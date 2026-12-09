#!/usr/bin/env bash
# Primary kinome screen: 332 receptors x 101 ligands = 33,532 dockings.
#
# Resumable: the worklist is filtered against pairs already recorded, so this can
# be stopped and restarted without losing or repeating work.
# Fail-loud: a failed docking is written as a STATUS=err row rather than dropped,
# so a silently missing target can never be mistaken for a target that scored badly.
# Each worker appends to its own shard, so there is no concurrent-write race.
set -u
cd "$(dirname "$0")/.."
source scripts/resources.sh

VINA=~/miniconda3/envs/crc/bin/vina
EXH=8
BOX=24
RES=results
mkdir -p $RES/poses $RES/shards

# ---- build the worklist -------------------------------------------------------
awk -F'\t' 'NR>1{print $1"\t"$2"\t"$3"\t"$4}' receptors/boxes/boxes.tsv > $RES/receptors.lst
cut -f1,2 ligands/screen_ligands.txt > $RES/ligands.lst

# pairs already done (from any previous run)
cat $RES/shards/*.tsv 2>/dev/null | awk -F'\t' '{print $1"\t"$2}' | sort -u > $RES/.done
NDONE=$(wc -l < $RES/.done)

awk -F'\t' 'NR==FNR{r[FNR]=$0; nr=FNR; next}
            {l[FNR]=$0; nl=FNR}
            END{for(i=1;i<=nr;i++) for(j=1;j<=nl;j++) print r[i]"\t"l[j]}' \
    $RES/receptors.lst $RES/ligands.lst > $RES/.allpairs

# NOTE: do not use the NR==FNR idiom here. When .done is empty, FNR never
# advances for it, so NR==FNR stays true across the whole second file and every
# pair is wrongly treated as already done - which silently produces an empty
# worklist and a "finished" run that did nothing.
if [ -s "$RES/.done" ]; then
    awk -F'\t' 'ARGIND==1{d[$1"\t"$2]=1; next} !( ($1"\t"$5) in d )' \
        "$RES/.done" "$RES/.allpairs" > $RES/worklist.tsv
else
    cp "$RES/.allpairs" "$RES/worklist.tsv"
fi

NTOTAL=$(wc -l < $RES/.allpairs)
NTODO=$(wc -l < $RES/worklist.tsv)
echo "total pairs   : $NTOTAL"
echo "already done  : $NDONE"
echo "to run        : $NTODO"
echo "parallelism   : $SCREEN_NCORE cores, nice +$SCREEN_NICE, GPU blocked"
echo "started       : $(date -Is)"
echo

if [ "$NTODO" -eq 0 ]; then
    if [ "$NDONE" -ge "$NTOTAL" ]; then
        echo "nothing to do - all $NTOTAL pairs already recorded."
    else
        echo "ABORT: worklist is empty but only $NDONE of $NTOTAL pairs are done." >&2
        echo "Refusing to report success on a run that did nothing." >&2
        exit 2
    fi
fi

# ---- the unit of work ---------------------------------------------------------
cat > $RES/dock_one.sh <<'INNER'
#!/usr/bin/env bash
# args: receptor_tag cx cy cz ligand_id ligand_class
set -u
if [ $# -ne 6 ]; then
    echo "dock_one.sh: expected 6 args, got $# ($*)" >&2
    exit 64
fi
tag=$1; cx=$2; cy=$3; cz=$4; lig=$5; cls=$6
case "$cls" in compound|decoy) ;; *) echo "bad class '$cls'" >&2; exit 64;; esac
VINA=~/miniconda3/envs/crc/bin/vina
SHARD=results/shards/part_$$.tsv

if [ "$cls" = "compound" ]; then
    outf="results/poses/${tag}__${lig}.pdbqt"; modes=9
else
    outf=$(mktemp /tmp/claude-1000/s/354708295265/scratchpad/dk.XXXXXX.pdbqt); modes=3
fi

t0=$(date +%s.%N)
raw=$($VINA --receptor "receptors/pdbqt/${tag}.pdbqt" \
            --ligand "ligands/pdbqt/${lig}.pdbqt" \
            --center_x "$cx" --center_y "$cy" --center_z "$cz" \
            --size_x 24 --size_y 24 --size_z 24 \
            --exhaustiveness 8 --cpu 1 --seed 42 --num_modes $modes \
            --out "$outf" 2>&1)
rc=$?
t1=$(date +%s.%N)
secs=$(echo "$t1-$t0" | bc)

best=$(echo "$raw" | awk '$1=="1"{print $2; exit}')
if [ $rc -ne 0 ] || [ -z "$best" ]; then
    msg=$(echo "$raw" | grep -iE "error|exception" | head -1 | tr '\t\n' '  ' | cut -c1-120)
    printf "%s\t%s\t%s\tNA\tNA\t%.1f\terr\t%s\n" \
           "$tag" "$lig" "$cls" "$secs" "${msg:-no-score-parsed}" >> "$SHARD"
else
    second=$(echo "$raw" | awk '$1=="2"{print $2; exit}')
    printf "%s\t%s\t%s\t%s\t%s\t%.1f\tok\t\n" \
           "$tag" "$lig" "$cls" "$best" "${second:-NA}" "$secs" >> "$SHARD"
fi
[ "$cls" = "decoy" ] && rm -f "$outf"
exit 0
INNER
chmod +x $RES/dock_one.sh

# ---- run ----------------------------------------------------------------------
# -r is essential: without it GNU xargs runs the command ONCE with no arguments
# when the input is empty, which produced a junk result row.
run_throttled xargs -r -a $RES/worklist.tsv -P "$SCREEN_NCORE" -L1 \
    bash -c './results/dock_one.sh "$0" "$1" "$2" "$3" "$4" "$5"'

# ---- collate ------------------------------------------------------------------
{
  printf "receptor\tligand\tclass\tscore\tscore2\tseconds\tstatus\tnote\n"
  cat $RES/shards/*.tsv | sort -u
} > $RES/scores.tsv

NROW=$(( $(wc -l < $RES/scores.tsv) - 1 ))
NOK=$(awk -F'\t' 'NR>1 && $7=="ok"' $RES/scores.tsv | wc -l)
NERR=$(awk -F'\t' 'NR>1 && $7=="err"' $RES/scores.tsv | wc -l)
echo
echo "finished  : $(date -Is)"
echo "rows      : $NROW   ok: $NOK   err: $NERR"
echo "poses kept: $(ls $RES/poses/*.pdbqt 2>/dev/null | wc -l)"
if [ "$NERR" -gt 0 ]; then
  echo "--- error notes (top 10 by frequency) ---"
  awk -F'\t' 'NR>1 && $7=="err"{print $8}' $RES/scores.tsv | sort | uniq -c | sort -rn | head -10
fi
