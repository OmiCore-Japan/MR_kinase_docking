#!/usr/bin/env bash
# Throughput benchmark: N random (receptor, ligand) pairs at the real parallelism
# and the real Vina settings. Measures wall time, so parallel and memory-bandwidth
# contention are included rather than assumed away.
set -u
cd "$(dirname "$0")/.."
source scripts/resources.sh
VINA=~/miniconda3/envs/crc/bin/vina
N=${1:-960}
B=/tmp/claude-1000/s/354708295265/scratchpad/bench_tp
rm -rf $B; mkdir -p $B

# all receptor/ligand ids
awk -F'\t' 'NR>1{print $1"\t"$2"\t"$3"\t"$4}' receptors/boxes/boxes.tsv > $B/recs
ls ligands/pdbqt/*.pdbqt | xargs -n1 basename | sed 's/.pdbqt//' > $B/ligs
NR_=$(wc -l < $B/recs); NL=$(wc -l < $B/ligs)

# random pairs, reproducible
awk -v n="$N" -v nr="$NR_" -v nl="$NL" 'BEGIN{srand(7);for(i=0;i<n;i++)print int(rand()*nr)+1"\t"int(rand()*nl)+1}' > $B/pairs

cat > $B/one.sh <<'INNER'
#!/usr/bin/env bash
ri=$1; li=$2; B=$3
IFS=$'\t' read -r tag cx cy cz <<< "$(sed -n "${ri}p" $B/recs)"
lig=$(sed -n "${li}p" $B/ligs)
s=$(date +%s.%N)
sc=$(~/miniconda3/envs/crc/bin/vina --receptor receptors/pdbqt/$tag.pdbqt \
  --ligand ligands/pdbqt/$lig.pdbqt --center_x $cx --center_y $cy --center_z $cz \
  --size_x 24 --size_y 24 --size_z 24 --exhaustiveness 8 --cpu 1 --seed 42 \
  --num_modes 5 --out $B/out_${tag}_${lig}.pdbqt 2>/dev/null | awk '$1=="1"{print $2}')
e=$(date +%s.%N)
echo -e "$tag\t$lig\t${sc:-ERR}\t$(echo "$e-$s"|bc)"
INNER
chmod +x $B/one.sh

echo "pairs=$N  receptors=$NR_  ligands=$NL  parallel=$SCREEN_NCORE"
T0=$(date +%s.%N)
run_throttled xargs -a $B/pairs -P "$SCREEN_NCORE" -L1 bash -c "$B/one.sh \$0 \$1 $B" > $B/results.tsv
T1=$(date +%s.%N)

WALL=$(echo "$T1-$T0"|bc)
OK=$(awk -F'\t' '$3!="ERR"' $B/results.tsv | wc -l)
ERR=$(awk -F'\t' '$3=="ERR"' $B/results.tsv | wc -l)
echo
echo "wall seconds for $N dockings: $WALL"
echo "ok=$OK err=$ERR"
awk -F'\t' '$3!="ERR"{t+=$4;n++; if($4>mx)mx=$4; s+=$3}END{
  printf "mean core-seconds/docking: %.1f\nmax: %.1f\nmean score: %.2f\n", t/n, mx, s/n}' $B/results.tsv
echo "throughput: $(echo "scale=2; $N/$WALL" | bc) dockings/sec"
echo
TOTAL=$(( 332 * 333 ))
echo "full screen = 332 receptors x 333 ligands = $TOTAL dockings"
echo "projected wall HOURS: $(echo "scale=2; $TOTAL*$WALL/$N/3600" | bc)"
