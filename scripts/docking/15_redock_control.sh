#!/usr/bin/env bash
# Redocking control: can the pipeline put the co-crystal ligand back where the
# crystal says it is? 290 receptors have a bound ligand, so this is a direct,
# quantitative test of receptor preparation and box placement, independent of
# anything to do with the MR/TB/AA/AW compounds.
#
# Standard acceptance: symmetry-corrected RMSD <= 2.0 A against the crystal pose.
# A pipeline that redocks well below ~60% success is not fit to rank targets.
set -u
cd "$(dirname "$0")/.."
source scripts/resources.sh
OB=~/miniconda3/envs/crc/bin/obabel
VINA=~/miniconda3/envs/crc/bin/vina
OBRMS=~/miniconda3/envs/crc/bin/obrms

: > control/redock_rmsd.tsv
cat > control/one.sh <<'INNER'
#!/usr/bin/env bash
set -u
tag=$1; cx=$2; cy=$3; cz=$4
OB=~/miniconda3/envs/crc/bin/obabel
VINA=~/miniconda3/envs/crc/bin/vina
OBRMS=~/miniconda3/envs/crc/bin/obrms
xtal="receptors/raw/ligand/${tag}.mol2"
[ -s "$xtal" ] || exit 0
lp="control/lig_pdbqt/${tag}.pdbqt"
$OB "$xtal" -O "$lp" -p 7.4 >/dev/null 2>&1 || { echo -e "$tag\tNA\tNA\tprep-fail" >> control/redock_rmsd.tsv; exit 0; }
out="control/redock/${tag}.pdbqt"
sc=$($VINA --receptor "receptors/pdbqt/${tag}.pdbqt" --ligand "$lp" \
      --center_x $cx --center_y $cy --center_z $cz --size_x 24 --size_y 24 --size_z 24 \
      --exhaustiveness 8 --cpu 1 --seed 42 --num_modes 9 --out "$out" 2>/dev/null \
      | awk '$1=="1"{print $2;exit}')
[ -s "$out" ] || { echo -e "$tag\tNA\tNA\tdock-fail" >> control/redock_rmsd.tsv; exit 0; }
# best-pose RMSD and best-of-9 RMSD, symmetry corrected
top=$($OB "$out" -O /tmp/claude-1000/s/354708295265/scratchpad/rd_$$.sdf -f 1 -l 1 >/dev/null 2>&1 && \
      $OBRMS "$xtal" /tmp/claude-1000/s/354708295265/scratchpad/rd_$$.sdf 2>/dev/null | awk '{print $NF}')
allr=$($OB "$out" -O /tmp/claude-1000/s/354708295265/scratchpad/rda_$$.sdf >/dev/null 2>&1 && \
      $OBRMS "$xtal" /tmp/claude-1000/s/354708295265/scratchpad/rda_$$.sdf 2>/dev/null | awk '{print $NF}' | sort -n | head -1)
rm -f /tmp/claude-1000/s/354708295265/scratchpad/rd_$$.sdf /tmp/claude-1000/s/354708295265/scratchpad/rda_$$.sdf
echo -e "$tag\t${top:-NA}\t${allr:-NA}\t${sc:-NA}" >> control/redock_rmsd.tsv
INNER
chmod +x control/one.sh

awk -F'\t' 'NR>1{print $1"\t"$2"\t"$3"\t"$4}' receptors/boxes/boxes.tsv > control/recs.lst
N=$(wc -l < control/recs.lst)
echo "redocking up to $N receptors (only those with a co-crystal ligand)"
run_throttled xargs -r -a control/recs.lst -P "$SCREEN_NCORE" -L1 \
  bash -c './control/one.sh "$0" "$1" "$2" "$3"'

echo; echo "=== redocking control result ==="
awk -F'\t' '{
  if($2=="NA"){bad++; next}
  n++; t=$2+0; a=$3+0
  if(t<=2.0)ok2++; if(t<=1.0)ok1++; if(t<=2.5)ok25++
  if(a<=2.0)any2++
  s+=t; if(t>mx)mx=t
}END{
  printf "receptors redocked        : %d  (failed/no ligand: %d)\n", n, bad+0
  printf "top pose RMSD <= 1.0 A    : %d (%.1f%%)\n", ok1, 100*ok1/n
  printf "top pose RMSD <= 2.0 A    : %d (%.1f%%)   <- the acceptance criterion\n", ok2, 100*ok2/n
  printf "top pose RMSD <= 2.5 A    : %d (%.1f%%)\n", ok25, 100*ok25/n
  printf "any of 9 poses <= 2.0 A   : %d (%.1f%%)\n", any2, 100*any2/n
  printf "mean top-pose RMSD        : %.2f A   worst %.2f A\n", s/n, mx
}' control/redock_rmsd.tsv
