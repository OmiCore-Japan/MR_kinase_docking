#!/usr/bin/env bash
# CREST conformer/rotamer ensembles at GFN2-xTB with ALPB water, for all 16
# species. The spirolactam and the quinoid have different flexibility, so
# comparing single conformers would bias the dG; each form needs its own
# Boltzmann-weighted ensemble.
#
# --noreftopo is required: the closed->open isomerisation changes bonding, and
# CREST's default topology check would abort runs where a structure relaxes
# across that boundary.
set -u
cd "$(dirname "$0")/.."
source ../kinome_screen/scripts/resources.sh
CREST=~/miniconda3/envs/crc/bin/crest
NTHREAD=6

run_one() {
    local sp=$1
    local chrg; chrg=$(cat structures/${sp}.charge)
    local d=crest/${sp}
    [ -s "$d/crest_conformers.xyz" ] && { echo "  $sp already done"; return 0; }
    mkdir -p "$d"
    ( cd "$d" && nice -n 15 $CREST ../../structures/${sp}.xyz \
        --gfn2 --alpb water --chrg "$chrg" --noreftopo -T $NTHREAD \
        > crest.log 2>&1 )
    if [ -s "$d/crest_conformers.xyz" ]; then
        n=$(grep -c "^ *[0-9]*$" "$d/crest_conformers.xyz" 2>/dev/null || echo 0)
        echo "  $sp OK  ($(grep -c "Energy" "$d/crest_conformers.xyz" 2>/dev/null || echo ?) confs)"
    else
        echo "  $sp FAILED - see $d/crest.log"
    fi
}
export -f run_one; export CREST NTHREAD

cut -f1 structures/manifest.tsv | tail -n +2 > crest/species.lst
echo "running CREST on $(wc -l < crest/species.lst) species, ${NTHREAD} threads each"
echo "started $(date -Is)"
OMP_NUM_THREADS=$NTHREAD MKL_NUM_THREADS=$NTHREAD \
  xargs -r -a crest/species.lst -P 16 -I{} bash -c 'run_one "$@"' _ {}
echo "finished $(date -Is)"
