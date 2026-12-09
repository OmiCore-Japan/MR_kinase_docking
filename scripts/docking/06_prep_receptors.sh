#!/usr/bin/env bash
# mol2 -> pdbqt receptors, protonated at pH 7.4. One obabel call per receptor,
# fanned out over the allowed core budget at low priority.
set -u
cd "$(dirname "$0")/.."
source scripts/resources.sh
OB=~/miniconda3/envs/crc/bin/obabel

prep_one() {
    local f="$1" tag
    tag=$(basename "$f" .mol2)
    local out="receptors/pdbqt/${tag}.pdbqt"
    [ -s "$out" ] && return 0
    $OB "$f" -O "$out" -xr -p 7.4 >/dev/null 2>&1
    [ -s "$out" ] || echo "FAILED $tag" >> logs/06_failures.txt
}
export -f prep_one; export OB

: > logs/06_failures.txt
ls receptors/raw/protein/*.mol2 | \
  run_throttled xargs -P "$SCREEN_NCORE" -I{} bash -c 'prep_one "$@"' _ {}

echo "pdbqt written: $(ls receptors/pdbqt/*.pdbqt 2>/dev/null | wc -l)"
echo "failures: $(wc -l < logs/06_failures.txt)"
