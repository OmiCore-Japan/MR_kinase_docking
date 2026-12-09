#!/usr/bin/env python3
"""Drop non-protein buffer/cryoprotectant residues left in the KLIFS files.

6UNP carries cacodylate (CAS), whose arsenic has no AutoDock atom type, so every
docking at that receptor failed silently. These are rigid receptors with no
torsion tree, so deleting the ATOM lines is safe. Scans for every unsupported
type rather than special-casing arsenic."""
import glob, os, collections

VALID = {"C","A","N","NA","NS","OA","OS","SA","S","H","HD","HS","P","F","Cl","Br","I",
         "Mg","MG","Ca","CA","Mn","MN","Fe","FE","Zn","ZN"}
JUNK_RES = {"CAS","DMS","EDO","GOL","PEG","SO4","PO4","MES","TRS","EPE","IMD",
            "ACT","ACY","FMT","CIT","TAR","MPD","BME","DTT","NAG","BMA","PGE"}

fixed = collections.Counter()
for f in sorted(glob.glob("receptors/pdbqt/*.pdbqt")):
    lines = open(f).readlines()
    keep, dropped = [], collections.Counter()
    for ln in lines:
        if ln.startswith(("ATOM", "HETATM")):
            res = ln[17:20].strip()
            typ = ln[77:].strip()
            if res in JUNK_RES or (typ and typ not in VALID):
                dropped[f"{res}/{typ}"] += 1
                continue
        keep.append(ln)
    if dropped:
        open(f, "w").writelines(keep)
        tag = os.path.basename(f)[:-6]
        print(f"  {tag}: removed {dict(dropped)}")
        fixed[tag] = sum(dropped.values())
print(f"\nreceptors cleaned: {len(fixed)}")
