#!/usr/bin/env python3
"""Define every ligand state to be screened, and check each one is chemically sane.

The 33 published compounds are taken as drawn. The four MR compounds are
additionally built in the ring-OPENED quinoid form: spirolactam opening is an
isomerisation, not a reaction, so the open form must come out with an identical
molecular formula to the closed form. That identity is asserted below - if it
fails, the SMILES is wrong, not the assertion.
"""
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
import os, csv, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SMI = os.path.join(HERE, "..", "..", "molecules", "all_compounds.smi")

pub = []
for line in open(SMI):
    line = line.strip()
    if not line:
        continue
    smi, name = line.split("\t")
    pub.append((name, smi))
print(f"published compounds read: {len(pub)}")

# Ring-opened quinoid forms. The spiro C-N bond breaks; the spiro carbon becomes
# xanthene C9 of a planar quinoid, and the lactam becomes an open benzamide.
OPEN = {
 "MR1": r"O=C(N/N=C1\C(=O)Nc2ccccc21)c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
 "MR2": r"O=C(N/N=C1\C(=O)N(Cc2ccccc2)c2ccccc21)c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
 "MR3": r"O=C(N/N=C/c1ccc(Cl)cc1Cl)c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
 "MR4": r"O=C(N/N=C/c1ccccc1[N+](=O)[O-])c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
}

closed = dict(pub)
states, bad = [], []

def row(sid, parent, form, smi):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        bad.append((sid, "unparseable", smi)); return None
    return dict(state_id=sid, parent=parent, form=form,
                smiles=Chem.MolToSmiles(m),
                formula=rdMolDescriptors.CalcMolFormula(m),
                mw=round(Descriptors.MolWt(m), 3),
                heavy=m.GetNumHeavyAtoms(),
                rotb=rdMolDescriptors.CalcNumRotatableBonds(m),
                charge=Chem.GetFormalCharge(m))

for name, smi in pub:
    r = row(name, name, "as-drawn", smi)
    if r: states.append(r)

print("\nring-opening check (formula must be identical to the closed form):")
for name, osmi in OPEN.items():
    rc = row(name, name, "closed", closed[name])
    ro = row(f"{name}_open", name, "open-quinoid", osmi)
    if ro is None:
        continue
    same = rc["formula"] == ro["formula"]
    print(f"  {name}: closed {rc['formula']}  open {ro['formula']}  "
          f"{'OK' if same else 'MISMATCH'}")
    if not same:
        bad.append((name, f"formula {rc['formula']} != {ro['formula']}", osmi))
    else:
        states.append(ro)

if bad:
    print("\nPROBLEMS:")
    for b in bad:
        print("  ", b)
    sys.exit(1)

out = os.path.join(HERE, "..", "ligands", "ligand_states.tsv")
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(states[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(states)
print(f"\nligand states to screen: {len(states)}  ->  {out}")
