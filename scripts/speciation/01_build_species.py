#!/usr/bin/env python3
"""Build starting 3D structures for the speciation study.

Species, per MR compound:
  closed_0   neutral spirolactam        (2 phenol OH, spiro sp3 C)
  open_0     neutral quinoid            (1 phenol OH, 1 amide NH, quinone ring)
  closed_m1  mono-anion, one phenolate
  open_m1    mono-anion, phenolate quinoid

The neutral pair is a proton-conserving isomerisation, so its dG is well defined
on its own. The anions are needed because fluorescein-type phenols have pKa near
6.4, so at pH 7.4 the phenol is mostly deprotonated and the anionic branch is
what actually dominates the equilibrium. Without them the pH question cannot be
answered, only the gas-phase-like neutral one.
"""
import os
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolDescriptors
RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "structures")
SMI = os.path.join(HERE, "..", "..", "molecules", "all_compounds.smi")

closed = {}
for line in open(SMI):
    s, n = line.strip().split("\t")
    if n.startswith("MR"):
        closed[n] = s

OPEN = {
 "MR1": r"O=C(N/N=C1\C(=O)Nc2ccccc21)c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
 "MR2": r"O=C(N/N=C1\C(=O)N(Cc2ccccc2)c2ccccc21)c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
 "MR3": r"O=C(N/N=C/c1ccc(Cl)cc1Cl)c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
 "MR4": r"O=C(N/N=C/c1ccccc1[N+](=O)[O-])c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
}

def deprotonate_phenol(smi):
    """Remove the proton from an aromatic phenol, giving the mono-anion."""
    m = Chem.MolFromSmiles(smi)
    patt = Chem.MolFromSmarts("[OX2H]c")
    hits = m.GetSubstructMatches(patt)
    if not hits:
        return None
    rw = Chem.RWMol(m)
    o = rw.GetAtomWithIdx(hits[0][0])
    o.SetNoImplicit(True); o.SetNumExplicitHs(0); o.SetFormalCharge(-1)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return Chem.MolToSmiles(out)

def write_xyz(name, smi, charge):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        print(f"  {name}: UNPARSEABLE"); return None
    m = Chem.AddHs(m)
    ps = AllChem.ETKDGv3(); ps.randomSeed = 20261206; ps.useSmallRingTorsions = True
    cids = AllChem.EmbedMultipleConfs(m, numConfs=20, params=ps)
    if not cids:
        ps.useRandomCoords = True
        cids = AllChem.EmbedMultipleConfs(m, numConfs=20, params=ps)
    if not cids:
        print(f"  {name}: EMBED FAILED"); return None
    res = AllChem.MMFFOptimizeMoleculeConfs(m, mmffVariant="MMFF94s", maxIters=3000)
    ok = [(e, c) for (conv, e), c in zip(res, cids) if conv == 0]
    if not ok:
        ok = [(e, c) for (conv, e), c in zip(res, cids)]
    e, cid = min(ok)
    conf = m.GetConformer(cid)
    path = f"{OUT}/{name}.xyz"
    with open(path, "w") as fh:
        fh.write(f"{m.GetNumAtoms()}\n")
        fh.write(f"{name} charge={charge} MMFF={e:.3f} "
                 f"{rdMolDescriptors.CalcMolFormula(m)}\n")
        for a in m.GetAtoms():
            p = conf.GetAtomPosition(a.GetIdx())
            fh.write(f"{a.GetSymbol():2s} {p.x:12.6f} {p.y:12.6f} {p.z:12.6f}\n")
    with open(f"{OUT}/{name}.charge", "w") as fh:
        fh.write(f"{charge}\n")
    print(f"  {name:16s} {rdMolDescriptors.CalcMolFormula(m):18s} "
          f"atoms {m.GetNumAtoms():3d}  charge {charge:+d}  confs {len(cids)}")
    return path

print("building starting geometries (ETKDGv3 + MMFF94s, best of 20 confs)\n")
manifest = []
for c in ("MR1", "MR2", "MR3", "MR4"):
    for form, smi in (("closed", closed[c]), ("open", OPEN[c])):
        if write_xyz(f"{c}_{form}_0", smi, 0):
            manifest.append((f"{c}_{form}_0", c, form, 0, smi))
        an = deprotonate_phenol(smi)
        if an and write_xyz(f"{c}_{form}_m1", an, -1):
            manifest.append((f"{c}_{form}_m1", c, form, -1, an))
    print()

import csv
with open(f"{OUT}/manifest.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["species", "compound", "form", "charge", "smiles"])
    w.writerows(manifest)
print(f"species built: {len(manifest)}  -> structures/manifest.tsv")
