#!/usr/bin/env python3
"""Build a property-matched background ligand set for per-target normalisation.

Why this exists. A raw Vina score cannot be compared across different proteins:
a large greasy pocket scores almost anything at -10 kcal/mol, a small polar one
scores almost nothing below -7. Ranking 293 kinases by raw score therefore ranks
pockets by size, not compounds by affinity - this is the single most common way
an inverse-docking paper gets rejected.

The fix: dock a few hundred property-matched decoys into every receptor, giving
each receptor its own score distribution, then report each real compound as a
z-score against that distribution. A hit then means "this compound scores better
against this kinase than a typical molecule of the same size and greasiness
does", which is the claim we actually want to make.

Decoys are drawn from ChEMBL and matched to the 37 ligand states on MW, cLogP,
HBD, HBA, TPSA and rotatable bonds.
"""
import json, os, csv, random, time, urllib.request, urllib.parse, sys
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
L = os.path.join(HERE, "..", "ligands")
random.seed(20261206)

lig = list(csv.DictReader(open(f"{L}/ligand_states.tsv"), delimiter="\t"))
mws = [float(r["mw"]) for r in lig]
print(f"ligand states: {len(lig)}  MW {min(mws):.0f}-{max(mws):.0f}")

def props(m):
    return dict(mw=Descriptors.MolWt(m), logp=Crippen.MolLogP(m),
                hbd=rdMolDescriptors.CalcNumHBD(m), hba=rdMolDescriptors.CalcNumHBA(m),
                tpsa=rdMolDescriptors.CalcTPSA(m),
                rotb=rdMolDescriptors.CalcNumRotatableBonds(m))

# Sample ChEMBL across the MW window our compounds occupy.
BASE = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
pool, seen = [], set()
windows = [(260, 340), (340, 400), (400, 460), (460, 520), (520, 580)]
for lo, hi in windows:
    for offset in range(0, 1200, 300):
        q = urllib.parse.urlencode({
            "molecule_properties__full_mwt__gte": lo,
            "molecule_properties__full_mwt__lt": hi,
            "molecule_properties__alogp__gte": 2.5,
            "molecule_properties__alogp__lte": 7.0,
            "molecule_type": "Small molecule",
            "limit": 300, "offset": offset,
        })
        try:
            with urllib.request.urlopen(f"{BASE}?{q}", timeout=120) as r:
                d = json.load(r)
        except Exception as e:
            print(f"  chembl {lo}-{hi} off{offset}: {e}", file=sys.stderr); continue
        for mol in d.get("molecules", []):
            s = (mol.get("molecule_structures") or {}).get("canonical_smiles")
            cid = mol.get("molecule_chembl_id")
            if not s or cid in seen or "." in s:
                continue
            seen.add(cid)
            pool.append((cid, s))
        time.sleep(0.2)
    print(f"  MW {lo}-{hi}: pool now {len(pool)}", flush=True)

print(f"\nChEMBL pool: {len(pool)}")

cand = []
for cid, s in pool:
    m = Chem.MolFromSmiles(s)
    if m is None or Chem.GetFormalCharge(m) != 0:
        continue
    p = props(m)
    if not (260 <= p["mw"] <= 580 and 2.0 <= p["logp"] <= 7.5 and p["rotb"] <= 12):
        continue
    cand.append((cid, Chem.MolToSmiles(m), p))
print(f"drug-like neutral candidates: {len(cand)}")

# Match each ligand state to N decoys nearest in standardised property space.
ref = [props(Chem.MolFromSmiles(r["smiles"])) for r in lig]
keys = ["mw", "logp", "hbd", "hba", "tpsa", "rotb"]
import statistics as st
scale = {k: (st.pstdev([c[2][k] for c in cand]) or 1.0) for k in keys}

PER = 8                      # 37 x 8 = ~296 decoys
chosen, used = [], set()
for r in ref:
    d = sorted(((sum(((c[2][k]-r[k])/scale[k])**2 for k in keys), i)
                for i, c in enumerate(cand) if i not in used))
    for _, i in d[:PER]:
        used.add(i); chosen.append(cand[i])

print(f"matched decoys selected: {len(chosen)}")
with open(f"{L}/background_decoys.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["decoy_id", "chembl_id", "smiles", "mw", "logp", "hbd", "hba", "tpsa", "rotb"])
    for n, (cid, s, p) in enumerate(chosen, 1):
        w.writerow([f"DEC{n:04d}", cid, s] + [round(p[k], 2) for k in keys])

print("\nproperty match (ligands vs decoys):")
for k in keys:
    a = st.mean([r[k] for r in ref]); b = st.mean([c[2][k] for c in chosen])
    print(f"  {k:5s} ligands {a:7.2f}   decoys {b:7.2f}")
