#!/usr/bin/env python3
"""SMILES -> 3D -> PDBQT for the 37 compound states and the 296 decoys.

RDKit ETKDGv3 for the embedding and MMFF94s for the relaxation (better ring
geometry than obabel --gen3d on the MR spiro systems), then Meeko writes the
PDBQT with Vina atom types and rotatable-bond tree.
"""
import os, csv, sys, multiprocessing as mp
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from meeko import MoleculePreparation, PDBQTWriterLegacy
RDLogger.DisableLog("rdApp.*")

HERE = os.path.dirname(os.path.abspath(__file__))
L = os.path.join(HERE, "..", "ligands")
OUT = f"{L}/pdbqt"

def build(job):
    name, smi = job
    dest = f"{OUT}/{name}.pdbqt"
    if os.path.exists(dest) and os.path.getsize(dest) > 200:
        return (name, "skip")
    try:
        m = Chem.MolFromSmiles(smi)
        if m is None:
            return (name, "parse-fail")
        m = Chem.AddHs(m)
        ps = AllChem.ETKDGv3()
        ps.randomSeed = 20261206
        ps.useSmallRingTorsions = True
        if AllChem.EmbedMolecule(m, ps) != 0:
            ps.useRandomCoords = True
            if AllChem.EmbedMolecule(m, ps) != 0:
                return (name, "embed-fail")
        try:
            AllChem.MMFFOptimizeMolecule(m, mmffVariant="MMFF94s", maxIters=2000)
        except Exception:
            AllChem.UFFOptimizeMolecule(m, maxIters=2000)
        prep = MoleculePreparation()
        setups = prep.prepare(m)
        txt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
        if not ok:
            return (name, f"pdbqt-fail:{err}")
        open(dest, "w").write(txt)
        return (name, "ok")
    except Exception as e:
        return (name, f"error:{type(e).__name__}:{e}")

jobs = []
for r in csv.DictReader(open(f"{L}/ligand_states.tsv"), delimiter="\t"):
    jobs.append((r["state_id"], r["smiles"]))
n_cmpd = len(jobs)
for r in csv.DictReader(open(f"{L}/background_decoys.tsv"), delimiter="\t"):
    jobs.append((r["decoy_id"], r["smiles"]))
print(f"compounds {n_cmpd} + decoys {len(jobs)-n_cmpd} = {len(jobs)}", flush=True)

NPROC = int(os.environ.get("SCREEN_NCORE", "32"))
with mp.Pool(NPROC) as pool:
    res = pool.map(build, jobs, chunksize=4)

from collections import Counter
c = Counter(s.split(":")[0] for _, s in res)
print(f"results: {dict(c)}")
bad = [(n, s) for n, s in res if s not in ("ok", "skip")]
for n, s in bad[:20]:
    print(f"  BAD {n}: {s}")
if bad:
    open(f"{L}/prep_failures.txt", "w").write("\n".join(f"{n}\t{s}" for n, s in bad))
print(f"pdbqt files: {len([f for f in os.listdir(OUT) if f.endswith('.pdbqt')])}")
