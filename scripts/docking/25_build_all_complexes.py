#!/usr/bin/env python3
"""v2: assemble receptor + MR pose complexes for ALL 18 passing candidates.

Supersedes 22_build_complexes.py, which capped the set at 8 (PICK[:8]) for the
original Figure 6 and left ten passing pairs - JAK1 and FGFR4 among them, both
named in the abstract - with no structural figure at all.

Differences from 22:
  * every candidate with n_criteria == 4 is built, not the first eight;
  * tool paths are resolved at run time instead of hard-coded to a conda prefix
    that only existed on the machine the first version was run on;
  * output goes to structural/complexes_all/, leaving the v1 assets untouched.
Contact geometry and KLIFS role assignment are unchanged from 22, so the eight
complexes common to both versions rebuild identically.
"""
import csv, os, subprocess, json, math, shutil, sys

os.chdir(os.path.dirname(os.path.abspath(__file__)) + "/..")
sys.path.insert(0, "scripts")

OB = shutil.which("obabel") or os.path.expanduser("~/miniconda3/envs/crc/bin/obabel")
if not os.path.exists(OB):
    sys.exit("Open Babel not found")
OUT = "structural/complexes_all"
os.makedirs(OUT, exist_ok=True)

def rows(path):
    # the candidate table was written with CRLF; int("4\r") raises
    with open(path, newline="") as fh:
        for r in csv.DictReader((l.replace("\r", "") for l in fh), delimiter="\t"):
            yield r

cand = [r for r in rows("results/mr_candidates.tsv") if int(r["n_criteria"]) == 4]
cand.sort(key=lambda r: float(r["z"]))
print(f"candidates passing all four criteria: {len(cand)}")

klifs = {}
for s in json.load(open("receptors/klifs_all_structures.json")):
    k = f"{s['_kinase_name']}_{s['pdb']}_alt{s.get('alt') or 'X'}_ch{s.get('chain') or 'X'}"
    klifs.setdefault(k, s["pocket"])

THREE2ONE = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
 "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P",
 "SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M"}
ROLE = {}
for p in range(1, 9):   ROLE[p] = "G-rich loop"
ROLE[17] = "catalytic Lys"
for p in range(19, 31): ROLE[p] = "aC-helix"
ROLE[45] = "gatekeeper"
for p in (46, 47, 48):  ROLE[p] = "hinge"
for p in (81, 82, 83):  ROLE[p] = "DFG"

def read_pocket(path):
    res, order, on = {}, [], False
    for line in open(path):
        if line.startswith("@<TRIPOS>ATOM"): on = True; continue
        if line.startswith("@<TRIPOS>BOND"): break
        if not on: continue
        p = line.split()
        if len(p) < 9: continue
        if p[6] not in res:
            res[p[6]] = (p[7], []); order.append(p[6])
        res[p[6]][1].append((p[1], p[5].split(".")[0], float(p[2]), float(p[3]), float(p[4])))
    return [res[k] for k in order]

def align(obs, ref):
    n, m = len(obs), len(ref); NEG = -1e9
    dp = [[NEG]*(m+1) for _ in range(n+1)]; bt = [[None]*(m+1) for _ in range(n+1)]
    dp[0][0] = 0
    for j in range(1, m+1): dp[0][j] = -0.1*j; bt[0][j] = "skip"
    for i in range(1, n+1):
        for j in range(1, m+1):
            sc = 2.0 if obs[i-1] == ref[j-1] else -1.0
            best, how = dp[i-1][j-1]+sc, "match"
            if dp[i][j-1]-0.1 > best: best, how = dp[i][j-1]-0.1, "skip"
            dp[i][j], bt[i][j] = best, how
    i, j, out = n, m, [None]*n
    while i > 0 and j > 0:
        if bt[i][j] == "match": out[i-1] = j; i -= 1; j -= 1
        else: j -= 1
    return out

def read_pose(path):
    out = []
    for line in open(path):
        if line.startswith("ENDMDL"): break
        if line.startswith(("ATOM", "HETATM")):
            t = line[77:].strip()
            if t in ("HD", "H", "HS"): continue
            el = t if t in ("Cl", "Br") else t[:1]
            out.append((el, float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return out

from mol2_to_pdb import convert as mol2pdb

manifest = []
for r in cand:
    tag, lig = r["receptor"], r["ligand"]
    name = f"{r['kinase']}__{lig}"
    if any(m["name"] == name for m in manifest):      # INSR appears twice, with
        name = f"{r['kinase']}__{lig}__{r['pdb']}"    # different compounds
    rec_mol2 = f"receptors/raw/protein/{tag}.mol2"
    pose = f"results/poses/{tag}__{lig}.pdbqt"
    if not (os.path.exists(rec_mol2) and os.path.exists(pose)):
        print(f"  SKIP {name}: missing input"); continue

    rec_pdb = f"{OUT}/{name}_receptor.pdb"
    mol2pdb(rec_mol2, rec_pdb)              # not obabel: it renumbers residues
    lig_sdf = f"{OUT}/{name}_ligand.sdf"
    subprocess.run([OB, pose, "-O", lig_sdf, "-f", "1", "-l", "1"], capture_output=True)

    pocket = read_pocket(f"receptors/raw/pocket/{tag}.mol2")
    ref = klifs["_".join(tag.split("_")[:-1])]
    obs = ["".join(c for c in rn if c.isalpha())[:3].upper() for rn, _ in pocket]
    pos = align([THREE2ONE.get(o, "X") for o in obs], ref)
    atoms = read_pose(pose)

    contacts = []
    for (rname, ratoms), p in zip(pocket, pos):
        if p is None: continue
        best, hb = 999.0, False
        for an, ae, x, y, z in ratoms:
            for le, lx, ly, lz in atoms:
                d = math.sqrt((x-lx)**2 + (y-ly)**2 + (z-lz)**2)
                best = min(best, d)
                if an in ("N", "O") and le in ("N","O","F","S","Cl","Br") and d <= 3.4:
                    hb = True
        if best <= 4.5:
            contacts.append(dict(resn="".join(c for c in rname if c.isalpha()),
                                 resi="".join(c for c in rname if c.isdigit()),
                                 klifs_pos=p, role=ROLE.get(p, ""),
                                 min_dist=round(best, 2), hbond=int(hb)))
    contacts.sort(key=lambda c: c["min_dist"])
    json.dump(contacts, open(f"{OUT}/{name}_contacts.json", "w"), indent=1)
    manifest.append(dict(name=name, kinase=r["kinase"], ligand=lig,
                         form="open" if lig.endswith("_open") else "closed",
                         pdb=r["pdb"], role=r["role"], z=r["z"], receptor=tag,
                         receptor_pdb=rec_pdb, ligand_sdf=lig_sdf,
                         n_contacts=len(contacts),
                         n_hbond=sum(c["hbond"] for c in contacts)))
    print(f"  {name:26s} z={float(r['z']):6.2f}  {len(contacts):2d} contacts, "
          f"{sum(c['hbond'] for c in contacts)} H-bond res   "
          f"roles: {','.join(sorted({c['role'] for c in contacts if c['role']}))}")

json.dump(manifest, open(f"{OUT}/manifest.json", "w"), indent=1)
print(f"\ncomplexes built: {len(manifest)}")
