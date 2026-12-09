#!/usr/bin/env python3
"""Download protein, co-crystal ligand and aligned 85-residue pocket for each
selected receptor. All three come back as mol2 regardless of endpoint name."""
import json, os, sys, time, urllib.request
from concurrent.futures import ThreadPoolExecutor

API = "https://klifs.net/api"
HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "receptors")
sel = json.load(open(f"{R}/receptor_selection.json"))
print(f"receptors to fetch: {len(sel)}", flush=True)

JOBS = [("structure_get_protein", "protein"),
        ("structure_get_ligand",  "ligand"),
        ("structure_get_pocket",  "pocket")]

def tag(s):
    return f"{s['_kinase_name']}_{s['pdb']}_alt{s.get('alt') or 'X'}_ch{s.get('chain') or 'X'}_{s['_role']}"

def fetch(args):
    s, (ep, sub) = args
    dest = f"{R}/raw/{sub}/{tag(s)}.mol2"
    if os.path.exists(dest) and os.path.getsize(dest) > 200:
        return ("skip", dest)
    url = f"{API}/{ep}?structure_ID={s['structure_ID']}"
    for a in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                data = r.read()
            if len(data) < 150 or b"TRIPOS" not in data[:400]:
                return ("empty", dest)
            open(dest, "wb").write(data)
            return ("ok", dest)
        except Exception as e:
            if a == 3:
                return (f"fail:{e}", dest)
            time.sleep(1.5 * (a + 1))

work = [(s, j) for s in sel for j in JOBS]
counts, done = {}, 0
with ThreadPoolExecutor(max_workers=10) as ex:
    for status, dest in ex.map(fetch, work):
        k = status.split(":")[0]
        counts[k] = counts.get(k, 0) + 1
        done += 1
        if done % 200 == 0:
            print(f"  {done}/{len(work)}  {counts}", flush=True)
print(f"\ndone {done}: {counts}")
for sub in ("protein", "ligand", "pocket"):
    n = len([f for f in os.listdir(f"{R}/raw/{sub}") if f.endswith('.mol2')])
    print(f"  {sub}: {n} files")
