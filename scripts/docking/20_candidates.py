#!/usr/bin/env python3
"""The MR candidate-kinase shortlist, and the data behind the figures.

Four independent criteria, each of which a pocket-volume artefact tends to fail:
  C1 score     z <= -2.0 at that kinase
  C2 vs decoy  better than the BEST of the 64 arbitrary decoys at that same
               kinase (not merely better than their median)
  C3 geometry  the pose makes the canonical hinge backbone H-bond
  C4 subsite   the pose also contacts the gatekeeper (pos 45), i.e. it engages
               the back pocket rather than sitting in solvent-exposed space

C2 is deliberately harsh. The decoys reach a median best-z of -2.26 per kinase,
so 'z <= -2' on its own is unremarkable; requiring a compound to beat all 64
random molecules at the same pocket is what makes the claim mean something.
"""
import csv, json, collections, statistics as st

MADC = 1.4826
rows = list(csv.DictReader(open("results/scores.tsv"), delimiter="\t"))
for r in rows:
    r["score"] = float(r["score"]) if r["score"] != "NA" else None
stats = json.load(open("results/receptor_stats.json"))
bm = {(r["receptor"], r["ligand"]): r
      for r in csv.DictReader(open("results/binding_mode.tsv"), delimiter="\t")}
meta = {}
for r in csv.DictReader(open("receptors/receptor_selection.tsv"), delimiter="\t"):
    tag = f"{r['kinase_name']}_{r['pdb']}_alt{r['alt'] or 'X'}_ch{r['chain'] or 'X'}_{r['role']}"
    meta[tag] = r

MR = ["MR1", "MR2", "MR3", "MR4", "MR1_open", "MR2_open", "MR3_open", "MR4_open"]
by_rec = collections.defaultdict(lambda: {"decoy": [], "compound": []})
for r in rows:
    if r["score"] is not None and stats.get(r["receptor"], {}).get("flag") == "ok":
        by_rec[r["receptor"]][r["class"]].append(r)

out = []
for tag, d in by_rec.items():
    ds = [x["score"] for x in d["decoy"]]
    med = st.median(ds); mad = st.median([abs(s-med) for s in ds]) * MADC
    if mad <= 0.05:
        continue
    dz = sorted((s - med) / mad for s in ds)
    best_decoy_z = dz[0]
    for x in d["compound"]:
        if x["ligand"] not in MR:
            continue
        z = (x["score"] - med) / mad
        b = bm.get((tag, x["ligand"]))
        if b is None:
            continue
        out.append(dict(
            kinase=meta[tag]["kinase_name"], receptor=tag, role=meta[tag]["role"],
            tier=meta[tag]["tier"], pdb=meta[tag]["pdb"],
            ligand=x["ligand"], form="open" if x["ligand"].endswith("_open") else "closed",
            score=x["score"], z=round(z, 3),
            best_decoy_z=round(best_decoy_z, 3),
            beats_all_decoys=int(z < best_decoy_z),
            hinge_hbond=int(b["hinge_hbond"]), gatekeeper=int(b["gatekeeper"]),
            dfg=int(b["dfg"]), n_contacts=int(b["n_contacts"]),
            back_pocket_n=int(b["back_pocket_n"]),
            C1=int(z <= -2.0), C2=int(z < best_decoy_z),
            C3=int(b["hinge_hbond"] == "1"), C4=int(b["gatekeeper"] == "1")))
for r in out:
    r["n_criteria"] = r["C1"] + r["C2"] + r["C3"] + r["C4"]

out.sort(key=lambda r: (-r["n_criteria"], r["z"]))
with open("results/mr_candidates.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(out)

print(f"MR compound-kinase pairs evaluated: {len(out)}\n")
print("Attrition through the four criteria:")
n = len(out)
for lab, key in (("C1  z <= -2.0", "C1"), ("C2  beats all 64 decoys", "C2"),
                 ("C3  hinge H-bond", "C3"), ("C4  gatekeeper contact", "C4")):
    k = sum(r[key] for r in out)
    print(f"  {lab:28s} {k:5d}  ({100*k/n:5.1f}%)")
print()
for k in (4, 3, 2):
    s = [r for r in out if r["n_criteria"] >= k]
    print(f"  passing >= {k} criteria: {len(s):4d}   distinct kinases {len({r['kinase'] for r in s}):3d}")

print("\n" + "=" * 92)
print("ALL FOUR CRITERIA  — the MR candidate shortlist")
print("=" * 92)
print(f"{'kinase':10s}{'cmpd':11s}{'form':7s}{'role':9s}{'z':>7s}{'bestDecoy':>10s}"
      f"{'contacts':>9s}{'tier':>5s}{'pdb':>6s}")
top = [r for r in out if r["n_criteria"] == 4]
for r in top:
    print(f"{r['kinase']:10s}{r['ligand']:11s}{r['form']:7s}{r['role']:9s}"
          f"{r['z']:7.2f}{r['best_decoy_z']:10.2f}{r['n_contacts']:9d}"
          f"{r['tier']:>5s}{r['pdb']:>6s}")
print(f"\n{len(top)} pairs, {len({r['kinase'] for r in top})} distinct kinases")
cf = collections.Counter(r["form"] for r in top)
print(f"by ring form: {dict(cf)}")
