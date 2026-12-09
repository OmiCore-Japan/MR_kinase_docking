#!/usr/bin/env python3
"""Choose the receptor set: the best experimental structure per human kinase.

Ranking within a kinase (all preferences are hard filters first, then a sort):
  hard   complete pocket     missing_residues == 0 and missing_atoms == 0
  hard   resolution present and <= 3.0 A
  prefer an orthosteric ligand is bound (defines the pocket centre reliably)
  sort   KLIFS quality_score desc, then resolution asc

Two receptors are kept per kinase where available: the best DFG-in structure
(type-I / type-1.5 binding) and the best DFG-out structure (type-II, back
pocket). The MR spirolactams are large and rigid, so the back pocket is a real
possibility and worth carrying rather than assuming away.
"""
import json, os, collections, csv

HERE = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(HERE, "..", "receptors")
rows = json.load(open(f"{R}/klifs_all_structures.json"))
print(f"structures loaded: {len(rows)}")

def ok(s, tier=1):
    """tier 1 = publication-grade; tier 2 = usable, flagged, for kinases with
    nothing better. Tier is carried through to the results so any hit resting on
    a tier-2 receptor can be re-checked before it is believed."""
    if s.get("species") != "Human" or not s.get("pocket"):
        return False
    res = s.get("resolution")
    if tier == 1:
        if s.get("missing_residues", 99) != 0 or s.get("missing_atoms", 99) != 0:
            return False
        return res is not None and 0 < res <= 3.0
    # tier 2: allow a few gaps and lower resolution
    if (s.get("missing_residues") or 0) > 3 or (s.get("missing_atoms") or 0) > 12:
        return False
    return res is not None and 0 < res <= 3.5

def key(s):
    has_lig = 1 if (s.get("ligand") not in (0, "0", "", None)) else 0
    return (-has_lig, -(s.get("quality_score") or 0), s.get("resolution") or 9.9)

by_kin = collections.defaultdict(list)
for s in rows:
    if ok(s, 1):
        s["_tier"] = 1
        by_kin[s["_kinase_name"]].append(s)
print(f"kinases with tier-1 structures: {len(by_kin)}")

# second pass: kinases that tier 1 could not serve at all
t2 = collections.defaultdict(list)
for s in rows:
    if s["_kinase_name"] not in by_kin and ok(s, 2):
        s["_tier"] = 2
        t2[s["_kinase_name"]].append(s)
print(f"kinases rescued at tier 2:      {len(t2)}")
by_kin.update(t2)
print(f"kinases total:                  {len(by_kin)}")

selected = []
for kin, structs in sorted(by_kin.items()):
    for dfg in ("in", "out"):
        cand = [s for s in structs if (s.get("DFG") or "").lower() == dfg]
        if cand:
            best = sorted(cand, key=key)[0]
            best["_role"] = f"DFG-{dfg}"
            selected.append(best)
    # kinase with no DFG annotation at all: still take its best structure
    if not any(s["_kinase_name"] == kin for s in selected):
        best = sorted(structs, key=key)[0]
        best["_role"] = "DFG-na"
        selected.append(best)

json.dump(selected, open(f"{R}/receptor_selection.json", "w"), indent=1)

cols = ["_kinase_name", "_kinase_full", "kinase_ID", "structure_ID", "pdb", "alt",
        "chain", "_role", "_tier", "DFG", "aC_helix", "resolution", "quality_score",
        "ligand"]
with open(f"{R}/receptor_selection.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow([c.lstrip("_") for c in cols])
    for s in selected:
        w.writerow([s.get(c, "") for c in cols])

nkin = len({s["_kinase_name"] for s in selected})
cnt = collections.Counter(s["_role"] for s in selected)
tiers = collections.Counter(s["_tier"] for s in selected)
print(f"\nselected {len(selected)} receptors across {nkin} kinases")
for k, v in sorted(cnt.items()):
    print(f"  {k}: {v}")
for k, v in sorted(tiers.items()):
    print(f"  tier {k}: {v}")
with_lig = sum(1 for s in selected if s.get("ligand") not in (0, "0", "", None))
print(f"  with co-crystal ligand: {with_lig}/{len(selected)}")

# sanity: are the kinases with measured data for this compound set present?
for t in ["EGFR", "ErbB2", "HER2", "KDR", "VEGFR2", "CDK2", "AurC", "AURKC",
          "mTOR", "ABL1", "SRC", "GSK3B"]:
    hits = [s for s in selected if s["_kinase_name"].upper() == t.upper()]
    if hits:
        print(f"  control {t:8s} -> " + ", ".join(f"{h['pdb']}({h['_role']})" for h in hits))
