#!/usr/bin/env python3
"""Literature-free validation: do the 64 random decoys pick the same "hits"?

This test uses no published activity data at all. Each decoy is z-scored by
leave-one-out against the other 63 at the same receptor, exactly as the compounds
were, and then ranked across kinases the same way. The decoys are 64 arbitrary
ChEMBL molecules with no connection to this programme.

If the top kinases for the decoys are the same as the top kinases for the
compounds, then the ranking is a property of those kinases' pockets and not of
the compounds - and no published IC50 is needed to establish that.

Second test, also internal: scaffold specificity. The 37 states span four
chemically unrelated scaffolds. Real molecular recognition would make target
profiles agree WITHIN a series more than BETWEEN series. If within- and
between-series agreement are the same, the profiles are not reporting chemistry.
"""
import csv, collections, statistics as st, json, itertools

rows = list(csv.DictReader(open("results/scores.tsv"), delimiter="\t"))
for r in rows:
    r["score"] = float(r["score"]) if r["score"] != "NA" else None
stats = json.load(open("results/receptor_stats.json"))
meta = {}
for r in csv.DictReader(open("receptors/receptor_selection.tsv"), delimiter="\t"):
    tag = f"{r['kinase_name']}_{r['pdb']}_alt{r['alt'] or 'X'}_ch{r['chain'] or 'X'}_{r['role']}"
    meta[tag] = r

MADC = 1.4826
by_rec = collections.defaultdict(lambda: {"decoy": [], "compound": []})
for r in rows:
    if r["score"] is not None and stats.get(r["receptor"], {}).get("flag") == "ok":
        by_rec[r["receptor"]][r["class"]].append(r)

# leave-one-out z for every decoy, same recipe as the compounds got
dz = []
for tag, d in by_rec.items():
    ds = [x["score"] for x in d["decoy"]]
    for x in d["decoy"]:
        others = [s for s in ds if s is not x]
        others = ds[:]; others.remove(x["score"])
        med = st.median(others)
        mad = st.median([abs(s - med) for s in others]) * MADC
        if mad <= 0.05:
            continue
        dz.append(dict(kinase=meta[tag]["kinase_name"], role=meta[tag]["role"],
                       ligand=x["ligand"], z=(x["score"] - med) / mad))

cz = [r for r in csv.DictReader(open("results/compound_zscores.tsv"), delimiter="\t")
      if r["flag"] == "ok" and r["z"] != ""]
for r in cz:
    r["z"] = float(r["z"])

def top_counts(recs, N=20):
    best = {}
    for r in recs:
        k = (r["ligand"], r["kinase"])
        if k not in best or r["z"] < best[k]["z"]:
            best[k] = r
    ks = {r["kinase"] for r in recs}
    c = collections.Counter(); roles = collections.Counter()
    ligs = sorted({r["ligand"] for r in recs})
    for lig in ligs:
        v = sorted((best[(lig, k)]["z"], k, best[(lig, k)]["role"])
                   for k in ks if (lig, k) in best)
        for _, k, ro in v[:N]:
            c[k] += 1; roles[ro] += 1
    return c, roles, len(ligs)

cc, crole, nlig_c = top_counts(cz)
dc, drole, nlig_d = top_counts(dz)

print("=" * 72)
print("TEST 1 — do 64 arbitrary decoys pick the same top kinases?")
print("=" * 72)
print(f"{'kinase':10s} {'compounds':>12s} {'decoys':>12s}")
for k, n in cc.most_common(12):
    print(f"{k:10s} {n}/{nlig_c:<10d} {dc.get(k,0)}/{nlig_d:<10d}"
          f"  ({100*n/nlig_c:.0f}% vs {100*dc.get(k,0)/nlig_d:.0f}%)")

shared = set(k for k, _ in cc.most_common(20)) & set(k for k, _ in dc.most_common(20))
print(f"\noverlap of the two top-20 kinase lists: {len(shared)}/20 = {100*len(shared)/20:.0f}%")
print(f"  shared: {', '.join(sorted(shared))}")
import math
exp = 20 * 20 / len({r['kinase'] for r in cz})
print(f"  overlap expected if independent: {exp:.1f}/20")

print("\nDFG-out share of the top 20 (base rate 16% of receptors):")
for nm, roles in (("compounds", crole), ("decoys", drole)):
    t = sum(roles.values())
    print(f"  {nm:10s} " + "  ".join(f"{k} {100*v/t:.0f}%" for k, v in sorted(roles.items())))

print("\n" + "=" * 72)
print("TEST 2 — scaffold specificity: within-series vs between-series agreement")
print("=" * 72)
best = {}
for r in cz:
    k = (r["ligand"], r["kinase"])
    if k not in best or r["z"] < best[k]["z"]:
        best[k] = r
ks = sorted({r["kinase"] for r in cz})
prof = {}
for lig in sorted({r["ligand"] for r in cz}):
    prof[lig] = [best[(lig, k)]["z"] if (lig, k) in best else 0.0 for k in ks]

def spearman(a, b):
    def rk(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0]*len(v)
        for i, j in enumerate(o): r[j] = i
        return r
    ra, rb = rk(a), rk(b); n = len(a)
    ma, mb = st.mean(ra), st.mean(rb)
    num = sum((ra[i]-ma)*(rb[i]-mb) for i in range(n))
    den = (sum((x-ma)**2 for x in ra)*sum((x-mb)**2 for x in rb))**0.5
    return num/den

def series(l): return "MR" if l.startswith("MR") else l[:2]
within, between = [], []
for a, b in itertools.combinations(sorted(prof), 2):
    r = spearman(prof[a], prof[b])
    (within if series(a) == series(b) else between).append(r)
print(f"within-series  profile correlation: median {st.median(within):.3f}  (n={len(within)})")
print(f"between-series profile correlation: median {st.median(between):.3f}  (n={len(between)})")
print(f"difference: {st.median(within)-st.median(between):+.3f}")
print("\nIf the screen reported chemistry, within-series would be much higher.")
