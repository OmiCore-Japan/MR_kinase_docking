#!/usr/bin/env python3
"""Does the screen recover the targets that were measured in the lab?

The TB and AA papers report nanomolar IC50s against a defined kinase panel. If
the screen cannot rank those kinases highly for those compounds, then it has no
standing to make claims about MR1-MR4 either, and the docking stage should be
replaced rather than built on. This is the load-bearing test of the whole
exercise, so it is run before any hit is looked at.

Measured values, from literature/FOUND.md:
  TB 2024 Pharmaceuticals (6h = TB7/TB9/TB10 family, 6i):
      6h  EGFR 73.2 nM, Her2 23.2 nM, CDK2 284 nM, AURKC 11 nM
      6i  EGFR 30.1 nM, CDK2 364 nM
  AA 2023 Pharmaceuticals (5k):
      EGFR / Her2 / VEGFR2 / CDK2 all 40-204 nM
Panel kinases as named in KLIFS: EGFR, ERBB2 (Her2), KDR (VEGFR2), CDK2, AURKC.
"""
import csv, os, collections, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
rows = [r for r in csv.DictReader(open(f"{RES}/compound_zscores.tsv"), delimiter="\t")
        if r["flag"] == "ok" and r["z"] != ""]
for r in rows:
    r["z"] = float(r["z"]); r["score"] = float(r["score"])
print(f"usable compound-receptor pairs: {len(rows)}")

# best z per (ligand, kinase): a kinase may contribute DFG-in and DFG-out
best = {}
for r in rows:
    k = (r["ligand"], r["kinase"])
    if k not in best or r["z"] < best[k]["z"]:
        best[k] = r
kinases = sorted({r["kinase"] for r in rows})
NK = len(kinases)
print(f"kinases with usable statistics: {NK}")

def ranking(lig):
    v = sorted((best[(lig, k)]["z"], k) for k in kinases if (lig, k) in best)
    return [k for _, k in v], {k: i + 1 for i, (_, k) in enumerate(v)}

PANEL = ["EGFR", "ERBB2", "KDR", "CDK2", "AURKC"]
series = collections.defaultdict(list)
for r in rows:
    s = r["ligand"].rstrip("_open")
    s = "".join(c for c in s if c.isalpha())
    series[s].append(r["ligand"])

print("\n" + "=" * 78)
print("VALIDATION: rank of the measured panel kinases, out of %d" % NK)
print("=" * 78)
print(f"{'compound':10s} " + "".join(f"{p:>8s}" for p in PANEL) + "   best-ranked kinase")
hits_in_top10 = tot = 0
for lig in [l for l in sorted(set(sum(series.values(), []))) if l.startswith(("TB", "AA"))]:
    order, rank = ranking(lig)
    cells = ""
    for p in PANEL:
        rk = rank.get(p)
        if rk is None:
            cells += f"{'-':>8s}"
        else:
            cells += f"{rk:>8d}"
            tot += 1
            if rk <= 10:
                hits_in_top10 += 1
    print(f"{lig:10s} {cells}   {order[0]} (z={best[(lig,order[0])]['z']:.2f})")
print(f"\npanel kinases landing in each compound's top 10: {hits_in_top10}/{tot} "
      f"({100*hits_in_top10/tot:.0f}%)")
print(f"expected by chance if ranking were random: {100*10/NK:.1f}%")

print("\n" + "=" * 78)
print("Panel-kinase ranks, pooled by series (median rank out of %d)" % NK)
print("=" * 78)
for s in ("TB", "AA", "MR", "AW"):
    ligs = [l for l in sorted(set(sum(series.values(), []))) if l.startswith(s)]
    if not ligs:
        continue
    print(f"  {s} (n={len(ligs)})")
    for p in PANEL:
        rks = []
        for lig in ligs:
            _, rank = ranking(lig)
            if p in rank:
                rks.append(rank[p])
        if rks:
            print(f"     {p:6s} median rank {st.median(rks):6.0f}   best {min(rks):4d}   "
                  f"worst {max(rks):4d}")
