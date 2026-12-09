#!/usr/bin/env python3
"""Closed spirolactam vs ring-opened quinoid: a fully internal, paired test.

This is the strongest comparison the screen supports, and it needs no published
activity data and no assumption about the decoy set. Each MR compound was
screened in both ring forms. The two forms are isomers - identical molecular
formula, identical atom count, identical mass - so any difference in how they
dock cannot be an artefact of ligand size, greasiness or property mismatch
against the decoys. The decoy distribution cancels, because both forms are
z-scored against the SAME decoys at the SAME receptor.

Test: paired by kinase, across all 289 kinases, for each of the four compounds.
"""
import csv, statistics as st, collections

rows = [r for r in csv.DictReader(open("results/compound_zscores.tsv"), delimiter="\t")
        if r["flag"] == "ok" and r["z"] != ""]
for r in rows:
    r["z"] = float(r["z"])

z = collections.defaultdict(dict)          # ligand -> kinase -> best z
for r in rows:
    k, l = r["kinase"], r["ligand"]
    if k not in z[l] or r["z"] < z[l][k]:
        z[l][k] = r["z"]

def sign_test(diffs):
    """Two-sided exact sign test; no distributional assumption."""
    from math import comb
    n = sum(1 for d in diffs if d != 0)
    k = sum(1 for d in diffs if d < 0)
    p = sum(comb(n, i) for i in range(0, min(k, n - k) + 1)) / 2**n * 2
    return k, n, min(p, 1.0)

print("Paired comparison, open (quinoid) minus closed (spirolactam).")
print("Negative difference = the OPEN form docks better.\n")
print(f"{'cmpd':6s}{'kinases':>8s}{'median dz':>11s}{'mean dz':>9s}"
      f"{'open better':>13s}{'sign-test p':>13s}")
alld = []
for c in ("MR1", "MR2", "MR3", "MR4"):
    o, cl = f"{c}_open", c
    ks = sorted(set(z[o]) & set(z[cl]))
    d = [z[o][k] - z[cl][k] for k in ks]
    alld += d
    kk, n, p = sign_test(d)
    print(f"{c:6s}{len(ks):8d}{st.median(d):11.2f}{st.mean(d):9.2f}"
          f"{f'{kk}/{n}':>13s}{p:13.2e}")

kk, n, p = sign_test(alld)
print(f"\npooled: {kk}/{n} kinases favour the open form, median "
      f"{st.median(alld):.2f} z   p = {p:.2e}")

print("\nSanity check - the same test on pairs that should show NOTHING.")
print("TB7/TB9 are 3-F and 4-F regioisomers; AW6/AW7 are 3-OMe and 4-OMe.")
print("A near-zero result here shows the test is not simply manufacturing effects.\n")
for a, b in (("TB7", "TB9"), ("AW6", "AW7"), ("AA7", "AA9")):
    ks = sorted(set(z[a]) & set(z[b]))
    d = [z[a][k] - z[b][k] for k in ks]
    kk, n, p = sign_test(d)
    print(f"  {a} vs {b}: median dz {st.median(d):+.2f}  "
          f"{kk}/{n} favour {a}  p = {p:.2g}")

print("\nWhere the open form gains most (top 15 kinases by mean gain over 4 cmpds):")
gain = {}
for k in sorted(set(z["MR1"]) & set(z["MR1_open"])):
    g = []
    for c in ("MR1", "MR2", "MR3", "MR4"):
        if k in z[c] and k in z[f'{c}_open']:
            g.append(z[f'{c}_open'][k] - z[c][k])
    if len(g) == 4:
        gain[k] = st.mean(g)
for k, g in sorted(gain.items(), key=lambda kv: kv[1])[:15]:
    zo = st.mean(z[f'{c}_open'][k] for c in ("MR1","MR2","MR3","MR4"))
    print(f"  {k:10s} mean gain {g:6.2f} z   mean open-form z {zo:6.2f}")
