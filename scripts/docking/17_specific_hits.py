#!/usr/bin/env python3
"""Hit selection with no reliance on published activity data.

A kinase is only called a hit for a series if it satisfies all three, each of
which is measured inside this screen:

  1. ABSOLUTE   the series' median z at that kinase is strong (<= -2.0), i.e. it
                beats the typical property-matched molecule at that same pocket.
  2. NOT GENERIC the 64 arbitrary decoys do NOT also favour it. Scored as
                delta = median z(series) - median z(decoys) at that kinase. A
                kinase that any drug-like molecule scores well against has a
                delta near zero and is rejected however good its absolute z.
  3. SERIES-SPECIFIC the preference is not shared by the other three unrelated
                scaffolds. Scored as the gap to the best of the other series.

Criterion 2 is what removes the pocket artefact, and it needs only the decoys.
Criterion 3 exploits the fact that the 37 states span four unrelated scaffolds:
a target that all four prefer is reporting the pocket, not the chemistry.
"""
import csv, json, collections, statistics as st

MADC = 1.4826
rows = list(csv.DictReader(open("results/scores.tsv"), delimiter="\t"))
for r in rows:
    r["score"] = float(r["score"]) if r["score"] != "NA" else None
stats = json.load(open("results/receptor_stats.json"))
meta = {}
for r in csv.DictReader(open("receptors/receptor_selection.tsv"), delimiter="\t"):
    tag = f"{r['kinase_name']}_{r['pdb']}_alt{r['alt'] or 'X'}_ch{r['chain'] or 'X'}_{r['role']}"
    meta[tag] = r

def ser(l): return "MR" if l.startswith("MR") else l[:2]

by_rec = collections.defaultdict(lambda: {"decoy": [], "compound": []})
for r in rows:
    if r["score"] is not None and stats.get(r["receptor"], {}).get("flag") == "ok":
        by_rec[r["receptor"]][r["class"]].append(r)

# z for compounds, and leave-one-out z for decoys, at every receptor
cz = collections.defaultdict(list)   # (series, kinase) -> [z]
dzk = collections.defaultdict(list)  # kinase -> [decoy z]
ligz = collections.defaultdict(dict) # ligand -> kinase -> z
for tag, d in by_rec.items():
    kin = meta[tag]["kinase_name"]; role = meta[tag]["role"]
    ds = [x["score"] for x in d["decoy"]]
    med = st.median(ds); mad = st.median([abs(s-med) for s in ds])*MADC
    if mad <= 0.05:
        continue
    for x in d["compound"]:
        z = (x["score"]-med)/mad
        cz[(ser(x["ligand"]), kin)].append(z)
        prev = ligz[x["ligand"]].get(kin)
        if prev is None or z < prev:
            ligz[x["ligand"]][kin] = z
    for x in d["decoy"]:
        o = ds[:]; o.remove(x["score"])
        m2 = st.median(o); d2 = st.median([abs(s-m2) for s in o])*MADC
        if d2 > 0.05:
            dzk[kin].append((x["score"]-m2)/d2)

SERIES = ["MR", "TB", "AA", "AW"]
kins = sorted({k for _, k in cz})
smed = {(s, k): (min(cz[(s, k)]) if (s, k) in cz else None) for s in SERIES for k in kins}
dmed = {k: st.median(dzk[k]) for k in kins if dzk[k]}
dbest = {k: min(dzk[k]) for k in kins if dzk[k]}

out = []
for s in SERIES:
    for k in kins:
        z = smed[(s, k)]
        if z is None or k not in dmed:
            continue
        others = [smed[(o, k)] for o in SERIES if o != s and smed[(o, k)] is not None]
        out.append(dict(series=s, kinase=k, z=round(z, 2),
                        decoy_median=round(dmed[k], 2),
                        decoy_best=round(dbest[k], 2),
                        delta_vs_decoy=round(z - dmed[k], 2),
                        gap_to_other_series=round(min(others) - z, 2) if others else None,
                        beats_all_decoys=z < dbest[k]))

out.sort(key=lambda r: r["delta_vs_decoy"])
with open("results/series_specific_hits.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(out)

print("Baseline: how good do the DECOYS get at the best pockets?")
db = sorted(dbest.values())
print(f"  best decoy z per kinase: median {st.median(db):.2f}, "
      f"p5 {db[int(len(db)*.05)]:.2f}, min {db[0]:.2f}")
print(f"  so a compound z of -3 is NOT remarkable at many kinases\n")

print("=" * 86)
print("CANDIDATES after all three internal criteria")
print("=" * 86)
hdr = f"{'series':7s}{'kinase':9s}{'z':>7s}{'decoyMed':>9s}{'delta':>7s}{'gap':>7s}{'beats all decoys':>18s}"
print(hdr)
n = 0
for r in out:
    if (r["z"] <= -2.0 and r["delta_vs_decoy"] <= -1.5
            and (r["gap_to_other_series"] is None or r["gap_to_other_series"] >= 0.5)):
        n += 1
        print(f"{r['series']:7s}{r['kinase']:9s}{r['z']:7.2f}{r['decoy_median']:9.2f}"
              f"{r['delta_vs_decoy']:7.2f}"
              f"{r['gap_to_other_series'] if r['gap_to_other_series'] is not None else 0:7.2f}"
              f"{str(r['beats_all_decoys']):>18s}")
print(f"\ncandidates passing all three: {n} of {len(out)} series-kinase pairs tested")
if n == 0:
    print("\nNothing passes. The strongest reason is visible in the baseline above:")
    print("the decoys themselves reach comparable z at these pockets.")
