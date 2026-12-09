#!/usr/bin/env python3
"""Per-target normalisation of the screen, and the validation that decides
whether any of it can be believed.

Normalisation is robust (median / MAD), not mean / sd. 0.47% of dockings return
a POSITIVE score - the ligand could not be placed without a clash - and those
values run to +51 kcal/mol. A single such outlier in a 64-decoy sample inflates
the standard deviation enough to crush every z-score at that target toward zero,
which would hide real hits at exactly the targets where the pocket is tight.
Median and MAD are unmoved by them.

A receptor is marked UNRELIABLE when more than 10% of its decoys fail to dock:
its pocket is occluded or its box is mis-centred, so neither its scores nor its
normalisation mean anything.

z is defined so that MORE NEGATIVE = BETTER, matching docking-score convention:
    z = (score - median_decoy) / (1.4826 * MAD_decoy)
"""
import csv, os, statistics as st, collections, json

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")
REC = os.path.join(HERE, "..", "receptors")

rows = list(csv.DictReader(open(f"{RES}/scores.tsv"), delimiter="\t"))
for r in rows:
    r["score"] = float(r["score"]) if r["score"] != "NA" else None
print(f"rows: {len(rows)}")

meta = {}
for r in csv.DictReader(open(f"{REC}/receptor_selection.tsv"), delimiter="\t"):
    tag = f"{r['kinase_name']}_{r['pdb']}_alt{r['alt'] or 'X'}_ch{r['chain'] or 'X'}_{r['role']}"
    meta[tag] = r

by_rec = collections.defaultdict(lambda: {"decoy": [], "compound": []})
for r in rows:
    if r["score"] is not None:
        by_rec[r["receptor"]][r["class"]].append(r)

MADC = 1.4826
stats, unreliable = {}, []
for tag, d in by_rec.items():
    ds = [x["score"] for x in d["decoy"]]
    npos = sum(1 for s in ds if s > 0)
    med = st.median(ds)
    mad = st.median([abs(s - med) for s in ds]) * MADC
    stats[tag] = dict(n_decoy=len(ds), n_pos_decoy=npos, median=med, mad=mad,
                      mean=st.mean(ds), sd=st.pstdev(ds),
                      best_decoy=min(ds))
    if npos > 0.10 * len(ds) or mad <= 0.05:
        unreliable.append(tag)
        stats[tag]["flag"] = "UNRELIABLE"
    else:
        stats[tag]["flag"] = "ok"

print(f"receptors: {len(stats)}   flagged UNRELIABLE: {len(unreliable)}")
for t in sorted(unreliable):
    s = stats[t]
    print(f"  {t}: {s['n_pos_decoy']}/{s['n_decoy']} decoys clashed, MAD {s['mad']:.2f}")

# why robust matters, in one number
infl = [(stats[t]["sd"] / stats[t]["mad"], t) for t in stats if stats[t]["mad"] > 0.05]
infl.sort(reverse=True)
print(f"\nsd/MAD ratio - how far outliers inflate the naive spread:")
print(f"  median across receptors: {st.median([x[0] for x in infl]):.2f}")
for ratio, t in infl[:5]:
    print(f"  {t}: sd {stats[t]['sd']:.2f} vs MAD {stats[t]['mad']:.2f}  ({ratio:.1f}x)")

out = []
for r in rows:
    if r["class"] != "compound" or r["score"] is None:
        continue
    s = stats[r["receptor"]]
    z = (r["score"] - s["median"]) / s["mad"] if s["mad"] > 0.05 else None
    m = meta.get(r["receptor"], {})
    out.append(dict(
        kinase=m.get("kinase_name", "?"), receptor=r["receptor"],
        role=m.get("role", "?"), tier=m.get("tier", "?"),
        pdb=m.get("pdb", "?"), resolution=m.get("resolution", ""),
        ligand=r["ligand"], score=r["score"],
        z=round(z, 3) if z is not None else "",
        decoy_median=round(s["median"], 3), decoy_mad=round(s["mad"], 3),
        best_decoy=round(s["best_decoy"], 2),
        pct_rank_vs_decoys=round(
            100.0 * sum(1 for x in by_rec[r["receptor"]]["decoy"]
                        if x["score"] < r["score"]) / s["n_decoy"], 1),
        flag=s["flag"]))

out.sort(key=lambda x: (x["z"] if x["z"] != "" else 0))
with open(f"{RES}/compound_zscores.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(out)
json.dump(stats, open(f"{RES}/receptor_stats.json", "w"), indent=1)
print(f"\nwrote {len(out)} compound z-scores -> results/compound_zscores.tsv")
