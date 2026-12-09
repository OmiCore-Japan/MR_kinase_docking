#!/usr/bin/env python3
"""Cut the 296-decoy background down to 64 while preserving its distribution.

A plain random 64 would preserve the means but wander on the tails, and the
tails are what set the standard deviation the z-scores are divided by. So this
stratifies on MW quartile x cLogP median (8 strata), allocates the 64 slots in
proportion to stratum size, and samples within stratum with a fixed seed. The
unused 232 stay on disk: if a hit later looks marginal we can top up the
normalisation at that one target cheaply, without redoing anything.
"""
import csv, os, random, statistics as st

HERE = os.path.dirname(os.path.abspath(__file__))
L = os.path.join(HERE, "..", "ligands")
N_TARGET = 64
random.seed(20261206)

rows = list(csv.DictReader(open(f"{L}/background_decoys.tsv"), delimiter="\t"))
for r in rows:
    for k in ("mw", "logp", "hbd", "hba", "tpsa", "rotb"):
        r[k] = float(r[k])
print(f"full background: {len(rows)} decoys")

mws = sorted(r["mw"] for r in rows)
q = [mws[int(len(mws) * f)] for f in (0.25, 0.50, 0.75)]
lp_med = st.median(r["logp"] for r in rows)

def stratum(r):
    mwb = sum(r["mw"] > t for t in q)          # 0..3
    lpb = int(r["logp"] > lp_med)              # 0..1
    return (mwb, lpb)

strata = {}
for r in rows:
    strata.setdefault(stratum(r), []).append(r)

# proportional allocation, largest-remainder so the total lands exactly on 64
raw = {k: len(v) / len(rows) * N_TARGET for k, v in strata.items()}
alloc = {k: int(v) for k, v in raw.items()}
rem = sorted(strata, key=lambda k: raw[k] - alloc[k], reverse=True)
i = 0
while sum(alloc.values()) < N_TARGET:
    alloc[rem[i % len(rem)]] += 1
    i += 1

chosen = []
for k in sorted(strata):
    pool = sorted(strata[k], key=lambda r: r["decoy_id"])
    take = min(alloc[k], len(pool))
    chosen.extend(random.sample(pool, take))
    print(f"  stratum MW-q{k[0]} logP-{'hi' if k[1] else 'lo'}: "
          f"{len(pool):3d} available -> {take} taken")

assert len(chosen) == N_TARGET, f"allocated {len(chosen)}, wanted {N_TARGET}"
chosen.sort(key=lambda r: r["decoy_id"])

with open(f"{L}/background_decoys_64.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
    w.writeheader(); w.writerows(chosen)

lig = list(csv.DictReader(open(f"{L}/ligand_states.tsv"), delimiter="\t"))
print(f"\nselected {len(chosen)} decoys -> ligands/background_decoys_64.tsv")
print("\ndistribution check (did the subset keep the shape?)")
print(f"{'':6s} {'296 mean':>9s} {'64 mean':>9s} {'296 sd':>8s} {'64 sd':>8s}")
for k in ("mw", "logp", "hbd", "hba", "tpsa", "rotb"):
    a = [r[k] for r in rows]; b = [r[k] for r in chosen]
    print(f"{k:6s} {st.mean(a):9.2f} {st.mean(b):9.2f} "
          f"{st.pstdev(a):8.2f} {st.pstdev(b):8.2f}")

with open(f"{L}/screen_ligands.txt", "w") as fh:
    for r in lig:
        fh.write(f"{r['state_id']}\tcompound\n")
    for r in chosen:
        fh.write(f"{r['decoy_id']}\tdecoy\n")
print(f"\nscreen list: {len(lig)} compounds + {len(chosen)} decoys = "
      f"{len(lig)+len(chosen)} ligands per receptor")
print(f"total dockings: {(len(lig)+len(chosen)) * 332}")
