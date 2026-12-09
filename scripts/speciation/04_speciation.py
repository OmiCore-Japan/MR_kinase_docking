#!/usr/bin/env python3
"""Spirolactam <-> quinoid speciation at pH 7.4 from the ensemble free energies.

Thermodynamic cycle, avoiding any absolute proton solvation free energy:

    C0  --dG_neutral-->  O0
    |                     |
    pKa_C                 pKa_O
    v                     v
    C-  --dG_anion---->   O-

    dG_a(open) - dG_a(closed) = dG_anion - dG_neutral
    => dpKa = pKa_open - pKa_closed = (dG_anion - dG_neutral) / (2.303 RT)

Absolute pKa is anchored on experiment rather than computed: the closed
spirolactam carries a fluorescein-type phenol, taken as pKa 6.4. Only the SHIFT
is computed. Populations at a given pH then follow from the four relative free
energies, with the deprotonated states placed at 2.303 RT (pKa - pH).
"""
import json, math, sys

RT = 0.0019872041 * 298.15
LN10RT = 2.302585 * RT
PKA_CLOSED_ANCHOR = 6.4      # fluorescein-type phenol, experimental
PH = 7.4

G = json.load(open("thermo/ensemble_G.json"))
cmpds = sorted({k.split("_")[0] for k in G})
print(f"{'cmpd':5s}{'dG_neutral':>12s}{'dG_anion':>11s}{'dpKa':>8s}"
      f"{'pKa_open':>10s}{'open % at pH 7.4':>18s}")
rows = {}
for c in cmpds:
    need = [f"{c}_closed_0", f"{c}_open_0", f"{c}_closed_m1", f"{c}_open_m1"]
    if not all(n in G for n in need):
        print(f"{c:5s}  incomplete ({[n for n in need if n not in G]})"); continue
    c0, o0, cm, om = (G[n]["G_ensemble_kcal"] for n in need)
    dG_n = o0 - c0
    dG_a = om - cm
    dpKa = (dG_a - dG_n) / LN10RT
    pKa_open = PKA_CLOSED_ANCHOR + dpKa
    # relative free energies at pH, reference = closed neutral
    gs = {"C0": 0.0,
          "C-": LN10RT * (PKA_CLOSED_ANCHOR - PH),
          "O0": dG_n,
          "O-": dG_n + LN10RT * (pKa_open - PH)}
    gmin = min(gs.values())
    w = {k: math.exp(-(v - gmin) / RT) for k, v in gs.items()}
    Z = sum(w.values())
    popen = 100.0 * (w["O0"] + w["O-"]) / Z
    rows[c] = dict(dG_neutral=dG_n, dG_anion=dG_a, dpKa=dpKa,
                   pKa_open=pKa_open, pct_open=popen,
                   pops={k: 100*v/Z for k, v in w.items()})
    print(f"{c:5s}{dG_n:12.2f}{dG_a:11.2f}{dpKa:8.2f}{pKa_open:10.2f}"
          f"{popen:17.2e}%")

if rows:
    print("\nSensitivity: GFN2-xTB error on a bond-breaking isomerisation is "
          "large.\nHow far would dG have to be WRONG for the open form to reach 1% "
          "at pH 7.4?")
    print(f"{'cmpd':5s}{'computed dG_n':>15s}{'dG_n for 1% open':>19s}{'error needed':>15s}")
    for c, r in rows.items():
        # solve for dG_n such that open population = 1%
        target = None
        lo, hi = -40.0, r["dG_neutral"]
        for _ in range(200):
            mid = (lo + hi) / 2
            pKo = PKA_CLOSED_ANCHOR + (r["dG_anion"] - mid) / LN10RT
            gs = {"C0": 0.0, "C-": LN10RT*(PKA_CLOSED_ANCHOR - PH),
                  "O0": mid, "O-": mid + LN10RT*(pKo - PH)}
            gmin = min(gs.values())
            w = {k: math.exp(-(v-gmin)/RT) for k, v in gs.items()}
            Z = sum(w.values()); p = 100*(w["O0"]+w["O-"])/Z
            if p < 1.0: hi = mid
            else: lo = mid
        target = (lo + hi) / 2
        print(f"{c:5s}{r['dG_neutral']:15.2f}{target:19.2f}"
              f"{r['dG_neutral']-target:15.2f}")
    json.dump(rows, open("thermo/speciation.json", "w"), indent=1)
    print("\nwrote thermo/speciation.json")
