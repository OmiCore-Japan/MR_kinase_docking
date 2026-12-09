#!/usr/bin/env python3
"""Publication multi-panel figures for the MR1-MR4 kinome screen.

Design constraints applied (validated palette, see logs):
  form encoding  closed #257de0 / open #f47230 - PASS all-pairs light & dark
                 (CVD dE 26.6, normal-vision dE 35.2)
  relief rule    orange is 2.88:1 on white, below 3:1, so every series carries a
                 visible direct label in addition to the legend
  sequential     single blue hue, light->dark, for magnitude
  diverging      blue<->red with a GRAY midpoint for signed differences
  no dual axes anywhere; thin marks; recessive grid; legend for every >=2 series
"""
import csv, json, collections, math, statistics as st
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import matplotlib.colors as mcolors
import numpy as np

CLOSED, OPEN = "#257de0", "#f47230"
INK, INK2, GRID = "#191919", "#666666", "#e8e8e8"
BLUE_RAMP = ["#cce3fd","#9dc8f7","#6aabf1","#338ced","#2370cd","#1757ac","#0e3d7e"]
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8,
    "axes.edgecolor": INK2, "axes.linewidth": 0.6, "axes.labelcolor": INK,
    "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "legend.frameon": False,
    "figure.dpi": 150, "savefig.dpi": 400, "savefig.bbox": "tight",
})

def style(ax, grid="y"):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.5, zorder=0)
        ax.set_axisbelow(True)

# ---------------------------------------------------------------- load
cand = list(csv.DictReader(open("results/mr_candidates.tsv"), delimiter="\t"))
for r in cand:
    for k in ("z", "best_decoy_z", "score"):
        r[k] = float(r[k])
    for k in ("C1","C2","C3","C4","n_criteria","hinge_hbond","gatekeeper","dfg",
              "n_contacts","back_pocket_n"):
        r[k] = int(r[k])
bm = list(csv.DictReader(open("results/binding_mode.tsv"), delimiter="\t"))
CMPD = ["MR1","MR2","MR3","MR4"]

def pairs(lig):
    return [r for r in cand if r["ligand"] == lig]

# ================================================================ FIGURE 1
fig = plt.figure(figsize=(7.4, 6.6))
gs = fig.add_gridspec(2, 2, hspace=0.50, wspace=0.26)

# --- A: ranked z curves, closed vs open, per compound
axA = fig.add_subplot(gs[0, 0])
decoy_best = sorted({(r["kinase"], r["best_decoy_z"]) for r in cand},
                    key=lambda t: t[1])
db = [v for _, v in decoy_best]
for lig, ls in ((None, None),):
    pass
for c in CMPD:
    for form, col in (("", CLOSED), ("_open", OPEN)):
        v = sorted(r["z"] for r in pairs(c + form))
        axA.plot(range(1, len(v)+1), v, color=col, lw=0.9, alpha=0.55, zorder=3)
# bold the median curve of each form for legibility
for form, col, lab in (("", CLOSED, "closed spirolactam"), ("_open", OPEN, "ring-opened quinoid")):
    mats = [sorted(r["z"] for r in pairs(c + form)) for c in CMPD]
    n = min(len(m) for m in mats)
    med = [st.median([m[i] for m in mats]) for i in range(n)]
    axA.plot(range(1, n+1), med, color=col, lw=2.0, zorder=5, label=lab)
axA.plot(range(1, len(db)+1), db, color=INK2, lw=1.2, ls=(0,(4,2)), zorder=4,
         label="best of 64 decoys")
axA.axhline(-2, color=INK2, lw=0.5, ls=":", zorder=2)
axA.set_xlabel("kinase, ranked by z-score"); axA.set_ylabel("robust z-score")
axA.set_title("a   Kinome-wide landscape")
# Clip to the informative band: a handful of clashing poses run to z > +15 and
# would otherwise compress everything that matters into a few pixels.
axA.set_ylim(-5.2, 2.6); axA.set_xlim(0, 330)
axA.annotate("closed spirolactam", xy=(136, 1.28), color=CLOSED,
             fontsize=7, fontweight="bold")
axA.annotate("ring-opened quinoid", xy=(136, -2.52), color=OPEN,
             fontsize=7, fontweight="bold")
axA.annotate("best of 64 decoys", xy=(136, -4.45), color=INK2, fontsize=7,
             fontweight="bold")
axA.annotate("a few clashing poses above z = +2.6 are clipped",
             xy=(0.985, 0.035), xycoords="axes fraction", ha="right",
             fontsize=6, color=INK2)
style(axA, "y")

# --- B: paired delta z per compound
axB = fig.add_subplot(gs[0, 1])
rng = np.random.default_rng(7)
stats_txt = []
for i, c in enumerate(CMPD):
    zc = {r["kinase"]: r["z"] for r in pairs(c)}
    zo = {r["kinase"]: r["z"] for r in pairs(c + "_open")}
    ks = sorted(set(zc) & set(zo))
    d = np.array([zo[k] - zc[k] for k in ks])
    x = i + rng.normal(0, 0.075, len(d))
    axB.scatter(x, d, s=3.0, color=OPEN, alpha=0.30, lw=0, zorder=3)
    axB.plot([i-0.30, i+0.30], [np.median(d)]*2, color=INK, lw=2.0, zorder=6)
    frac = 100*np.mean(d < 0)
    stats_txt.append((i, np.median(d), frac))
    axB.annotate(f"{frac:.0f}%", xy=(i, 1.33), ha="center", fontsize=7.5,
                 color=INK, fontweight="bold")
axB.axhline(0, color=INK2, lw=0.8, zorder=2)
axB.set_xticks(range(4)); axB.set_xticklabels(CMPD)
axB.set_ylabel("Δz   (open − closed)")
axB.set_title("b   Ring form, paired by kinase")
axB.set_ylim(-6.2, 2.0)
axB.annotate("open form binds better ↓", xy=(0.03, 0.055), xycoords="axes fraction",
             fontsize=7, color=OPEN, fontweight="bold")
axB.annotate("% of kinases favouring the open form", xy=(0.985, 0.045),
             xycoords="axes fraction", ha="right", fontsize=6.3, color=INK2)
style(axB, "y")

# --- C: binding-mode criteria by form
axC = fig.add_subplot(gs[1, 0])
feats = [("hinge\nH-bond", "hinge_hbond"), ("gate-\nkeeper", "gatekeeper"),
         ("DFG\nmotif", "dfg"), ("hinge\ncontact", "hinge_contact")]
w = 0.36
for j, (form, col, lab) in enumerate((("closed", CLOSED, "closed spirolactam"),
                                      ("open", OPEN, "ring-opened quinoid"))):
    sub = [r for r in bm if r["form"] == form]
    vals = [100*sum(int(r[k]) > 0 for r in sub)/len(sub) for _, k in feats]
    xs = np.arange(len(feats)) + (j - 0.5)*w
    axC.bar(xs, vals, w*0.94, color=col, lw=0, zorder=3, label=lab)
    for x, v in zip(xs, vals):
        axC.annotate(f"{v:.0f}%", xy=(x, v+1.4), ha="center", fontsize=6.5,
                     color=INK, fontweight="bold")
axC.set_xticks(range(len(feats)))
axC.set_xticklabels([n for n, _ in feats], fontsize=7)
axC.set_ylabel("% of poses"); axC.set_ylim(0, 88)
axC.set_title("c   Binding mode, 2,608 MR poses")
axC.legend(loc="upper left")
style(axC, "y")

# --- D: criteria attrition
axD = fig.add_subplot(gs[1, 1])
N = len(cand)
steps = [("all MR–kinase pairs", N),
         ("C4  gatekeeper contact", sum(r["C4"] for r in cand)),
         ("C3  hinge H-bond", sum(r["C3"] for r in cand)),
         ("C1  z ≤ −2.0", sum(r["C1"] for r in cand)),
         ("C2  beats all 64 decoys", sum(r["C2"] for r in cand)),
         ("all four, combined", sum(1 for r in cand if r["n_criteria"] == 4))]
ys = np.arange(len(steps))[::-1]
cols = [BLUE_RAMP[min(6, 1+i)] for i in range(len(steps))]
for y, (lab, v), col in zip(ys, steps, cols):
    axD.barh(y, v, 0.58, color=col, lw=0, zorder=3)
    # label sits inside the bar when there is room, outside when there is not
    if v > N*0.42:
        axD.annotate(f"{v:,}   {100*v/N:.1f}%", xy=(v - N*0.02, y), va="center",
                     ha="right", fontsize=6.8, color="#ffffff", fontweight="bold")
    else:
        axD.annotate(f"{v:,}   {100*v/N:.1f}%", xy=(v + N*0.02, y), va="center",
                     fontsize=6.8, color=INK, fontweight="bold")
    axD.annotate(lab, xy=(N*0.015, y + 0.42), va="bottom", fontsize=6.6,
                 color=INK2)
axD.set_yticks([]); axD.set_ylim(-0.6, len(steps)-0.25)
axD.set_xlabel("MR compound–kinase pairs"); axD.set_xlim(0, N*1.02)
axD.set_title("d   Criteria applied independently")
style(axD, "x")

fig.suptitle("Figure 1   Kinome-wide computational screen of MR1–MR4",
             x=0.005, ha="left", fontsize=10.5, fontweight="bold", y=1.005)
fig.text(0.005, -0.035,
         "Robust z-scores (median/MAD) against 64 property-matched decoys at each "
         "receptor. Each MR compound screened in both the closed spirolactam and "
         "ring-opened quinoid form;\nthe two are isomers of identical formula, so the "
         "paired comparison in b is independent of ligand size and of the decoy set. "
         "Dashed line in a is the best score reached by any\nof the 64 decoys at each "
         "kinase — the floor a genuine hit must clear.",
         ha="left", fontsize=6.2, color=INK2)
fig.savefig("figures/Figure1_kinome_screen.png")
fig.savefig("figures/Figure1_kinome_screen.pdf")
plt.close(fig)
print("Figure 1 written")


# ================================================================ FIGURE 2
# Binding mode across the KLIFS structural frame.
prof = {"closed": collections.defaultdict(list), "open": collections.defaultdict(list)}
cont = {"closed": collections.defaultdict(list), "open": collections.defaultdict(list)}
for r in bm:
    for item in r["profile"].split(";"):
        if not item:
            continue
        ps, ds = item.split(":")
        p_, d_ = int(ps), float(ds)
        prof[r["form"]][p_].append(d_)
        cont[r["form"]][p_].append(1 if d_ <= 4.5 else 0)

POS = list(range(1, 86))
REGIONS = [(1, 8, "G-rich loop"), (17, 17, "cat. Lys"), (19, 30, "αC-helix"),
           (45, 45, "gatekeeper"), (46, 48, "hinge"), (81, 83, "DFG")]

fig2 = plt.figure(figsize=(7.4, 5.0))
gs2 = fig2.add_gridspec(2, 1, hspace=0.52)

ax2a = fig2.add_subplot(gs2[0])
for form, col, lab in (("closed", CLOSED, "closed spirolactam"),
                       ("open", OPEN, "ring-opened quinoid")):
    y = [100*np.mean(cont[form][p]) if cont[form][p] else 0 for p in POS]
    ax2a.plot(POS, y, color=col, lw=1.4, zorder=4, label=lab)
# Region labels are staggered on two rows: the gatekeeper and catalytic Lys are
# single positions, so a label at their own x would overlap the hinge label.
for i, (a, b_, nm) in enumerate(REGIONS):
    ax2a.axvspan(a-0.5, b_+0.5, color="#f2f2f2", zorder=1)
    ax2a.annotate(nm, xy=((a+b_)/2, 104 if i % 2 == 0 else 115), ha="center",
                  fontsize=5.8, color=INK2, va="bottom")
ax2a.set_ylim(0, 128); ax2a.set_xlim(0.5, 85.5)
ax2a.set_ylabel("% of poses in contact\n(≤ 4.5 Å)")
ax2a.set_xlabel("KLIFS pocket position")
ax2a.set_title("a   Contact frequency across the aligned kinase pocket")
# positions 57-70 are the empty stretch, so the legend sits there without
# covering any mark
ax2a.legend(loc="upper left", bbox_to_anchor=(0.60, 0.70), ncol=1)
style(ax2a, "y")

ax2b = fig2.add_subplot(gs2[1])
d = [ (100*np.mean(cont["open"][p]) - 100*np.mean(cont["closed"][p]))
      if cont["open"][p] and cont["closed"][p] else 0 for p in POS ]
cols = ["#ec4647" if v < 0 else "#257de0" for v in d]
ax2b.bar(POS, d, 0.78, color=cols, lw=0, zorder=3)
ax2b.axhline(0, color=INK2, lw=0.7, zorder=4)
for a, b_, nm in REGIONS:
    ax2b.axvspan(a-0.5, b_+0.5, color="#f2f2f2", zorder=1)
mx = max(d); imx = POS[d.index(mx)]
ax2b.annotate(f"gatekeeper  +{mx:.0f} pts", xy=(imx, mx), xytext=(imx+7, mx-7),
              fontsize=6.5, color=INK, fontweight="bold",
              arrowprops=dict(arrowstyle="-", lw=0.6, color=INK2))
ax2b.set_xlim(0.5, 85.5)
ax2b.set_ylabel("Δ contact frequency\n(open − closed, pts)")
ax2b.set_xlabel("KLIFS pocket position")
ax2b.set_title("b   Where the ring-opened form gains contact")
ax2b.annotate("blue = open form contacts more", xy=(0.985, 0.055),
              xycoords="axes fraction", ha="right", fontsize=6.3, color="#257de0")
style(ax2b, "y")

fig2.suptitle("Figure 2   Binding mode of MR1–MR4 in the KLIFS structural frame",
              x=0.005, ha="left", fontsize=10.5, fontweight="bold", y=1.01)
fig2.text(0.005, -0.06,
    "KLIFS aligns all kinases onto a common 85-residue pocket, so a position index "
    "denotes the same structural element in every kinase. Observed pocket residues were\n"
    "aligned to the 85-character reference by dynamic programming (median identity 100%), "
    "recovering the 96 structures with unresolved pocket residues. n = 2,608 poses\n"
    "over 326 structures. The closed spirolactam barely reaches the gatekeeper; the "
    "planar quinoid passes it into the back pocket.",
    ha="left", fontsize=6.2, color=INK2)
fig2.savefig("figures/Figure2_binding_mode.png")
fig2.savefig("figures/Figure2_binding_mode.pdf")
plt.close(fig2)
print("Figure 2 written")

# ================================================================ FIGURE 3
fig3 = plt.figure(figsize=(7.4, 3.9))
gs3 = fig3.add_gridspec(1, 2, wspace=0.30, width_ratios=[1.0, 1.15])

ax3a = fig3.add_subplot(gs3[0])
oth = [r for r in cand if r["n_criteria"] < 4]
hit = [r for r in cand if r["n_criteria"] == 4]
ax3a.scatter([r["best_decoy_z"] for r in oth], [r["z"] for r in oth],
             s=4, color="#c9c9c9", lw=0, zorder=2, label="did not pass")
ax3a.scatter([r["best_decoy_z"] for r in hit], [r["z"] for r in hit],
             s=26, color=OPEN, lw=0.6, edgecolor="#ffffff", zorder=5,
             label="passes all four criteria")
lim = [-5.0, 1.0]
ax3a.plot(lim, lim, color=INK2, lw=0.8, ls=(0,(4,2)), zorder=3)
# Points BELOW the diagonal are where the compound beats every decoy, so the
# label belongs on that side of the line - it was on the wrong side.
ax3a.annotate("below the line: compound beats\nevery decoy at that kinase",
              xy=(0.97, 0.04), xycoords="axes fraction", ha="right",
              fontsize=6.3, color=INK2)
ax3a.annotate("y = x", xy=(-1.35, -1.75), fontsize=6.3, color=INK2, rotation=38)
ax3a.set_xlim(*lim); ax3a.set_ylim(-5.0, 1.0)
ax3a.set_xlabel("best z reached by any of the 64 decoys")
ax3a.set_ylabel("MR compound z-score")
ax3a.set_title("a   Compound vs decoy floor, per kinase")
ax3a.legend(loc="upper left")
style(ax3a, "both")

ax3b = fig3.add_subplot(gs3[1])
hit_s = sorted(hit, key=lambda r: r["z"])
ys = np.arange(len(hit_s))
for y, r in zip(ys, hit_s):
    ax3b.plot([r["best_decoy_z"], r["z"]], [y, y], color="#dcdcdc", lw=1.4, zorder=2)
ax3b.scatter([r["best_decoy_z"] for r in hit_s], ys, s=16, color=INK2, lw=0,
             zorder=4, label="decoy floor")
ax3b.scatter([r["z"] for r in hit_s], ys, s=30, color=OPEN, lw=0, zorder=5,
             label="MR compound")
for y, r in zip(ys, hit_s):
    ax3b.annotate(r["ligand"].replace("_open", ""), xy=(r["z"] - 0.10, y),
                  ha="right", va="center", fontsize=5.8, color=INK2)
ax3b.set_yticks(ys)
ax3b.set_yticklabels([f"{r['kinase']}  ({r['role'].replace('DFG-','')})" for r in hit_s],
                     fontsize=6.6)
ax3b.set_xlabel("robust z-score")
ax3b.set_title("b   Candidate kinases — all four criteria")
ax3b.set_xlim(-5.0, -1.2)
ax3b.legend(loc="upper left", bbox_to_anchor=(0.01, 1.0), ncol=1)
style(ax3b, "x")

fig3.suptitle("Figure 3   Candidate kinases for the ring-opened MR series",
              x=0.005, ha="left", fontsize=10.5, fontweight="bold", y=1.03)
fig3.text(0.005, -0.14,
    "All 18 pairs clearing the four criteria are the ring-OPENED form; no closed "
    "spirolactam pair survives. Criteria: z ≤ −2.0; better than the best of 64 decoys at that\n"
    "kinase; canonical hinge backbone H-bond; gatekeeper contact. These are "
    "computational candidates for experimental testing, not demonstrated targets — "
    "docking scores alone\ndo not establish affinity, and the ring-opened form must first "
    "be shown to be populated under assay conditions.",
    ha="left", fontsize=6.2, color=INK2)
fig3.savefig("figures/Figure3_candidates.png")
fig3.savefig("figures/Figure3_candidates.pdf")
plt.close(fig3)
print("Figure 3 written")
