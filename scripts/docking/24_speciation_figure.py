#!/usr/bin/env python3
"""Figure 7: the spirolactam/quinoid equilibrium decides whether the docking
result is reachable. Built from ../speciation/thermo/speciation.json."""
import json, math, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

os.chdir(os.path.dirname(os.path.abspath(__file__)) + "/..")
SPEC = "../speciation/thermo/speciation.json"
if not os.path.exists(SPEC):
    sys.exit("speciation.json not found - run speciation/scripts/04_speciation.py")
S = json.load(open(SPEC))
CMPD = [c for c in ("MR1", "MR2", "MR3", "MR4") if c in S]
missing = [c for c in ("MR1", "MR2", "MR3", "MR4") if c not in S]

CLOSED, OPEN = "#257de0", "#f47230"
INK, INK2, GRID = "#000000", "#2b2b2b", "#e0e0e0"
LINE = "#8a8a8a"
RED = "#ec4647"
plt.rcParams.update({
    # Elsevier asks for Arial (or Helvetica). Arial is not installed here;
    # Liberation Sans is metric-compatible with Arial and Nimbus Sans with
    # Helvetica, so the list degrades to an acceptable substitute and picks up
    # real Arial automatically if it is ever installed.
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Nimbus Sans",
                        "Helvetica", "DejaVu Sans"],
    "font.size": 8,
    # embed TrueType rather than Type 3: publishers' prepress tools handle
    # Type 3 badly and some reject it outright
    "pdf.fonttype": 42, "ps.fonttype": 42,
    # keep mathtext in the same face: the default mathtext font would embed a
    # second family just for a superscript
    "mathtext.fontset": "custom", "mathtext.default": "regular",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    # opaque white canvas, so the saved PNG has no alpha channel to flatten
    "figure.facecolor": "white", "savefig.facecolor": "white",
    "savefig.transparent": False,
    "axes.edgecolor": "#555555", "axes.linewidth": 0.7, "axes.labelcolor": INK,
    "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "xtick.color": INK, "ytick.color": INK, "text.color": INK,
    "axes.titlecolor": INK, "legend.labelcolor": INK,
    "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "legend.frameon": False,
    "figure.dpi": 150, "savefig.dpi": 600, "savefig.bbox": "tight",
    "svg.fonttype": "none"})


def to_rgb(path):
    """matplotlib always writes RGBA PNGs. Elsevier asks for RGB, so flatten
    the alpha channel onto white and drop it."""
    from PIL import Image
    im = Image.open(path)
    if im.mode in ("RGBA", "LA", "P"):
        im = im.convert("RGBA")
        bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
        Image.alpha_composite(bg, im).convert("RGB").save(
            path, dpi=(600, 600))
    im.close()
def plab(fig, ax, letter, dx=0.085, dy=0.060, size=14):
    """Panel letter outside the axes box, so it does not read as part of the
    plot. See the matching helper in 23_paper_figures.py."""
    q = ax.get_position()
    fig.text(max(0.0, q.x0 - dx), q.y1 + dy, letter, fontsize=size,
             fontweight="bold", ha="left", va="top", color=INK)


def style(ax, grid="y"):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    if grid: ax.grid(axis=grid, color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)

RT = 0.0019872041*298.15
LN10RT = 2.302585*RT
PKA_C, PH = 6.4, 7.4

fig = plt.figure(figsize=(7.4, 5.6))
gs = fig.add_gridspec(2, 2, hspace=0.50, wspace=0.30)

# --- a  free-energy ladder ---------------------------------------------------
ax = fig.add_subplot(gs[0, 0])
w = 0.17
for i, c in enumerate(CMPD):
    r = S[c]
    pKo = r["pKa_open"]
    lvl = {"C0": 0.0, "C−": LN10RT*(PKA_C-PH),
           "O0": r["dG_neutral"], "O−": r["dG_neutral"]+LN10RT*(pKo-PH)}
    for j, (k, v) in enumerate(lvl.items()):
        col = CLOSED if k.startswith("C") else OPEN
        ax.plot([i-0.34+j*0.22, i-0.34+j*0.22+0.17], [v, v], color=col, lw=2.6,
                solid_capstyle="butt", zorder=4)
        if i == 0:
            # C0 and C- sit ~1.4 kcal apart, so stagger their labels
            dy = {"C0": 1.6, "C\u2212": -2.6, "O0": 1.3, "O\u2212": -2.6}[k]
            ax.annotate(k, xy=(i-0.34+j*0.22+0.085, v+dy), ha="center",
                        fontsize=6.2, color=col, fontweight="bold")
ax.axhline(0, color=LINE, lw=0.7, ls=":", zorder=2)
ax.set_xticks(range(len(CMPD))); ax.set_xticklabels(CMPD)
ax.set_ylabel("relative free energy at pH 7.4\n(kcal/mol)")
ax.set_title("Four accessible states")
ax.annotate("closed spirolactam", xy=(0.97, 0.20), xycoords="axes fraction",
            ha="right", color=CLOSED, fontsize=6.8, fontweight="bold")
ax.annotate("ring-opened quinoid", xy=(0.97, 0.12), xycoords="axes fraction",
            ha="right", color=OPEN, fontsize=6.8, fontweight="bold")
style(ax)

# --- b  dG neutral vs anion --------------------------------------------------
ax2 = fig.add_subplot(gs[0, 1])
x = np.arange(len(CMPD)); bw = 0.36
dn = [S[c]["dG_neutral"] for c in CMPD]
da = [S[c]["dG_anion"] for c in CMPD]
ax2.bar(x-bw/2, dn, bw*0.94, color=CLOSED, lw=0, zorder=3, label="neutral")
ax2.bar(x+bw/2, da, bw*0.94, color=OPEN, lw=0, zorder=3, label="mono-anion")
for xi, v in zip(x-bw/2, dn):
    ax2.annotate(f"{v:.1f}", xy=(xi, v+0.7), ha="center", fontsize=6.5,
                 color=INK, fontweight="bold")
for xi, v in zip(x+bw/2, da):
    ax2.annotate(f"{v:.1f}", xy=(xi, v+0.7), ha="center", fontsize=6.5,
                 color=INK, fontweight="bold")
ax2.axhline(0, color="#555555", lw=0.8, zorder=4)
ax2.set_xticks(x); ax2.set_xticklabels(CMPD)
ax2.set_ylabel("ΔG  closed → open  (kcal/mol)")
ax2.set_ylim(0, max(dn+da)*1.42)
ax2.set_title("Ring opening is strongly uphill")
ax2.legend(loc="upper left", bbox_to_anchor=(0.0, 0.86), ncol=1)
ax2.annotate("deprotonation helps by 6–9 kcal/mol,\nbut nowhere near enough",
             xy=(0.98, 0.985), xycoords="axes fraction", ha="right", va="top",
             fontsize=6.6, color=INK)
style(ax2)

# --- c  pH profile -----------------------------------------------------------
ax3 = fig.add_subplot(gs[1, 0])
phs = np.linspace(2, 12, 400)
for c, ls in zip(CMPD, ["-", "--", "-.", ":"]):
    r = S[c]; pKo = r["pKa_open"]
    frac = []
    for ph in phs:
        g = {"C0": 0.0, "C-": LN10RT*(PKA_C-ph),
             "O0": r["dG_neutral"], "O-": r["dG_neutral"]+LN10RT*(pKo-ph)}
        gm = min(g.values())
        wts = {k: math.exp(-(v-gm)/RT) for k, v in g.items()}
        Z = sum(wts.values())
        frac.append(100*(wts["O0"]+wts["O-"])/Z)
    ax3.plot(phs, frac, color=OPEN, lw=1.5, ls=ls, zorder=4, label=c)
ax3.axvline(7.4, color=RED, lw=1.2, ls=(0,(4,2)), zorder=5)
ax3.annotate("pH 7.4", xy=(7.62, 1e-5), color=RED, fontsize=6.8, fontweight="bold")
ax3.axhline(1.0, color=LINE, lw=0.8, ls=":", zorder=3)
ax3.annotate("1% population", xy=(11.9, 1.9), ha="right", fontsize=6.6, color=INK)
ax3.set_yscale("log"); ax3.set_ylim(1e-16, 1e5)
ax3.set_xlabel("pH"); ax3.set_ylabel("ring-opened form (%)")
ax3.set_title("Open-form population vs pH")
ax3.legend(loc="upper left", ncol=4, bbox_to_anchor=(0.0, 1.0),
           columnspacing=1.1, handlelength=2.8, fontsize=6.8)
style(ax3)

# --- d  sensitivity ----------------------------------------------------------
ax4 = fig.add_subplot(gs[1, 1])
need = []
for c in CMPD:
    r = S[c]
    lo, hi = -40.0, r["dG_neutral"]
    for _ in range(200):
        mid = (lo+hi)/2
        pKo = PKA_C + (r["dG_anion"]-mid)/LN10RT
        g = {"C0": 0.0, "C-": LN10RT*(PKA_C-PH), "O0": mid,
             "O-": mid+LN10RT*(pKo-PH)}
        gm = min(g.values()); wts = {k: math.exp(-(v-gm)/RT) for k, v in g.items()}
        p = 100*(wts["O0"]+wts["O-"])/sum(wts.values())
        if p < 1.0: hi = mid
        else: lo = mid
    need.append(r["dG_neutral"]-(lo+hi)/2)
y = np.arange(len(CMPD))[::-1]
ax4.barh(y, need, 0.55, color="#9dc8f7", lw=0, zorder=3)
ax4.axvline(10, color=RED, lw=1.4, ls=(0,(4,2)), zorder=5)
# left-anchored at x=10.6 this ran into the right spine; right-align it inside
# the axes instead, where it still reads as a note on the dashed line at 10.
ax4.annotate("upper end of typical GFN2-xTB error", xy=(0.99, 0.012),
             xycoords="axes fraction", ha="right",
             va="bottom", fontsize=6.6, color=RED, fontweight="bold")
for yi, v in zip(y, need):
    ax4.annotate(f"{v:.0f}", xy=(v+0.6, yi), va="center", fontsize=7,
                 color=INK, fontweight="bold")
ax4.set_yticks(y); ax4.set_yticklabels(CMPD)
# blank band at the bottom for the error-threshold note
ax4.set_ylim(-1.0, len(CMPD) - 0.45)
ax4.set_xlabel("error in ΔG required for 1% open form (kcal/mol)")
ax4.set_xlim(0, max(need)*1.2)
ax4.set_title("Error in ΔG required for 1% open form")
style(ax4, "x")

for _a, _l in ((ax, "A"), (ax2, "B"), (ax3, "C"), (ax4, "D")):
    plab(fig, _a, _l)

for ext in ("png", "pdf", "svg"):
    fig.savefig(f"figures/Figure7_speciation.{ext}")
to_rgb("figures/Figure7_speciation.png")
plt.close(fig)
print(f"Figure7_speciation  (png/pdf/svg)   compounds: {', '.join(CMPD)}"
      + (f"   MISSING: {', '.join(missing)}" if missing else ""))
