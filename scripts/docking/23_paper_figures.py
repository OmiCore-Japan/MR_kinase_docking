#!/usr/bin/env python3
"""All paper figures: 6 main + supplementary, for the MR1-MR4 kinome screen.

Palette (validated with the data-viz validator before drawing):
  closed #257de0 / open #f47230 - PASS all-pairs, light and dark
  (CVD dE 26.6, normal-vision dE 35.2). Orange is 2.88:1 on white, below 3:1,
  so the relief rule applies: every series carries a visible direct label.
  Signed differences use blue<->red with a GRAY midpoint. No dual axes.
"""
import csv, json, collections, math, statistics as st, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

os.chdir(os.path.dirname(os.path.abspath(__file__)) + "/..")
CLOSED, OPEN = "#257de0", "#f47230"
INK, INK2, GRID = "#000000", "#2b2b2b", "#e0e0e0"
# rules and axis furniture stay grey; TEXT never does.
LINE = "#8a8a8a"
BLUE = ["#cce3fd","#9dc8f7","#6aabf1","#338ced","#2370cd","#1757ac","#0e3d7e"]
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
    # keep SVG text as real text elements (editable in Illustrator/Inkscape)
    # rather than converting glyphs to paths
    "svg.fonttype": "none"})


BOOT_N, BOOT_SEED = 10000, 20240607

def boot_ci_median(x, n=BOOT_N, seed=BOOT_SEED):
    """Percentile bootstrap 95% CI for a median. Fixed seed: the figure must
    redraw identically on a rebuild."""
    import numpy as _np
    a = _np.asarray(list(x), float)
    if a.size == 0:
        return (float("nan"), float("nan"))
    rng = _np.random.default_rng(seed)
    idx = rng.integers(0, a.size, size=(n, a.size))
    meds = _np.median(a[idx], axis=1)
    lo, hi = _np.percentile(meds, [2.5, 97.5])
    return float(lo), float(hi)

def wilson_ci(k, n, z=1.959963985):
    """Wilson score interval for a proportion, as a percentage. Preferred to
    the normal approximation at proportions near 0 or 1."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1.0 + z * z / n
    centre = (p + z * z / (2 * n)) / d
    half = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / d
    return 100.0 * (centre - half), 100.0 * (centre + half)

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

def style(ax, grid="y"):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)

def plab(fig, ax, letter, dx=0.085, dy=0.060, size=14):
    """Panel letter: large, bold, at the top-left OUTSIDE the axes box.

    Drawn as its own figure-level text rather than as part of the title, so it
    clears the y-axis label and the tick numbers instead of starting at the
    axes edge, where it read as if it were inside the panel."""
    q = ax.get_position()
    fig.text(max(0.0, q.x0 - dx), q.y1 + dy, letter, fontsize=size,
             fontweight="bold", ha="left", va="top", color=INK)


def save(fig, name):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"figures/{name}.{ext}")
    to_rgb(f"figures/{name}.png")
    plt.close(fig); print(f"  {name}  (png/pdf/svg)")

# ------------------------------------------------------------------ data
cand = list(csv.DictReader(open("results/mr_candidates.tsv"), delimiter="\t"))
for r in cand:
    for k in ("z","best_decoy_z","score"): r[k] = float(r[k])
    for k in ("C1","C2","C3","C4","n_criteria","hinge_hbond","gatekeeper","dfg",
              "n_contacts","back_pocket_n"): r[k] = int(r[k])
bm = list(csv.DictReader(open("results/binding_mode.tsv"), delimiter="\t"))
allz = [r for r in csv.DictReader(open("results/compound_zscores.tsv"), delimiter="\t")
        if r["flag"]=="ok" and r["z"]!=""]
for r in allz: r["z"] = float(r["z"])
CMPD = ["MR1","MR2","MR3","MR4"]
pairs = lambda l: [r for r in cand if r["ligand"]==l]
HIT = [r for r in cand if r["n_criteria"]==4]
json.dump({"n_hits":len(HIT)}, open("/dev/null","w"))

# ============================================================ FIGURE 1
# Compounds and study design.
from rdkit import Chem, RDLogger
from rdkit.Chem import Draw, AllChem
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem import rdCoordGen
RDLogger.DisableLog("rdApp.*")

closed_smi = {}
for line in open("../molecules/all_compounds.smi"):
    s, n = line.strip().split("\t")
    if n.startswith("MR"): closed_smi[n] = s
OPEN_SMI = {
 "MR1": r"O=C(N/N=C1\C(=O)Nc2ccccc21)c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
 "MR2": r"O=C(N/N=C1\C(=O)N(Cc2ccccc2)c2ccccc21)c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
 "MR3": r"O=C(N/N=C/c1ccc(Cl)cc1Cl)c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21",
 "MR4": r"O=C(N/N=C/c1ccccc1[N+](=O)[O-])c1ccccc1C1=C2C=CC(=O)C=C2Oc2cc(O)ccc21"}

def draw(smi, path, w=1520, h=720):
    """Raster for embedding in the composed figure, at 2x the previous size so it
    survives the SVG/PDF embed, plus a true-vector SVG of the same structure."""
    m = Chem.MolFromSmiles(smi)
    # Compute2DCoords overlaps the MR4 nitro group with the xanthene ring
    rdCoordGen.AddCoords(m)
    d = rdMolDraw2D.MolDraw2DCairo(w, h)
    o = d.drawOptions(); o.bondLineWidth = 3; o.fixedBondLength = 52
    o.clearBackground = True
    rdMolDraw2D.PrepareAndDrawMolecule(d, m)
    d.FinishDrawing(); open(path, "wb").write(d.GetDrawingText())
    # RDKit pads each structure with white, so the drawing floated small in the
    # middle of its frame. Crop to the ink, scale it up, then pad back to one
    # common canvas: imshow sizes the axes to the image, so unequal aspect
    # ratios would give every compound a differently shaped box.
    from PIL import Image, ImageChops
    im = Image.open(path).convert("RGB")
    bg = Image.new("RGB", im.size, (255, 255, 255))
    bb = ImageChops.difference(im, bg).getbbox()
    if bb:
        im = im.crop(bb)
        CW, CH = w, h
        sc = min((CW - 24) / im.size[0], (CH - 24) / im.size[1])
        im = im.resize((max(1, int(im.size[0]*sc)), max(1, int(im.size[1]*sc))),
                       Image.LANCZOS)
        canvas = Image.new("RGB", (CW, CH), (255, 255, 255))
        canvas.paste(im, ((CW - im.size[0])//2, (CH - im.size[1])//2))
        canvas.save(path)
    # vector twin, for anyone who needs the structures as real paths
    sv = rdMolDraw2D.MolDraw2DSVG(w // 2, h // 2)
    so = sv.drawOptions(); so.bondLineWidth = 2; so.fixedBondLength = 26
    so.clearBackground = False
    rdMolDraw2D.PrepareAndDrawMolecule(sv, m)
    sv.FinishDrawing()
    svg_dir = "figures/svg_structures"
    os.makedirs(svg_dir, exist_ok=True)
    open(f"{svg_dir}/{os.path.basename(path)[:-4]}.svg", "w").write(sv.GetDrawingText())

os.makedirs("figures/_mol", exist_ok=True)
for c in CMPD:
    draw(closed_smi[c], f"figures/_mol/{c}_closed.png")
    draw(OPEN_SMI[c],   f"figures/_mol/{c}_open.png")

fig = plt.figure(figsize=(7.4, 5.4))
gs = fig.add_gridspec(3, 4, height_ratios=[1.0, 1.0, 1.45], hspace=0.08, wspace=0.06,
                      left=0.055, right=0.995, top=0.945, bottom=0.02)
for j, c in enumerate(CMPD):
    for i, (form, col) in enumerate((("closed", CLOSED), ("open", OPEN))):
        ax = fig.add_subplot(gs[i, j])
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_color(col); sp.set_linewidth(1.3)
        ax.imshow(mpimg.imread(f"figures/_mol/{c}_{form}.png"))
        if i == 0:
            ax.set_title(c, fontsize=8.5, color=INK, loc="center", pad=2)
        if j == 0:
            ax.set_ylabel("closed\nspirolactam" if form == "closed"
                          else "ring-opened\nquinoid",
                          color=col, fontsize=7.4, fontweight="bold", labelpad=3)
fig.text(0.0, 0.995, "A", fontsize=14, fontweight="bold", ha="left", va="top")
fig.text(0.040, 0.992, "Compound structures in both ring forms",
         fontsize=9, fontweight="bold", ha="left", va="top")

# workflow strip
axw = fig.add_subplot(gs[2, :]); axw.axis("off")
axw.set_xlim(0, 100); axw.set_ylim(4, 26)
steps = [("KLIFS\n14,177 structures", "293 kinases\n332 receptors"),
         ("Ligand prep\n37 states", "MR closed + open\n+ 64 decoys"),
         ("Docking\n33,532 runs", "AutoDock Vina\nuniform 24 Å box"),
         ("Normalisation\nmedian / MAD", "per-target z\nvs 64 decoys"),
         ("Binding mode\nKLIFS frame", "hinge · gatekeeper\nDFG"),
         ("Candidates\n4 criteria", "17 kinases\n18 pairs")]
W, G = 13.5, 3.0
for i, (top, bot) in enumerate(steps):
    x = 1 + i*(W+G)
    axw.add_patch(FancyBboxPatch((x, 9), W, 12, boxstyle="round,pad=0.25,rounding_size=1.0",
                  fc="#ffffff", ec=INK, lw=0.9, zorder=3))
    axw.text(x+W/2, 17.4, top, ha="center", va="center", fontsize=6.6,
             fontweight="bold", color=INK, zorder=4)
    axw.text(x+W/2, 12.2, bot, ha="center", va="center", fontsize=5.9,
             color=INK2, zorder=4)
    if i < len(steps)-1:
        axw.add_patch(FancyArrowPatch((x+W+0.3, 15), (x+W+G-0.3, 15),
                      arrowstyle="-|>", mutation_scale=7, lw=1.0, color=INK, zorder=4))
axw.text(-4.2, 26.6, "B", fontsize=14, fontweight="bold", ha="left", va="top")
axw.text(0, 26.2, "Screening workflow", fontsize=9, fontweight="bold",
         ha="left", va="top")

save(fig, "Figure1_compounds_workflow")

# ============================================================ FIGURE 2  landscape
fig = plt.figure(figsize=(7.4, 3.3))
gs = fig.add_gridspec(1, 2, wspace=0.26)
axA = fig.add_subplot(gs[0])
decoy_best = sorted({(r["kinase"], r["best_decoy_z"]) for r in cand}, key=lambda t: t[1])
db = [v for _, v in decoy_best]
for c in CMPD:
    for form, col in (("", CLOSED), ("_open", OPEN)):
        v = sorted(r["z"] for r in pairs(c + form))
        axA.plot(range(1, len(v)+1), v, color=col, lw=0.8, alpha=0.5, zorder=3)
for form, col, lab in (("", CLOSED, "closed"), ("_open", OPEN, "open")):
    mats = [sorted(r["z"] for r in pairs(c + form)) for c in CMPD]
    n = min(len(m) for m in mats)
    axA.plot(range(1, n+1), [st.median([m[i] for m in mats]) for i in range(n)],
             color=col, lw=2.0, zorder=5, label=lab)
axA.plot(range(1, len(db)+1), db, color="#4d4d4d", lw=1.3, ls=(0,(4,2)), zorder=4,
         label="best of 64 decoys")
axA.axhline(-2, color=INK2, lw=0.5, ls=":", zorder=2)
axA.set_ylim(-5.2, 2.6); axA.set_xlim(0, 330)
axA.set_xlabel("kinase, ranked by z-score"); axA.set_ylabel("robust z-score")
axA.set_title("Kinome-wide landscape")
axA.annotate("closed spirolactam", xy=(8, 2.05), color=CLOSED, fontsize=7.2, fontweight="bold")
axA.annotate("ring-opened quinoid", xy=(128, -2.62), color=OPEN, fontsize=7.2, fontweight="bold")
axA.annotate("best of 64 decoys", xy=(128, -4.55), color=INK, fontsize=7.2, fontweight="bold")
axA.annotate("clashing poses above z = +2.6 clipped", xy=(0.985, 0.025),
             xycoords="axes fraction", ha="right", fontsize=6.3, color=INK2)
style(axA)

axB = fig.add_subplot(gs[1])
# DFG-out share of each ligand set's top 20, against the receptor-set base rate.
# Computed over every compound state and over the 64 decoys put through the
# identical leave-one-out normalisation.
MADC = 1.4826
_rows = list(csv.DictReader(open("results/scores.tsv"), delimiter="\t"))
for _r in _rows:
    _r["score"] = float(_r["score"]) if _r["score"] != "NA" else None
_stats = json.load(open("results/receptor_stats.json"))
_meta = {}
for _r in csv.DictReader(open("receptors/receptor_selection.tsv"), delimiter="\t"):
    _t = f"{_r['kinase_name']}_{_r['pdb']}_alt{_r['alt'] or 'X'}_ch{_r['chain'] or 'X'}_{_r['role']}"
    _meta[_t] = _r
_by = collections.defaultdict(lambda: {"decoy": [], "compound": []})
for _r in _rows:
    if _r["score"] is not None and _stats.get(_r["receptor"], {}).get("flag") == "ok":
        _by[_r["receptor"]][_r["class"]].append(_r)
_dz = []
for _t, _d in _by.items():
    _ds = [x["score"] for x in _d["decoy"]]
    for _x in _d["decoy"]:
        _o = _ds[:]; _o.remove(_x["score"]); _m = st.median(_o)
        _mad = st.median([abs(v - _m) for v in _o]) * MADC
        if _mad > 0.05:
            _dz.append(dict(ligand=_x["ligand"], kinase=_meta[_t]["kinase_name"],
                            role=_meta[_t]["role"], z=(_x["score"] - _m) / _mad))
def _share(recs, N=20, pre=None):
    if pre: recs = [r for r in recs if r["ligand"].startswith(pre)]
    best = {}
    for r in recs:
        k = (r["ligand"], r["kinase"])
        if k not in best or r["z"] < best[k]["z"]: best[k] = r
    ks = {r["kinase"] for r in recs}; c = collections.Counter()
    for l in sorted({r["ligand"] for r in recs}):
        v = sorted((best[(l, k)]["z"], best[(l, k)]["role"]) for k in ks if (l, k) in best)
        for _, ro in v[:N]: c[ro] += 1
    tot_ = sum(c.values())
    return 100 * c.get("DFG-out", 0) / tot_ if tot_ else 0
_basec = collections.Counter(_meta[t]["role"] for t in _by)
_baser = 100 * _basec["DFG-out"] / sum(_basec.values())
sets = [("MR", _share(allz, pre="MR"), OPEN), ("AW", _share(allz, pre="AW"), "#c9c9c9"),
        ("random\ndecoys", _share(_dz), INK2), ("TB", _share(allz, pre="TB"), "#c9c9c9"),
        ("AA", _share(allz, pre="AA"), "#c9c9c9")]
sets.sort(key=lambda t: t[1])
xs = np.arange(len(sets))
axB.bar(xs, [v for _, v, _c in sets], 0.6, color=[c for _, _v, c in sets], lw=0, zorder=3)
axB.axhline(_baser, color=RED, lw=1.4, ls=(0, (4, 2)), zorder=5)
axB.annotate(f"receptor-set base rate {_baser:.0f}%", xy=(-0.42, _baser + 1.3),
             ha="left", fontsize=6.6, color=RED, fontweight="bold", zorder=6)
for x, (lab, v, _c) in zip(xs, sets):
    axB.annotate(f"{v:.0f}%", xy=(x, v + 1.4), ha="center", fontsize=7,
                 color=INK, fontweight="bold")
axB.set_xticks(xs); axB.set_xticklabels([lab for lab, _v, _c in sets], fontsize=6.8)
axB.set_ylabel("% of each set's top 20 that is DFG-out")
axB.set_ylim(0, 62)
axB.set_title("Only the MR series avoids the open back pocket")
plab(fig, axA, "A"); plab(fig, axB, "B")
style(axB)

save(fig, "Figure2_kinome_landscape")

# ============================================================ FIGURE 3  ring form
zmap = collections.defaultdict(dict)
for r in allz:
    k, l = r["kinase"], r["ligand"]
    if k not in zmap[l] or r["z"] < zmap[l][k]: zmap[l][k] = r["z"]

def signtest(d):
    from math import comb
    n = sum(1 for x in d if x != 0); k = sum(1 for x in d if x < 0)
    p = sum(comb(n, i) for i in range(0, min(k, n-k)+1)) / 2**n * 2
    return k, n, min(p, 1.0)

fig = plt.figure(figsize=(7.4, 5.6))
gs = fig.add_gridspec(2, 2, hspace=0.46, wspace=0.34, height_ratios=[1, 1])

axA = fig.add_subplot(gs[0, 0])
rng = np.random.default_rng(7)
for i, c in enumerate(CMPD):
    ks = sorted(set(zmap[c]) & set(zmap[c+"_open"]))
    d = np.array([zmap[c+"_open"][k] - zmap[c][k] for k in ks])
    axA.scatter(i + rng.normal(0, 0.075, len(d)), d, s=3, color=OPEN, alpha=0.30,
                lw=0, zorder=3)
    axA.plot([i-0.3, i+0.3], [np.median(d)]*2, color=INK, lw=2.0, zorder=6)
    kk, n, p = signtest(d)
    axA.annotate(f"{100*kk/n:.0f}%", xy=(i, 1.35), ha="center", fontsize=7.5,
                 color=INK, fontweight="bold")
axA.axhline(0, color=INK2, lw=0.8, zorder=2)
axA.set_xticks(range(4)); axA.set_xticklabels(CMPD)
axA.set_ylabel("Δz   (open − closed)"); axA.set_ylim(-6.2, 2.0)
axA.set_title("Paired by kinase, 289 each")
axA.annotate("% = kinases favouring\nthe open form", xy=(0.985, 0.06),
             xycoords="axes fraction", ha="right", fontsize=6.6, color=INK)
axA.annotate("open form binds better ↓", xy=(0.03, 0.055), xycoords="axes fraction",
             fontsize=7, color=OPEN, fontweight="bold")
style(axA)

axB = fig.add_subplot(gs[0, 1])
tests = [("MR1", "MR1_open", "MR1 ring"), ("MR2", "MR2_open", "MR2 ring"),
         ("MR3", "MR3_open", "MR3 ring"), ("MR4", "MR4_open", "MR4 ring"),
         ("TB7", "TB9", "TB7/TB9"), ("AW6", "AW7", "AW6/AW7"),
         ("AA7", "AA9", "AA7/AA9")]
labs, meds, cols, los, his = [], [], [], [], []
for a, b, lab in tests:
    ks = sorted(set(zmap[a]) & set(zmap[b]))
    d = [zmap[b][k] - zmap[a][k] for k in ks] if "_open" in b else [zmap[a][k] - zmap[b][k] for k in ks]
    lo, hi = boot_ci_median(d)
    labs.append(lab); meds.append(st.median(d)); los.append(lo); his.append(hi)
    cols.append(OPEN if "_open" in b else "#9a9a9a")
ys = np.arange(len(labs))[::-1]
err = np.array([[m - l for m, l in zip(meds, los)],
                [h - m for m, h in zip(meds, his)]])
axB.barh(ys, meds, 0.6, color=cols, lw=0, zorder=3,
         xerr=err, error_kw=dict(ecolor=INK, elinewidth=0.9, capsize=2.0,
                                 capthick=0.9, zorder=6))
axB.axvline(0, color=INK2, lw=0.8, zorder=4)
for y, v, lo, hi in zip(ys, meds, los, his):
    edge = (lo - 0.06) if v < 0 else (hi + 0.06)
    axB.annotate(f"{v:+.2f}", xy=(edge, y), va="center",
                 ha="right" if v < 0 else "left", fontsize=6.6, color=INK, fontweight="bold")
axB.set_yticks(ys); axB.set_yticklabels(labs, fontsize=6.6)
axB.set_xlabel("median Δz"); axB.set_xlim(-1.9, 0.6)
axB.set_title("Effect size vs regioisomer controls")
axB.annotate("regioisomer controls\n= the noise floor", xy=(0.03, 0.055),
             xycoords="axes fraction", fontsize=6.6, color=INK)
style(axB, "x")

axC = fig.add_subplot(gs[1, 0])
feats = [("hinge\nH-bond", "hinge_hbond"), ("gate-\nkeeper", "gatekeeper"),
         ("DFG\nmotif", "dfg"), ("hinge\ncontact", "hinge_contact")]
w = 0.36
for j, (form, col, lab) in enumerate((("closed", CLOSED, "closed spirolactam"),
                                      ("open", OPEN, "ring-opened quinoid"))):
    sub = [r for r in bm if r["form"] == form]
    hits = [sum(int(r[k]) > 0 for r in sub) for _, k in feats]
    vals = [100*h/len(sub) for h in hits]
    cis = [wilson_ci(h, len(sub)) for h in hits]
    cerr = np.array([[v - c[0] for v, c in zip(vals, cis)],
                     [c[1] - v for v, c in zip(vals, cis)]])
    xs = np.arange(len(feats)) + (j-0.5)*w
    axC.bar(xs, vals, w*0.94, color=col, lw=0, zorder=3, label=lab,
            yerr=cerr, error_kw=dict(ecolor=INK, elinewidth=0.9, capsize=2.0,
                                     capthick=0.9, zorder=6))
    for xi, v, c in zip(xs, vals, cis):
        axC.annotate(f"{v:.0f}%", xy=(xi, c[1]+1.4), ha="center", fontsize=6.5,
                     color=INK, fontweight="bold")
axC.set_xticks(range(len(feats))); axC.set_xticklabels([n for n, _ in feats], fontsize=7)
axC.set_ylabel("% of poses"); axC.set_ylim(0, 88)
axC.set_title("Binding mode by ring form")
axC.legend(loc="upper left")
style(axC)

axD = fig.add_subplot(gs[1, 1])
N = len(cand)
steps = [("all MR–kinase pairs", N),
         ("C4  gatekeeper contact", sum(r["C4"] for r in cand)),
         ("C3  hinge H-bond", sum(r["C3"] for r in cand)),
         ("C1  z ≤ −2.0", sum(r["C1"] for r in cand)),
         ("C2  beats all 64 decoys", sum(r["C2"] for r in cand)),
         ("all four, combined", len(HIT))]
ys = np.arange(len(steps))[::-1]
for y, (lab, v), col in zip(ys, steps, [BLUE[min(6, 1+i)] for i in range(len(steps))]):
    axD.barh(y, v, 0.46, color=col, lw=0, zorder=3)
    if v > N*0.42:
        axD.annotate(f"{v:,}   {100*v/N:.1f}%", xy=(v-N*0.02, y), va="center",
                     ha="right", fontsize=6.8, color="#ffffff", fontweight="bold")
    else:
        axD.annotate(f"{v:,}   {100*v/N:.1f}%", xy=(v+N*0.02, y), va="center",
                     fontsize=6.8, color=INK, fontweight="bold")
    axD.annotate(lab, xy=(N*0.015, y+0.36), va="bottom", fontsize=6.8, color=INK)
axD.set_yticks([]); axD.set_ylim(-0.6, len(steps)-0.02)
axD.set_xlabel("MR compound–kinase pairs"); axD.set_xlim(0, N*1.02)
axD.set_title("Criteria applied independently")
style(axD, "x")
for _a, _l in ((axA, "A"), (axB, "B"), (axC, "C"), (axD, "D")):
    plab(fig, _a, _l)
save(fig, "Figure3_ring_form")

# ============================================================ FIGURE 4  KLIFS frame
prof = {"closed": collections.defaultdict(list), "open": collections.defaultdict(list)}
cont = {"closed": collections.defaultdict(list), "open": collections.defaultdict(list)}
for r in bm:
    for item in r["profile"].split(";"):
        if not item: continue
        ps, ds = item.split(":"); p_, d_ = int(ps), float(ds)
        prof[r["form"]][p_].append(d_)
        cont[r["form"]][p_].append(1 if d_ <= 4.5 else 0)
POS = list(range(1, 86))
REGIONS = [(1,8,"G-rich loop"), (17,17,"cat. Lys"), (19,30,"αC-helix"),
           (45,45,"gatekeeper"), (46,48,"hinge"), (81,83,"DFG")]
fig = plt.figure(figsize=(7.4, 4.8))
gs = fig.add_gridspec(2, 1, hspace=0.55)
ax = fig.add_subplot(gs[0])
for form, col, lab in (("closed", CLOSED, "closed spirolactam"),
                       ("open", OPEN, "ring-opened quinoid")):
    ax.plot(POS, [100*np.mean(cont[form][p]) if cont[form][p] else 0 for p in POS],
            color=col, lw=1.4, zorder=4, label=lab)
for i, (a, b_, nm) in enumerate(REGIONS):
    ax.axvspan(a-0.5, b_+0.5, color="#f2f2f2", zorder=1)
    ax.annotate(nm, xy=((a+b_)/2, 92 if i % 2 == 0 else 105), ha="center",
                fontsize=6.4, color=INK, va="bottom")
ax.set_ylim(0, 134); ax.set_xlim(0.5, 85.5)
ax.set_ylabel("% of poses in contact\n(≤ 4.5 Å)"); ax.set_xlabel("KLIFS pocket position")
ax.set_title("Contact frequency across the aligned kinase pocket")
ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.0), ncol=2, fontsize=7,
          columnspacing=1.6, handlelength=1.8)
style(ax)
ax2 = fig.add_subplot(gs[1])
d = [(100*np.mean(cont["open"][p]) - 100*np.mean(cont["closed"][p]))
     if cont["open"][p] and cont["closed"][p] else 0 for p in POS]
ax2.bar(POS, d, 0.78, color=[RED if v < 0 else BLUE[3] for v in d], lw=0, zorder=3)
ax2.axhline(0, color="#555555", lw=0.7, zorder=4)
for a, b_, nm in REGIONS: ax2.axvspan(a-0.5, b_+0.5, color="#f2f2f2", zorder=1)
mx = max(d); imx = POS[d.index(mx)]
ax2.annotate(f"gatekeeper  +{mx:.0f} pts", xy=(imx, mx), xytext=(imx+7, mx-7),
             fontsize=6.5, color=INK, fontweight="bold",
             arrowprops=dict(arrowstyle="-", lw=0.6, color=INK2))
ax2.set_xlim(0.5, 85.5)
ax2.set_ylabel("Δ contact frequency\n(open − closed, pts)")
ax2.set_xlabel("KLIFS pocket position")
ax2.set_title("Where the ring-opened form gains contact")
plab(fig, ax, "A"); plab(fig, ax2, "B")
ax2.annotate("blue = open form contacts more", xy=(0.985, 0.045),
             xycoords="axes fraction", ha="right", fontsize=6.6,
             color="#1757ac", fontweight="bold")
style(ax2)
save(fig, "Figure4_binding_mode")

# ============================================================ FIGURE 5  candidates
fig = plt.figure(figsize=(7.4, 3.9))
gs = fig.add_gridspec(1, 2, wspace=0.30, width_ratios=[1.0, 1.15])
ax = fig.add_subplot(gs[0])
oth = [r for r in cand if r["n_criteria"] < 4]
ax.scatter([r["best_decoy_z"] for r in oth], [r["z"] for r in oth], s=4,
           color="#c9c9c9", lw=0, zorder=2, label="did not pass")
ax.scatter([r["best_decoy_z"] for r in HIT], [r["z"] for r in HIT], s=26,
           color=OPEN, lw=0.6, edgecolor="#ffffff", zorder=5, label="passes all four")
ax.plot([-5, 1], [-5, 1], color=INK2, lw=0.8, ls=(0,(4,2)), zorder=3)
ax.annotate("y = x", xy=(-1.30, -1.80), fontsize=6.6, color=INK, rotation=34)
ax.annotate("below the line: compound beats\nevery decoy at that kinase",
            xy=(0.97, 0.03), xycoords="axes fraction", ha="right", fontsize=6.6, color=INK)
ax.set_xlim(-5, 1); ax.set_ylim(-5, 2.1)
ax.set_xlabel("best z reached by any of the 64 decoys")
ax.set_ylabel("MR compound z-score")
ax.set_title("Compound vs decoy floor, per kinase")
ax.legend(loc="upper left"); style(ax, "both")
ax2 = fig.add_subplot(gs[1])
hs = sorted(HIT, key=lambda r: r["z"]); ys = np.arange(len(hs))
for y, r in zip(ys, hs):
    ax2.plot([r["best_decoy_z"], r["z"]], [y, y], color="#dcdcdc", lw=1.4, zorder=2)
ax2.scatter([r["best_decoy_z"] for r in hs], ys, s=16, color="#595959", lw=0, zorder=4,
            label="decoy floor")
ax2.scatter([r["z"] for r in hs], ys, s=30, color=OPEN, lw=0, zorder=5, label="MR compound")
for y, r in zip(ys, hs):
    ax2.annotate(r["ligand"].replace("_open", ""), xy=(r["z"]-0.10, y), ha="right",
                 va="center", fontsize=6.3, color=INK, fontweight="bold")
ax2.set_yticks(ys)
ax2.set_yticklabels([f"{r['kinase']}  ({r['role'].replace('DFG-','')})" for r in hs],
                    fontsize=6.6)
ax2.set_xlabel("robust z-score"); ax2.set_xlim(-5.0, -1.2)
# blank band under the lowest row, so the conditional note below sits on
# nothing. Without it the box covered the EPHA3 and ROS1 rows.
ax2.set_ylim(-3.1, len(hs) - 0.4)
ax2.set_title("Candidate kinases — all four criteria")
ax2.legend(loc="upper left", bbox_to_anchor=(0.01, 1.0)); style(ax2, "x")
# The speciation result (Figure 7) governs how this panel may be read, so it is
# stated on the figure itself rather than left to the discussion.
try:
    _sp = json.load(open("../speciation/thermo/speciation.json"))
    _dg = [v["dG_neutral"] for v in _sp.values()]
    _msg = (f"ΔG(closed→open) = +{min(_dg):.0f} to +{max(_dg):.0f} kcal/mol: "
            f"the ring-opened form is <$10^{{-10}}$ % populated at pH 7.4 (Figure 7).\n"
            f"These poses are reachable only if ring opening is TRIGGERED.")
except Exception:
    _msg = "Conditional on the ring-opened form being populated — see Figure 7."
ax2.annotate(_msg, xy=(0.015, 0.012), xycoords="axes fraction", fontsize=6.2,
             color="#b3261e", fontweight="bold", va="bottom",
             bbox=dict(boxstyle="round,pad=0.35", fc="#fdecea", ec="#f3b6b0", lw=0.7))
plab(fig, ax, "A"); plab(fig, ax2, "B", dx=0.035)
save(fig, "Figure5_candidates")

# ============================================================ FIGURE 6  structures
man = json.load(open("structural/complexes/manifest.json"))
order = ["ROS1__MR2_open", "EPHA3__MR2_open", "MARK4__MR2_open",
         "ZAP70__MR1_open", "AXL__MR3_open", "PKN1__MR4_open"]
byname = {m["name"]: m for m in man}
fig = plt.figure(figsize=(7.4, 5.2))
gs = fig.add_gridspec(2, 3, hspace=0.10, wspace=0.04,
                      left=0.028, right=0.995, top=0.925, bottom=0.075)
for i, nm in enumerate(order):
    m = byname[nm]
    ax = fig.add_subplot(gs[i//3, i % 3]); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color("#d8d8d8"); sp.set_linewidth(0.8)
    ax.imshow(mpimg.imread(f"structural/images/{nm}.png"))
    cj = json.load(open(f"structural/complexes/{nm}_contacts.json"))
    nhb = sum(c["hbond"] for c in cj)
    ax.set_title(f"{m['kinase']} · {m['ligand'].replace('_open',' open')}",
                 fontsize=8.5, loc="left", pad=3)
    plab(fig, ax, "ABCDEF"[i], dx=0.028, dy=0.072)
    ax.annotate(f"z = {float(m['z']):.2f}   {m['n_contacts']} contacts   "
                f"{nhb} H-bond residues", xy=(0.02, 0.025), xycoords="axes fraction",
                fontsize=6.6, color=INK, fontweight="bold")
save(fig, "Figure6_binding_poses")

# ============================================================ SUPPLEMENTARY
def saveS(fig, name):
    for ext in ("png", "pdf", "svg"):
        fig.savefig(f"figures/supplementary/{name}.{ext}")
    to_rgb(f"figures/supplementary/{name}.png")
    plt.close(fig); print(f"  supplementary/{name}  (png/pdf/svg)")

# --- S1  redocking control ---------------------------------------------------
rd = []
for line in open("control/redock_rmsd.tsv"):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 3 and p[1] not in ("NA", ""):
        try:
            v = float(p[1])
            if math.isfinite(v): rd.append((p[0], v))
        except ValueError: pass
fig = plt.figure(figsize=(7.4, 3.0)); gs = fig.add_gridspec(1, 2, wspace=0.28)
ax = fig.add_subplot(gs[0])
vals = [v for _, v in rd]
ax.hist(vals, bins=np.arange(0, 10.5, 0.4), color=BLUE[3], lw=0, zorder=3)
ax.axvline(2.0, color=RED, lw=1.4, ls=(0,(4,2)), zorder=5)
ax.annotate(f"≤ 2.0 Å: {100*sum(v<=2 for v in vals)/len(vals):.1f}%",
            xy=(2.25, ax.get_ylim()[1]*0.88), fontsize=7, color=RED, fontweight="bold")
ax.set_xlabel("top-pose RMSD to crystal (Å)"); ax.set_ylabel("receptors")
ax.set_title("Redocking control"); style(ax)
ax2 = fig.add_subplot(gs[1])
sv = np.sort(vals); cum = 100*np.arange(1, len(sv)+1)/len(sv)
ax2.plot(sv, cum, color=BLUE[4], lw=1.8, zorder=4)
# all three thresholds crowd into 1.5 Å of curve, so the labels go in the
# empty region beneath it, each beside its own drop line.
for t, lab, ly in ((1.0, "1 Å", 26), (2.0, "2 Å", 16), (2.5, "2.5 Å", 6)):
    pc = 100*sum(v <= t for v in vals)/len(vals)
    ax2.plot([t, t], [0, pc], color=LINE, lw=0.7, ls=":", zorder=3)
    ax2.annotate(f"{lab}: {pc:.1f}%", xy=(t+0.22, ly), fontsize=6.8,
                 va="center", color=INK, fontweight="bold")
ax2.set_xlim(0, 8); ax2.set_ylim(0, 100)
ax2.set_xlabel("RMSD threshold (Å)"); ax2.set_ylabel("% of receptors within threshold")
ax2.set_title("Cumulative success"); style(ax2)
plab(fig, ax, "A"); plab(fig, ax2, "B")
saveS(fig, "FigureS1_redocking")

# --- S2  decoy property match ------------------------------------------------
from rdkit import Chem as _C
from rdkit.Chem import Descriptors as _D, Crippen as _Cr, rdMolDescriptors as _R
dec = list(csv.DictReader(open("ligands/background_decoys_64.tsv"), delimiter="\t"))
lig = list(csv.DictReader(open("ligands/ligand_states.tsv"), delimiter="\t"))
def props(smi):
    m = _C.MolFromSmiles(smi)
    return dict(MW=_D.MolWt(m), cLogP=_Cr.MolLogP(m), HBD=_R.CalcNumHBD(m),
                HBA=_R.CalcNumHBA(m), TPSA=_R.CalcTPSA(m),
                RotB=_R.CalcNumRotatableBonds(m), Heavy=m.GetNumHeavyAtoms())
P = ["MW", "cLogP", "TPSA", "RotB", "Heavy"]
dp = [props(r["smiles"]) for r in dec]
lp = [props(r["smiles"]) for r in lig]
mp = [props(r["smiles"]) for r in lig if r["parent"].startswith("MR")]
fig, axes = plt.subplots(1, len(P), figsize=(7.4, 2.6))
# each panel carries its own y scale, so they need real gutters: without
# them the tick labels of one panel sit on top of the boxes of the last.
fig.subplots_adjust(wspace=0.62, top=0.80, bottom=0.17)
for i, (ax, k) in enumerate(zip(axes, P)):
    data = [[d[k] for d in dp], [d[k] for d in lp], [d[k] for d in mp]]
    bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False)
    for patch, col in zip(bp["boxes"], ["#c9c9c9", BLUE[3], OPEN]):
        patch.set_facecolor(col); patch.set_edgecolor(INK); patch.set_linewidth(0.7)
    for el in ("medians", "whiskers", "caps"):
        for ln in bp[el]: ln.set_color(INK); ln.set_linewidth(0.9)
    ax.set_xticks([1, 2, 3]); ax.set_xticklabels(["decoy", "all", "MR"], fontsize=6.2)
    ax.set_title(k, fontsize=7.8, loc="center")
    plab(fig, ax, "ABCDE"[i], dx=0.055, dy=0.075, size=12)
    ax.tick_params(axis="y", pad=1.5)
    style(ax)
saveS(fig, "FigureS2_decoy_properties")

# --- S3  the decoy null: do random molecules pick the same kinases? ----------
MADC = 1.4826
rows_s = list(csv.DictReader(open("results/scores.tsv"), delimiter="\t"))
for r in rows_s:
    r["score"] = float(r["score"]) if r["score"] != "NA" else None
rstats = json.load(open("results/receptor_stats.json"))
meta_s = {}
for r in csv.DictReader(open("receptors/receptor_selection.tsv"), delimiter="\t"):
    t = f"{r['kinase_name']}_{r['pdb']}_alt{r['alt'] or 'X'}_ch{r['chain'] or 'X'}_{r['role']}"
    meta_s[t] = r
byrec = collections.defaultdict(lambda: {"decoy": [], "compound": []})
for r in rows_s:
    if r["score"] is not None and rstats.get(r["receptor"], {}).get("flag") == "ok":
        byrec[r["receptor"]][r["class"]].append(r)
dz = []
for t, dd in byrec.items():
    ds = [x["score"] for x in dd["decoy"]]
    for x in dd["decoy"]:
        o = ds[:]; o.remove(x["score"])
        m2 = st.median(o); d2 = st.median([abs(v-m2) for v in o])*MADC
        if d2 > 0.05:
            dz.append(dict(kinase=meta_s[t]["kinase_name"], ligand=x["ligand"],
                           z=(x["score"]-m2)/d2, role=meta_s[t]["role"]))
def topcount(recs, N=20):
    best = {}
    for r in recs:
        k = (r["ligand"], r["kinase"])
        if k not in best or r["z"] < best[k]["z"]: best[k] = r
    ks = {r["kinase"] for r in recs}; c = collections.Counter(); roles = collections.Counter()
    ligs = sorted({r["ligand"] for r in recs})
    for l in ligs:
        v = sorted((best[(l, k)]["z"], k, best[(l, k)]["role"]) for k in ks if (l, k) in best)
        for _, k, ro in v[:N]: c[k] += 1; roles[ro] += 1
    return c, roles, len(ligs)
cc, crole, nc = topcount(allz)
dc, drole, nd = topcount(dz)
# Overlap between the two top-20 lists, against the hypergeometric null of two
# independent draws of 20 from the same pool of kinases.
# the pool is every kinase BOTH sets could have ranked, not merely those that
# reached some ligand's top 20
_pool = len({r["kinase"] for r in allz} & {r["kinase"] for r in dz})
_c20, _d20 = {k for k, _ in cc.most_common(20)}, {k for k, _ in dc.most_common(20)}
_shared = len(_c20 & _d20)
_expect = 20 * 20 / _pool
from scipy.stats import hypergeom as _hg
_p_overlap = float(_hg.sf(_shared - 1, _pool, 20, 20))
print(f"    S3 overlap: {_shared}/20 shared, {_expect:.1f} expected, "
      f"hypergeometric p = {_p_overlap:.2g} (pool {_pool})")
fig = plt.figure(figsize=(7.4, 3.1)); gs = fig.add_gridspec(1, 2, wspace=0.34,
                                                            width_ratios=[1.3, 1])
ax = fig.add_subplot(gs[0])
top = [k for k, _ in cc.most_common(12)]
y = np.arange(len(top))[::-1]; w = 0.38
ax.barh(y+w/2, [100*cc[k]/nc for k in top], w, color=BLUE[4], lw=0, zorder=3,
        label="33 published compounds")
ax.barh(y-w/2, [100*dc.get(k, 0)/nd for k in top], w, color="#c9c9c9", lw=0, zorder=3,
        label="64 random decoys")
ax.set_yticks(y); ax.set_yticklabels(top, fontsize=6.6)
ax.set_xlabel("% of ligands ranking this kinase in their top 20")
ax.set_title("Shared preference with random molecules")
ax.set_xlim(0, 96)
ax.annotate(f"{_shared} of the two top-20 lists shared\n"
            f"({_expect:.1f} expected, hypergeometric "
            f"p = {_p_overlap:.1g})",
            xy=(0.985, 0.40), xycoords="axes fraction", ha="right", va="top",
            fontsize=6.4, color=INK)
# bottom rows are the shortest, so the only clear corner is the lower right
ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.0)); style(ax, "x")
ax2 = fig.add_subplot(gs[1])
cats = ["compounds", "decoys", "base rate"]
vals = [100*crole.get("DFG-out", 0)/sum(crole.values()),
        100*drole.get("DFG-out", 0)/sum(drole.values()),
        _baser]
ax2.bar(range(3), vals, 0.55, color=[BLUE[4], "#c9c9c9", RED], lw=0, zorder=3)
for i, v in enumerate(vals):
    ax2.annotate(f"{v:.0f}%", xy=(i, v+0.9), ha="center", fontsize=7,
                 color=INK, fontweight="bold")
ax2.set_xticks(range(3)); ax2.set_xticklabels(cats, fontsize=6.8)
ax2.set_ylabel("% DFG-out in the top 20"); ax2.set_ylim(0, 48)
ax2.set_title("DFG-out enrichment is largely generic"); style(ax2)
plab(fig, ax, "A"); plab(fig, ax2, "B", dx=0.035)
saveS(fig, "FigureS3_decoy_null")

# --- S4  scaffold specificity ------------------------------------------------
import itertools
best4 = {}
for r in allz:
    k = (r["ligand"], r["kinase"])
    if k not in best4 or r["z"] < best4[k]["z"]: best4[k] = r
ks4 = sorted({r["kinase"] for r in allz})
profv = {l: [best4[(l, k)]["z"] if (l, k) in best4 else 0.0 for k in ks4]
         for l in sorted({r["ligand"] for r in allz})}
def spearman(a, b):
    rk = lambda v: [i for i, _ in sorted(enumerate(sorted(range(len(v)),
                    key=lambda j: v[j])), key=lambda t: t[1])]
    def rank(v):
        o = sorted(range(len(v)), key=lambda i: v[i]); r = [0]*len(v)
        for i, j in enumerate(o): r[j] = i
        return r
    ra, rb = rank(a), rank(b); n = len(a)
    ma, mb = st.mean(ra), st.mean(rb)
    num = sum((ra[i]-ma)*(rb[i]-mb) for i in range(n))
    den = (sum((x-ma)**2 for x in ra)*sum((x-mb)**2 for x in rb))**0.5
    return num/den
ser = lambda l: "MR" if l.startswith("MR") else l[:2]
within, between = [], []
for a, b in itertools.combinations(sorted(profv), 2):
    (within if ser(a) == ser(b) else between).append(spearman(profv[a], profv[b]))
fig, ax = plt.subplots(figsize=(4.4, 3.0))
parts = ax.violinplot([within, between], showextrema=False, widths=0.75)
for pc, col in zip(parts["bodies"], [BLUE[3], "#c9c9c9"]):
    pc.set_facecolor(col); pc.set_alpha(0.85); pc.set_edgecolor(INK); pc.set_linewidth(0.7)
for i, d in enumerate([within, between], start=1):
    ax.plot([i-0.22, i+0.22], [st.median(d)]*2, color=INK, lw=2, zorder=6)
    ax.annotate(f"{st.median(d):.3f}", xy=(i, st.median(d)+0.045), ha="center",
                fontsize=7.5, color=INK, fontweight="bold")
ax.set_xticks([1, 2])
ax.set_xticklabels([f"within series\n(n={len(within)})", f"between series\n(n={len(between)})"],
                   fontsize=7)
ax.set_ylabel("Spearman r of kinome target profiles")
ax.set_title("Scaffold specificity"); style(ax)
saveS(fig, "FigureS4_scaffold_specificity")

# --- S5  remaining complexes -------------------------------------------------
rest = [m["name"] for m in man if m["name"] not in order]
fig = plt.figure(figsize=(7.4, 2.8))
gs = fig.add_gridspec(1, max(len(rest), 1), hspace=0.08, wspace=0.04,
                      left=0.028, right=0.995, top=0.88, bottom=0.10)
for i, nm in enumerate(rest):
    m = byname[nm]
    ax = fig.add_subplot(gs[0, i]); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color("#d8d8d8"); sp.set_linewidth(0.8)
    ax.imshow(mpimg.imread(f"structural/images/{nm}.png"))
    ax.set_title(f"{m['kinase']} · {m['ligand'].replace('_open',' open')}",
                 fontsize=8, loc="left", pad=3)
    plab(fig, ax, "ABCDEF"[i], dx=0.028, dy=0.072)
    ax.annotate(f"z = {float(m['z']):.2f}   {m['n_contacts']} contacts",
                xy=(0.02, 0.03), xycoords="axes fraction", fontsize=6.4,
                color=INK, fontweight="bold")
saveS(fig, "FigureS5_more_complexes")
print("\nall figures complete")
