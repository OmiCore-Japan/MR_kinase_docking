#!/usr/bin/env python3
"""v2 figures: typed physical interactions of the MR quinoids with kinases.

Produces
  Figure6_binding_poses      six complexes, interactions drawn and colour-typed
  Figure7_interaction_map    where in the pocket each interaction type is made,
                             and the hinge hydrogen-bond audit that splits the
                             18 candidates into 12 canonical and 6 weaker
  FigureS5_complexes_canonical   the remaining canonical complexes
  FigureS6_complexes_noncanonical the six without a canonical hinge H-bond
  interaction_inventory.tsv  every interaction, with distance and angle
"""
import json, os, csv, math
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from matplotlib.patches import Patch, Rectangle
import numpy as np

os.chdir(os.path.dirname(os.path.abspath(__file__)) + "/..")
IN, IX, IMG = "structural/complexes_all", "structural/interactions", "structural/images_v2"
os.makedirs("figures", exist_ok=True)

INK, GRID, LINE = "#000000", "#e0e0e0", "#8a8a8a"
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Nimbus Sans", "Helvetica", "DejaVu Sans"],
    "font.size": 8, "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.default": "regular",
    "mathtext.rm": "Arial", "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold",
    "figure.facecolor": "white", "savefig.facecolor": "white", "savefig.transparent": False,
    "axes.edgecolor": "#555555", "axes.linewidth": 0.7, "axes.labelcolor": INK,
    "axes.titlesize": 9, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "xtick.color": INK, "ytick.color": INK, "text.color": INK, "axes.titlecolor": INK,
    "legend.labelcolor": INK, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "legend.frameon": False,
    "figure.dpi": 150, "savefig.dpi": 600, "savefig.bbox": "tight",
    "svg.fonttype": "none"})

def to_rgb(path):
    from PIL import Image
    im = Image.open(path)
    if im.mode in ("RGBA", "LA", "P"):
        im = im.convert("RGBA")
        bg = Image.new("RGBA", im.size, (255, 255, 255, 255))
        Image.alpha_composite(bg, im).convert("RGB").save(path, dpi=(600, 600))
    im.close()

def panel_image(path, target_px=1500):
    """Load a ray-traced panel, downsampled to what the printed panel can show.

    The renders are 2400 px wide; a panel occupies about 2.4 in, so at 600 dpi
    1440 px is already more than the page can carry. Embedding the full 2400 px
    tripled the size of the composed manuscript PDF for no visible gain."""
    from PIL import Image
    im = Image.open(path)
    if im.width > target_px:
        h = round(im.height * target_px / im.width)
        im = im.resize((target_px, h), Image.LANCZOS)
    return np.asarray(im.convert("RGB"))

def style(ax, grid="y"):
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    if grid: ax.grid(axis=grid, color=GRID, lw=0.5, zorder=0); ax.set_axisbelow(True)

def plab(fig, ax, letter, dx=0.085, dy=0.060, size=14):
    q = ax.get_position()
    fig.text(max(0.0, q.x0 - dx), q.y1 + dy, letter, fontsize=size,
             fontweight="bold", ha="left", va="top", color=INK)

def save(fig, name, sub=""):
    d = f"figures/{sub}" if sub else "figures"
    os.makedirs(d, exist_ok=True)
    for ext in ("png", "pdf", "svg"): fig.savefig(f"{d}/{name}.{ext}")
    to_rgb(f"{d}/{name}.png")
    plt.close(fig); print(f"  {sub+'/' if sub else ''}{name}  (png/pdf/svg)")

# ---------------------------------------------------------------- data
audit = json.load(open(f"{IN}/hinge_audit.json"))
man = {m["name"]: m for m in json.load(open(f"{IN}/manifest.json"))}
IXD = {r["name"]: json.load(open(f"{IX}/{r['name']}.json")) for r in audit}

# interaction classes, their colours (matching the PyMOL dash colours) and order
TYPES = [("hbond",      "hydrogen bond", "#1f5fbf"),
         ("pication",   "π–cation",   "#c724b1"),
         ("pipi",       "π–π",   "#0f8f8f"),
         ("halogen",    "halogen bond",  "#1a1a1a"),
         ("hydrophobic","hydrophobic",   "#b0b0b0")]
TCOL = {t: c for t, _, c in TYPES}
TLAB = {t: l for t, l, _ in TYPES}

CANON = [r for r in audit if r["tier"] == "high-confidence"]
OTHER = [r for r in audit if r["tier"] != "high-confidence"]
print(f"canonical {len(CANON)}  non-canonical {len(OTHER)}")

# ============================================================ FIGURE 6
# one complex per compound, plus the two strongest overall, all canonical
ORDER6 = ["ROS1__MR2_open", "EPHA3__MR2_open", "JAK1__MR1_open",
          "AXL__MR3_open", "PKN1__MR4_open", "TAOK3__MR2_open"]
A = {r["name"]: r for r in audit}
fig = plt.figure(figsize=(7.4, 5.55))
gs = fig.add_gridspec(2, 3, hspace=0.12, wspace=0.035,
                      left=0.022, right=0.996, top=0.925, bottom=0.095)
for i, nm in enumerate(ORDER6):
    r, m = A[nm], man[nm]
    ax = fig.add_subplot(gs[i//3, i % 3]); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values(): sp.set_color("#d8d8d8"); sp.set_linewidth(0.8)
    ax.imshow(panel_image(f"{IMG}/{nm}.png"))
    ax.set_title(f'{r["kinase"]} · {r["ligand"].replace("_open", " open")} '
                 f'· {m["pdb"].upper()}', fontsize=8.5, loc="left", pad=3)
    plab(fig, ax, "ABCDEF"[i], dx=0.022, dy=0.070)
    bits = [f'{r["n_hbond_total"]} H-bond']
    if r["n_pication"]: bits.append(f'{r["n_pication"]} π–cation')
    if r["n_pipi"]:     bits.append(f'{r["n_pipi"]} π–π')
    if r["n_halogen"]:  bits.append(f'{r["n_halogen"]} halogen')
    bits.append(f'{r["n_hydrophobic"]} hydrophobic')
    ax.annotate(f'z = {r["z"]:.2f}', xy=(0.02, 0.055), xycoords="axes fraction",
                fontsize=6.8, color=INK, fontweight="bold")
    ax.annotate("   ".join(bits), xy=(0.02, 0.012), xycoords="axes fraction",
                fontsize=6.0, color="#333333")
handles = [plt.Line2D([], [], color=c, lw=2.2, ls=(0, (1.6, 1.2)), label=l)
           for t, l, c in TYPES if t != "hydrophobic"]
handles += [Patch(facecolor="#f3b0a6", label="gatekeeper"),
            Patch(facecolor="#a8dba8", label="hinge"),
            Patch(facecolor="#f6c9dc", label="DFG"),
            Patch(facecolor="#efe6a8", label="catalytic Lys")]
fig.legend(handles=handles, loc="lower center", ncol=8, frameon=False,
           fontsize=6.8, bbox_to_anchor=(0.5, -0.004), handlelength=1.8,
           columnspacing=1.3, handletextpad=0.5)
save(fig, "Figure6_binding_poses")

# ============================================================ FIGURE 7
fig = plt.figure(figsize=(7.4, 7.3))
gs = fig.add_gridspec(3, 1, height_ratios=[1.35, 1.0, 0.92], hspace=0.52,
                      left=0.145, right=0.985, top=0.965, bottom=0.055)

# --- A: interaction type by KLIFS pocket position -----------------------------
axA = fig.add_subplot(gs[0])
rows = CANON + OTHER
ypos = {r["name"]: len(rows)-1-i for i, r in enumerate(rows)}
drawn = set()
for r in rows:
    y = ypos[r["name"]]
    for it in IXD[r["name"]]:
        kp = it.get("klifs_pos")
        if not kp: continue
        t = it["type"]
        axA.scatter(kp, y, s=16 if t != "hydrophobic" else 9,
                    marker="s" if t != "hydrophobic" else "o",
                    color=TCOL[t], lw=0,
                    zorder=4 if t != "hydrophobic" else 2,
                    alpha=1.0 if t != "hydrophobic" else 0.55)
        drawn.add(t)
BANDS = [(1, 8, "G-rich"), (17, 17, "K"), (19, 30, "αC"),
         (45, 45, "GK"), (46, 48, "hinge"), (81, 83, "DFG")]
for lo, hi, lab in BANDS:
    axA.axvspan(lo-0.5, hi+0.5, color="#f0f4f8", zorder=0)
    dy = 0.95 if lab == "GK" else 0.1
    axA.annotate(lab, xy=((lo+hi)/2, len(rows)-0.1+dy), ha="center", va="bottom",
                 fontsize=6.2, color="#555555", annotation_clip=False)
axA.axhline(len(OTHER)-0.5, color=LINE, lw=0.9, ls=(0, (4, 2)), zorder=5)
axA.set_yticks(range(len(rows)))
axA.set_yticklabels([f'{r["kinase"]}·{r["ligand"][:3]}'
                     for r in rows[::-1]], fontsize=6.0)
axA.set_xlim(0, 86); axA.set_ylim(-0.8, len(rows)+0.6)
axA.set_xlabel("KLIFS pocket position")
axA.set_title("Physical interactions across the aligned kinase pocket", pad=15)
axA.tick_params(length=2)
for sp in ("top", "right"): axA.spines[sp].set_visible(False)
# tier is carried by the colour of the row label, not by a floating annotation
for lab, r in zip(axA.get_yticklabels(), rows[::-1]):
    lab.set_color("#1f5fbf" if r["tier"] == "high-confidence" else "#8a8a8a")
    lab.set_fontweight("bold" if r["tier"] == "high-confidence" else "normal")
axA.legend(handles=[plt.Line2D([], [], marker="s", ls="", color=c, label=l,
                               markersize=4) for t, l, c in TYPES],
           loc="upper center", ncol=5, fontsize=6.4, handletextpad=0.3,
           columnspacing=1.4, bbox_to_anchor=(0.5, -0.185))

# --- B: interaction inventory per complex ------------------------------------
axB = fig.add_subplot(gs[1])
x = np.arange(len(rows))
bottom = np.zeros(len(rows))
for t, lab, col in TYPES:
    v = np.array([sum(1 for i in IXD[r["name"]] if i["type"] == t) for r in rows], float)
    axB.bar(x, v, bottom=bottom, color=col, lw=0, width=0.74, label=lab, zorder=3)
    bottom += v
axB.axvline(len(CANON)-0.5, color=LINE, lw=0.9, ls=(0, (4, 2)), zorder=5)
axB.set_xticks(x)
axB.set_xticklabels([f'{r["kinase"]}·{r["ligand"][:3]}' for r in rows],
                    rotation=55, ha="right", fontsize=6.0)
axB.set_ylabel("interactions")
axB.set_title("Interaction inventory per predicted complex")
style(axB)
axB.annotate("canonical hinge H-bond", xy=(len(CANON)/2-0.5, bottom.max()*1.03),
             ha="center", fontsize=6.4, color="#1f5fbf", fontweight="bold")
axB.annotate("no canonical", xy=(len(CANON)+len(OTHER)/2-0.5, bottom.max()*1.03),
             ha="center", fontsize=6.4, color="#999999", fontweight="bold")
axB.set_ylim(0, bottom.max()*1.16)

# --- C: the hinge hydrogen-bond audit ----------------------------------------
axC = fig.add_subplot(gs[2])
for r in rows:
    hb = [i for i in IXD[r["name"]] if i["type"] == "hbond"
          and i["role"] == "hinge" and i["prot_atom"] in ("N", "O")]
    if hb:
        b = min(hb, key=lambda i: i["h_dist"])
        axC.scatter(b["h_dist"], b["angle"], s=30, color="#1f5fbf",
                    edgecolor="white", lw=0.5, zorder=4)
        k = rows.index(r)
        off = [(5.0, 2.5), (5.0, -8.5), (-5.0, 4.5), (-5.0, -9.5)][k % 4]
        axC.annotate(r["kinase"], xy=(b["h_dist"], b["angle"]), xytext=off,
                     textcoords="offset points", fontsize=5.6, color="#1f5fbf",
                     ha="left" if off[0] > 0 else "right")
axC.axvspan(2.5, 4.2, color="#fbeaea", zorder=0)
axC.axhspan(60, 120, color="#fbeaea", zorder=0)
axC.axvline(2.5, color="#ec4647", lw=1.1, ls=(0, (4, 2)), zorder=3)
axC.axhline(120, color="#ec4647", lw=1.1, ls=(0, (4, 2)), zorder=3)
axC.set_xlim(1.5, 4.2); axC.set_ylim(60, 185)
axC.set_xlabel("H···A distance (Å)")
axC.set_ylabel("D–H···A angle (°)")
axC.set_title("Hinge hydrogen-bond geometry audit")
style(axC, grid=None)
axC.annotate(f"{len(CANON)} of 18 satisfy donor–H···acceptor geometry;\n"
             f"the other {len(OTHER)} make only a close polar contact,\n"
             "five of them acceptor-to-acceptor",
             xy=(3.02, 92), fontsize=6.4, color="#8a3a3a", va="center")
plab(fig, axA, "A", dx=0.128, dy=0.030)
plab(fig, axB, "B", dx=0.128, dy=0.040)
plab(fig, axC, "C", dx=0.128, dy=0.034)
save(fig, "Figure7_interaction_map")

# ====================================================== SUPPLEMENTARY GALLERIES
def gallery(names, fname, title_extra=""):
    n = len(names)
    ncol, nrow = 3, int(math.ceil(n/3))
    fig = plt.figure(figsize=(7.4, 1.90*nrow + 0.42))
    gs = fig.add_gridspec(nrow, ncol, hspace=0.14, wspace=0.035,
                          left=0.022, right=0.996, top=0.935, bottom=0.030)
    for i, nm in enumerate(names):
        r, m = A[nm], man[nm]
        ax = fig.add_subplot(gs[i//ncol, i % ncol]); ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_color("#d8d8d8"); sp.set_linewidth(0.8)
        ax.imshow(panel_image(f"{IMG}/{nm}.png"))
        ax.set_title(f'{r["kinase"]} · {r["ligand"].replace("_open"," open")} '
                     f'· {m["pdb"].upper()}', fontsize=8.0, loc="left", pad=3)
        plab(fig, ax, "ABCDEFGHIJKL"[i], dx=0.022, dy=0.068)
        bits = [f'{r["n_hbond_total"]} H-bond']
        if r["n_pication"]: bits.append(f'{r["n_pication"]} π–cat')
        if r["n_pipi"]:     bits.append(f'{r["n_pipi"]} π–π')
        if r["n_halogen"]:  bits.append(f'{r["n_halogen"]} halogen')
        bits.append(f'{r["n_hydrophobic"]} phob')
        ax.annotate(f'z = {r["z"]:.2f}   ' + "  ".join(bits), xy=(0.02, 0.02),
                    xycoords="axes fraction", fontsize=5.8, color=INK)
    save(fig, fname, sub="supplementary")

gallery([r["name"] for r in CANON if r["name"] not in ORDER6],
        "FigureS5_complexes_canonical")
gallery([r["name"] for r in OTHER], "FigureS6_complexes_noncanonical")

# ====================================================== inventory table
with open("structural/interaction_inventory.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["kinase", "pdb", "ligand", "tier", "interaction", "detail",
                "residue", "klifs_position", "klifs_role", "distance_A",
                "H_dist_A", "angle_deg", "rotamer_relaxed"])
    for r in rows:
        for i in IXD[r["name"]]:
            w.writerow([r["kinase"], man[r["name"]]["pdb"], r["ligand"],
                        "canonical" if r["tier"] == "high-confidence" else "non-canonical",
                        i["type"], i.get("geometry") or i.get("direction", ""),
                        f'{i["resn"]}{i["resi"]}', i.get("klifs_pos") or "",
                        i.get("role", ""), i.get("dist", ""), i.get("h_dist", ""),
                        i.get("angle", ""), i.get("rotamer_adjusted", 0)])
print("  structural/interaction_inventory.tsv")
