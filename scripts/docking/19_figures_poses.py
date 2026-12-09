#!/usr/bin/env python3
"""Manuscript figures 8 and 9: docked poses and their interaction fingerprints.

  Fig 8  Ray-traced poses of the top predicted complexes, each annotated with
         its score, its normalised z, and the interactions that were actually
         detected in that pose.
  Fig 9  Interaction fingerprints across those complexes: which kinase
         sub-pockets are engaged, by what kind of interaction, and whether the
         hinge - the thing that makes a molecule an ATP-competitive inhibitor
         rather than a pocket-filler - is touched at all.

Both read what scripts/18_pose_interactions.py wrote. Nothing is recomputed
here, so the images and the fingerprint panels can never disagree.

Usage
-----
  python scripts/19_figures_poses.py
  python scripts/19_figures_poses.py --cols 3
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                              # noqa: E402
import matplotlib.image as mpimg                             # noqa: E402
from matplotlib.gridspec import GridSpec                     # noqa: E402
from matplotlib.lines import Line2D                          # noqa: E402
from matplotlib.patches import Patch                         # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs                                        # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
PA = f"{ROOT}/results/poses_analysis"
FIG = f"{ROOT}/results/figures"

# interaction types, in a fixed order with fixed colours: the palette's
# categorical slots, assigned once and never cycled
ITYPES = ["HBDonor", "HBAcceptor", "Hydrophobic", "PiStacking", "PiCation",
          "CationPi", "Anionic", "Cationic", "XBDonor", "XBAcceptor"]
ICOLOR = {"HBDonor": fs.BLUE, "HBAcceptor": "#84b9f3",
          "Hydrophobic": fs.ORANGE, "PiStacking": fs.AQUA,
          "PiCation": fs.YELLOW, "CationPi": "#f8c96a",
          "Anionic": fs.VIOLET, "Cationic": fs.MAGENTA,
          "XBDonor": fs.GREEN, "XBAcceptor": "#7ec98a"}
ILABEL = {"HBDonor": "H-bond (ligand donor)",
          "HBAcceptor": "H-bond (ligand acceptor)",
          "Hydrophobic": "hydrophobic", "PiStacking": "pi-stacking",
          "PiCation": "pi-cation", "CationPi": "cation-pi",
          "Anionic": "salt bridge (ligand -)",
          "Cationic": "salt bridge (ligand +)",
          "XBDonor": "halogen bond", "XBAcceptor": "halogen bond (acc)"}

REGION_ORDER = ["G-loop", "beta1", "beta2", "beta3", "alphaC", "b.l",
                "alphaC-beta4 loop", "beta5", "gatekeeper", "hinge", "linker",
                "alphaD", "alphaE", "beta6", "catalytic loop", "beta7",
                "beta8", "DFG", "activation loop"]


def load():
    for f, maker in [(f"{PA}/interactions.tsv", "scripts/18_pose_interactions.py"),
                     (f"{PA}/complex_summary.tsv",
                      "scripts/18_pose_interactions.py")]:
        if not os.path.exists(f):
            sys.exit(f"ABORT: missing {f}\n       run {maker} first.")
    I = pd.read_csv(f"{PA}/interactions.tsv", sep="\t")
    S = pd.read_csv(f"{PA}/complex_summary.tsv", sep="\t")
    S = S.sort_values("z", ascending=False).reset_index(drop=True)
    return I, S


# ===========================================================================
def fig8(I: pd.DataFrame, S: pd.DataFrame, cols: int) -> None:
    have = [r for r in S.itertuples()
            if os.path.exists(f"{PA}/images/{r.complex}.png")]
    if not have:
        sys.exit("ABORT: no rendered pose images. Run "
                 "scripts/18_pose_interactions.py without --no-render.")
    n = len(have)
    rows = int(np.ceil(n / cols))
    fig = plt.figure(figsize=(2.75 * cols, 2.95 * rows), layout="constrained")
    gs = GridSpec(rows, cols, figure=fig)

    for i, r in enumerate(have):
        ax = fig.add_subplot(gs[i // cols, i % cols])
        ax.imshow(mpimg.imread(f"{PA}/images/{r.complex}.png"))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        for sp in ax.spines.values():
            sp.set_visible(True)
            sp.set_color(fs.GRID)
            sp.set_linewidth(0.6)
        lig, kin = r.ligand, r.kinase
        ax.set_title(f"{lig} - {kin}", fontsize=7.5, pad=3)
        sub = I[I["complex"] == r.complex]
        kinds = (sub["interaction"].value_counts()
                 .reindex(ITYPES).dropna().astype(int))
        bits = ", ".join(f"{int(v)} {ILABEL.get(k, k)}"
                         for k, v in kinds.items() if v)
        mode = ("hinge H-bond" if r.hinge_hbond else
                "no hinge H-bond")
        ax.set_xlabel(f"{r.score:.2f} kcal/mol   z = {r.z:.2f}   [{mode}]\n"
                      f"{bits}", fontsize=5.6, color=fs.INK2, labelpad=3)
        fs.panel(ax, "abcdefghijkl"[i], dx=-0.02, dy=1.02)

    fs.caption(fig,
               "Figure 8. Best-scoring docked pose for each top predicted "
               "complex, ray traced. Ligand carbons blue; residues that the "
               "interaction fingerprint identifies as contacts, wheat; hinge "
               "residues, salmon; hydrogen bonds, dashed red. Nonpolar "
               "hydrogens are hidden. Under each panel: the raw docking score, "
               "the normalised z at that target, whether the pose hydrogen-"
               "bonds to the hinge, and the interactions detected. A pose "
               "without a hinge hydrogen bond may still bind, but it is not a "
               "classical ATP-competitive inhibitor pose and should not be "
               "presented as one.", y=-0.015)
    print("  " + " ".join(fs.save(fig, FIG, "Fig8_poses")))


# ===========================================================================
def fig9(I: pd.DataFrame, S: pd.DataFrame) -> None:
    order = S["complex"].tolist()
    fig = plt.figure(figsize=(8.4, 6.0), layout="constrained")
    gs = GridSpec(2, 3, figure=fig, width_ratios=[1.15, 1, 0.9])

    # (a) contacts per sub-pocket
    ax = fig.add_subplot(gs[0, :2])
    reg = (I[I["klifs_region"].notna() & (I["klifs_region"] != "")]
           .pivot_table(index="complex", columns="klifs_region",
                        values="interaction", aggfunc="count")
           .reindex(index=order)
           .reindex(columns=[r for r in REGION_ORDER
                             if r in set(I["klifs_region"])]))
    if reg.size:
        im = ax.imshow(reg.to_numpy(), cmap=fs.SEQ, aspect="auto",
                       vmin=0, vmax=max(1, np.nanmax(reg.to_numpy())))
        ax.set_xticks(range(reg.shape[1]), reg.columns, rotation=40,
                      ha="right", fontsize=6)
        ax.set_yticks(range(reg.shape[0]), reg.index, fontsize=6)
        for i_ in range(reg.shape[0]):
            for j_ in range(reg.shape[1]):
                v = reg.to_numpy()[i_, j_]
                if np.isfinite(v) and v > 0:
                    ax.text(j_, i_, int(v), ha="center", va="center",
                            fontsize=5.5,
                            color="white" if v > np.nanmax(reg.to_numpy()) / 2
                            else fs.INK)
        # mark the hinge column, the one that decides the binding-mode call
        if "hinge" in list(reg.columns):
            j = list(reg.columns).index("hinge")
            ax.add_patch(plt.Rectangle((j - 0.5, -0.5), 1, reg.shape[0],
                                       fill=False, edgecolor=fs.RED,
                                       linewidth=1.3))
        ax.set_title("Contacts per kinase sub-pocket (KLIFS regions)")
        ax.grid(False)
        fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01).ax.tick_params(
            labelsize=5.5)
    fs.panel(ax, "a", dx=-0.17)

    # (b) interaction types per complex
    ax = fig.add_subplot(gs[0, 2])
    counts = (I.pivot_table(index="complex", columns="interaction",
                            values="residue", aggfunc="count")
               .reindex(index=order).fillna(0))
    left = np.zeros(len(counts))
    for it in ITYPES:
        if it not in counts.columns:
            continue
        v = counts[it].to_numpy()
        ax.barh(np.arange(len(counts)), v, left=left, height=0.72,
                color=ICOLOR[it], label=ILABEL[it], edgecolor=fs.SURFACE,
                linewidth=0.5)
        left += v
    ax.set_yticks(range(len(counts)), [""] * len(counts))
    ax.invert_yaxis()
    ax.set_xlabel("contacts detected")
    ax.set_title("Interaction type")
    ax.legend(fontsize=5.2, loc="lower right")
    ax.grid(axis="y", visible=False)
    fs.panel(ax, "b", dx=-0.06)

    # (c) landmark engagement matrix
    ax = fig.add_subplot(gs[1, 0])
    marks = ["hinge_hbond", "hinge_contact", "gatekeeper_contact",
             "DFG_contact", "catLys_contact", "alphaC_Glu_contact"]
    nice = ["hinge H-bond", "hinge contact", "gatekeeper", "DFG motif",
            "catalytic Lys", "alphaC Glu"]
    M = S.set_index("complex")[marks].reindex(order).astype(float)
    ax.imshow(M.to_numpy(), cmap=fs.SEQ, vmin=0, vmax=1.5, aspect="auto")
    ax.set_xticks(range(len(nice)), nice, rotation=40, ha="right", fontsize=6)
    ax.set_yticks(range(len(M)), M.index, fontsize=6)
    for i_ in range(M.shape[0]):
        for j_ in range(M.shape[1]):
            if M.to_numpy()[i_, j_] > 0:
                ax.plot(j_, i_, marker="x", ms=4, color="white", mew=1.3)
    ax.set_title("Functional landmarks engaged")
    ax.grid(False)
    fs.panel(ax, "c", dx=-0.3)

    # (d) most frequently contacted residues
    ax = fig.add_subplot(gs[1, 1])
    freq = (I.assign(lab=I["resname"] + I["resnum"].astype(str)
                     + I["klifs_region"].fillna("").radd(" ").str.rstrip())
             .groupby("lab")["complex"].nunique().sort_values()
             .tail(12))
    if len(freq):
        ax.barh(np.arange(len(freq)), freq.to_numpy(), color=fs.BLUE,
                height=0.72, edgecolor=fs.SURFACE, linewidth=0.5)
        ax.set_yticks(range(len(freq)), freq.index, fontsize=5.5)
        ax.set_xlabel("complexes contacting this residue")
        ax.set_title("Most engaged residues")
        ax.grid(axis="y", visible=False)
        ax.set_xticks(range(0, int(freq.max()) + 1))
    fs.panel(ax, "d", dx=-0.22)

    # (e) does score track contact count?
    ax = fig.add_subplot(gs[1, 2])
    hb = S["hinge_hbond"].fillna(False).astype(bool)
    ax.scatter(S.loc[~hb, "n_contacts"], S.loc[~hb, "z"], s=26,
               color=fs.MUTED, linewidth=0, label="no hinge H-bond")
    ax.scatter(S.loc[hb, "n_contacts"], S.loc[hb, "z"], s=30, color=fs.BLUE,
               linewidth=0, label="hinge H-bond")
    for r in S.itertuples():
        ax.annotate(r.kinase, (r.n_contacts, r.z), fontsize=5,
                    textcoords="offset points", xytext=(3, 2), color=fs.INK2)
    ax.set_xlabel("contacts detected in the pose")
    ax.set_ylabel("z at that target")
    ax.set_title("Score vs contacts")
    ax.legend(fontsize=5.5, loc="lower right")
    fs.panel(ax, "e", dx=-0.24)

    nhb = int(S["hinge_hbond"].sum())
    fs.caption(fig,
               "Figure 9. Interaction fingerprints of the poses in Figure 8, "
               "computed with ProLIF on the chemically restored poses and "
               "mapped onto canonical KLIFS pocket positions, so sub-pocket "
               "labels are comparable between kinases. (a) contacts per "
               "sub-pocket; the hinge column is outlined. (b) contacts by "
               "interaction type. (c) engagement of the functional landmarks "
               "of a kinase ATP site. (d) residues contacted in the most "
               f"complexes. (e) normalised score against contact count. "
               f"{nhb} of {len(S)} poses hydrogen-bond to the hinge; the rest "
               "occupy the site without reading it, which is the pattern an "
               "inverse-docking artefact produces and the reason these "
               "predictions need orthogonal confirmation before they are "
               "called inhibitors.", y=-0.02)
    print("  " + " ".join(fs.save(fig, FIG, "Fig9_interaction_fingerprints")))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cols", type=int, default=3)
    args = ap.parse_args()
    fs.use_style()
    os.makedirs(FIG, exist_ok=True)
    I, S = load()
    print("Figure 8:")
    fig8(I, S, args.cols)
    print("Figure 9:")
    fig9(I, S)
    return 0


if __name__ == "__main__":
    sys.exit(main())
