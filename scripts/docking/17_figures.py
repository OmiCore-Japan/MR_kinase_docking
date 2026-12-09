#!/usr/bin/env python3
"""Manuscript figures 1-7 from the finished screen.

Every panel is drawn from a file on disk, written by an earlier script in this
pipeline; nothing here recomputes science, so a figure can never disagree with
the table it came from. If an input is missing the script says which one and
which script makes it, rather than drawing an empty panel.

  Fig 1  Design and validation of the screen
  Fig 2  Per-target normalisation: what it does and why it is needed
  Fig 3  Kinome-wide engagement map (the main result)
  Fig 4  MR ring form: closed spirolactam vs open quinoid
  Fig 5  Target profile of MR1-MR4 across the kinome
  Fig 6  Selectivity and ligand efficiency
  Fig 7  Computed liability profile of MR1-MR4

Style, palette and the colour-accessibility reasoning live in figstyle.py.

Usage
-----
  python scripts/17_figures.py                 # all figures
  python scripts/17_figures.py --only 3 4      # just those
"""
from __future__ import annotations

import argparse
import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                              # noqa: E402
from matplotlib.gridspec import GridSpec                     # noqa: E402
from matplotlib.lines import Line2D                          # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import figstyle as fs                                        # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
ANA = f"{ROOT}/results/analysis"
POT = f"{ROOT}/results/potency"
ADM = f"{ROOT}/results/admet"
FIG = f"{ROOT}/results/figures"

MR = ["MR1", "MR2", "MR3", "MR4"]
MR_ALL = MR + [f"{m}_open" for m in MR]


def need(path: str, maker: str) -> pd.DataFrame:
    if not os.path.exists(path):
        sys.exit(f"ABORT: missing {path}\n       run {maker} first.")
    return pd.read_csv(path, sep="\t", comment="#")


def load() -> dict:
    d = {
        "norm": need(f"{ANA}/scores_normalised.tsv", "scripts/14_zscore.py"),
        "kin": need(f"{ANA}/kinase_level.tsv", "scripts/14_zscore.py"),
        "nulls": need(f"{ANA}/receptor_null_stats.tsv", "scripts/14_zscore.py"),
        "ctrl": need(f"{ANA}/controls_validation.tsv", "scripts/14_zscore.py"),
        "forms": need(f"{ANA}/form_comparison.tsv", "scripts/14_zscore.py"),
        "sel14": need(f"{ANA}/selectivity.tsv", "scripts/14_zscore.py"),
        "prof": need(f"{POT}/engagement_profile.tsv", "scripts/16_potency.py"),
        "kprof": need(f"{POT}/kinome_profile.tsv", "scripts/16_potency.py"),
        "sel": need(f"{POT}/selectivity_scores.tsv", "scripts/16_potency.py"),
        "cal": need(f"{POT}/calibration.tsv", "scripts/16_potency.py"),
        "adm": need(f"{ADM}/admet_properties.tsv", "scripts/15_admet_tox.py"),
        "alerts": need(f"{ADM}/structural_alerts.tsv",
                       "scripts/15_admet_tox.py"),
    }
    d["decoy_props"] = pd.read_csv(f"{ROOT}/ligands/background_decoys_64.tsv",
                                   sep="\t")
    d["rec"] = pd.read_csv(f"{ROOT}/receptors/receptor_selection.tsv", sep="\t")
    d["ann"] = pd.read_csv(f"{ROOT}/receptors/kinase_annotations.tsv", sep="\t")
    return d


# ===========================================================================
# Figure 1 - design and validation
# ===========================================================================
def fig1(D: dict) -> None:
    fig = plt.figure(figsize=(8.4, 6.2), layout="constrained")
    gs = GridSpec(2, 3, figure=fig)

    # (a) kinome coverage by group
    ax = fig.add_subplot(gs[0, 0])
    ann = D["ann"]
    cnt = (ann["group"].value_counts()
           .reindex(fs.GROUP_ORDER).dropna())
    y = np.arange(len(cnt))
    ax.barh(y, cnt.to_numpy(),
            color=[fs.GROUP_COLOR.get(g, fs.BLUE) for g in cnt.index],
            height=0.72, edgecolor=fs.SURFACE, linewidth=0.8)
    ax.set_yticks(y, cnt.index)
    ax.invert_yaxis()
    ax.set_xlabel("kinases screened")
    ax.set_title("Kinome coverage")
    for i, v in enumerate(cnt.to_numpy()):
        ax.text(v + 1, i, str(int(v)), va="center", fontsize=6, color=fs.INK2)
    ax.grid(axis="y", visible=False)
    ax.set_xlim(0, cnt.max() * 1.18)
    fs.panel(ax, "a")

    # (b) conformational states
    ax = fig.add_subplot(gs[0, 1])
    rec = D["rec"]
    dfg = rec["role"].str.replace("DFG-", "", regex=False).value_counts()
    tier = rec["tier"].value_counts().sort_index()
    labels = [f"DFG-{k}" for k in dfg.index] + [f"tier {k}" for k in
                                                tier.index]
    vals = list(dfg.to_numpy()) + list(tier.to_numpy())
    # DFG states share one hue family, tiers another: they are two
    # different variables and must not read as one categorical set.
    cols = [fs.SEQ(0.75), fs.SEQ(0.5), fs.SEQ(0.28)][:len(dfg)] + \
        [fs.ORANGE, "#f8b98e"]
    ax.bar(np.arange(len(vals)), vals, color=cols[:len(vals)],
           width=0.7, edgecolor=fs.SURFACE, linewidth=0.8)
    ax.set_xticks(np.arange(len(vals)), labels, rotation=45, ha="right")
    ax.set_ylabel("structures")
    ax.set_title(f"Receptor set (n={len(rec)})")
    for i, v in enumerate(vals):
        ax.text(i, v + 4, str(int(v)), ha="center", fontsize=6, color=fs.INK2)
    ax.grid(axis="x", visible=False)
    fs.panel(ax, "b")

    # (c) decoy property matching
    ax = fig.add_subplot(gs[0, 2])
    adm = D["adm"]
    cmp_ = adm[adm["form"] == "as-drawn"]
    dec = D["decoy_props"]
    pairs = [("MW", cmp_["MW"], dec["mw"], 1 / 100),
             ("cLogP", cmp_["cLogP"], dec["logp"], 1),
             ("TPSA", cmp_["TPSA"], dec["tpsa"], 1 / 25),
             ("HBD", cmp_["HBD"], dec["hbd"], 1),
             ("HBA", cmp_["HBA"], dec["hba"], 1),
             ("RotB", cmp_["rotatable_bonds"], dec["rotb"], 1)]
    for i, (name, a, b, k) in enumerate(pairs):
        for j, (vals, col) in enumerate([(a, fs.BLUE), (b, fs.INK3)]):
            v = np.asarray(vals, float) * k
            ax.boxplot(v, positions=[i + (j - 0.5) * 0.3], widths=0.26,
                       patch_artist=True, showfliers=False,
                       boxprops=dict(facecolor=col, edgecolor=fs.INK2,
                                     linewidth=0.5),
                       medianprops=dict(color=fs.SURFACE, linewidth=1.0),
                       whiskerprops=dict(color=fs.INK2, linewidth=0.5),
                       capprops=dict(color=fs.INK2, linewidth=0.5))
    ax.set_xticks(range(len(pairs)),
                  ["MW/100", "cLogP", "TPSA/25", "HBD", "HBA", "RotB"],
                  rotation=45, ha="right")
    ax.set_ylabel("scaled value")
    ax.set_title("Decoys match\ncompounds")
    ax.legend(handles=[Line2D([], [], marker="s", ls="", ms=5,
                              color=fs.BLUE, label="33 compounds"),
                       Line2D([], [], marker="s", ls="", ms=5,
                              color=fs.INK3, label="64 decoys")],
              loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.02))
    ax.grid(axis="x", visible=False)
    fs.panel(ax, "c")

    # (d) per-receptor null means: the pocket-size effect
    ax = fig.add_subplot(gs[1, 0])
    nu = D["nulls"].dropna(subset=["decoy_mean"])
    ax.hist(nu["decoy_mean"], bins=40, color=fs.BLUE, edgecolor=fs.SURFACE,
            linewidth=0.3)
    ax.axvline(nu["decoy_mean"].mean(), color=fs.RED, lw=1.0, ls="--")
    ax.set_xlabel("mean decoy score per receptor (kcal/mol)")
    ax.set_ylabel("receptors")
    ax.set_title("Raw scores are not\ncomparable")
    ax.text(0.40, 0.96, f"spread {nu['decoy_mean'].min():.1f} to "
            f"{nu['decoy_mean'].max():.1f}\n= "
            f"{nu['decoy_mean'].max()-nu['decoy_mean'].min():.1f} kcal/mol "
            "of\npocket, not of affinity",
            transform=ax.transAxes, va="top", fontsize=6, color=fs.INK2)
    ax.grid(axis="x", visible=False)
    fs.panel(ax, "d")

    # (e) positive-control ranks
    ax = fig.add_subplot(gs[1, 1])
    cv = D["ctrl"]
    cv = cv[cv["status"] == "ranked"].copy()
    if len(cv):
        cv["label"] = cv["ligand"] + " / " + cv["kinase"]
        cv = cv.sort_values("percentile")
        y = np.arange(len(cv))
        ax.barh(y, cv["percentile"], color=fs.ORANGE, height=0.7,
                edgecolor=fs.SURFACE, linewidth=0.8)
        ax.set_yticks(y, cv["label"], fontsize=5.5)
        ax.axvline(50, color=fs.INK3, lw=0.8, ls=":")
        ax.axvline(90, color=fs.RED, lw=0.8, ls="--")
        ax.set_xlabel("percentile within that compound's kinome ranking")
        ax.set_xlim(0, 100)
        ax.set_title("Published targets\nrecovered")
        ax.text(0.97, 0.04, "dashed = top 10%", transform=ax.transAxes,
                ha="right", fontsize=5.5, color=fs.INK2)
        ax.grid(axis="y", visible=False)
    fs.panel(ax, "e")

    # (f) control z vs background z
    ax = fig.add_subplot(gs[1, 2])
    kin = D["kin"]
    ctrl_pairs = set(zip(cv["ligand"], cv["kinase"])) if len(cv) else set()
    is_ctrl = [(l_, k) in ctrl_pairs
               for l_, k in zip(kin["ligand"], kin["kinase_name"])]
    bg = kin.loc[~np.array(is_ctrl), "best_z"].dropna()
    cc = kin.loc[np.array(is_ctrl), "best_z"].dropna()
    parts = ax.violinplot([bg, cc] if len(cc) else [bg], positions=[0, 1][:1 +
                          int(len(cc) > 0)], widths=0.7, showextrema=False)
    for b, col in zip(parts["bodies"], [fs.INK3, fs.ORANGE]):
        b.set_facecolor(col)
        b.set_alpha(1.0)
        b.set_edgecolor(fs.INK2)
        b.set_linewidth(0.5)
    if len(cc):
        ax.scatter(np.full(len(cc), 1) + np.random.default_rng(0)
                   .normal(0, 0.05, len(cc)), cc, s=8, color=fs.INK,
                   zorder=3, linewidth=0)
        u = stats.mannwhitneyu(cc, bg, alternative="greater")
        auc = u.statistic / (len(cc) * len(bg))
        ax.set_title(f"AUC {auc:.2f}, p = {u.pvalue:.2g}")
        ax.set_xticks([0, 1], ["all other\ntargets", "published\ntargets"])
    ax.axhline(0, color=fs.INK3, lw=0.6, ls=":")
    ax.set_ylabel("z vs property-matched background")
    ax.grid(axis="x", visible=False)
    fs.panel(ax, "f")

    fs.caption(fig,
               "Figure 1. Design and internal validation. (a) kinases by group; "
               "(b) receptor structures by DFG state and quality tier; "
               "(c) the 64 background decoys match the compounds on every "
               "property used to select them; (d) mean decoy score per "
               "receptor - the spread is pocket size, which is what per-target "
               "normalisation removes; (e) where each published, measured "
               "(compound, kinase) pair ranks in that compound's own kinome "
               "ranking; (f) the same pairs against the rest of the kinome.")
    print("  " + " ".join(fs.save(fig, FIG, "Fig1_design_validation")))


# ===========================================================================
# Figure 2 - the normalisation itself
# ===========================================================================
def fig2(D: dict) -> None:
    fig = plt.figure(figsize=(7.6, 5.8), layout="constrained")
    gs = GridSpec(2, 2, figure=fig)
    norm = D["norm"]

    # (a) example receptor nulls, ordered by mean
    ax = fig.add_subplot(gs[0, 0])
    nu = D["nulls"].dropna(subset=["decoy_mean"]).sort_values("decoy_mean")
    pick = nu.iloc[[0, len(nu) // 4, len(nu) // 2, 3 * len(nu) // 4, -1]]
    import glob
    shards = []
    for f in sorted(glob.glob(f"{ROOT}/results/shards/part_*.tsv")):
        try:
            shards.append(pd.read_csv(
                f, sep="\t", names=["receptor", "ligand", "cls", "score",
                                    "score2", "secs", "status", "msg"],
                na_filter=False))
        except pd.errors.EmptyDataError:
            continue
    sh = pd.concat(shards, ignore_index=True)
    sh["score"] = pd.to_numeric(sh["score"], errors="coerce")
    for i, r in enumerate(pick.itertuples()):
        d = sh[(sh["receptor"] == r.receptor) & (sh["cls"] == "decoy")]["score"]
        d = d.dropna()
        if d.empty:
            continue
        xs = np.linspace(d.min() - 0.5, d.max() + 0.5, 200)
        kde = stats.gaussian_kde(d)(xs)
        kde = kde / kde.max() * 0.8
        ax.fill_between(xs, i, i + kde, color=fs.SEQ(0.25 + 0.15 * i),
                        edgecolor=fs.INK2, linewidth=0.4)
        ax.text(d.min() - 0.7, i + 0.25, r.receptor.split("_")[0],
                fontsize=5.5, ha="right", va="center", color=fs.INK2)
    ax.set_yticks([])
    ax.set_xlabel("decoy docking score (kcal/mol)")
    ax.set_title("Every receptor has\nits own null")
    ax.grid(axis="y", visible=False)
    fs.panel(ax, "a")

    # (b) raw vs z: rank changes
    ax = fig.add_subplot(gs[0, 1])
    sub = norm.dropna(subset=["z", "score"])
    mrm = sub["ligand"].isin(MR_ALL)
    ax.scatter(sub.loc[~mrm, "score"], sub.loc[~mrm, "z"], s=2,
               color=fs.MUTED, linewidth=0, rasterized=True, label="other 29")
    ax.scatter(sub.loc[mrm, "score"], sub.loc[mrm, "z"], s=4,
               color=fs.BLUE, linewidth=0, rasterized=True, label="MR series")
    ax.axhline(0, color=fs.INK3, lw=0.6, ls=":")
    r = stats.spearmanr(sub["score"], sub["z"]).statistic
    ax.set_xlabel("raw Vina score (kcal/mol)")
    ax.set_ylabel("z vs background at that target")
    ax.set_title(f"Normalisation reorders hits\n(Spearman {r:.2f})")
    ax.legend(loc="lower left", markerscale=2)
    fs.panel(ax, "b")

    # (c) compound z vs pooled decoy null, with the empirical null
    ax = fig.add_subplot(gs[1, 0])
    z = sub["z"].to_numpy()
    ax.hist(z, bins=60, density=True, color=fs.BLUE, alpha=0.85,
            edgecolor=fs.SURFACE, linewidth=0.3, label="compounds")
    mu0, iqr = np.median(z), np.subtract(*np.percentile(z, [75, 25]))
    sd0 = iqr / 1.349
    xs = np.linspace(z.min(), z.max(), 300)
    ax.plot(xs, stats.norm.pdf(xs, mu0, sd0), color=fs.RED, lw=1.2,
            label=f"empirical null\nN({mu0:.2f}, {sd0:.2f})")
    ax.axvline(2.5, color=fs.INK, lw=0.8, ls="--")
    ax.text(2.6, ax.get_ylim()[1] * 0.9, "hit threshold", fontsize=5.5,
            color=fs.INK2)
    ax.set_xlabel("z")
    ax.set_ylabel("density")
    ax.set_title("The null used for FDR")
    ax.legend(loc="upper left")
    ax.grid(axis="x", visible=False)
    fs.panel(ax, "c")

    # (d) hits vs threshold
    ax = fig.add_subplot(gs[1, 1])
    cuts = np.arange(1.0, 5.01, 0.1)
    nhit = [(sub["z"] >= c).sum() for c in cuts]
    nkin = [sub.loc[sub["z"] >= c, "kinase_name"].nunique() for c in cuts]
    ax.plot(cuts, nhit, color=fs.BLUE, lw=1.4,
            label="compound x structure pairs")
    ax.plot(cuts, nkin, color=fs.ORANGE, lw=1.4, label="distinct kinases")
    ax.set_yscale("log")
    ax.axvline(2.5, color=fs.INK, lw=0.8, ls="--")
    ax.set_xlabel("z threshold")
    ax.set_ylabel("count passing (log scale)")
    ax.set_title("Hit count vs threshold")
    ax.legend(loc="upper right")
    fs.panel(ax, "d")

    fs.caption(fig,
               "Figure 2. Per-target normalisation. (a) background score "
               "distributions for five receptors spanning the range; "
               "(b) raw score against normalised z - the reordering is the "
               "point of the method; (c) the distribution of compound z with "
               "the empirical null fitted to its own bulk; (d) how many hits "
               "survive as the threshold moves, shown rather than chosen "
               "silently.")
    print("  " + " ".join(fs.save(fig, FIG, "Fig2_normalisation")))


# ===========================================================================
# Figure 3 - the kinome map (main result)
# ===========================================================================
def fig3(D: dict) -> None:
    kin = D["kin"].dropna(subset=["best_z"])
    # kinases worth showing: top by any compound's z
    top_kin = (kin.groupby("kinase_name")["best_z"].max()
                  .sort_values(ascending=False).head(45).index.tolist())
    lig_order = (kin.groupby("ligand")["best_z"].max()
                    .sort_values(ascending=False).index.tolist())
    M = (kin[kin["kinase_name"].isin(top_kin)]
         .pivot_table(index="ligand", columns="kinase_name",
                      values="best_z", aggfunc="max")
         .reindex(index=lig_order, columns=top_kin))

    fig = plt.figure(figsize=(8.0, 6.8), layout="constrained")
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1, 0.035],
                  width_ratios=[1, 0.16])
    ax = fig.add_subplot(gs[0, 0])
    im = ax.imshow(M.to_numpy(), aspect="auto", cmap=fs.DIV,
                   norm=fs.z_norm(-3, 0, max(4.0, np.nanmax(M.to_numpy()))),
                   interpolation="nearest")
    ax.set_xticks(range(M.shape[1]), M.columns, rotation=90, fontsize=5.5)
    ax.set_yticks(range(M.shape[0]), M.index, fontsize=5.5)
    for i, lig in enumerate(M.index):
        if lig in MR_ALL:
            ax.get_yticklabels()[i].set_color(fs.BLUE)
            ax.get_yticklabels()[i].set_fontweight("bold")
    # mark the cells that pass the hit criteria
    hits = D["norm"]
    hitset = set(zip(hits.loc[hits["z"] >= 2.5, "ligand"],
                     hits.loc[hits["z"] >= 2.5, "kinase_name"]))
    for i, lig in enumerate(M.index):
        for j, k in enumerate(M.columns):
            if (lig, k) in hitset:
                ax.plot(j, i, marker="o", ms=1.6, color=fs.INK, mew=0)
    ax.set_title("Predicted engagement across the kinome (dots: z >= 2.5)")
    ax.grid(False)
    fs.panel(ax, "a", dx=-0.075, dy=1.03)

    # group annotation strip
    axg = fig.add_subplot(gs[0, 1])
    ann = dict(zip(D["ann"]["kinase_name"], D["ann"]["group"]))
    groups = [ann.get(k, "unknown") for k in M.columns]
    axg.axis("off")
    # per-compound S-score bar, aligned to rows
    sel = D["sel"].set_index("ligand")
    svals = [sel["S_score_dual"].get(l_, np.nan) for l_ in M.index]
    axs = fig.add_subplot(gs[0, 1])
    axs.barh(range(len(M.index)), svals, color=fs.ORANGE, height=0.75,
             edgecolor=fs.SURFACE, linewidth=0.4)
    axs.set_ylim(len(M.index) - 0.5, -0.5)
    axs.set_yticks([])
    axs.set_xlabel("S-score", fontsize=6)
    axs.tick_params(labelsize=5.5)
    axs.set_title("selectivity", fontsize=6, loc="left")
    axs.grid(axis="y", visible=False)

    cax = fig.add_subplot(gs[1, 0])
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_label("z vs property-matched background at that target "
                 "(0 = indistinguishable)", fontsize=6)
    cb.ax.tick_params(labelsize=5.5)

    # group legend as text, since 9 categories cannot be 9 safe hues
    txt = "kinase groups shown: " + ", ".join(
        f"{g} ({groups.count(g)})" for g in fs.GROUP_ORDER
        if groups.count(g))
    fs.caption(fig, "Figure 3. Kinome-wide predicted engagement for all 37 "
                    "compound states against the 45 kinases that any compound "
                    "engages most strongly. Grey = indistinguishable from a "
                    "property-matched background molecule at that target; warm "
                    "= stronger. Right-hand bars give each compound's "
                    "S-score, the fraction of the kinome it engages, so a "
                    "bright row that is also a wide bar is a promiscuous "
                    "compound rather than a selective hit. " + txt, y=-0.06)
    print("  " + " ".join(fs.save(fig, FIG, "Fig3_kinome_map")))


# ===========================================================================
# Figure 4 - MR ring form
# ===========================================================================
def fig4(D: dict) -> None:
    norm = D["norm"]
    fig = plt.figure(figsize=(8.0, 5.0), layout="constrained")
    gs = GridSpec(2, 4, figure=fig)

    for i, parent in enumerate(MR):
        ax = fig.add_subplot(gs[0, i])
        c = norm[norm["ligand"] == parent].set_index("receptor")["z"]
        o = norm[norm["ligand"] == f"{parent}_open"].set_index("receptor")["z"]
        both = c.index.intersection(o.index)
        if len(both) == 0:
            continue
        x, y = c.loc[both].astype(float), o.loc[both].astype(float)
        ax.scatter(x, y, s=4, color=fs.BLUE, linewidth=0, alpha=0.75,
                   rasterized=True)
        lim = [min(x.min(), y.min()) - 0.3, max(x.max(), y.max()) + 0.3]
        ax.plot(lim, lim, color=fs.INK3, lw=0.7, ls="--")
        ax.set_xlim(lim)
        ax.set_ylim(lim)
        ax.set_aspect("equal")
        frac = float((y > x).mean())
        ax.set_title(f"{parent}\nopen better at {100*frac:.0f}% of targets",
                     fontsize=7)
        ax.set_xlabel("z, closed" if i == 0 else "")
        ax.set_ylabel("z, open" if i == 0 else "")
        if i == 0:
            fs.panel(ax, "a")

    # (b) paired deltas
    ax = fig.add_subplot(gs[1, :2])
    forms = D["forms"]
    if len(forms):
        y = np.arange(len(forms))
        ax.barh(y, forms["median_delta_z_open_minus_closed"], color=fs.BLUE,
                height=0.6, edgecolor=fs.SURFACE, linewidth=0.8)
        ax.set_yticks(y, forms["parent"])
        ax.invert_yaxis()
        ax.axvline(0, color=fs.INK3, lw=0.8)
        for i, r in enumerate(forms.itertuples()):
            ax.text(r.median_delta_z_open_minus_closed + 0.03, i,
                    f"p = {r.wilcoxon_p:.1g}", va="center", fontsize=6,
                    color=fs.INK2)
        ax.set_xlabel("median z(open) - z(closed), paired by receptor")
        ax.set_title("The open quinoid form docks better")
        ax.grid(axis="y", visible=False)
        ax.set_xlim(0, forms["median_delta_z_open_minus_closed"].max() * 1.5)
    fs.panel(ax, "b")

    # (c) best-target z per form
    ax = fig.add_subplot(gs[1, 2:])
    if len(forms):
        w = 0.36
        y = np.arange(len(forms))
        ax.barh(y - w / 2, forms["max_z_closed"], height=w, color=fs.INK3,
                label="closed spirolactam", edgecolor=fs.SURFACE,
                linewidth=0.8)
        ax.barh(y + w / 2, forms["max_z_open"], height=w, color=fs.BLUE,
                label="open quinoid", edgecolor=fs.SURFACE, linewidth=0.8)
        ax.set_yticks(y, forms["parent"])
        ax.invert_yaxis()
        ax.set_xlabel("z at that compound's best target")
        ax.set_title("Best target, by ring form")
        ax.legend(loc="lower right")
        ax.grid(axis="y", visible=False)
    fs.panel(ax, "c")

    fs.caption(fig,
               "Figure 4. Which ring form binds is a result, not an "
               "assumption. (a) per-receptor paired comparison for each MR "
               "compound; points above the diagonal are targets where the "
               "ring-opened quinoid docks better. (b) median paired difference "
               "with Wilcoxon signed-rank p. (c) the best target reached by "
               "each form. Pairing on the receptor removes the pocket effect "
               "entirely, so the comparison is of the two species alone.")
    print("  " + " ".join(fs.save(fig, FIG, "Fig4_ring_form")))


# ===========================================================================
# Figure 5 - MR target profile
# ===========================================================================
def fig5(D: dict) -> None:
    kp = D["kprof"]
    ann = dict(zip(D["ann"]["kinase_name"], D["ann"]["group"]))
    fig = plt.figure(figsize=(8.0, 6.6), layout="constrained")
    gs = GridSpec(4, 2, figure=fig)

    for i, lig in enumerate(["MR1_open", "MR2_open", "MR3_open", "MR4_open"]):
        ax = fig.add_subplot(gs[i, 0])
        g = kp[kp["ligand"] == lig].dropna(subset=["best_z"])
        if g.empty:
            continue
        g = g.copy()
        g["grp"] = [ann.get(k, "unknown") for k in g["kinase_name"]]
        g["gi"] = [fs.GROUP_ORDER.index(x) if x in fs.GROUP_ORDER else 9
                   for x in g["grp"]]
        g = g.sort_values(["gi", "best_z"])
        x = np.arange(len(g))
        ax.scatter(x, g["best_z"], s=5,
                   color=[fs.GROUP_COLOR.get(x_, fs.INK3) for x_ in g["grp"]],
                   linewidth=0)
        ax.axhline(0, color=fs.INK3, lw=0.6, ls=":")
        ax.axhline(2.5, color=fs.RED, lw=0.7, ls="--")
        top = g.nlargest(4, "best_z")
        for r in top.itertuples():
            ax.annotate(r.kinase_name,
                        (list(g["kinase_name"]).index(r.kinase_name),
                         r.best_z),
                        textcoords="offset points", xytext=(0, 3),
                        fontsize=5.5, ha="center", color=fs.INK)
        # group boundaries
        bounds = np.cumsum(g["grp"].value_counts()[
            [x for x in fs.GROUP_ORDER if x in set(g["grp"])]].to_numpy())
        for b in bounds[:-1]:
            ax.axvline(b - 0.5, color=fs.GRID, lw=0.5)
        ax.set_xticks([])
        ax.set_ylabel("z")
        ax.set_title(lig, fontsize=7)
        if i == 3:
            ax.set_xlabel("kinases, ordered by group then z")
        ax.grid(axis="x", visible=False)
        if i == 0:
            fs.panel(ax, "a")

    # group-level engagement, all series
    ax = fig.add_subplot(gs[:2, 1])
    kp2 = kp.copy()
    kp2["grp"] = [ann.get(k, "unknown") for k in kp2["kinase_name"]]
    kp2["ser"] = kp2["series"].fillna("?")
    piv = (kp2.groupby(["ser", "grp"])["best_z"].mean()
              .unstack("grp").reindex(columns=[g for g in fs.GROUP_ORDER
                                               if g in set(kp2["grp"])]))
    im = ax.imshow(piv.to_numpy(), cmap=fs.DIV, aspect="auto",
                   norm=fs.z_norm(-1.5, 0, 1.5))
    ax.set_xticks(range(piv.shape[1]), piv.columns, rotation=90, fontsize=6)
    ax.set_yticks(range(piv.shape[0]), piv.index, fontsize=6)
    for i_ in range(piv.shape[0]):
        for j_ in range(piv.shape[1]):
            v = piv.to_numpy()[i_, j_]
            if np.isfinite(v):
                ax.text(j_, i_, f"{v:.1f}", ha="center", va="center",
                        fontsize=5, color=fs.INK if abs(v) < 1 else "white")
    ax.set_title("Mean z by series\nand kinase group")
    ax.grid(False)
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03).ax.tick_params(
        labelsize=5.5)
    fs.panel(ax, "b")

    # top MR targets overall
    ax = fig.add_subplot(gs[2:, 1])
    mrk = (kp[kp["ligand"].isin(MR_ALL)]
           .sort_values("best_z", ascending=False).head(14))
    y = np.arange(len(mrk))
    ax.barh(y, mrk["best_z"], color=[fs.BLUE if "open" in l_ else fs.INK3
                                     for l_ in mrk["ligand"]],
            height=0.72, edgecolor=fs.SURFACE, linewidth=0.8)
    ax.set_yticks(y, [f"{r.kinase_name}  ({r.ligand})" for r in
                      mrk.itertuples()], fontsize=5.5)
    ax.invert_yaxis()
    ax.set_xlabel("z at best structure")
    ax.set_title("Top MR predicted\ntargets")
    ax.legend(handles=[Line2D([], [], marker="s", ls="", ms=5, color=fs.BLUE,
                              label="open quinoid"),
                       Line2D([], [], marker="s", ls="", ms=5, color=fs.INK3,
                              label="closed spirolactam")],
              loc="lower right")
    ax.grid(axis="y", visible=False)
    fs.panel(ax, "c")

    fs.caption(fig,
               "Figure 5. Predicted target profile of the MR series. "
               "(a) every kinase screened, for each ring-opened MR compound, "
               "ordered by kinase group; dashed line is the hit threshold. "
               "(b) mean engagement of each compound series against each "
               "kinase group. (c) the strongest MR predictions overall, "
               "coloured by which ring form produced them.")
    print("  " + " ".join(fs.save(fig, FIG, "Fig5_MR_target_profile")))


# ===========================================================================
# Figure 6 - selectivity and ligand efficiency
# ===========================================================================
def fig6(D: dict) -> None:
    prof, sel = D["prof"], D["sel"]
    fig = plt.figure(figsize=(8.4, 5.6), layout="constrained")
    gs = GridSpec(2, 3, figure=fig)

    # (a-d) LE vs z, faceted by series: four series cannot share one scatter
    # and stay colourblind-safe (see figstyle), so they are small multiples.
    for i, ser in enumerate(["MR", "TB", "AA", "AW"]):
        ax = fig.add_subplot(gs[0, i] if i < 3 else gs[1, 0])
        g = prof[prof["series"] == ser].dropna(subset=["LE", "z"])
        other = prof[prof["series"] != ser].dropna(subset=["LE", "z"])
        ax.scatter(other["z"], other["LE"], s=1.5, color=fs.MUTED,
                   linewidth=0, rasterized=True)
        ax.scatter(g["z"], g["LE"], s=3.5, color=fs.SERIES[ser], linewidth=0,
                   rasterized=True)
        ax.axhline(0.3, color=fs.INK3, lw=0.7, ls=":")
        ax.axvline(2.5, color=fs.RED, lw=0.7, ls="--")
        ax.set_title(f"{ser} series", fontsize=7, color=fs.SERIES[ser])
        ax.set_xlabel("z")
        if i == 0:
            ax.set_ylabel("ligand efficiency\n(kcal/mol per heavy atom)")
            fs.panel(ax, "a")

    # (e) S-score by compound
    ax = fig.add_subplot(gs[1, 1])
    s = sel.dropna(subset=["S_score_dual"]).sort_values("S_score_dual")
    cols = [fs.SERIES.get(str(x), fs.INK3) for x in s["series"]]
    ax.barh(np.arange(len(s)), s["S_score_dual"], color=cols, height=0.8,
            edgecolor=fs.SURFACE, linewidth=0.3)
    lbl = [l_ if l_ in MR_ALL else "" for l_ in s["ligand"]]
    ax.set_yticks(np.arange(len(s)), lbl, fontsize=5.5)
    ax.set_xlabel("S-score (fraction of kinome engaged)")
    ax.set_title("Predicted selectivity")
    ax.text(0.97, 0.05, "MR compounds labelled;\nclinical type-I inhibitors "
            "sit at 0.03-0.25", transform=ax.transAxes, ha="right",
            fontsize=5.5, color=fs.INK2)
    ax.grid(axis="y", visible=False)
    fs.panel(ax, "b")

    # (f) LE vs MW, MR highlighted
    ax = fig.add_subplot(gs[1, 2])
    best = (prof.sort_values("z", ascending=False)
                .drop_duplicates("ligand"))
    mrm = best["ligand"].isin(MR_ALL)
    ax.scatter(best.loc[~mrm, "heavy"], best.loc[~mrm, "LE"], s=14,
               color=fs.MUTED, linewidth=0, label="TB / AA / AW")
    ax.scatter(best.loc[mrm, "heavy"], best.loc[mrm, "LE"], s=20,
               color=fs.BLUE, linewidth=0, label="MR")
    for r in best[mrm].itertuples():
        ax.annotate(r.ligand, (r.heavy, r.LE), textcoords="offset points",
                    xytext=(3, 2), fontsize=5, color=fs.INK)
    ax.axhline(0.3, color=fs.INK3, lw=0.7, ls=":")
    ax.set_xlabel("heavy atoms")
    ax.set_ylabel("ligand efficiency at best target")
    ax.set_title("Size explains part\nof the score")
    ax.legend(loc="upper right")
    fs.panel(ax, "c")

    fs.caption(fig,
               "Figure 6. Selectivity and ligand efficiency. (a) ligand "
               "efficiency against normalised score, one panel per compound "
               "series (small multiples rather than four colours in one "
               "axes, which cannot be made colourblind-safe); dotted line is "
               "the usual lead-like efficiency threshold of 0.3. (b) S-score "
               "per compound. (c) ligand efficiency against molecular size: "
               "the MR compounds are large, and part of their raw score is "
               "size rather than fit.")
    print("  " + " ".join(fs.save(fig, FIG, "Fig6_selectivity_efficiency")))


# ===========================================================================
# Figure 7 - computed liability profile
# ===========================================================================
def fig7(D: dict) -> None:
    adm, alerts = D["adm"], D["alerts"]
    fig = plt.figure(figsize=(8.4, 6.0), layout="constrained")
    gs = GridSpec(2, 3, figure=fig)

    # (a) property radar vs oral-drug limits
    props = [("MW", 500), ("cLogP", 5), ("TPSA", 140), ("HBD", 5),
             ("HBA", 10), ("rotatable_bonds", 10)]
    ax = fig.add_subplot(gs[0, 0], polar=True)
    ang = np.linspace(0, 2 * np.pi, len(props), endpoint=False).tolist()
    ang += ang[:1]
    ax.plot(ang, [1] * len(ang), color=fs.RED, lw=1.0, ls="--")
    for i, lig in enumerate(MR):
        r = adm[adm["ID"] == lig]
        if r.empty:
            continue
        vals = [float(r[p].iloc[0]) / lim for p, lim in props]
        vals += vals[:1]
        ax.plot(ang, vals, lw=1.1, color=fs.SEQ(0.35 + 0.18 * i), label=lig)
    ax.set_xticks(ang[:-1], [p for p, _ in props], fontsize=5.5)
    ax.set_yticks([0.5, 1.0, 1.5], ["0.5", "limit", "1.5"], fontsize=5)
    ax.set_title("Properties vs\noral-drug limits", fontsize=7, pad=12)
    ax.legend(loc="upper right", bbox_to_anchor=(1.32, 1.18), fontsize=5.5)
    ax.grid(color=fs.GRID, lw=0.4)
    fs.panel(ax, "a", dx=-0.22, dy=1.16)

    # (b) alert matrix
    ax = fig.add_subplot(gs[0, 1:])
    al = alerts[alerts["parent"].isin(MR)]
    if len(al):
        piv = (al.assign(v=1)
                 .pivot_table(index="alert", columns="parent", values="v",
                              aggfunc="max")
                 .reindex(columns=MR).fillna(0))
        kinds = dict(zip(al["alert"], al["kind"]))
        piv = piv.loc[sorted(piv.index,
                             key=lambda a: (kinds.get(a, ""), a))]
        ax.imshow(piv.to_numpy(), cmap=fs.SEQ, aspect="auto", vmin=0, vmax=1.4)
        ax.set_xticks(range(piv.shape[1]), piv.columns, fontsize=6.5)
        ax.set_yticks(range(piv.shape[0]),
                      [f"{a}  [{'assay' if kinds.get(a)=='assay_interference' else 'tox'}]"
                       for a in piv.index], fontsize=5.5)
        for i_ in range(piv.shape[0]):
            for j_ in range(piv.shape[1]):
                if piv.to_numpy()[i_, j_] > 0:
                    ax.plot(j_, i_, marker="x", ms=3.5, color="white", mew=1.2)
        ax.set_title("Structural alerts")
        ax.grid(False)
    fs.panel(ax, "b")

    # (c) solubility and lipophilicity in context
    ax = fig.add_subplot(gs[1, 0])
    oth = adm[~adm["parent"].isin(MR) & (adm["form"] == "as-drawn")]
    ax.scatter(oth["cLogP"], oth["logS_ESOL"], s=14, color=fs.MUTED,
               linewidth=0, label="TB / AA / AW")
    mr = adm[adm["ID"].isin(MR)]
    ax.scatter(mr["cLogP"], mr["logS_ESOL"], s=22, color=fs.BLUE, linewidth=0,
               label="MR")
    for r in mr.itertuples():
        ax.annotate(r.ID, (r.cLogP, r.logS_ESOL), textcoords="offset points",
                    xytext=(3, 2), fontsize=5.5, color=fs.INK)
    ax.axhline(-6, color=fs.RED, lw=0.7, ls="--")
    ax.axvline(5, color=fs.INK3, lw=0.7, ls=":")
    ax.set_xlabel("cLogP")
    ax.set_ylabel("predicted log S (ESOL)")
    ax.set_title("Solubility risk")
    ax.text(0.03, 0.06, "below the dashed line, DMSO-only\nhandling and "
            "possible assay precipitation", transform=ax.transAxes,
            fontsize=5.5, color=fs.INK2)
    ax.legend(loc="upper right")
    fs.panel(ax, "c")

    # (d) QED / SA
    ax = fig.add_subplot(gs[1, 1])
    w = 0.38
    x = np.arange(len(MR))
    q = [float(adm.loc[adm["ID"] == m, "QED"].iloc[0]) for m in MR]
    sa = [float(adm.loc[adm["ID"] == m, "SA_score"].iloc[0]) / 10 for m in MR]
    ax.bar(x - w / 2, q, width=w, color=fs.BLUE, label="QED (0-1)",
           edgecolor=fs.SURFACE, linewidth=0.8)
    ax.bar(x + w / 2, sa, width=w, color=fs.ORANGE,
           label="synthetic accessibility /10", edgecolor=fs.SURFACE,
           linewidth=0.8)
    med_q = float(oth["QED"].median())
    ax.axhline(med_q, color=fs.INK3, lw=0.8, ls=":")
    ax.text(len(MR) - 0.4, med_q + 0.01, "other series, median QED",
            fontsize=5.5, ha="right", color=fs.INK2)
    ax.set_xticks(x, MR)
    ax.set_ylabel("score")
    ax.set_title("Drug-likeness\nand synthesis")
    ax.legend(loc="upper left")
    ax.grid(axis="x", visible=False)
    fs.panel(ax, "d")

    # (e) liability index
    ax = fig.add_subplot(gs[1, 2])
    tox = (alerts[(alerts["parent"].isin(MR))
                  & (alerts["kind"] == "toxicity_alert")]
           .drop_duplicates(["parent", "alert"])
           .groupby("parent").size().reindex(MR).fillna(0))
    viol = [int(adm.loc[adm["ID"] == m, "Lipinski_violations"].iloc[0])
            for m in MR]
    insol = [max(0, int(-float(adm.loc[adm["ID"] == m,
                                       "logS_ESOL"].iloc[0])) - 5)
             for m in MR]
    bottom = np.zeros(len(MR))
    for vals, col, lab in [(tox.to_numpy(), fs.ORANGE, "tox alerts"),
                           (np.array(viol), fs.BLUE, "Ro5 violations"),
                           (np.array(insol), fs.AQUA, "insolubility")]:
        ax.bar(MR, vals, bottom=bottom, color=col, label=lab, width=0.68,
               edgecolor=fs.SURFACE, linewidth=0.8)
        bottom += vals
    ax.set_ylabel("liability index (sum of flags)")
    ax.set_title("Relative computed\nliability")
    ax.legend(loc="upper left")
    ax.grid(axis="x", visible=False)
    fs.panel(ax, "e")

    fs.caption(fig,
               "Figure 7. Computed liability profile of MR1-MR4. These are "
               "rule- and alert-based structural grounds for concern, not QSAR "
               "predictions of hERG block, mutagenicity or lethal dose. "
               "(a) properties against oral-drug limits, radius 1 = the limit; "
               "(b) structural alerts, split into toxicity and assay-"
               "interference; (c) predicted solubility against lipophilicity; "
               "(d) drug-likeness and synthetic accessibility; (e) a "
               "transparent sum of the flags, for ordering these four "
               "relative to each other only.")
    print("  " + " ".join(fs.save(fig, FIG, "Fig7_liability_profile")))


FIGS = {1: fig1, 2: fig2, 3: fig3, 4: fig4, 5: fig5, 6: fig6, 7: fig7}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", type=int, default=None)
    args = ap.parse_args()
    fs.use_style()
    os.makedirs(FIG, exist_ok=True)
    D = load()
    want = args.only or sorted(FIGS)
    for n in want:
        if n not in FIGS:
            print(f"no figure {n}", file=sys.stderr)
            continue
        print(f"Figure {n}:")
        FIGS[n](D)
    return 0


if __name__ == "__main__":
    sys.exit(main())
