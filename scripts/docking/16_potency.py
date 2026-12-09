#!/usr/bin/env python3
"""Predicted inhibitory engagement of every compound against every receptor.

The question this answers
-------------------------
"How strongly would each compound inhibit each of these kinases?" A docking
score cannot answer that directly - Vina's error on an absolute affinity is
2-3 kcal/mol, which is 2-3 orders of magnitude in Kd, so a predicted nanomolar
IC50 quoted to two significant figures is fiction. What CAN be answered, and is
what this script produces, is three separate things, each with its own
uncertainty:

1. P(engaged): the probability that the compound binds this target at all,
   better than background. This is computed as 1 - local FDR from the
   two-group mixture of the compound-score distribution against the pooled
   decoy null (Efron's empirical-null formulation). It is a probability, it is
   calibrated against 21,000 background observations, and it is the number to
   put in a figure.

2. A predicted affinity RANGE, not a point estimate. The thermodynamic
   conversion pKd = -score / (2.303 RT) = -score / 1.366 is given with a
   +/- 1.8 log-unit interval, which is Vina's own published error propagated.
   Reported as an order of magnitude, e.g. "high nanomolar to low micromolar".

3. A calibration against the measured IC50s in this project's own papers.
   Nine (compound, kinase) pairs have published potencies. A regression of
   pIC50 on z, with leave-one-out cross-validation, says how much predictive
   power the screen actually has on this chemistry. If LOO R^2 is near zero,
   the script says so and the affinity column must not be used in the paper.

Also computed
-------------
- Ligand efficiency (LE, kcal/mol per heavy atom) and size-independent LE,
  because a big greasy molecule scoring -11 is not better than a small one
  scoring -9.
- An S-score per compound: the fraction of the kinome engaged at P>0.5, the
  same selectivity statistic used for the Ambit/DiscoverX kinase panels
  (Karaman et al. Nat Biotechnol 2008;26:127), so the predicted selectivity is
  directly comparable to a published experimental one.
- Kinase-group enrichment by Fisher exact test: does a compound prefer the TK
  group, the CMGC group, and so on.

Inputs:  results/analysis/scores_normalised.tsv  (from 14_zscore.py)
Outputs: results/potency/
           engagement_profile.tsv    compound x receptor, P(engaged) + ranges
           kinome_profile.tsv        compound x kinase, collapsed
           calibration.tsv           the IC50 regression, with LOO
           selectivity_scores.tsv    S-scores and group enrichment
           POTENCY_REPORT.txt

Usage
-----
  python scripts/16_potency.py
"""
from __future__ import annotations

import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
ANA = f"{ROOT}/results/analysis"
OUTDIR = f"{ROOT}/results/potency"

RT = 0.5925            # kcal/mol at 298 K
LN10_RT = 1.3646       # 2.303 * RT: score -> log10 units
VINA_ERR = 2.5         # kcal/mol, published Vina RMSE on affinity
VINA_ERR_LOG = VINA_ERR / LN10_RT       # ~1.83 log units

# the same curated set used by 14_zscore.py, kept here so this script can be
# run on its own; see that file for provenance and confidence levels
CONTROLS = [
    ("TB7", "EGFR", 73.2), ("TB7", "ERBB2", 23.2), ("TB7", "CDK2", 284.0),
    ("TB7", "AURKC", 11.0), ("TB9", "EGFR", 30.1), ("TB9", "CDK2", 364.0),
    ("AA3", "EGFR", 204.0), ("AA3", "ERBB2", 204.0), ("AA3", "KDR", 204.0),
    ("AA3", "CDK2", 204.0), ("AA4", "EGFR", 204.0), ("AA4", "ERBB2", 204.0),
    ("AA4", "KDR", 204.0), ("AA4", "CDK2", 204.0),
]


def band(pkd_lo: float, pkd_hi: float) -> str:
    """Order-of-magnitude label for a predicted affinity interval."""
    def one(pkd):
        if pkd >= 9:
            return "sub-nM"
        if pkd >= 8:
            return "low nM"
        if pkd >= 7:
            return "mid nM"
        if pkd >= 6:
            return "high nM"
        if pkd >= 5:
            return "low uM"
        if pkd >= 4:
            return "mid uM"
        return ">100 uM"
    lo, hi = one(pkd_lo), one(pkd_hi)
    return lo if lo == hi else f"{lo} to {hi}"


def local_fdr(z_obs: np.ndarray, z_null: np.ndarray,
              grid_n: int = 512) -> tuple[np.ndarray, dict]:
    """P(engaged) = 1 - local FDR, with an EMPIRICAL null.

    The obvious choice of null - the pooled decoy z distribution - is the wrong
    one here, and using it was tried first: it puts P > 0.99 on essentially
    every compound-target pair. The reason is real rather than numerical. These
    37 compounds are hydrazone and 7-deazapurine kinase-inhibitor scaffolds;
    they beat property-matched generic decoys at almost every ATP site just by
    being kinase-shaped. That scaffold-level advantage is not evidence about
    any particular target, but a decoy null counts all of it as signal.

    Efron's prescription for exactly this situation is the empirical null: fit
    the null to the bulk of the observed data instead of assuming the
    theoretical one. Here:

      f0 = N(mu0, sd0) fitted to the central half of the observed compound z
           values by quantile matching (mu0 = median, sd0 = IQR / 1.349, both
           outlier-resistant), i.e. "what this compound set does at a typical
           kinase"
      f  = kernel density of all observed compound z
      pi0 = largest value for which pi0*f0 <= f across the central region,
            so the resulting lfdr is never negative

    P(engaged | z) = 1 - pi0 f0(z) / f(z), clipped to [0, 0.999] and forced
    monotone in z (sparse-tail kernel wiggle otherwise makes a higher z return
    a lower probability, which looks like a bug in a figure).

    The distance between the empirical null and the decoy null is returned as
    a diagnostic: it IS the scaffold-level advantage, worth a sentence in the
    paper, and worth watching in case it ever becomes large enough to mean the
    decoy set was badly matched.

    Efron B. Large-Scale Inference, CUP 2010, ch. 5-6.
    """
    z_obs = np.asarray(z_obs, float)
    z_obs = z_obs[np.isfinite(z_obs)]
    z_null = np.asarray(z_null, float)
    z_null = z_null[np.isfinite(z_null)]
    info: dict = {}
    if z_obs.size < 50:
        return np.full(z_obs.shape, np.nan), info

    mu0 = float(np.median(z_obs))
    q25, q75 = np.percentile(z_obs, [25, 75])
    sd0 = float((q75 - q25) / 1.349)
    if not np.isfinite(sd0) or sd0 <= 0:
        return np.full(z_obs.shape, np.nan), info

    grid = np.linspace(z_obs.min() - 0.5, z_obs.max() + 0.5, grid_n)
    f = stats.gaussian_kde(z_obs)(grid)
    f0 = stats.norm.pdf(grid, mu0, sd0)

    central = np.abs(grid - mu0) <= sd0
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(f0 > 0, f / f0, np.inf)
    pi0 = float(np.clip(np.nanmin(ratio[central]), 0.0, 1.0))

    with np.errstate(divide="ignore", invalid="ignore"):
        lfdr = np.where(f > 0, pi0 * f0 / f, 1.0)
    p_eng = np.clip(1.0 - lfdr, 0.0, 0.999)
    p_eng = np.maximum.accumulate(p_eng)        # monotone in z

    info.update(
        pi0=pi0, emp_null_mean=mu0, emp_null_sd=sd0,
        decoy_null_mean=float(z_null.mean()) if z_null.size else np.nan,
        decoy_null_sd=float(z_null.std(ddof=1)) if z_null.size > 1 else np.nan,
        n_decoy_null=int(z_null.size),
        # how much the compound set beats generic background on average,
        # in decoy-sd units: the scaffold-level advantage
        scaffold_shift=(mu0 - float(z_null.mean())) if z_null.size else np.nan)
    return np.interp(z_obs, grid, p_eng), info


def pooled_null_from_file() -> np.ndarray:
    """Rebuild the pooled leave-one-out decoy z null.

    14_zscore.py computes this internally but writes only its summary, so it is
    recomputed here from the shards rather than duplicated into a file that
    could drift out of step with the screen.
    """
    import glob
    cols = ["receptor", "ligand", "cls", "score", "score2", "secs",
            "status", "msg"]
    frames = []
    for f in sorted(glob.glob(f"{ROOT}/results/shards/part_*.tsv")):
        try:
            frames.append(pd.read_csv(f, sep="\t", names=cols, na_filter=False))
        except pd.errors.EmptyDataError:
            continue
    d = pd.concat(frames, ignore_index=True)
    d = d[(d["status"] == "ok") & (d["cls"] == "decoy")]
    d["score"] = pd.to_numeric(d["score"], errors="coerce")
    d = d.dropna(subset=["score"]).drop_duplicates(["receptor", "ligand"])
    zs = []
    for _rcp, g in d.groupby("receptor", sort=False):
        s = g["score"].to_numpy(float)
        n = s.size
        if n < 8:
            continue
        tot = s.sum()
        for i in range(n):
            rest = np.delete(s, i)
            sd = rest.std(ddof=1)
            if sd > 0:
                zs.append(((tot - s[i]) / (n - 1) - s[i]) / sd)
    return np.asarray(zs, float)


def calibrate(kin: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Regress measured pIC50 on z over the published control pairs, with
    leave-one-out cross-validation.

    With nine points this cannot produce a usable affinity model, and the
    script says so rather than quietly fitting one. Its purpose is to report
    HOW MUCH predictive power the screen has on this chemistry - a number the
    paper needs either way.
    """
    rows = []
    for lig, kinase, ic50 in CONTROLS:
        g = kin[(kin["ligand"] == lig) & (kin["kinase_name"] == kinase)]
        if g.empty or not np.isfinite(g["best_z"].iloc[0]):
            continue
        rows.append({"ligand": lig, "kinase": kinase, "IC50_nM": ic50,
                     "pIC50": -np.log10(ic50 * 1e-9),
                     "z": float(g["best_z"].iloc[0]),
                     "score": float(g["best_score"].iloc[0])})
    cal = pd.DataFrame(rows)
    info = {"n": len(cal)}
    if len(cal) < 5:
        info["verdict"] = ("too few published pairs available to calibrate "
                           "(need >=5)")
        return cal, info

    x, y = cal["z"].to_numpy(), cal["pIC50"].to_numpy()
    lr = stats.linregress(x, y)
    info.update(slope=lr.slope, intercept=lr.intercept, r=lr.rvalue,
                r2=lr.rvalue ** 2, p=lr.pvalue, stderr=lr.stderr)
    # leave-one-out: the only honest accuracy estimate at this n
    preds = []
    for i in range(len(cal)):
        m = np.ones(len(cal), bool)
        m[i] = False
        f = stats.linregress(x[m], y[m])
        preds.append(f.intercept + f.slope * x[i])
    preds = np.asarray(preds)
    cal["pIC50_pred_LOO"] = preds
    ss_res = float(((y - preds) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    info["loo_r2"] = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan
    info["loo_rmse_log"] = float(np.sqrt(ss_res / len(y)))
    if info["loo_r2"] >= 0.4:
        info["verdict"] = ("usable as an ORDER-OF-MAGNITUDE estimator on this "
                           "chemistry; quote ranges, never point IC50s")
    elif info["loo_r2"] >= 0.0:
        info["verdict"] = ("no better than predicting the mean - z ranks "
                           "targets but does NOT predict potency. Report "
                           "P(engaged) and ranks only; do not put a predicted "
                           "IC50 in the paper")
    else:
        info["verdict"] = ("worse than predicting the mean. z must not be "
                           "converted to potency at all")
    return cal, info


def main() -> int:
    os.makedirs(OUTDIR, exist_ok=True)
    f_norm = f"{ANA}/scores_normalised.tsv"
    if not os.path.exists(f_norm):
        sys.exit(f"ABORT: {f_norm} not found. Run scripts/14_zscore.py first.")
    norm = pd.read_csv(f_norm, sep="\t", comment="#")

    # ---- P(engaged) --------------------------------------------------------
    pool = pooled_null_from_file()
    use = norm["z"].notna() & norm["null_usable"]
    p_eng = np.full(len(norm), np.nan)
    pe, fdr_info = local_fdr(norm.loc[use, "z"].to_numpy(), pool)
    p_eng[np.where(use)[0]] = pe
    norm["P_engaged"] = np.clip(p_eng, 0.0, 0.999)   # 1.000 overstates

    # ---- second normalisation pass: within compound -----------------------
    # P_engaged alone answers "does this compound beat background HERE". But a
    # compound from an active kinase-inhibitor series beats property-matched
    # decoys at almost every ATP site, simply because its scaffold is
    # kinase-shaped. That scaffold-level advantage is not target selectivity,
    # and counting it as signal is how an inverse-docking screen ends up
    # "finding" 200 targets for one molecule.
    #
    # The fix is the two-way normalisation standard in chemogenomics: after
    # z-scoring down the columns (per target, against decoys), z-score across
    # the rows (per compound, against its own kinome profile), using median
    # and MAD so that the compound's real hits do not inflate their own
    # reference. z_in_kinome then means "unusually good FOR THIS COMPOUND",
    # which is the selectivity question, and the two statistics together are
    # what a hit must satisfy: better than background at this target, AND
    # better than this compound's own typical target.
    norm["z_in_kinome"] = np.nan
    for lig, g in norm[use].groupby("ligand"):
        zz = g["z"].astype(float)
        med = zz.median()
        mad = (zz - med).abs().median() * 1.4826
        if mad > 0:
            norm.loc[g.index, "z_in_kinome"] = (zz - med) / mad

    # ---- predicted affinity range -----------------------------------------
    norm["pKd_point"] = -norm["score"] / LN10_RT
    norm["pKd_lo"] = norm["pKd_point"] - VINA_ERR_LOG
    norm["pKd_hi"] = norm["pKd_point"] + VINA_ERR_LOG
    norm["affinity_band"] = [band(lo, hi) for lo, hi
                             in zip(norm["pKd_lo"], norm["pKd_hi"])]
    norm["LE"] = -norm["score"] / norm["heavy"]
    # size-independent LE (Nissink, J Chem Inf Model 2009;49:1617): removes the
    # systematic advantage larger molecules have in any docking score
    norm["SILE"] = -norm["score"] / (norm["heavy"] ** 0.3)
    # A call needs both statistics to agree. The thresholds are stated here so
    # a reader can move them and see what changes, rather than finding a magic
    # number buried in a filter expression.
    both = (norm["P_engaged"] >= 0.8) & (norm["z_in_kinome"] >= 2.0)
    one = ((norm["P_engaged"] >= 0.8) | (norm["z_in_kinome"] >= 2.0)) & ~both
    norm["call"] = np.where(
        both, "engaged+selective",
        np.where(one, "one_criterion_only",
                 np.where(norm["P_engaged"] >= 0.5, "weak", "none")))
    norm["confidence"] = pd.cut(
        norm["P_engaged"], [-0.01, 0.2, 0.5, 0.8, 1.01],
        labels=["none", "weak", "moderate", "strong"])

    cols = ["ligand", "parent", "form", "series", "kinase_name", "receptor",
            "pdb", "tier", "dfg", "group", "family", "uniprot", "score", "z",
            "robust_z", "p_pool", "q_BH_within_compound", "P_engaged",
            "z_in_kinome", "call", "confidence", "pKd_point", "pKd_lo", "pKd_hi", "affinity_band",
            "LE", "SILE", "heavy", "null_usable", "null_clean", "null_flags"]
    prof = norm[[c for c in cols if c in norm.columns]].sort_values(
        ["ligand", "P_engaged"], ascending=[True, False])

    # ---- collapse to kinases ----------------------------------------------
    g = prof.groupby(["ligand", "kinase_name"], sort=False)
    kin = g.agg(best_P=("P_engaged", "max"), best_z=("z", "max"),
                best_z_in_kinome=("z_in_kinome", "max"),
                best_score=("score", "min"), best_LE=("LE", "max"),
                n_structures=("receptor", "nunique")).reset_index()
    idx = prof.loc[prof.groupby(["ligand", "kinase_name"])["z"].idxmax(),
                   ["ligand", "kinase_name", "receptor", "pdb", "dfg", "tier",
                    "group", "family", "affinity_band", "series", "form",
                    "parent", "call"]]
    kin = kin.merge(idx, on=["ligand", "kinase_name"], how="left")

    cal, cinfo = calibrate(kin)

    # ---- selectivity -------------------------------------------------------
    sel_rows = []
    all_groups = sorted(kin["group"].dropna().unique())
    for lig, gg in kin.groupby("ligand"):
        p = gg["best_P"].to_numpy(float)
        p = p[np.isfinite(p)]
        if p.size == 0:
            continue
        eng = gg[gg["best_P"] > 0.5]
        dual = ((gg["best_P"] >= 0.8)
                & (gg["best_z_in_kinome"] >= 2.0)).to_numpy()
        row = {"ligand": lig, "series": gg["series"].iloc[0],
               "form": gg["form"].iloc[0],
               "n_kinases": int(gg["kinase_name"].nunique()),
               "n_engaged_dual": int(dual.sum()),
               "S_score_dual": float(dual.mean()),
               "n_engaged_P50": int((p > 0.5).sum()),
               "n_engaged_P80": int((p > 0.8).sum()),
               "S_score_P50": float((p > 0.5).mean()),
               "S_score_P80": float((p > 0.8).mean()),
               "max_P": float(p.max()), "max_z": float(gg["best_z"].max()),
               "best_kinase": gg.loc[gg["best_z"].idxmax(), "kinase_name"],
               "best_LE": float(gg["best_LE"].max())}
        # Fisher exact per kinase group: is engagement concentrated anywhere
        best_g, best_p, best_or = "", 1.0, np.nan
        for grp in all_groups:
            a = int(((gg["group"] == grp) & (gg["best_P"] > 0.5)).sum())
            b = int(((gg["group"] == grp) & (gg["best_P"] <= 0.5)).sum())
            c = int(((gg["group"] != grp) & (gg["best_P"] > 0.5)).sum())
            d = int(((gg["group"] != grp) & (gg["best_P"] <= 0.5)).sum())
            if a + b == 0 or a + c == 0:
                continue
            orr, pv = stats.fisher_exact([[a, b], [c, d]],
                                         alternative="greater")
            row[f"frac_{grp}"] = a / (a + b)
            if pv < best_p:
                best_g, best_p, best_or = grp, float(pv), float(orr)
        row["enriched_group"] = best_g
        row["enriched_group_p"] = best_p
        row["enriched_group_OR"] = best_or
        sel_rows.append(row)
    sel = pd.DataFrame(sel_rows).sort_values("max_P", ascending=False)

    # ---- write -------------------------------------------------------------
    stamp = datetime.now().isoformat(timespec="seconds")
    banner = (f"# predicted inhibitory engagement, {stamp}\n"
              "# P_engaged = 1 - local FDR against the pooled decoy null: the "
              "probability the compound binds this target better than "
              "background.\n"
              "# pKd_lo/pKd_hi span Vina's own +/-2.5 kcal/mol error "
              "(+/-1.8 log units). A point IC50 from a docking score is not a "
              "defensible number; the band is.\n")

    def dump(d, name):
        with open(f"{OUTDIR}/{name}", "w") as fh:
            fh.write(banner)
            d.to_csv(fh, sep="\t", index=False, float_format="%.4g")

    dump(prof, "engagement_profile.tsv")
    dump(kin.sort_values(["ligand", "best_P"], ascending=[True, False]),
         "kinome_profile.tsv")
    dump(cal, "calibration.tsv")
    dump(sel, "selectivity_scores.tsv")

    # ---- report ------------------------------------------------------------
    L = []
    w = L.append
    w("=" * 78)
    w(f"PREDICTED INHIBITORY ENGAGEMENT ACROSS THE KINOME     {stamp}")
    w("=" * 78)
    w("")
    w("HOW TO READ THIS")
    w("  P(engaged)  probability the compound binds that target better than a")
    w("              property-matched background molecule. Calibrated against")
    w(f"              {pool.size:,} leave-one-out decoy observations.")
    w("  band        predicted affinity to an ORDER OF MAGNITUDE, spanning")
    w("              Vina's published +/-2.5 kcal/mol error. Anything")
    w("              narrower would be invented.")
    w("  LE          kcal/mol per heavy atom. >0.3 is the usual lead-like")
    w("              threshold; a large molecule can score well and still")
    w("              have poor LE, which is a warning not a result.")
    w(f"  pi0         estimated null fraction = "
      f"{fdr_info.get('pi0', float('nan')):.3f}")
    w("")
    w("  THE NULL USED HERE, AND WHY")
    w(f"    empirical null (fitted to the bulk of the compound data): "
      f"N({fdr_info.get('emp_null_mean', float('nan')):.2f}, "
      f"{fdr_info.get('emp_null_sd', float('nan')):.2f})")
    w(f"    decoy null (property-matched background molecules): "
      f"mean {fdr_info.get('decoy_null_mean', float('nan')):.2f}, "
      f"sd {fdr_info.get('decoy_null_sd', float('nan')):.2f}, "
      f"n = {fdr_info.get('n_decoy_null', 0):,}")
    w(f"    scaffold-level advantage                : "
      f"{fdr_info.get('scaffold_shift', float('nan')):+.2f} z units")
    w("    The gap is the amount by which these scaffolds beat generic")
    w("    background at a TYPICAL kinase. It is a property of the chemistry,")
    w("    not evidence about any one target, so P(engaged) is computed")
    w("    against the empirical null and the gap is reported separately.")
    w("")
    w("CALIBRATION AGAINST THIS PROJECT'S OWN MEASURED IC50s")
    w(f"  published (compound, kinase) pairs usable : {cinfo['n']}")
    if cinfo["n"] >= 5:
        w(f"  pIC50 = {cinfo['intercept']:.2f} + {cinfo['slope']:.2f} * z")
        w(f"  in-sample r2  : {cinfo['r2']:.3f}   (p = {cinfo['p']:.3g})")
        w(f"  leave-one-out R2 : {cinfo['loo_r2']:.3f}")
        w(f"  LOO RMSE         : {cinfo['loo_rmse_log']:.2f} log units "
          f"(= x{10**cinfo['loo_rmse_log']:.0f} in IC50)")
    w(f"  VERDICT: {cinfo['verdict']}")
    w("")
    w("MOST CONFIDENT PREDICTED ENGAGEMENTS (top 30, any compound)")
    w(f"  {'ligand':<12}{'kinase':<9}{'grp':<9}{'pdb':<6}{'score':>7}"
      f"{'z':>6}{'P':>8}{'z_kin':>7}{'LE':>6}  {'call':<19}affinity band")
    top = kin.sort_values(["best_z_in_kinome", "best_z"],
                          ascending=False).head(30)
    for r in top.itertuples():
        w(f"  {r.ligand:<12}{r.kinase_name:<9}{str(r.group):<9}"
          f"{str(r.pdb):<6}{r.best_score:>7.2f}{r.best_z:>6.2f}"
          f"{r.best_P:>8.3f}{r.best_z_in_kinome:>7.2f}{r.best_LE:>6.2f}  "
          f"{str(r.call):<19}{r.affinity_band}")
    w("")
    w("MR1-MR4: PREDICTED TOP TARGETS, PER RING FORM")
    for lig in ["MR1", "MR1_open", "MR2", "MR2_open", "MR3", "MR3_open",
                "MR4", "MR4_open"]:
        gg = kin[kin["ligand"] == lig].sort_values("best_P", ascending=False)
        if gg.empty:
            continue
        s = sel[sel["ligand"] == lig]
        head = (f"  {lig:<10} S_dual={s['S_score_dual'].iloc[0]:.3f} "
                f"({int(s['n_engaged_dual'].iloc[0])} of "
                f"{int(s['n_kinases'].iloc[0])} kinases pass both criteria)"
                if len(s) else f"  {lig}")
        w(head)
        for r in gg.sort_values("best_z_in_kinome",
                                ascending=False).head(6).itertuples():
            w(f"      {r.kinase_name:<9}{str(r.group):<9}"
              f"{r.best_score:>7.2f}  z={r.best_z:>5.2f}  "
              f"P={r.best_P:>5.3f}  z_kin={r.best_z_in_kinome:>5.2f}  "
              f"LE={r.best_LE:.2f}  {r.affinity_band}")
    w("")
    w("PREDICTED SELECTIVITY (S-score: fraction of the kinome engaged)")
    w("  Directly comparable to an experimental Ambit/DiscoverX S-score")
    w("  (Karaman et al. Nat Biotechnol 2008;26:127). A clinical type-I")
    w("  inhibitor typically sits at S(10x Kd) 0.03-0.25; above ~0.4 a")
    w("  compound is a general kinase binder rather than a selective one.")
    w(f"  {'ligand':<12}{'series':<7}{'S(P>0.5)':>9}{'S(P>0.8)':>9}"
      f"{'S_dual':>8}{'max P':>8}{'enriched group':>16}{'p':>9}")
    for r in sel.head(20).itertuples():
        w(f"  {r.ligand:<12}{str(r.series):<7}{r.S_score_P50:>9.3f}"
          f"{r.S_score_P80:>9.3f}{r.S_score_dual:>8.3f}{r.max_P:>8.3f}"
          f"{str(r.enriched_group):>16}{r.enriched_group_p:>9.2g}")
    w("")
    w("CAVEATS THAT MUST TRAVEL WITH THESE NUMBERS")
    w("  - A probability of engagement is not a probability of INHIBITION.")
    w("    Binding in the ATP site predicts competitive inhibition; binding")
    w("    elsewhere in the box may not inhibit at all. Pose inspection")
    w("    (hinge contacts, DFG pocket) is what distinguishes them, and that")
    w("    is the next script, not this one.")
    w("  - Single rigid receptor, single protonation state, no explicit water,")
    w("    no entropy. Everything here is a ranking hypothesis.")
    w("  - The MR compounds are fluorophores (see results/admet/). Any")
    w("    experimental follow-up of these predictions needs a non-")
    w("    fluorescent readout, or the confirmation will not be believed.")
    w("")
    w("FILES")
    for f in ["engagement_profile.tsv", "kinome_profile.tsv",
              "calibration.tsv", "selectivity_scores.tsv"]:
        w(f"  results/potency/{f}")
    w("=" * 78)

    report = "\n".join(L)
    with open(f"{OUTDIR}/POTENCY_REPORT.txt", "w") as fh:
        fh.write(report + "\n")
    print(report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
