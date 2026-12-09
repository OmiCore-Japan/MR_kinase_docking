#!/usr/bin/env python3
"""Per-target normalisation of the kinome screen, and the statistics that
decide what counts as a hit.

Why this step exists
--------------------
A raw Vina score cannot be compared between two different proteins. A large,
greasy ATP site scores almost any drug-sized molecule near -10; a small, polar
one rarely gets past -7. Ranking 293 kinases by raw score therefore ranks
pockets by size, not compounds by affinity, and that single mistake is the most
common reason an inverse-docking paper is rejected.

Each receptor in this screen was also docked against the same 64 property-
matched background decoys, which gives every receptor its own empirical score
distribution. A compound is then scored as a deviation from that receptor's own
null:

    z      = (mu_decoy - score) / sd_decoy          positive = better than null
    rz     = (median_decoy - score) / (1.4826 * MAD)   outlier-resistant
    p_emp  = (1 + #decoys at least as good) / (n + 1) one-sided, no normality
             assumption; floor 1/65 = 0.0154 at n = 64

so "hit" means *better than a typical molecule of the same size and greasiness
at this specific target* - a claim that survives review.

Sign convention: Vina scores are negative and more negative is better. Every
z, rz and delta in the output is flipped so that LARGER IS BETTER, with 0 =
indistinguishable from the background. This is stated in the header of every
output file so no downstream reader has to guess.

Fail-loud design
----------------
- A receptor whose decoy null is too small (<--min-decoys) is excluded from
  hit calling and listed in the QC report, never silently z-scored on 3 decoys.
- err rows are counted and reported per receptor and per ligand; a receptor that
  failed everywhere is reported as FAILED, not as "scored badly".
- Missing (receptor, ligand) pairs are counted. Without --allow-partial the
  script refuses to run on an incomplete screen, so a half-finished run cannot
  be mistaken for a result.
- Duplicate pairs (possible after a resume) are de-duplicated with the better
  score kept, and the count is reported.

Outputs (results/analysis/)
---------------------------
  receptor_null_stats.tsv   the null distribution of every receptor + its QC
  scores_normalised.tsv     every compound x receptor, raw and normalised
  kinase_level.tsv          best structure per kinase x compound
  hits.tsv                  what passed the hit criteria, ranked
  controls_validation.tsv   published-IC50 positive controls, with ranks
  form_comparison.tsv       MR closed spirolactam vs open quinoid, paired
  selectivity.tsv           per-compound promiscuity and group preference
  QC_report.txt             everything above as prose, with the warnings

Usage
-----
  python scripts/14_zscore.py                      # finished screen
  python scripts/14_zscore.py --allow-partial      # mid-run preview
  python scripts/14_zscore.py --z-cut 2.5 --q-cut 0.01
"""
from __future__ import annotations

import argparse
import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
SHARDS = f"{ROOT}/results/shards"
OUTDIR = f"{ROOT}/results/analysis"

SHARD_COLS = ["receptor", "ligand", "cls", "score", "score2", "secs",
              "status", "msg"]

# ---------------------------------------------------------------------------
# Published activities used as positive controls.
#
# These are the screen's own falsification test: the TB and AA series were
# measured against a 7-kinase panel in the source papers, and all of those
# kinases are in the receptor set. If the screen does not rank them highly for
# those compounds, nothing it says about MR1-MR4 can be believed.
#
# confidence:
#   high   compound identity in our set is confirmed against the paper's
#          R-group table (see literature/FOUND.md)
#   med    the series and the kinase panel are confirmed, but the exact
#          compound tested maps ambiguously onto our IDs
# Sources: TB = Mirgany 2024 Pharmaceuticals 17:839 (10.3390/ph17070839);
#          AA = Alotaibi 2023 Pharmaceuticals 16:1324 (10.3390/ph16091324).
# ---------------------------------------------------------------------------
CONTROLS = [
    # TB7 = 6h (2-F) - the most completely profiled compound in either paper
    ("TB7", "EGFR",   73.2,  "high", "TB_Mirgany_2024 6h"),
    ("TB7", "ERBB2",  23.2,  "high", "TB_Mirgany_2024 6h (Her2)"),
    ("TB7", "CDK2",   284.0, "high", "TB_Mirgany_2024 6h"),
    ("TB7", "AURKC",  11.0,  "high", "TB_Mirgany_2024 6h"),
    # TB9 = 6i (3-F)
    ("TB9", "EGFR",   30.1,  "high", "TB_Mirgany_2024 6i"),
    ("TB9", "CDK2",   364.0, "high", "TB_Mirgany_2024 6i"),
    # AA series lead 5k: EGFR/Her2/VEGFR2/CDK2 all 40-204 nM. 5k is not
    # unambiguously one of our AA IDs, so these are attached to the two AA
    # compounds that ARE confirmed (5l = AA3, 5m = AA4) at med confidence:
    # the claim being tested is series-level, not compound-level.
    ("AA3", "EGFR",   204.0, "med",  "AA_Alotaibi_2023 5k (series-level)"),
    ("AA3", "ERBB2",  204.0, "med",  "AA_Alotaibi_2023 5k (series-level)"),
    ("AA3", "KDR",    204.0, "med",  "AA_Alotaibi_2023 5k (VEGFR2)"),
    ("AA3", "CDK2",   204.0, "med",  "AA_Alotaibi_2023 5k (series-level)"),
    ("AA4", "EGFR",   204.0, "med",  "AA_Alotaibi_2023 5k (series-level)"),
    ("AA4", "ERBB2",  204.0, "med",  "AA_Alotaibi_2023 5k (series-level)"),
    ("AA4", "KDR",    204.0, "med",  "AA_Alotaibi_2023 5k (VEGFR2)"),
    ("AA4", "CDK2",   204.0, "med",  "AA_Alotaibi_2023 5k (series-level)"),
]
# Kinases named in the panels, under the gene symbols KLIFS uses.
PANEL_KINASES = ["EGFR", "ERBB2", "KDR", "CDK2", "AURKC", "HDAC1", "MTOR"]


# ---------------------------------------------------------------------------
# loading
# ---------------------------------------------------------------------------
def load_shards() -> tuple[pd.DataFrame, dict]:
    """Read every shard, de-duplicate, split ok from err."""
    import glob
    files = sorted(glob.glob(f"{SHARDS}/part_*.tsv"))
    if not files:
        sys.exit(f"ABORT: no shards in {SHARDS}. Has the screen been run?")
    frames = []
    for f in files:
        try:
            frames.append(pd.read_csv(f, sep="\t", names=SHARD_COLS,
                                      dtype={"score": "str", "score2": "str"},
                                      na_filter=False))
        except pd.errors.EmptyDataError:
            continue
    df = pd.concat(frames, ignore_index=True)
    note = {"n_shards": len(files), "n_rows_raw": len(df)}

    # A row written while vina was mid-print would be short; pandas gives it
    # NaN in the later fields. Such a row is unusable, not a bad score.
    bad = df["status"].isin(["ok", "err"]) == False          # noqa: E712
    note["n_malformed"] = int(bad.sum())
    df = df[~bad].copy()

    df["score"] = pd.to_numeric(df["score"], errors="coerce")
    df["score2"] = pd.to_numeric(df["score2"], errors="coerce")
    df["secs"] = pd.to_numeric(df["secs"], errors="coerce")

    err = df[df["status"] == "err"].copy()
    ok = df[(df["status"] == "ok") & df["score"].notna()].copy()
    note["n_err"] = len(err)

    dup = ok.duplicated(subset=["receptor", "ligand"], keep=False)
    note["n_duplicate_pairs"] = int(
        ok[dup].groupby(["receptor", "ligand"]).ngroups) if dup.any() else 0
    # keep the better (more negative) score of a repeated pair
    ok = (ok.sort_values("score")
            .drop_duplicates(subset=["receptor", "ligand"], keep="first")
            .reset_index(drop=True))
    note["n_pairs"] = len(ok)
    return ok, err, note


def load_metadata() -> dict:
    sel = pd.read_csv(f"{ROOT}/receptors/receptor_selection.tsv", sep="\t")
    sel["alt"] = sel["alt"].fillna("").astype(str).str.strip()
    # The tag is built from `role` (DFG-in / DFG-out / DFG-na), which is what
    # script 02 assigned and what the PDBQT filenames carry. It is NOT the raw
    # `DFG` column: KLIFS writes "out-like" there for the 10 structures that
    # script 02 took as DFG-na, and keying on that column silently loses them.
    sel["dfg"] = sel["role"].str.replace("DFG-", "", regex=False)
    sel["dfg_klifs"] = sel["DFG"].fillna("na").replace({"": "na"})
    sel["tag"] = (sel["kinase_name"] + "_" + sel["pdb"] + "_alt"
                  + sel["alt"].where(sel["alt"] != "", "X") + "_ch"
                  + sel["chain"] + "_" + sel["role"])

    boxes = pd.read_csv(f"{ROOT}/receptors/boxes/boxes.tsv", sep="\t")
    missing = set(boxes["tag"]) - set(sel["tag"])
    if missing:
        sys.exit("ABORT: receptor tags in boxes.tsv do not map onto "
                 f"receptor_selection.tsv ({len(missing)}), e.g. "
                 f"{sorted(missing)[:3]}. The tag convention changed; fix the "
                 "mapping rather than dropping receptors.")
    if sel["tag"].duplicated().any():
        dups = sel.loc[sel["tag"].duplicated(), "tag"].tolist()[:3]
        sys.exit(f"ABORT: duplicate receptor tags {dups}; a docking result "
                 "could not be attributed to one structure.")

    ann = pd.read_csv(f"{ROOT}/receptors/kinase_annotations.tsv", sep="\t")
    rec = (sel[["tag", "kinase_name", "kinase_full", "pdb", "alt", "chain",
                "tier", "dfg", "dfg_klifs", "aC_helix", "resolution",
                "quality_score", "ligand"]]
           .merge(ann[["kinase_name", "group", "family", "uniprot"]],
                  on="kinase_name", how="left"))
    rec["group"] = rec["group"].fillna("unknown")
    rec = rec.rename(columns={"tag": "receptor", "ligand": "cocrystal_ligand"})

    states = pd.read_csv(f"{ROOT}/ligands/ligand_states.tsv", sep="\t")
    props = pd.read_csv(f"{ROOT}/../molecules/properties.tsv", sep="\t")
    states = states.merge(props[["ID", "Series"]], left_on="parent",
                          right_on="ID", how="left").drop(columns=["ID"])
    states["Series"] = states["Series"].fillna("?")
    states = states.rename(columns={"state_id": "ligand", "Series": "series"})
    return {"rec": rec, "states": states}


# ---------------------------------------------------------------------------
# normalisation
# ---------------------------------------------------------------------------
def null_stats(decoys: pd.DataFrame, min_decoys: int) -> pd.DataFrame:
    """One row per receptor describing its background score distribution."""
    rows = []
    for rcp, grp in decoys.groupby("receptor", sort=True):
        s = grp["score"].to_numpy(float)
        n = s.size
        med = float(np.median(s))
        mad = float(np.median(np.abs(s - med)))
        sd = float(s.std(ddof=1)) if n > 1 else np.nan
        n_pos = int((s > 0).sum())
        row = {
            "receptor": rcp, "n_decoy": n,
            "decoy_mean": float(s.mean()), "decoy_sd": sd,
            "decoy_median": med, "decoy_mad_sigma": 1.4826 * mad,
            "decoy_min": float(s.min()), "decoy_max": float(s.max()),
            "decoy_q05": float(np.percentile(s, 5)),
            "decoy_q25": float(np.percentile(s, 25)),
            "decoy_iqr": float(np.percentile(s, 75) - np.percentile(s, 25)),
            # 20% trimmed, as a sensitivity check on the classical z: a null
            # with a clash tail has an inflated sd, which shrinks z and HIDES
            # hits rather than inventing them. Reporting both shows by how much.
            "decoy_mean_trim20": float(stats.trim_mean(s, 0.2)),
            "decoy_sd_trim20": float(
                stats.mstats.trimmed_std(s, limits=(0.2, 0.2))),
            "n_decoy_positive": n_pos,
            "frac_decoy_positive": n_pos / n if n else np.nan,
            "skew": float(stats.skew(s)) if n > 7 else np.nan,
            "kurtosis": float(stats.kurtosis(s)) if n > 7 else np.nan,
        }
        # Normality is not required (p_emp is the primary statistic) but a
        # badly non-normal null is worth flagging, because z then overstates.
        row["shapiro_p"] = (float(stats.shapiro(s).pvalue)
                            if 3 <= n <= 5000 else np.nan)
        row["sem"] = sd / np.sqrt(n) if n > 1 else np.nan
        flags = []
        if n < min_decoys:
            flags.append(f"n_decoy<{min_decoys}")
        if not np.isfinite(sd) or sd < 0.2:
            flags.append("sd_degenerate")
        if row["decoy_mad_sigma"] < 1e-6:
            flags.append("mad_zero")
        if np.isfinite(row["shapiro_p"]) and row["shapiro_p"] < 1e-3:
            flags.append("non_normal_null")
        # A positive Vina score means the ligand never found a pose without a
        # hard clash: the box encloses no usable cavity for a molecule that
        # size. A few such decoys mean a tight or partly occluded site; many
        # mean the box is wrong. Either way the classical z there is inflated
        # in sd and must not be read as if it came from a clean null. Found
        # live in this screen at DCLK1_6kyq (10/64 decoys scored up to +29).
        if n_pos >= max(2, 0.05 * n):
            flags.append(f"clash_null({n_pos}/{n}_positive)")
        if np.isfinite(sd) and (row["decoy_max"] - med) > 5:
            flags.append("heavy_tail")
        row["null_flags"] = ";".join(flags)
        row["usable"] = not any(f.startswith("n_decoy") or
                                f in ("sd_degenerate", "mad_zero")
                                for f in flags)
        # usable but not clean: hits are still callable, with a caveat column
        row["null_clean"] = row["usable"] and not any(
            f.startswith("clash_null") or f == "heavy_tail" for f in flags)
        rows.append(row)
    return pd.DataFrame(rows)


def normalise(compounds: pd.DataFrame, decoys: pd.DataFrame,
              nulls: pd.DataFrame) -> pd.DataFrame:
    """Attach z, robust z, empirical p and percentile to every compound row."""
    dec_by_rec = {r: g["score"].to_numpy(float)
                  for r, g in decoys.groupby("receptor", sort=False)}
    nul = nulls.set_index("receptor")
    out = []
    for row in compounds.itertuples(index=False):
        rcp = row.receptor
        if rcp not in nul.index:
            continue
        st = nul.loc[rcp]
        d = dec_by_rec.get(rcp, np.array([]))
        n = d.size
        sc = float(row.score)
        # flipped so that larger = better than background
        z = ((st.decoy_mean - sc) / st.decoy_sd
             if np.isfinite(st.decoy_sd) and st.decoy_sd > 0 else np.nan)
        rz = ((st.decoy_median - sc) / st.decoy_mad_sigma
              if st.decoy_mad_sigma > 0 else np.nan)
        n_better = int((d <= sc).sum())
        p_emp = (1.0 + n_better) / (n + 1.0) if n else np.nan
        z_trim = ((st.decoy_mean_trim20 - sc) / st.decoy_sd_trim20
                  if np.isfinite(st.decoy_sd_trim20)
                  and st.decoy_sd_trim20 > 0 else np.nan)
        out.append({
            "receptor": rcp, "ligand": row.ligand, "score": sc,
            "score2": row.score2, "mode_gap": (row.score2 - sc
                                               if pd.notna(row.score2)
                                               else np.nan),
            "z": z, "robust_z": rz, "z_trim20": z_trim, "p_emp": p_emp,
            "pct_of_decoys_beaten": 100.0 * (n - n_better) / n if n else np.nan,
            "delta_vs_decoy_mean": sc - st.decoy_mean,
            "n_decoy": n, "null_usable": bool(st.usable),
            "null_clean": bool(st.null_clean), "null_flags": st.null_flags,
        })
    df = pd.DataFrame(out)
    if df.empty:
        sys.exit("ABORT: no compound rows could be normalised.")

    # p against the pooled leave-one-out background-z distribution. This, not
    # the per-receptor p_emp, is the statistic FDR is applied to: see
    # pooled_null_z() for why the per-receptor one cannot work here.
    pool = pooled_null_z(decoys, nulls)
    df["p_pool"] = np.nan
    ok = df["null_usable"] & df["z"].notna()
    df.loc[ok, "p_pool"] = p_from_pooled(df.loc[ok, "z"].to_numpy(), pool)

    # Benjamini-Hochberg over the usable pairs only, so unusable nulls neither
    # gain nor dilute significance.
    m = ok & df["p_pool"].notna()
    df["q_BH"] = np.nan
    df.loc[m, "q_BH"] = bh_fdr(df.loc[m, "p_pool"].to_numpy())
    # and within each compound, which is the question actually being asked
    # ("where in the kinome does THIS compound bind")
    df["q_BH_within_compound"] = np.nan
    for _lig, g in df[m].groupby("ligand"):
        df.loc[g.index, "q_BH_within_compound"] = bh_fdr(
            g["p_pool"].to_numpy())
    df.attrs["pooled_null_n"] = int(pool.size)
    df.attrs["pooled_null_q"] = {
        f"p{p}": float(np.percentile(pool, p)) for p in (50, 95, 99, 99.9)}
    return df


def pooled_null_z(decoys: pd.DataFrame, nulls: pd.DataFrame) -> np.ndarray:
    """The distribution of z that a *background* molecule attains, pooled over
    every usable receptor, computed leave-one-out.

    Why this is needed: a per-receptor empirical p-value from 64 decoys cannot
    go below 1/65 = 0.0154. Across 37 compounds x 332 receptors that floor
    makes Benjamini-Hochberg structurally incapable of ever declaring anything
    significant - every top hit ties at the floor and q comes back above 1.
    The floor is a property of the decoy count, not of the data.

    Per-target z-scoring already removes the receptor effect, which is what
    makes the z values comparable across receptors and lets their nulls be
    pooled: ~64 x 330 = 21,000 draws, so a floor of 1/21,000 = 4.6e-5 instead.

    Leave-one-out matters: scoring decoy i against a mean and sd that include
    decoy i shrinks its own z toward zero, which would make the pooled null
    too narrow and every compound look more significant than it is. Each decoy
    is therefore standardised against the other 63.
    """
    usable = set(nulls.loc[nulls["usable"], "receptor"])
    zs = []
    for rcp, grp in decoys.groupby("receptor", sort=False):
        if rcp not in usable:
            continue
        s = grp["score"].to_numpy(float)
        n = s.size
        if n < 4:
            continue
        tot = s.sum()
        for i in range(n):
            rest = np.delete(s, i)
            mu = (tot - s[i]) / (n - 1)
            sd = rest.std(ddof=1)
            if sd > 0:
                zs.append((mu - s[i]) / sd)
    return np.sort(np.asarray(zs, float))[::-1]      # descending: best first


def p_from_pooled(z: np.ndarray, pool_desc: np.ndarray) -> np.ndarray:
    """One-sided p against the pooled null, Laplace-corrected."""
    n = pool_desc.size
    if n == 0:
        return np.full(z.shape, np.nan)
    asc = pool_desc[::-1]
    # count of pooled null z >= each query z
    ge = n - np.searchsorted(asc, z, side="left")
    return (1.0 + ge) / (n + 1.0)


def bh_fdr(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        k = n - rank
        prev = min(prev, p[idx] * n / k)
        q[idx] = prev
    return np.clip(q, 0, 1)


# ---------------------------------------------------------------------------
# downstream tables
# ---------------------------------------------------------------------------
def kinase_level(norm: pd.DataFrame) -> pd.DataFrame:
    """Collapse structures to kinases: a kinase counts as engaged on its best
    structure, but the spread across structures is reported next to it so a hit
    resting on one conformer of five cannot hide.

    `norm` must already carry the receptor annotation columns; it is not
    re-merged here, because merging twice renames kinase_name to kinase_name_x
    and every lookup below then fails in a way that is tedious to trace.
    """
    j = norm
    g = j.groupby(["kinase_name", "ligand"], sort=False)
    out = g.agg(
        best_z=("z", "max"), mean_z=("z", "mean"), min_z=("z", "min"),
        best_robust_z=("robust_z", "max"),
        best_score=("score", "min"),
        best_p_emp=("p_emp", "min"), best_p_pool=("p_pool", "min"),
        best_q=("q_BH_within_compound", "min"),
        n_structures=("receptor", "nunique"),
    ).reset_index()
    idx = j.loc[j.groupby(["kinase_name", "ligand"])["z"].idxmax(),
                ["kinase_name", "ligand", "receptor", "pdb", "tier", "dfg",
                 "resolution", "group", "family", "uniprot", "kinase_full"]]
    out = out.merge(idx, on=["kinase_name", "ligand"], how="left")
    out["n_struct_z_ge_2"] = (j[j["z"] >= 2]
                              .groupby(["kinase_name", "ligand"])["receptor"]
                              .nunique()
                              .reindex(pd.MultiIndex.from_frame(
                                  out[["kinase_name", "ligand"]]))
                              .fillna(0).astype(int).to_numpy())
    return out.rename(columns={"receptor": "best_receptor",
                              "pdb": "best_pdb", "tier": "best_tier",
                              "dfg": "best_dfg"})


def selectivity(kin: pd.DataFrame, states: pd.DataFrame,
                z_cut: float) -> pd.DataFrame:
    """Per-compound promiscuity. A compound that 'hits' 200 kinases has not
    found 200 targets; it has found a scoring-function artefact."""
    rows = []
    for lig, g in kin.groupby("ligand"):
        z = g["best_z"].to_numpy(float)
        z = z[np.isfinite(z)]
        if z.size == 0:
            continue
        top = g.nlargest(5, "best_z")
        # Gini over positive z only: how concentrated the engagement is
        pos = np.sort(np.clip(z, 0, None))
        gini = (np.nan if pos.sum() <= 0 else
                float((2 * np.arange(1, pos.size + 1) - pos.size - 1).dot(pos)
                      / (pos.size * pos.sum())))
        grp = (g[g["best_z"] >= z_cut]["group"].value_counts(normalize=True)
               if (g["best_z"] >= z_cut).any() else pd.Series(dtype=float))
        rows.append({
            "ligand": lig,
            "n_kinases": int(g["kinase_name"].nunique()),
            "n_z_ge_cut": int((z >= z_cut).sum()),
            "frac_z_ge_cut": float((z >= z_cut).mean()),
            "max_z": float(z.max()), "median_z": float(np.median(z)),
            "gini_z": gini,
            "best_kinase": top.iloc[0]["kinase_name"],
            "top5_kinases": ",".join(top["kinase_name"]),
            "top5_z": ",".join(f"{v:.2f}" for v in top["best_z"]),
            "dominant_group": (grp.index[0] if len(grp) else ""),
            "dominant_group_frac": (float(grp.iloc[0]) if len(grp) else np.nan),
        })
    sel = pd.DataFrame(rows)
    return sel.merge(states[["ligand", "parent", "form", "series", "mw",
                             "heavy"]], on="ligand", how="left")


def controls_validation(kin: pd.DataFrame,
                        all_kinases: set[str]) -> tuple[pd.DataFrame, dict]:
    """Does the screen recover the kinases these compounds are known to hit?

    Two readouts, because a single rank proves nothing:
      - the rank of each measured target within that compound's own kinome
        ranking (the number a reader will look for)
      - a pooled ROC AUC and Mann-Whitney p over all measured pairs, which is
        the actual statistical test of whether the screen has signal.
    """
    rows = []
    pooled_actives, pooled_background = [], []
    for lig, kinase, ic50, conf, src in CONTROLS:
        g = kin[kin["ligand"] == lig]
        if g.empty:
            rows.append({"ligand": lig, "kinase": kinase, "IC50_nM": ic50,
                         "confidence": conf, "source": src,
                         "status": "compound not in screen"})
            continue
        g = g.sort_values("best_z", ascending=False).reset_index(drop=True)
        hit = g.index[g["kinase_name"] == kinase]
        if len(hit) == 0:
            # Distinguish "this kinase has no structure in the screen" - a
            # permanent gap the paper must declare - from "the screen has not
            # reached it yet", which only looks like a gap mid-run.
            why = ("not screened yet (structure exists in the receptor set)"
                   if kinase in all_kinases else
                   "kinase has no structure in the receptor set")
            rows.append({"ligand": lig, "kinase": kinase, "IC50_nM": ic50,
                         "confidence": conf, "source": src, "status": why})
            continue
        i = int(hit[0])
        r = g.loc[i]
        rows.append({
            "ligand": lig, "kinase": kinase, "IC50_nM": ic50,
            "pIC50": -np.log10(ic50 * 1e-9),
            "confidence": conf, "source": src, "status": "ranked",
            "rank": i + 1, "n_kinases": len(g),
            "percentile": 100.0 * (1 - i / len(g)),
            "best_z": float(r["best_z"]), "best_score": float(r["best_score"]),
            "best_q": float(r["best_q"]) if pd.notna(r["best_q"]) else np.nan,
            "best_pdb": r["best_pdb"], "best_dfg": r["best_dfg"],
        })
        if np.isfinite(r["best_z"]):
            pooled_actives.append(float(r["best_z"]))
            pooled_background.extend(
                g.loc[g["kinase_name"] != kinase, "best_z"]
                 .dropna().astype(float).tolist())
    cv = pd.DataFrame(rows)

    summary = {}
    a, b = np.array(pooled_actives), np.array(pooled_background)
    if a.size >= 3 and b.size >= 10:
        u = stats.mannwhitneyu(a, b, alternative="greater")
        summary["n_control_pairs"] = int(a.size)
        summary["auc"] = float(u.statistic / (a.size * b.size))
        summary["mannwhitney_p"] = float(u.pvalue)
        summary["median_control_z"] = float(np.median(a))
        summary["median_background_z"] = float(np.median(b))
        ranked = cv[cv["status"] == "ranked"]
        summary["median_rank"] = float(ranked["rank"].median())
        summary["median_percentile"] = float(ranked["percentile"].median())
        summary["n_in_top_10pct"] = int((ranked["percentile"] >= 90).sum())
        summary["n_in_top_25pct"] = int((ranked["percentile"] >= 75).sum())
        # does the ordering of measured potencies track z at all?
        hi = ranked[(ranked["confidence"] == "high")
                    & ranked["pIC50"].notna()]
        if hi["IC50_nM"].nunique() >= 4:
            sp = stats.spearmanr(hi["pIC50"], hi["best_z"])
            summary["spearman_pIC50_vs_z"] = float(sp.statistic)
            summary["spearman_p"] = float(sp.pvalue)
            summary["spearman_n"] = int(len(hi))
    return cv, summary


def form_comparison(norm: pd.DataFrame, states: pd.DataFrame) -> pd.DataFrame:
    """MR closed spirolactam vs open quinoid, paired by receptor.

    molecules/README.md flags the open form as possibly the species that binds.
    Pairing on the receptor removes the pocket effect entirely, so the Wilcoxon
    here is a clean test of which form docks better - a result, not a guess.
    """
    rows = []
    for parent in ["MR1", "MR2", "MR3", "MR4"]:
        closed = norm[norm["ligand"] == parent].set_index("receptor")
        openf = norm[norm["ligand"] == f"{parent}_open"].set_index("receptor")
        both = closed.index.intersection(openf.index)
        if len(both) < 10:
            continue
        zc = closed.loc[both, "z"].astype(float)
        zo = openf.loc[both, "z"].astype(float)
        d = (zo - zc).dropna()
        w = stats.wilcoxon(zo.loc[d.index], zc.loc[d.index]) if len(d) > 5 \
            else None
        rows.append({
            "parent": parent, "n_receptors": len(d),
            "median_z_closed": float(zc.median()),
            "median_z_open": float(zo.median()),
            "median_delta_z_open_minus_closed": float(d.median()),
            "frac_receptors_open_better": float((d > 0).mean()),
            "wilcoxon_p": float(w.pvalue) if w is not None else np.nan,
            "max_z_closed": float(zc.max()), "max_z_open": float(zo.max()),
            "best_receptor_closed": zc.idxmax(),
            "best_receptor_open": zo.idxmax(),
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--z-cut", type=float, default=2.5,
                    help="z threshold for a hit (default 2.5)")
    ap.add_argument("--rz-cut", type=float, default=2.0,
                    help="robust-z threshold for a hit (default 2.0)")
    ap.add_argument("--q-cut", type=float, default=0.05,
                    help="BH q threshold within compound (default 0.05)")
    ap.add_argument("--raw-cut", type=float, default=-8.0,
                    help="raw Vina score a hit must also reach (default -8)")
    ap.add_argument("--min-decoys", type=int, default=40,
                    help="receptors with fewer usable decoys are excluded")
    ap.add_argument("--allow-partial", action="store_true",
                    help="analyse an unfinished screen (marks output PARTIAL)")
    args = ap.parse_args()

    os.makedirs(OUTDIR, exist_ok=True)
    ok, err, note = load_shards()
    meta = load_metadata()
    rec, states = meta["rec"], meta["states"]

    n_expected = len(rec) * len(states) + len(rec) * 64
    partial = note["n_pairs"] + note["n_err"] < n_expected
    frac = (note["n_pairs"] + note["n_err"]) / n_expected
    if partial and not args.allow_partial:
        sys.exit(f"ABORT: screen is {100*frac:.1f}% complete "
                 f"({note['n_pairs']:,} of ~{n_expected:,} pairs). "
                 "Re-run with --allow-partial for a preview, or wait for the "
                 "screen to finish. Refusing to publish numbers from a "
                 "partial screen by default.")

    compounds = ok[ok["cls"] == "compound"]
    decoys = ok[ok["cls"] == "decoy"]
    nulls = null_stats(decoys, args.min_decoys).merge(rec, on="receptor",
                                                      how="left")
    norm = normalise(compounds, decoys, nulls)
    # pandas drops .attrs through merge, so keep the pooled-null description
    # before the joins below rather than reading it back off `norm` later.
    pool_info = dict(norm.attrs)
    norm = (norm.merge(rec, on="receptor", how="left")
                .merge(states[["ligand", "parent", "form", "series", "mw",
                               "heavy"]], on="ligand", how="left"))
    norm["ligand_efficiency"] = -norm["score"] / norm["heavy"]
    norm = norm.sort_values(["ligand", "z"], ascending=[True, False])

    kin = kinase_level(norm)
    hits = (norm[(norm["z"] >= args.z_cut)
                 & (norm["robust_z"] >= args.rz_cut)
                 & (norm["score"] <= args.raw_cut)
                 & (norm["q_BH_within_compound"] <= args.q_cut)
                 & norm["null_usable"]]
            .sort_values("z", ascending=False))
    sel = selectivity(kin, states, args.z_cut)
    cv, cv_sum = controls_validation(kin, set(rec["kinase_name"]))
    forms = form_comparison(norm, states)

    # ---- write -------------------------------------------------------------
    stamp = datetime.now().isoformat(timespec="seconds")
    banner = (f"# kinome screen normalisation, {stamp}"
              f"{'  *** PARTIAL SCREEN ({:.1f}% complete) ***'.format(100*frac) if partial else ''}\n"
              "# sign convention: z, robust_z, best_z are FLIPPED so LARGER IS "
              "BETTER (0 = same as background decoys); raw score stays negative\n")

    def dump(df, name):
        path = f"{OUTDIR}/{name}"
        with open(path, "w") as fh:
            fh.write(banner)
            df.to_csv(fh, sep="\t", index=False, float_format="%.4g")
        return path

    dump(nulls, "receptor_null_stats.tsv")
    dump(norm, "scores_normalised.tsv")
    dump(kin.sort_values(["ligand", "best_z"], ascending=[True, False]),
         "kinase_level.tsv")
    dump(hits, "hits.tsv")
    dump(cv, "controls_validation.tsv")
    dump(forms, "form_comparison.tsv")
    dump(sel.sort_values("max_z", ascending=False), "selectivity.tsv")
    if len(err):
        dump(err, "errors.tsv")

    # ---- QC report ---------------------------------------------------------
    L = []
    w = L.append
    w("=" * 78)
    w(f"KINOME SCREEN - PER-TARGET NORMALISATION   {stamp}")
    if partial:
        w(f"*** PARTIAL SCREEN: {100*frac:.1f}% of ~{n_expected:,} pairs "
          "recorded. Numbers below are a preview and will move. ***")
    w("=" * 78)
    w("")
    w("INPUT")
    w(f"  shards                : {note['n_shards']:,}")
    w(f"  rows read             : {note['n_rows_raw']:,}")
    w(f"  malformed rows        : {note['n_malformed']:,}")
    w(f"  failed dockings (err) : {note['n_err']:,}")
    w(f"  duplicate pairs       : {note['n_duplicate_pairs']:,} "
      "(better score kept)")
    w(f"  usable pairs          : {note['n_pairs']:,}")
    w(f"  compound x receptor   : {len(compounds):,}")
    w(f"  decoy x receptor      : {len(decoys):,}")
    w("")
    w("RECEPTOR NULLS")
    w(f"  receptors with a null : {len(nulls):,} of {len(rec):,}")
    w(f"  usable for hit calling: {int(nulls['usable'].sum()):,}")
    bad = nulls[~nulls["usable"]]
    if len(bad):
        w(f"  EXCLUDED ({len(bad)}):")
        for r in bad.itertuples():
            w(f"    {r.receptor:<42} n={r.n_decoy:<3} {r.null_flags}")
    nn = nulls[nulls["usable"]]
    if len(nn):
        w(f"  decoy mean  : {nn['decoy_mean'].mean():.2f} "
          f"(range {nn['decoy_mean'].min():.2f} to "
          f"{nn['decoy_mean'].max():.2f})")
        w(f"  decoy sd    : {nn['decoy_sd'].mean():.2f} "
          f"(range {nn['decoy_sd'].min():.2f} to "
          f"{nn['decoy_sd'].max():.2f})")
        w("  The spread of decoy means across receptors is exactly the "
          "pocket-size effect")
        w("  this normalisation removes: a raw-score ranking would be driven "
          "by it.")
        nonnorm = nn[nn["null_flags"].str.contains("non_normal_null")]
        w(f"  non-normal nulls (Shapiro p<1e-3): {len(nonnorm)} "
          "- z overstates there; p_emp and robust_z do not assume normality")
        clash = nn[nn["null_flags"].str.contains("clash_null")]
        w("")
        w(f"  CLASH NULLS ({len(clash)}): receptors where decoys scored "
          "POSITIVE, i.e. no clash-free pose exists")
        w("  for a molecule that size. The box encloses a tight, occluded or "
          "mis-centred site. Effect is")
        w("  conservative - the inflated sd shrinks z and HIDES hits there - "
          "so these are underpowered,")
        w("  NOT shown to be inactive. z_trim20 in scores_normalised.tsv is "
          "the same statistic computed")
        w("  on a 20%-trimmed null, for comparison.")
        for r in clash.sort_values("frac_decoy_positive",
                                   ascending=False).head(15).itertuples():
            w(f"    {r.receptor:<42} {r.n_decoy_positive:>3}/{r.n_decoy} "
              f"positive  max {r.decoy_max:+.1f}  sd {r.decoy_sd:.2f}  "
              f"box from {'ligand' if r.cocrystal_ligand not in ('0', 0) else 'pocket'}")
        if len(clash) > 15:
            w(f"    ... {len(clash)-15} more, see receptor_null_stats.tsv")
    w("")
    w("POOLED BACKGROUND-z NULL  (what FDR is computed against)")
    w(f"  leave-one-out decoy z values pooled over usable receptors: "
      f"{pool_info.get('pooled_null_n', 0):,}")
    pq = pool_info.get("pooled_null_q", {})
    if pq:
        w("  a background molecule reaches z >= "
          + ", ".join(f"{v:.2f} ({100-float(k[1:]):g}% of the time)"
                      for k, v in pq.items()))
        w(f"  smallest attainable p: 1/{pool_info['pooled_null_n']+1:,} = "
          f"{1/(pool_info['pooled_null_n']+1):.1e}  "
          "(per-receptor p_emp floors at 1/65 = 0.015, too coarse for FDR)")
    w("")
    w("ERRORS BY RECEPTOR (top 10)")
    if len(err):
        for rcp, n in err["receptor"].value_counts().head(10).items():
            tot = int((ok["receptor"] == rcp).sum()) + n
            w(f"  {rcp:<42} {n:>4} / {tot}")
        dead = [r for r, n in err["receptor"].value_counts().items()
                if (ok["receptor"] == r).sum() == 0]
        if dead:
            w(f"  FAILED EVERYWHERE ({len(dead)}): {dead[:5]}")
            w("  These targets are ABSENT from the results, not inactive.")
    else:
        w("  none")
    w("")
    w(f"HITS  (z>={args.z_cut}, robust_z>={args.rz_cut}, "
      f"score<={args.raw_cut}, q<={args.q_cut} within compound)")
    w(f"  compound x structure hits : {len(hits):,}")
    w(f"  distinct kinases hit      : {hits['kinase_name'].nunique():,}")
    w(f"  distinct compounds hitting: {hits['ligand'].nunique():,}")
    w("")
    w("  top 25 compound x kinase:")
    w(f"    {'ligand':<12}{'kinase':<10}{'pdb':<6}{'score':>7}{'z':>7}"
      f"{'rz':>7}{'q':>9}  {'DFG':<4}{'tier':<5}group")
    for r in hits.head(25).itertuples():
        w(f"    {r.ligand:<12}{r.kinase_name:<10}{r.pdb:<6}{r.score:>7.2f}"
          f"{r.z:>7.2f}{r.robust_z:>7.2f}{r.q_BH_within_compound:>9.2g}  "
          f"{r.dfg:<4}{r.tier:<5}{r.group}")
    w("")
    w("POSITIVE CONTROLS - the screen's own falsification test")
    if cv_sum:
        w(f"  measured pairs ranked : {cv_sum['n_control_pairs']}")
        w(f"  pooled ROC AUC        : {cv_sum['auc']:.3f}  "
          f"(0.5 = no signal)")
        w(f"  Mann-Whitney p        : {cv_sum['mannwhitney_p']:.2g} "
          "(control targets vs the rest of the kinome)")
        w(f"  median control z      : {cv_sum['median_control_z']:.2f}  "
          f"vs background {cv_sum['median_background_z']:.2f}")
        w(f"  median rank           : {cv_sum['median_rank']:.0f} of "
          f"~293 ({cv_sum['median_percentile']:.0f}th percentile)")
        w(f"  in top 10% / 25%      : {cv_sum['n_in_top_10pct']} / "
          f"{cv_sum['n_in_top_25pct']}")
        if "spearman_pIC50_vs_z" in cv_sum:
            w(f"  Spearman pIC50 vs z   : "
              f"{cv_sum['spearman_pIC50_vs_z']:+.2f} "
              f"(p={cv_sum['spearman_p']:.2g}, n={cv_sum['spearman_n']}) "
              "- n is tiny; indicative only")
        auc = cv_sum["auc"]
        w("")
        if auc >= 0.75:
            w("  VERDICT: the screen recovers the published targets. Claims "
              "about MR1-MR4 rest on a method shown to work on this chemistry.")
        elif auc >= 0.6:
            w("  VERDICT: weak but positive recovery. Report the AUC in the "
              "paper and keep MR claims to 'candidate targets for testing'.")
        else:
            w("  VERDICT: the screen does NOT recover the published targets. "
              "Do not report MR target predictions as findings until this is "
              "understood (box placement? protonation? scoring function?).")
    else:
        w("  not enough ranked control pairs to test "
          "(is the screen still running?)")
    w("")
    for r in cv.itertuples():
        if getattr(r, "status", "") == "ranked":
            w(f"  {r.ligand:<6}{r.kinase:<8}IC50 {r.IC50_nM:>7.1f} nM  "
              f"rank {int(r.rank):>4}/{int(r.n_kinases)}  "
              f"z={r.best_z:>6.2f}  {r.best_pdb}  [{r.confidence}]")
        else:
            w(f"  {r.ligand:<6}{r.kinase:<8}{r.status}")
    w("")
    w("MR RING FORM - closed spirolactam vs open quinoid (paired by receptor)")
    if len(forms):
        w(f"    {'parent':<8}{'n':>5}{'med z closed':>14}{'med z open':>12}"
          f"{'delta':>8}{'open better':>13}{'wilcoxon p':>12}")
        for r in forms.itertuples():
            w(f"    {r.parent:<8}{r.n_receptors:>5}"
              f"{r.median_z_closed:>14.2f}{r.median_z_open:>12.2f}"
              f"{r.median_delta_z_open_minus_closed:>8.2f}"
              f"{100*r.frac_receptors_open_better:>12.0f}%"
              f"{r.wilcoxon_p:>12.2g}")
        w("  Which form binds is now a measured result rather than an "
          "assumption. If the open form wins, the paper must say the")
        w("  predictions are for the ring-opened species, and the DFT "
          "speciation question becomes load-bearing.")
    else:
        w("  not enough paired receptors yet")
    w("")
    w("SELECTIVITY - promiscuity check")
    w(f"    {'ligand':<12}{'series':<7}{'n kin':>6}{'n z>=cut':>9}"
      f"{'frac':>7}{'max z':>7}{'gini':>6}  best kinases")
    for r in sel.sort_values("max_z", ascending=False).head(20).itertuples():
        w(f"    {r.ligand:<12}{str(r.series):<7}{r.n_kinases:>6}"
          f"{r.n_z_ge_cut:>9}{r.frac_z_ge_cut:>7.2f}{r.max_z:>7.2f}"
          f"{(r.gini_z if np.isfinite(r.gini_z) else float('nan')):>6.2f}  "
          f"{r.top5_kinases}")
    w("  A compound over ~15% of the kinome at z>=cut is more likely to be "
      "exploiting the scoring function than to be a real polypharmacology "
      "agent; treat its individual ranks with suspicion.")
    w("")
    w("WHAT THIS IS NOT")
    w("  Vina scores are a 2-3 kcal/mol-error ranking device, not affinities. "
      "A z of 4 means 'ranks far above background at this target', which is a")
    w("  hypothesis to test, not a measured potency. Steps 4-5 of STATUS.md "
      "(exhaustiveness 32, consensus rescoring, interaction fingerprints, "
      "MM/GBSA)")
    w("  exist because this step alone cannot distinguish a real binder from "
      "a well-shaped artefact.")
    w("")
    w("FILES")
    for f in ["receptor_null_stats.tsv", "scores_normalised.tsv",
              "kinase_level.tsv", "hits.tsv", "controls_validation.tsv",
              "form_comparison.tsv", "selectivity.tsv"]:
        w(f"  results/analysis/{f}")
    w("=" * 78)

    report = "\n".join(L)
    with open(f"{OUTDIR}/QC_report.txt", "w") as fh:
        fh.write(report + "\n")
    print(report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
