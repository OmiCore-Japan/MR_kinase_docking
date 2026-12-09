#!/usr/bin/env python3
"""Computational safety / liability profile of MR1-MR4, in context.

What this is
------------
A deterministic, fully reproducible liability profile: physicochemistry,
drug-likeness rule sets, published toxicity-risk rules, and a curated
structural-alert panel with a literature reason attached to every alert. Every
number here can be recomputed from the SMILES by anyone with RDKit, which is
what a reviewer will want for a safety claim.

What this is NOT
----------------
It is not a QSAR prediction of hERG block, Ames mutagenicity, DILI or LD50.
Those need trained models (ADMET-AI, pkCSM, ProTox-3.0). Rule and alert
systems flag *structural grounds for concern*, which is a different and weaker
claim than a predicted probability - and is stated that way in the output.
Where an alert fires, the mechanism and the experiment that would settle it are
named, because an alert nobody can act on is not useful.

The four MR compounds are profiled against two reference sets computed the same
way in the same run: the 29 other compounds of this project (TB/AA/AW), and the
oral-drug property ranges from the rule papers. A liability only means
something relative to a reference.

Two MR-specific issues this script exists to quantify
----------------------------------------------------
1. The fluorescein (xanthene) core. These are fluorophores: absorbance ~490 nm,
   emission ~515 nm, high quantum yield. That is an assay-interference risk in
   every fluorescence-read assay, including the fluorescence-based topoisomerase
   and kinase readouts this chemistry was tested in. It is also why the
   compounds were attractive as probes. The script flags it explicitly rather
   than letting it pass as "a phenol".
2. The hydrazone linkage. Acylhydrazones hydrolyse at acidic pH (lysosome,
   stomach) back to the hydrazide and the parent carbonyl. The released
   carbonyl is itself the liability: 2,4-dichlorobenzaldehyde (MR3) and
   2-nitrobenzaldehyde (MR4). MR4 additionally carries a nitroaromatic, the
   single most common structural cause of a positive Ames test. These are
   reported per compound with the hydrolysis products enumerated.

Outputs (results/admet/)
------------------------
  admet_properties.tsv    every descriptor and rule verdict, all 37 states
  structural_alerts.tsv   one row per (compound, alert) that fired
  hydrolysis_products.tsv predicted hydrazone hydrolysis fragments + their alerts
  SAFETY_REPORT.txt       the readable version, MR1-MR4 first

Usage
-----
  python scripts/15_admet_tox.py
"""
from __future__ import annotations

import os
import sys
from datetime import datetime

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import (AllChem, Crippen, Descriptors, FilterCatalog,  # noqa
                        Lipinski, QED, rdMolDescriptors)
from rdkit.Chem import RDConfig

RDLogger.DisableLog("rdApp.*")
sys.path.append(os.path.join(RDConfig.RDContribDir, "SA_Score"))
sys.path.append(os.path.join(RDConfig.RDContribDir, "NP_Score"))
import npscorer                                             # noqa: E402
import sascorer                                             # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, ".."))
OUTDIR = f"{ROOT}/results/admet"
MR = ["MR1", "MR2", "MR3", "MR4"]

# ---------------------------------------------------------------------------
# Structural alerts. Each entry: name, SMARTS, concern, mechanism, what would
# settle it experimentally. Kept short and specific; a 200-alert dump nobody
# reads is worse than 25 alerts with reasons.
# ---------------------------------------------------------------------------
ALERTS = [
    ("nitroaromatic", "[$([NX3](=O)=O),$([NX3+](=O)[O-])][c]",
     "mutagenicity (Ames)", "nitroreductase gives nitroso / hydroxylamine, "
     "which forms DNA adducts; nitroaromatics are the commonest single cause "
     "of a positive Ames result",
     "Ames test (TA98/TA100 +/- S9); if positive, replace the nitro group"),
    ("aromatic_nitroso", "[c][NX2]=O", "mutagenicity",
     "direct-acting DNA-reactive species", "Ames test"),
    ("aromatic_amine_primary", "[NX3;H2][c]", "mutagenicity",
     "N-hydroxylation then nitrenium ion formation; DNA adducts",
     "Ames test; check for N-acetylation as a detox route"),
    # Both nitrogens must be non-acylated: an ACYLhydrazide (R-CO-NH-NH2, what
    # these compounds hydrolyse to) is not a free hydrazine and does not carry
    # the same diazonium liability. Without the !$(NC=[O,S,N]) exclusions this
    # alert fired on every hydrazide fragment in the set and the report was
    # wrong about the chemistry.
    ("hydrazine",
     "[NX3;!$(N=*);!$(NC=[O,S,N])][NX3;!$(N=*);!$(NC=[O,S,N])]",
     "mutagenicity / hepatotoxicity",
     "free hydrazines are metabolised to diazonium and radical species",
     "Ames test, hepatocyte viability"),
    ("acylhydrazide", "[CX3](=[OX1])[NX3;H1,H2][NX3;H1,H2]",
     "metabolic liability, weaker than a free hydrazine",
     "can be N-acetylated or oxidised to acyl radicals; isoniazid is the "
     "precedent for both the utility and the hepatic risk of this group",
     "hepatocyte viability + metabolite ID; measure NAT2-dependent clearance"),
    ("acylhydrazone", "[CX3](=O)[NX3][NX2]=[CX3]",
     "hydrolytic instability, not toxicity per se",
     "reverts to hydrazide + carbonyl at acidic pH (lysosome pH 4.5-5, "
     "stomach pH 1-3); the liberated carbonyl carries its own liability",
     "pH-stability series (pH 1.2 / 4.5 / 7.4, 37 C, LC-MS at 0/1/4/24 h)"),
    ("hydrazone_generic", "[NX3][NX2]=[CX3]", "hydrolytic instability",
     "as acylhydrazone", "pH-stability series"),
    ("quinone", "O=C1C=CC(=O)C=C1", "redox cycling, covalent protein binding",
     "one-electron reduction gives semiquinone and superoxide; two-electron "
     "gives a Michael acceptor", "GSH-trapping LC-MS, NADPH-dependent "
     "oxygen consumption"),
    ("quinone_methide_precursor_para", "[OX2H][c]1[c][c][c]([CX4])[c][c]1",
     "covalent protein binding", "p-alkylphenol oxidises to a quinone "
     "methide, a hard electrophile", "GSH trapping in HLM + NADPH"),
    ("catechol", "[OX2H][c]1[c]([OX2H])[c][c][c][c]1",
     "redox cycling, COMT substrate", "ortho-quinone formation",
     "GSH trapping; COMT turnover"),
    ("michael_acceptor", "[CX3]=[CX3][CX3]=[OX1]", "covalent reactivity",
     "1,4-addition by cysteine thiols", "GSH / NAC trapping assay"),
    ("epoxide", "[OX2r3]1[CX4r3][CX4r3]1", "DNA and protein alkylation",
     "direct alkylation", "Ames, GSH trapping"),
    ("aldehyde", "[CX3H1](=O)[#6]", "protein cross-linking",
     "Schiff-base formation with lysine", "GSH/lysine trapping"),
    ("acyl_halide", "[CX3](=[OX1])[F,Cl,Br,I]", "direct acylation",
     "reacts with any nucleophile", "n/a - do not progress"),
    ("alkyl_halide_reactive", "[CX4;!$(C([F,Cl,Br,I])([F,Cl,Br,I]))][Cl,Br,I]",
     "alkylation", "SN2 with thiols and DNA bases", "Ames, GSH trapping"),
    ("azo", "[#6][NX2]=[NX2][#6]", "mutagenicity",
     "azoreduction liberates aromatic amines", "Ames +S9"),
    ("azide", "[NX2]=[NX2+]=[NX1-]", "reactivity / instability",
     "photolytic and reductive decomposition", "n/a"),
    ("isocyanate_isothiocyanate", "[NX2]=[CX2]=[OX1,SX1]", "protein haptenation",
     "carbamoylation of lysine; respiratory sensitisation", "n/a"),
    ("thiol", "[SX2H]", "oxidative instability, metal chelation",
     "disulfide exchange", "n/a"),
    ("sulfonate_ester", "[SX4](=[OX1])(=[OX1])([OX2][CX4])", "alkylation",
     "classic alkylating mutagen class", "Ames"),
    ("polyhalogenated_aromatic", "[c]([F,Cl,Br,I])[c][c]([F,Cl,Br,I])",
     "bioaccumulation, AhR activation",
     "high logP, slow metabolism; dioxin-like receptor activity for some",
     "AhR reporter assay, measured logD and microsomal stability"),
    ("phenol", "[OX2H][c]", "phase-II conjugation, reactive-metabolite route",
     "rapid glucuronidation/sulfation lowers exposure; CYP oxidation can give "
     "quinones", "glucuronidation rate in human microsomes + UDPGA"),
    ("beta_lactam", "O=C1C[CX4][NX3]1", "haptenation / allergy",
     "acylates serine and lysine", "n/a"),
    ("nitrile", "[NX1]#[CX2][#6]", "possible cyanide release (context)",
     "alpha-oxidation of some alkyl nitriles liberates HCN; aryl nitriles are "
     "usually safe", "metabolite ID; cyanide release assay if alkyl"),
    ("thiourea", "[NX3][CX3](=[SX1])[NX3]", "thyroid and hepatic toxicity",
     "oxidised to reactive sulfenic/sulfinic species", "n/a"),
    ("imine_schiff", "[CX3;!$(C=O)]=[NX2;!$(N[NX3])][#6]", "hydrolytic lability",
     "hydrolyses to amine + carbonyl", "pH-stability series"),
]

# Fluorophore cores: assay-interference risk, not toxicity. Separate table
# because the action to take is different (switch assay readout, not redesign).
# `smiles_query` entries are matched as substructures built from SMILES rather
# than SMARTS: the closed and open xanthene forms differ exactly in the
# aromaticity of the central ring, which a SMILES query captures correctly and
# a hand-written SMARTS kept getting wrong (verified: the first pattern matches
# MR1-MR4 and only those, the second matches MR1_open-MR4_open and only those).
INTERFERENCE = [
    ("xanthene_closed_spiro", "C1c2ccccc2Oc2ccccc21", "smiles",
     "9H-xanthene core, sp3-bridged: the closed spirolactam form of "
     "fluorescein"),
    ("xanthene_open_quinoid", "c1ccc2c(c1)[#6]c1ccccc1o2", "smarts",
     "fully conjugated xanthene core: the ring-opened quinoid form, the "
     "brightly fluorescent species"),
    ("spiro_isoindolinone", "O=C1N([#6,#7])[CX4;D4]c2ccccc21", "smarts",
     "spirolactam that locks the xanthene closed and non-fluorescent until "
     "it opens"),
]


def query(pattern: str, kind: str = "smarts"):
    return (Chem.MolFromSmiles(pattern) if kind == "smiles"
            else Chem.MolFromSmarts(pattern))


def validate_patterns() -> None:
    """A silently unparsable pattern is an alert that never fires, which reads
    as a clean compound. Fail loudly instead."""
    bad = []
    for name, pat, *rest in ALERTS:
        if query(pat) is None:
            bad.append(name)
    for name, pat, kind, _descr in INTERFERENCE:
        if query(pat, kind) is None:
            bad.append(name)
    if bad:
        sys.exit(f"ABORT: unparsable pattern in the alert table: {bad}. "
                 "An alert that cannot compile would silently never fire.")


# ---------------------------------------------------------------------------
def esol(mol) -> float:
    """Delaney ESOL log S (mol/L). Delaney, J Chem Inf Comput Sci 2004;44:1000."""
    logp = Crippen.MolLogP(mol)
    mw = Descriptors.MolWt(mol)
    rb = Lipinski.NumRotatableBonds(mol)
    heavy = mol.GetNumHeavyAtoms()
    arom = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    ap = arom / heavy if heavy else 0
    return 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rb - 0.74 * ap


def descriptors(name: str, smiles: str, fs) -> dict:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"ID": name, "smiles": smiles, "error": "unparsable SMILES"}
    mw = Descriptors.MolWt(mol)
    logp = Crippen.MolLogP(mol)
    tpsa = rdMolDescriptors.CalcTPSA(mol)
    hbd = Lipinski.NumHDonors(mol)
    hba = Lipinski.NumHAcceptors(mol)
    rotb = Lipinski.NumRotatableBonds(mol)
    heavy = mol.GetNumHeavyAtoms()
    arom_rings = rdMolDescriptors.CalcNumAromaticRings(mol)
    d = {
        "ID": name, "smiles": smiles,
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "MW": mw, "heavy_atoms": heavy, "cLogP": logp,
        "TPSA": tpsa, "HBD": hbd, "HBA": hba, "rotatable_bonds": rotb,
        "rings": rdMolDescriptors.CalcNumRings(mol),
        "aromatic_rings": arom_rings,
        "frac_Csp3": rdMolDescriptors.CalcFractionCSP3(mol),
        "molar_refractivity": Crippen.MolMR(mol),
        "formal_charge": Chem.GetFormalCharge(mol),
        "stereocentres": len(Chem.FindMolChiralCenters(
            mol, includeUnassigned=True, useLegacyImplementation=False)),
        "QED": QED.qed(mol),
        "SA_score": sascorer.calculateScore(mol),
        "NP_likeness": npscorer.scoreMol(mol, fs),
        "logS_ESOL": esol(mol),
        "heteroatoms": rdMolDescriptors.CalcNumHeteroatoms(mol),
        "N_plus_O": sum(1 for a in mol.GetAtoms()
                        if a.GetSymbol() in ("N", "O")),
    }
    # ---- drug-likeness rule sets -----------------------------------------
    ro5 = sum([mw > 500, logp > 5, hbd > 5, hba > 10])
    d["Lipinski_violations"] = ro5
    d["Lipinski_pass"] = ro5 <= 1
    d["Veber_pass"] = rotb <= 10 and tpsa <= 140
    d["Egan_pass"] = logp <= 5.88 and tpsa <= 131.6
    d["Ghose_pass"] = (160 <= mw <= 480 and -0.4 <= logp <= 5.6
                       and 20 <= heavy <= 70
                       and 40 <= d["molar_refractivity"] <= 130)
    d["Muegge_pass"] = (200 <= mw <= 600 and -2 <= logp <= 5 and tpsa <= 150
                        and d["rings"] <= 7 and rotb <= 15 and hbd <= 5
                        and hba <= 10
                        and sum(1 for a in mol.GetAtoms()
                                if a.GetSymbol() == "C") > 4)
    d["lead_like"] = 250 <= mw <= 350 and logp <= 3.5 and rotb <= 7
    # ---- toxicity-risk rules from the literature --------------------------
    # Hughes et al., Bioorg Med Chem Lett 2008;18:4872: logP>3 AND TPSA<75
    # raised the odds of in vivo toxicity ~2.5x across 245 preclinical
    # programmes. This is an empirical risk rule, not a mechanism.
    d["Pfizer_3_75_risk"] = bool(logp > 3 and tpsa < 75)
    # Gleeson, J Med Chem 2008;51:817: MW>400 AND logP>4 tracks with worse
    # ADMET and promiscuity across large in-house sets.
    d["GSK_4_400_risk"] = bool(mw > 400 and logp > 4)
    # hERG: the classical pharmacophore is a basic amine plus lipophilicity.
    basic_n = Chem.MolFromSmarts("[NX3;H0,H1,H2;!$(N[#6]=[O,N,S]);!$(Nc)]")
    n_basic = len(mol.GetSubstructMatches(basic_n)) if basic_n else 0
    d["basic_amines"] = n_basic
    d["hERG_pharmacophore_risk"] = bool(n_basic >= 1 and logp > 3.7
                                        and mw > 250)
    # Aggregation: planar, lipophilic, poorly soluble molecules form colloids
    # that inhibit enzymes non-specifically (Shoichet). This is the single most
    # common cause of an irreproducible in vitro IC50.
    d["aggregator_risk"] = bool(logp > 3.5 and d["logS_ESOL"] < -5
                                and arom_rings >= 3)
    d["BBB_Egan_like"] = bool(tpsa <= 90 and logp <= 5 and mw <= 450)
    d["Pgp_substrate_likely"] = bool(mw > 400 and (hbd + hba) > 8)
    return d


def run_catalogs(mol) -> dict:
    """RDKit's published filter catalogues."""
    out = {}
    names = ["PAINS_A", "PAINS_B", "PAINS_C", "BRENK", "NIH", "ZINC", "CHEMBL"]
    for n in names:
        params = FilterCatalog.FilterCatalogParams()
        params.AddCatalog(getattr(
            FilterCatalog.FilterCatalogParams.FilterCatalogs, n))
        cat = FilterCatalog.FilterCatalog(params)
        hits = cat.GetMatches(mol)
        out[f"cat_{n}"] = ";".join(sorted({h.GetDescription() for h in hits}))
        out[f"n_{n}"] = len(hits)
    return out


def main() -> int:
    validate_patterns()
    os.makedirs(OUTDIR, exist_ok=True)
    fs = npscorer.readNPModel()

    states = pd.read_csv(f"{ROOT}/ligands/ligand_states.tsv", sep="\t")
    props = pd.read_csv(f"{ROOT}/../molecules/properties.tsv", sep="\t")
    series = dict(zip(props["ID"], props["Series"]))

    rows, alert_rows = [], []
    for r in states.itertuples():
        d = descriptors(r.state_id, r.smiles, fs)
        d["parent"] = r.parent
        d["form"] = r.form
        d["series"] = series.get(r.parent, "?")
        mol = Chem.MolFromSmiles(r.smiles)
        if mol is not None:
            d.update(run_catalogs(mol))
            fired = []
            for name, sma, concern, mech, test in ALERTS:
                patt = Chem.MolFromSmarts(sma)
                n = len(mol.GetSubstructMatches(patt))
                if n:
                    fired.append(name)
                    alert_rows.append({
                        "ID": r.state_id, "parent": r.parent,
                        "series": d["series"], "kind": "toxicity_alert",
                        "alert": name, "n_matches": n, "concern": concern,
                        "mechanism": mech, "experiment_to_settle": test})
            for name, pat, kind, descr in INTERFERENCE:
                patt = query(pat, kind)
                n = len(mol.GetSubstructMatches(patt))
                if n:
                    fired.append(name)
                    alert_rows.append({
                        "ID": r.state_id, "parent": r.parent,
                        "series": d["series"], "kind": "assay_interference",
                        "alert": name, "n_matches": n,
                        "concern": "fluorescence / absorbance interference",
                        "mechanism": f"{descr}: absorbs ~490 nm, emits ~515 nm "
                                     "with high quantum yield",
                        "experiment_to_settle":
                            "repeat the key assay with a non-fluorescent "
                            "readout (radiometric, ADP-Glo, TR-FRET with "
                            "spectrally distant dyes); run a no-enzyme "
                            "compound-only fluorescence control"})
            d["alerts_fired"] = ";".join(fired)
            d["n_alerts"] = len([a for a in alert_rows
                                 if a["ID"] == r.state_id
                                 and a["kind"] == "toxicity_alert"])
        rows.append(d)

    df = pd.DataFrame(rows)
    alerts = pd.DataFrame(alert_rows)

    # ---- hydrazone hydrolysis products ------------------------------------
    # Every compound in all four series is a hydrazone. The fragments are what
    # the body actually sees after acid hydrolysis, so they get their own
    # alert pass: a clean parent that liberates 2-nitrobenzaldehyde is not a
    # clean compound.
    rxn = AllChem.ReactionFromSmarts(
        "[CX3:1](=[OX1:2])[NX3:3][NX2:4]=[CX3:5]>>"
        "[CX3:1](=[OX1:2])[NX3:3][NX3H2:4].[CX3:5]=[OX1]")
    hyd_rows = []
    for r in states.itertuples():
        mol = Chem.MolFromSmiles(r.smiles)
        if mol is None:
            continue
        try:
            prods = rxn.RunReactants((mol,))
        except Exception:                                   # noqa: BLE001
            prods = ()
        seen = set()
        for pset in prods:
            for p in pset:
                try:
                    Chem.SanitizeMol(p)
                except Exception:                           # noqa: BLE001
                    continue
                smi = Chem.MolToSmiles(p)
                if smi in seen:
                    continue
                seen.add(smi)
                fired = [n for n, sma, *_ in ALERTS
                         if p.HasSubstructMatch(Chem.MolFromSmarts(sma))]
                hyd_rows.append({
                    "parent_state": r.state_id, "parent": r.parent,
                    "series": series.get(r.parent, "?"),
                    "fragment_smiles": smi,
                    "fragment_formula": rdMolDescriptors.CalcMolFormula(p),
                    "fragment_MW": Descriptors.MolWt(p),
                    "fragment_cLogP": Crippen.MolLogP(p),
                    "fragment_alerts": ";".join(fired),
                })
    hyd = pd.DataFrame(hyd_rows)

    stamp = datetime.now().isoformat(timespec="seconds")
    banner = (f"# computational liability profile, {stamp}\n"
              "# RULE AND ALERT BASED. Not a QSAR prediction of hERG, Ames, "
              "DILI or LD50: an alert means a structural ground for concern, "
              "not a predicted probability of harm.\n")

    def dump(d, name):
        with open(f"{OUTDIR}/{name}", "w") as fh:
            fh.write(banner)
            d.to_csv(fh, sep="\t", index=False, float_format="%.4g")

    dump(df, "admet_properties.tsv")
    dump(alerts, "structural_alerts.tsv")
    dump(hyd, "hydrolysis_products.tsv")

    # ---- report -----------------------------------------------------------
    L = []
    w = L.append
    w("=" * 78)
    w(f"MR1-MR4 COMPUTATIONAL SAFETY / LIABILITY PROFILE      {stamp}")
    w("=" * 78)
    w("")
    w("METHOD AND ITS LIMITS")
    w("  Deterministic RDKit descriptors, published drug-likeness and")
    w("  toxicity-risk rules, and a curated structural-alert panel. Every")
    w("  value is recomputable from the SMILES in ligands/ligand_states.tsv.")
    w("  These are STRUCTURAL GROUNDS FOR CONCERN. They are not predicted")
    w("  probabilities of hERG block, mutagenicity, liver injury or lethal")
    w("  dose: those require trained QSAR models (ADMET-AI, ProTox-3.0,")
    w("  pkCSM), which are not installed here. Where a model number is needed")
    w("  for the paper, say so and run one - do not present an alert as a")
    w("  predicted probability.")
    w("")

    mrdf = df[df["parent"].isin(MR)].set_index("ID")
    others = df[~df["parent"].isin(MR)]

    w("PHYSICOCHEMISTRY - MR1-MR4 (closed spirolactam, as drawn)")
    w(f"  {'ID':<6}{'formula':<16}{'MW':>8}{'cLogP':>7}{'TPSA':>7}"
      f"{'HBD':>5}{'HBA':>5}{'RotB':>6}{'QED':>6}{'logS':>7}{'SA':>6}")
    for i in MR:
        if i not in mrdf.index:
            continue
        r = mrdf.loc[i]
        w(f"  {i:<6}{r['formula']:<16}{r['MW']:>8.1f}{r['cLogP']:>7.2f}"
          f"{r['TPSA']:>7.1f}{int(r['HBD']):>5}{int(r['HBA']):>5}"
          f"{int(r['rotatable_bonds']):>6}{r['QED']:>6.2f}"
          f"{r['logS_ESOL']:>7.2f}{r['SA_score']:>6.2f}")
    w(f"  {'other 29':<6}{'(median)':<16}"
      f"{others['MW'].median():>8.1f}{others['cLogP'].median():>7.2f}"
      f"{others['TPSA'].median():>7.1f}{others['HBD'].median():>5.0f}"
      f"{others['HBA'].median():>5.0f}"
      f"{others['rotatable_bonds'].median():>6.0f}"
      f"{others['QED'].median():>6.2f}{others['logS_ESOL'].median():>7.2f}"
      f"{others['SA_score'].median():>6.2f}")
    w("  oral drugs    (Lipinski/Veber reference)   <500  <5   <140  <=5 <=10"
      "  <=10   >0.5  >-6")
    w("")
    w("  logS is Delaney ESOL (log mol/L): -4 is ~0.05 mg/mL for these MWs,")
    w("  -6 is ~0.0005 mg/mL and means DMSO-only handling with a real risk")
    w("  that the compound is not in solution at the nominal assay")
    w("  concentration. QED is 0-1 drug-likeness; SA is 1 (easy) to 10 (hard).")
    w("")

    w("DRUG-LIKENESS AND RISK RULES - MR1-MR4")
    w(f"  {'ID':<6}{'Ro5':>5}{'Veber':>7}{'Egan':>6}{'Ghose':>7}"
      f"{'Muegge':>8}{'Pfizer3/75':>12}{'GSK4/400':>10}{'hERG':>6}"
      f"{'aggreg':>8}")
    for i in MR:
        if i not in mrdf.index:
            continue
        r = mrdf.loc[i]
        yn = lambda b: "pass" if b else "FAIL"               # noqa: E731
        rk = lambda b: "RISK" if b else "-"                  # noqa: E731
        w(f"  {i:<6}{int(r['Lipinski_violations']):>5}"
          f"{yn(r['Veber_pass']):>7}{yn(r['Egan_pass']):>6}"
          f"{yn(r['Ghose_pass']):>7}{yn(r['Muegge_pass']):>8}"
          f"{rk(r['Pfizer_3_75_risk']):>12}{rk(r['GSK_4_400_risk']):>10}"
          f"{rk(r['hERG_pharmacophore_risk']):>6}"
          f"{rk(r['aggregator_risk']):>8}")
    w("  Ro5 column = number of Lipinski violations (<=1 is a pass).")
    w("  Pfizer 3/75 (logP>3 and TPSA<75): ~2.5x in vivo toxicity odds,")
    w("    Hughes et al. Bioorg Med Chem Lett 2008;18:4872.")
    w("  GSK 4/400 (MW>400 and logP>4): worse ADMET and promiscuity,")
    w("    Gleeson, J Med Chem 2008;51:817.")
    w("  hERG column is the basic-amine + lipophilicity pharmacophore only;")
    w("    absence of a basic amine lowers but does not exclude hERG block.")
    w("  aggreg = colloidal-aggregation risk (lipophilic, planar, insoluble):")
    w("    the commonest cause of a non-reproducible in vitro IC50. Settle it")
    w("    with a detergent control (0.01% Triton X-100) and a")
    w("    pre-incubation / enzyme-concentration dependence check.")
    w("")

    w("STRUCTURAL ALERTS - MR1-MR4")
    for i in MR:
        sub = alerts[alerts["parent"] == i]
        tox = sub[sub["kind"] == "toxicity_alert"]
        itf = sub[sub["kind"] == "assay_interference"]
        w(f"  {i}  ({len(tox)} toxicity, {len(itf)} interference)")
        for a in tox.drop_duplicates("alert").itertuples():
            w(f"    [tox] {a.alert:<28} {a.concern}")
            w(f"           why : {a.mechanism}")
            w(f"           test: {a.experiment_to_settle}")
        for a in itf.drop_duplicates("alert").itertuples():
            w(f"    [assay] {a.alert:<26} {a.concern}")
        w("")

    w("PUBLISHED FILTER CATALOGUES (RDKit) - MR1-MR4")
    w(f"  {'ID':<6}{'PAINS':>7}{'BRENK':>7}{'NIH':>5}{'ZINC':>6}"
      f"{'ChEMBL':>8}   first PAINS/BRENK descriptions")
    for i in MR:
        if i not in mrdf.index:
            continue
        r = mrdf.loc[i]
        npains = int(r["n_PAINS_A"] + r["n_PAINS_B"] + r["n_PAINS_C"])
        desc = (str(r["cat_PAINS_A"]) + " " + str(r["cat_PAINS_B"]) + " "
                + str(r["cat_PAINS_C"]) + " " + str(r["cat_BRENK"])).strip()
        w(f"  {i:<6}{npains:>7}{int(r['n_BRENK']):>7}{int(r['n_NIH']):>5}"
          f"{int(r['n_ZINC']):>6}{int(r['n_CHEMBL']):>8}   {desc[:60]}")
    w("  A PAINS hit is a warning about assay behaviour, not proof of")
    w("  worthlessness; it means the readout needs an orthogonal confirmation.")
    w("")

    w("HYDRAZONE HYDROLYSIS - what the body actually sees")
    w("  Every compound in all four series is a hydrazone. At lysosomal")
    w("  (pH 4.5-5) and gastric pH these revert to the hydrazide plus the")
    w("  parent carbonyl, so the fragments carry their own liabilities.")
    w("")
    mrh = hyd[hyd["parent"].isin(MR)]
    for i in MR:
        sub = mrh[mrh["parent"] == i]
        if sub.empty:
            continue
        for state in sorted(sub["parent_state"].unique()):
            ss = sub[sub["parent_state"] == state]
            form = ("closed spirolactam" if state == i else "open quinoid")
            w(f"  {state}  ({form}):")
            for f in ss.itertuples():
                al = f.fragment_alerts or "-"
                w(f"    {f.fragment_formula:<16} "
                  f"logP {f.fragment_cLogP:>5.2f}  alerts: {al}")
                w(f"      {f.fragment_smiles}")
    w("")

    w("THE TWO FINDINGS THAT MATTER MOST")
    w("")
    w("  1. FLUORESCENCE INTERFERENCE (all four MR compounds)")
    w("     The fluorescein/xanthene core is a bright fluorophore (ex ~490,")
    w("     em ~515 nm). Any fluorescence-read assay - including")
    w("     fluorescence-based topoisomerase relaxation and most kinase")
    w("     activity kits - can report apparent inhibition from the compound's")
    w("     own emission, quenching, or inner filtering. This is the first")
    w("     question a reviewer will ask about this chemistry.")
    w("     Action: for every potency number carried into the next paper,")
    w("     confirm with a readout that does not use the 450-550 nm window")
    w("     (radiometric 33P, ADP-Glo luminescence, or a TR-FRET pair in the")
    w("     far red), and show the compound-only no-enzyme control.")
    w("")
    w("  2. MR4's NITROAROMATIC, AND WHAT HYDROLYSIS RELEASES")
    nitro = alerts[(alerts["alert"] == "nitroaromatic")
                   & alerts["parent"].isin(MR)]["parent"].unique().tolist()
    w(f"     nitroaromatic present in: {nitro if nitro else 'none'}")
    w("     Nitroaromatics are the commonest single structural cause of a")
    w("     positive Ames test, via nitroreduction to nitroso and")
    w("     hydroxylamine species that form DNA adducts. For a compound series")
    w("     whose proposed mechanism is topoisomerase inhibition - i.e. DNA")
    w("     damage - a genotoxicity flag is not a side issue: it is the")
    w("     central question of whether the effect is targeted or general.")
    w("     Action: Ames (TA98/TA100, +/- S9) on MR4 before any in vivo work,")
    w("     and a comet or micronucleus assay in a non-cancer line alongside")
    w("     the cancer-line potency data.")
    w("")
    w("  Also: MR3 liberates 2,4-dichlorobenzaldehyde and MR4")
    w("  2-nitrobenzaldehyde on hydrolysis (table above). A pH-stability")
    w("  series (pH 1.2 / 4.5 / 7.4 at 37 C, LC-MS at 0, 1, 4, 24 h) decides")
    w("  whether that matters in practice, and the same experiment tells you")
    w("  whether the closed or open ring form is the species in the assay -")
    w("  which the docking screen also needs to know.")
    w("")

    w("RANKING THE FOUR ON COMPUTED LIABILITY (least to most concerning)")
    sc = []
    for i in MR:
        if i not in mrdf.index:
            continue
        r = mrdf.loc[i]
        ntox = len(alerts[(alerts["parent"] == i)
                          & (alerts["kind"] == "toxicity_alert")]
                   .drop_duplicates("alert"))
        pen = (ntox
               + 2 * bool(len(alerts[(alerts["parent"] == i)
                                     & (alerts["alert"] == "nitroaromatic")]))
               + int(r["Lipinski_violations"])
               + int(bool(r["Pfizer_3_75_risk"]))
               + int(bool(r["GSK_4_400_risk"]))
               + int(bool(r["aggregator_risk"]))
               + max(0, int(-r["logS_ESOL"]) - 5))
        sc.append((pen, i, ntox, r))
    for pen, i, ntox, r in sorted(sc):
        w(f"  {i}  liability index {pen:>2}  "
          f"({ntox} tox alerts, {int(r['Lipinski_violations'])} Ro5 viol, "
          f"logS {r['logS_ESOL']:.1f}, cLogP {r['cLogP']:.1f})")
    w("  The index is a transparent sum of the flags above, not a validated")
    w("  score. Its only use is ordering these four relative to each other.")
    w("")
    w("WHAT TO RUN TO TURN THIS INTO NUMBERS")
    w("  ADMET-AI (Swanson et al. 2024) gives Chemprop-RDKit predictions for")
    w("  41 TDC endpoints including hERG, Ames, DILI, Caco-2, CYP and acute")
    w("  toxicity LD50, with percentile context against DrugBank. ProTox-3.0")
    w("  adds organ-specific and mechanistic toxicity endpoints. Both are free")
    w("  and would convert each flag above into a probability with a")
    w("  reportable value. Neither is installed in this workspace.")
    w("")
    w("FILES")
    for f in ["admet_properties.tsv", "structural_alerts.tsv",
              "hydrolysis_products.tsv"]:
        w(f"  results/admet/{f}")
    w("=" * 78)

    report = "\n".join(L)
    with open(f"{OUTDIR}/SAFETY_REPORT.txt", "w") as fh:
        fh.write(report + "\n")
    print(report)
    return 0


if __name__ == "__main__":
    sys.exit(main())
