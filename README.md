# Thermodynamic gating of a latent kinase-binding pharmacophore in fluorescein hydrazides

Analysis code and derived data for the study above: a kinome-wide docking and
free-energy investigation of four fluorescein hydrazide Schiff bases (MR1-MR4)
in both their closed spirolactam and ring-opened quinoid forms.

> **Citation**: this section will carry the journal reference and DOI once the
> paper is published.

## What the study found

Docking the four compounds against 293 human kinases (332 KLIFS-aligned
structures, 33,532 Vina runs) in **both** ring forms shows that the
ring-opened quinoid is far more kinase-competent than the closed spirolactam:
it is favoured at 1,065 of 1,156 paired compound-kinase comparisons, and it
engages the gatekeeper in 54.6% of poses against 16.3% for the closed form.
Eighteen state-receptor pairs across 17 kinases pass four independent
criteria, and every one of them is ring-opened. Resolving every contact into a
physical interaction type shows these complexes are held overwhelmingly by
hydrophobic burial (71.7% of 251 interactions) and by pi-cation contact with the
catalytic lysine rather than by a polar network, and a donor-H...acceptor audit
of the hinge hydrogen bond marks twelve of the eighteen as high-confidence.

Free-energy calculations then show that this pharmacophore is **not populated**.
Boltzmann-averaged GFN2-xTB energies over CREST conformer ensembles place ring
opening 23-29 kcal/mol uphill as the neutral species and 17-21 kcal/mol uphill
as the mono-anion, leaving the open form below 10^-10 % populated at pH 7.4.

The kinase pharmacophore of this scaffold is therefore real but **latent** --
encoded in the structure, gated by a thermodynamic switch that physiological pH
does not throw.

## Repository layout

```
scripts/docking/      KLIFS retrieval and receptor selection, ligand and decoy
                      preparation, the Vina screen, per-target normalisation,
                      binding-mode assignment in the KLIFS 85-residue frame,
                      the candidate filter, the typed interaction analysis and
                      the hinge hydrogen-bond audit, and figure generation.
scripts/speciation/   species construction, CREST conformer search, xtb
                      thermochemistry, pH 7.4 speciation.
scripts/structural/   PyMOL scene templates and the rendering driver.
data/                 The derived tables the manuscript cites (see below).
figures/              Every figure as published, vector PDF and 600 dpi PNG.
environment.yml       Package versions the published numbers were produced with.
```

Scripts run in the order of their numeric prefixes.

## Data files

| File | Contents |
|---|---|
| `scores.tsv` | all 33,532 raw docking results |
| `compound_zscores.tsv` | robust z-scores for all 33 compounds across 293 kinases |
| `mr_candidates.tsv` | 2,568 MR state-receptor pairs with the four criteria resolved |
| `binding_mode.tsv` | per-pose KLIFS positional contact profiles |
| `redock_rmsd.tsv` | redocking control, per receptor |
| `ensemble_G.json` | Boltzmann-averaged ensemble free energies, all 16 species |
| `speciation.json` | dG, dpKa and pH-dependent populations |
| `receptor_selection.tsv` | the 332 selected receptor structures, with tier and DFG state |
| `interaction_inventory.tsv` | every typed interaction of the 18 predicted complexes |
| `hinge_audit.json` | the hinge hydrogen-bond audit, per complex |

Raw receptor structures and the full docking output tree are **not** included:
they are large, and the KLIFS structures are redistributable only under their
own terms. `scripts/docking/01_fetch_klifs.py` and `03_download_receptors.py`
fetch them again from source.

## Reproducing the analysis

```bash
conda env create -f environment.yml
conda activate fluorescein-kinome
# then, from the appropriate directory, run the scripts in numeric order
```

Scripts that need scratch space honour a `SCRATCH` environment variable, and
fall back to the system temporary directory when it is unset:

```bash
export SCRATCH=/path/with/room        # the docking screen writes heavily here
```

AutoDock Vina, xtb, CREST and PyMOL are invoked by path in a few scripts
(`~/miniconda3/envs/...`), since they are installed outside the conda
environment above; adjust those paths to your own installation.

The stochastic steps of the docking workflow are seeded -- ETKDGv3 uses seed
20261206, every Vina call passes `--seed 42`, and the bootstrap confidence
intervals use a fixed seed -- so the docking results, the statistics and the
figures reproduce exactly rather than approximately.

The pipeline is substantial: the screen alone is 33,532 docking runs. Figures can
be regenerated from the tables in `data/` without rerunning it.

This repository carries the **whole pipeline**: the docking screen, the
interaction analysis, and the free-energy half of the study -- CREST conformer
searches and xtb GFN2-xTB thermochemistry for the 16 species, and the pH 7.4
speciation calculation -- under `scripts/speciation/`, with the PyMOL scene
templates and rendering driver under `scripts/structural/`. The CREST
metadynamics conformer search is not seeded, so a repeat run returns a slightly
different ensemble; the Boltzmann-averaged free energies are an ensemble
property and are insensitive to this at the resolution that matters here, the
ring-opening penalty being 23-29 kcal/mol against an ensemble spread of a few
tenths of a kcal/mol.

## A note on what these results are

The eighteen compound-kinase predictions are **computational hypotheses, not
demonstrated targets**. No experimental validation accompanies the study.
Docking scores do not establish affinity, receptors are treated as rigid, and
a single conformation per kinase per DFG state is used, so induced fit is not
modelled. The compounds as synthesised are closed, so none of the predicted
kinase activity is expressed by them in their present form.

## Third-party software

AutoDock Vina, RDKit, Open Babel, Meeko, xtb, CREST and PyMOL, together with
structural data from KLIFS and decoys drawn from ChEMBL. Each carries its own
licence and citation; the manuscript cites them individually.

## Licence

The code under `scripts/` is MIT licensed (see [`LICENSE`](LICENSE)); the
derived tables in `data/` and the figures in `figures/` are released under
[CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/). See
[`LICENSE-NOTE.md`](LICENSE-NOTE.md) for what this does and does not cover -- in
particular the third-party tools and the upstream KLIFS and ChEMBL data, which
carry their own terms.
