# Licence

This repository is licensed in the way usual for analysis code accompanying a
publication: the code under a permissive software licence, the derived data and
figures under a Creative Commons attribution licence.

| Content | Licence |
|---|---|
| Everything under `scripts/` | MIT - see [`LICENSE`](LICENSE) |
| The derived tables in `data/` and the figures in `figures/` | [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/) |

Under both licences you may reuse, modify and redistribute this material,
including commercially, provided you retain the copyright notice and credit the
source. If you use it in work you publish, please cite the paper (reference and
DOI to follow on publication) rather than only this repository.

## What these licences do not cover

The third-party tools the pipeline calls - AutoDock Vina, RDKit, Open Babel,
Meeko, xtb, CREST and PyMOL - each carry their own licence, which this
repository neither alters nor redistributes. The same applies to the upstream
structural data: receptor structures come from
[KLIFS](https://klifs.net/) and the property-matched decoys are drawn from
[ChEMBL](https://www.ebi.ac.uk/chembl/), and both are redistributable only under
their own terms. Neither is included here; the fetch scripts retrieve them from
source.
