# A mechanistic systems model of axolotl limb regeneration

Yuzhan Zhang · Independent Researcher, Beijing, China · ORCID [0009-0000-3121-7972](https://orcid.org/0009-0000-3121-7972)

Research software accompanying manuscript R0.22. Scientific calculations through v4.3.7; repository layout release v4.3.8-r1. The model connects wound competence, physiological support, material supply, lineage-restricted growth, positional signaling and spatial tissue organization. The coupled remodeling experiments examine how the state of regenerated tissue can influence subsequent injury responses.

## Repository structure

| Directory | Contents |
|---|---|
| `models/physiology/` | Common physiological engine and its physiological subsystems |
| `models/cell_migration/` | Recruitment and migration |
| `models/lineage/` | Lineage-constrained tissue production |
| `models/positional_carrier/` | Positional identity and signal-source capacity |
| `models/spatial_growth/` | Growing-domain condensation and mode selection |
| `experiments/` | Tissue fate, composition recovery, local remodeling, coupled injury cycles and intervention design |
| `data/model_inputs/` | Archived simulation input traces and a fitted length-response parameter row |
| `tests/` | Integrity and selected computational reproduction checks |
| `docs/` | Reproduction guide, data provenance, rights and release checks |

Model-specific reference outputs and plotting scripts are kept next to the corresponding computational module. Full historical archives, manuscript files and external experimental observation tables are not included.

## Quick start

Use Python 3 in a virtual environment:

```sh
python -m pip install -r requirements.txt
python tests/verify_release.py
python tests/smoke_physiology.py
python tests/smoke_coupling.py
```

The integrity check is intended for the unmodified release. Run longer experiments in a disposable copy because historical runners may replace their local output files. See [reproduction instructions](docs/REPRODUCE.md) for commands and limitations.

## Scope and data

This is a compact research-software distribution, not the full editorial S3 archive or a calibrated anatomical digital twin. It does not claim publication or a DOI. See [data sources](docs/DATA_SOURCES.md) for omitted experimental observations and [release checks](docs/PACKAGING_CHECKS.json) for tested scope. The relationship to the earlier directory layout is recorded in [file provenance](docs/FILE_PROVENANCE.tsv).

No software license has been granted; see [licensing status](docs/LICENSE_STATUS.md). Confirm the author's license choice and source-derived parameter rights before public distribution. Generative AI assisted research and software development as disclosed in the manuscript.
