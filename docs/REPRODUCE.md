# Reproduction guide

Use the repository root as the working directory. Install the root `requirements.txt`. Verify the unmodified distribution with `python tests/verify_release.py`.

## Core checks

```sh
python tests/smoke_physiology.py
python tests/smoke_coupling.py
```

The physiology check runs 24 conditions against the archived reference table. The coupled check compares five selected endpoints of a double-injury simulation. Neither is a complete historical regression or biological validation.

## Model-specific runs

Run in a disposable extracted copy. Model-specific scripts may overwrite their local reference outputs.

| Purpose | Command from the repository root |
|---|---|
| Migration | `python models/cell_migration/run.py` |
| Lineage composition | `python models/lineage/run.py` |
| Positional carrier | `python models/positional_carrier/quick.py` |
| Growing-domain spatial selection | `python models/spatial_growth/run.py` |
| Gross versus retained production | `python experiments/gross_net_fate/run.py` |
| Time-dependent cell fate | `python experiments/temporal_fate/run.py` |
| Composition correction | `python experiments/composition/run.py` |
| Local remodeling signals | `python experiments/local_signals/run.py` |
| Coupled remodeling | `python experiments/coupled_remodeling/coupled_remodeling.py` |
| Spatial transport and repeated injury | `python experiments/coupled_remodeling/spatial_transport.py` |
| Refinement and engine regression | `python experiments/coupled_remodeling/refinement.py` |
| Remodeling figure | `python experiments/coupled_remodeling/plot_remodel_history.py` |
| Intervention design | `python experiments/intervention_design/baseline/design.py` |
| Unknown time scales | `python experiments/intervention_design/unknown_times/design_unknown_times.py` |

The temporal fate runner uses an isolated copy and saves results under `outputs/temporal_fate/` by default. The coupled remodeling program reads the existing fitted length-response parameter row from `data/model_inputs/skeletal_fit_parameters.csv`; it does not rerun the historical empirical fit. The spatial growth program uses the archived model-generated trace in `data/model_inputs/paid_ct_traces.csv`.

## Optional historical analyses

The fitting scripts in `experiments/skeletal_fit/` require the attributed curated source table at `data/external/aires_fig1.csv`. It is intentionally excluded. Obtain the original data and perform the documented processing with appropriate permission. The recovery fitting script under `models/physiology/recovery/` also requires historical inputs outside this compact release. Full empirical reanalysis and full historical regression are outside the scope of the compact distribution. See `DATA_SOURCES.md`.

## Scientific scope

The reorganization changes paths, imports, entry points and documentation, not the mathematical mechanisms or reference numerical results. All original selected inputs and archived numerical outputs are retained byte-for-byte. `FILE_PROVENANCE.tsv` records the former and current paths and hashes. Some runners have only been retained for traceability; see `PACKAGING_CHECKS.json` for the tests actually executed for this layout release.
