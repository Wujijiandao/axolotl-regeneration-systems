# Data sources and provenance

The compact distribution contains model-generated outputs and fitted model parameters. It excludes curated experimental observation tables, original publications and third-party supplements. It is not the full editorial S3 archive. Consult the original records and check reuse terms before acquiring or redistributing experimental data.

## Included model inputs

- `data/model_inputs/paid_ct_traces.csv`: model-generated CT input traces inherited from the v4.2.9 BMP/morphogenesis simulations, used by the spatial growth model.
- `data/model_inputs/skeletal_fit_parameters.csv`: a single archived fitted parameter row for the calcified-length feedback model, derived from the Aires et al. Fig. 1 analysis; the values are not direct mass or molecular measurements.
- `models/physiology/recovery/results/recovery_fit.csv` and `models/physiology/wound/results/qa.json`: archived reference parameters required by the common engine. Recovery fit provenance traces to the earlier Bryant et al. aggregate analysis. These are not individual-animal records.

## External sources (not redistributed here)

| Analysis | Source | Notes |
|---|---|---|
| Repeated injury | Bryant et al. 2017, https://doi.org/10.1038/s41536-017-0034-z ; https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103087 | The full S3 archive records the figure-derived aggregate table `bryant_aggregate.csv`. The compact package does not include the table. |
| Mature and acute positional states | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE243137 ; https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284768 | Published matrices and the full analysis pipeline are outside this compact release. |
| Historical remote expression | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE260629 | Accession retained for provenance. |
| Chromatin | https://doi.org/10.1016/j.devcel.2024.05.002 | Original supplementary workbook `mmc2.xlsx` omitted. |
| Digit regeneration | https://doi.org/10.1038/s41536-026-00461-2 | Original supplementary archive and workbook omitted. |
| Skeletal integration | https://doi.org/10.1038/s41467-026-78607-5 | The curated Fig. 1 table is not bundled. The optional historical fitting scripts expect it at `data/external/aires_fig1.csv`. Full S3 records the detailed source provenance. |
| Gerber single-cell data | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106269 | Literature context. |

The Bryant figure-derived aggregates in the full S3 archive are attributed to the CC BY 4.0 source article and represent aggregate observations, not reconstructed individual-animal measurements. Online availability alone does not establish redistribution rights. The license status of the software and source-derived parameters remains subject to the author's confirmation.
