# Historical statistical-analysis replay

## Scope

The default runner verifies and plots frozen results. It does not execute this document's analysis sequence. Full inference was intentionally not rerun while packaging. Reference code records the actual methods used; an environment recreation or model rerun can produce different stochastic results or fail because an input/resource is absent. Do not replace frozen published values merely to resolve a replay difference.

## Stage a separate workspace

Run `python run.py prepare-analysis-workspace --out outputs/reference_workspace`. Work from that workspace's root. Scientific scripts use historical relative locations such as `phase_1_2/`, `phase_2/`, `data/` and `audit_20261201/data_reaudit/`; the staging command preserves them. No local username or installation path is required by this wrapper.

Obtain any missing inputs under the corresponding `project_relative_path` in `provenance/external_input_manifest.csv`. An `NR` source or incomplete landing page is a documented source limitation, not a usable automatic download. For an exact direct link, the optional downloader accepts an explicit input ID and verifies the historical SHA256. Current upstream bytes have not all been remotely checked during packaging. Changed bytes are rejected; they are not substituted.

Required external resources include MCP-counter source/signatures, xCell source/reference data, EPIC, and MSigDB2025.1.Hs Hallmark/Reactome symbol GMTs. Original package versions are recorded in `environment/`. The code uses survival, splines, mice, fgsea, BiocParallel, uwot and irlba where applicable; Python scientific components include numpy, pandas, scipy, statsmodels and openpyxl for the historical Hugo XLSX input. Access and licensing conditions are inherited from each resource. No installed package binaries or proprietary fonts are bundled.

## Method sequence and reference scripts

1. `phase_1_2/core_analysis.R`: patient-selection rules, locked scores, common-set Cox models and PH tests; produces `tcga_locked.rds/csv`.
2. `phase_1_2/prepare_hugo.py` and `prepare_external.py`: expression mapping/normalization; then `immune_gsea.R` for external immune estimates and enrichment.
3. `phase_1_2/sc_analysis.py`, `sc_identity_review.py`, `sc_embedding.R`: cell metadata, compartment results, name-flag sensitivity and the historical embedding. The embedding script also contains legacy diagnostic plotting; those plots are not the approved manuscript figures. Frozen coordinates supplied in `data/phase211` are authoritative for display reproduction.
4. `phase_1_2/clinical_response.py`: the exact original baseline Logistic analysis section, with unused RDKit imports and the unrelated docking section removed. The included baseline tables are frozen derived public-cohort inputs; their original export provenance has the limits recorded in the input manifest.
5. `phase_1_2/hugo_sensitivity.py`, `sensitivity_clinical.R`, `ph_sensitivity.R`, `adjusted_external_immune.R`, `external_cholesterol.py`: the retained normalization, missingness, partial-correlation, time-interaction and external score checks. CNA-only sections are excluded from scope-limited extracts.
6. `phase_2/prepare_tcga.py`, `epic_diagnostics.R`, `tcga_full_analysis.R`, `external_CI.R`, `external_all_CI.R`, `sc_prepare.py`, `tissue_review.R`, `tissue_raw_check.py`, `tissue_descriptive.py`, `freeze_plotdata.py`: full-matrix matching, immune/GSEA analyses, external CI calculations, corrected labels, tissue-context review and result-ID export. `fetch_tcga.py` and `fetch_xcell.py` record historical fetch mechanisms; downloaded bytes still require checksum review.

This is a dependency-ordered method map, not a claim that executing only this list will restore every external resource automatically. Read `provenance/reference_code_dependencies.csv` for literal input paths and missing/staged status. Some paths are constructed dynamically and cannot be exhaustively resolved by static inspection. Historical RDS inputs for optional tissue mapping and custom clinical joins may require manual reconstruction from the included original/project-derived inputs and recorded source materials. These gaps are retained; no input is synthesized to close them.

## Frozen results and interpretation

The 18 component tables in `results/` correspond to S1-S7 and retain full result IDs, numbers and limitations. Inference families and original missing values are preserved. `source_copy_manifest.csv` distinguishes exact copies from explicit code adaptations. No unsupported pooled survival/response claim, IHC experiment, CNA mechanism or docking result is added to the formal evidence here.

An independent full raw-data replay remains unverified in this public release. A successful frozen-data plotting run must not be described as a successful raw-data statistical reanalysis.
