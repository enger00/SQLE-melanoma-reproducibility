# Data interpretation

Column names and native numeric values in frozen CSVs are unchanged. `provenance/csv_schema_inventory.csv` lists exact headers and row counts. `results/S2a_cholesterol_genes.csv` and `data/gene_set_locked.csv` identify the SQLE-excluded primary 15-gene program; the 16-gene score is sensitivity-only.

- `data/phase32/Figure01_B_patient_points.csv`: 441 actual selected TCGA patients. `sqle_log2_RSEM1` is log2(RSEM+1); `chol15` is the mean of within-cohort gene z-scores. It is not cholesterol concentration or enzyme activity.
- `TCGA_441_locked.csv` and `inputs/analysis_ready/phase_1_2/results/tcga_locked.csv`: patient/sample and covariate records. Analysis populations overlap in parallel; do not interpret them as a single sequential exclusion chain.
- `data/phase211/GSE72056_plot_cells.csv`: 4,645 cells, stored normalized expression log2(TPM/10+1). `UMAP1/UMAP2` are actual frozen embedding coordinates. Labels include unclassified non-malignant and unresolved-status cells.
- `data/phase211/GSE115978_New_plot_cells.csv`: 2,987 New-derived cells, SQLE expressed on log1p(CPM) derived from RSEM counts. Do not directly compare absolute intensity with discovery expression. Sample labels are not verified independent donors.
- `Figure03_F_panel_data.csv`: paired detection fractions on native 0-1 scale; the display converts these to percentages. The stored effect/CI is a fraction; the approved display expresses the difference in percentage points. Each tumor/sample supplies one pair.
- `Figure03_G_panel_data.csv`: paired 15-gene program values on each dataset's native normalized scale. Discovery comparator is annotated T cells; New-derived comparator is CD8+ T cells. Original legacy filename G refers to the former panel designation, not a restored main Figure3G.
- `Figure03_E.csv`: mean expression and detection percentage for eight frozen genes; the main plot shows the fixed five-gene subset and S4 retains all eight. It is a descriptive pooled-cell summary, not a cell-level significance test.
- `results/S3*.csv`: algorithm-specific immune estimates/results. MCP-counter scores, xCell enrichments and EPIC fractions are not interchangeable quantities. Fibroblasts are not automatically CAFs, and monocytic lineage is not automatically macrophages.
- `results/S4_complete_GSEA.csv`: complete frozen enrichment families including non-estimable outputs; SQLE was excluded from frozen ranking vectors. NES is enrichment direction/strength, not a correlation. P and BH q retain original cohort test families.
- `results/S5*.csv`: threshold/name-flag/compartment sensitivity results and all paired observations. A name flag is not proof of donor duplication. The native expression scales are not pooled.
- `results/S6*.csv`: exploratory Cox, baseline-response, missingness/time-interaction and PH results. Cox uses HR per expression SD; baseline response uses OR per cohort-specific expression SD. Clinical models are not a validated predictor or treatment-interaction analysis. NR/blank values are retained and not filled.
- `results/S7_optional_tissue_context.csv`: public bulk tissue-category comparisons, not newly collected histology or tumor-cell-specific expression validation.

`result_id`, `source_record` and source-table references identify frozen estimates. A missing CI, P, q, sample count or donor mapping stays missing. The verify command checks retained files and selected invariants, not the biological validity of every association.
