# SQLE expression and cholesterol-biosynthesis programs in melanoma

Reproducibility materials for an **unpublished manuscript** by Qin Wu, Zhaohui Deng and Yun Yi. No journal acceptance, article DOI, public repository URL or dataset DOI is claimed by this local release. Prepared 2026-12-02.

The study examines SQLE-associated cholesterol-biosynthesis transcriptional features, context-dependent immune associations and single-cell expression mapping. Clinical associations are exploratory. This repository does not establish a causal immune mechanism, independent prognostic value, treatment prediction or terbinafine efficacy.

## What is included

- `data/`: frozen plotting inputs, real patient/sample observations, cell annotations and UMAP coordinates. `phase211` and `phase32` identify the original plotting stages, not separate biological cohorts.
- `results/`: all 18 component CSVs underlying Supplementary Tables S1-S7, complete immune/GSEA result families and result-ID traceability.
- `figures/`: approved original main and supplementary figure exports. These files are unchanged copies, not new analyses.
- `code/analysis/`: the relevant historical R/Python methods and explicitly documented scope-limited extracts. These scripts are reference analysis code; they are not executed by the plotting runner.
- `code/original_plotting/`: complete original R plotting source. `code/plotting/` contains documented portability/export adapters.
- `inputs/analysis_ready/`: small frozen public-cohort inputs and derived score/algorithm matrices.
- `provenance/`: source-copy hashes, external input locations and versions, panel/result mappings and adapter changes.
- `environment/`: recorded original R/Python environments. See also `environment/plotting_requirements.R`.
- `docs/`: methods, limitations, analysis replay instructions, figure legends and GitHub upload guidance.

## Quick checks

Use Python 3.11 or later. The verification/staging commands use only its standard library.

```sh
python run.py verify
```

This checks frozen hashes, patient/cell counts, annotation retention, score membership, complete displayed GSEA combinations and the retained New-derived negative result. It does **not** refit any statistical model or certify patient independence.

## Reproduce figures from the frozen results

Use R with the packages listed in `environment/plotting_requirements.R`. Arial must be installed by the user; fonts are not bundled or silently substituted. R 4.6.1 was used for the approved figures; historical package versions are recorded in `environment/`.

```sh
python run.py figures --pdf-only --out outputs/pdf_check
python run.py figures --out outputs/full_exports
```

If Rscript is not on PATH, pass its executable as `--rscript "/path/to/Rscript"` or set `RSCRIPT`. Each command requires a new output directory. It stages immutable data into that directory and constructs the original R plotting objects. `--pdf-only` exports vector PDFs; the full command also exports SVG, 600 dpi PNG and LZW TIFF. Main Figure 3 contains A-F; the cholesterol comparison is supplementary. The runner never calculates a new UMAP or correlation/Cox/Logistic/GSEA result. Figure1's fitted line is descriptive ordinary least squares, retained from the approved display; its annotation remains the frozen Spearman result.

Outputs will differ in PDF metadata and may differ in font/device rendering across environments. Only the files in `figures/` are the approved publication artwork. Newly reproduced plots are written elsewhere and do not replace them. The packaging-stage test coverage and limits are documented in `quality/REPRODUCIBILITY_REPORT.md`.

## Inspect or replay the historical statistical analysis

```sh
python run.py prepare-analysis-workspace --out outputs/reference_workspace
```

This stages the historical code and included small inputs **without running any inference**. Read `docs/ANALYSIS_REPLAY.md` before attempting analysis. Full raw-data statistical replay was not performed during this packaging task. Large inputs, signature resources, third-party dependencies and some historically incomplete source versions must be obtained separately. It is not an independently validated one-command raw-data-to-manuscript pipeline.

`provenance/external_input_manifest.csv` records 29 original/core inputs, their expected SHA256, historical source information, and which small inputs are included. `scripts/fetch_external_input.py` permits an explicit single-file download only where an exact HTTPS download URL is recorded. It rejects changed bytes and does not guess missing inputs. MSigDB2025.1.Hs gene sets are not redistributed; obtain them under the original access terms and compare their recorded hashes.

## Scientific boundaries

The primary score has 15 genes and excludes SQLE. TCGA analysis populations are parallel: 441 expression patients, 384 complete adjusted-correlation patients, and 382 common-set Cox patients with 189 events. The New-derived samples are candidate/exploratory validation, not verified independent patients. Discovery compares malignant cells with annotated T cells; New-derived compares malignant cells with CD8+ T cells. Tumor/sample units, not individual cells, support paired inference. The New-derived cholesterol comparison remains non-significant (P=0.109375; BH q=0.138557). Opposite-direction and non-significant immune/GSEA findings are retained.

## Rights, citation and disclosure

See `RIGHTS_AND_REUSE.md`: the authors selected public inspection **without granting an additional code reuse license**. No MIT license has been applied. Third-party datasets and software retain their original rights and conditions. `CITATION.cff` provides author/title metadata but contains no invented DOI or URL.

OpenAI Codex assisted with packaging, code adapters, documentation and checks. Statistical results and approved figure sources were not altered. The supplied code and checks do not replace author review of methods, data provenance and interpretation. No manuscript Word, ethics approval, funding application, signatures, internal correspondence or unverified histological image is included.
