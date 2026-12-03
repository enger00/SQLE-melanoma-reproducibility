# Current V27.1 figure legends

Figure 1. SQLE expression is associated with cholesterol-biosynthesis transcriptional programs across melanoma cohorts.

a, Study design and parallel analysis framework. TCGA contains 443 expression specimens from 441 selected patients. Expression associations and GSEA use 441 patients, complete covariate-adjusted correlations use 384, and common-set Cox models use 382 with 189 events. These are overlapping, parallel analysis populations, not successive exclusions. External bulk and single-cell sources and exploratory clinical analyses are shown for context. The New-derived component is an exploratory comparison set (Supplementary Table S1a).

b, SQLE expression and the SQLE-excluded cholesterol score in all 441 selected TCGA patients. The score is the mean of within-cohort gene z-scores. The red ordinary least-squares line is descriptive. The annotated Spearman correlation has a percentile 95% CI from 2,000 patient bootstrap resamples. Nominal P and BH q retain their original testing family.

c, Spearman correlations in TCGA, GSE65904 and GSE54467, with sample sizes, bootstrap 95% CIs, P and BH q. The dashed reference is zero. External specimens retain the donor-linkage limitations described in Methods.

d, Primary-priority, metastatic-priority and exclusion-of-repeated-patient selection rules (441, 441 and 439 patients), and the separate 384-patient clinical-plus-purity-adjusted partial Spearman estimate. Covariates are age, sex, stage, sample type and purity. All CIs use the recorded bootstrap procedure. Selection-rule and adjusted estimates use different analysis sets. The SQLE-including 16-gene score is supplementary.

Figure 2. Context-dependent associations between SQLE and the immune microenvironment

a, Crude Spearman and partial Spearman correlations of SQLE with immune and checkpoint signatures in the same 384 TCGA patients. Models adjust for ABSOLUTE purity alone or for purity, age, sex, pathological stage and primary/metastatic sample type. Bars are approximate Fisher-z 95% CIs; the dashed line denotes zero.

b, MCP-counter and xCell estimates in the same 384 patients, adjusted for clinical covariates and purity. Algorithm-specific scores are not observed cell counts or comparable absolute fractions. Monocytic lineage and macrophages retain distinct definitions.

c, External Spearman correlations; * denotes BH q < 0.05 within the cohort/algorithm/model family. The blue–white–red scale is centered on zero; grey NA denotes a population not returned by that method. MCP-counter includes 214 GSE65904 specimens and 25 baseline Hugo patients; EPIC includes 22 converged Hugo fits. Three non-converged fits are documented in Supplementary Table S3. Fibroblasts and CAFs retain method-specific definitions.

d, CD8 T-cell and NK-cell partial correlations with 95% CIs. TCGA adjusts for clinical covariates and purity; GSE65904 adjusts for age, sex, tumor stage and tissue type in 191 complete cases; Hugo adjusts for age and sex. External purity is unavailable. TCGA CIs use the Fisher approximation; external CIs use 2,000-unit bootstrap percentiles. Vertical offsets separate estimates only.

e, Continuous-SQLE GSEA using MSigDB 2025.1.Hs; H and R denote Hallmark and Reactome. Color and plus/minus signs encode NES direction; bubble area represents −log10(BH q), not nominal P. “ns” denotes q >= 0.05. All twelve cohort–pathway combinations are shown, including opposite-direction and non-significant Hugo findings. Cohort sizes are 441, 214 and 25 for TCGA, GSE65904 and Hugo, respectively. SQLE was excluded from ranking. BH correction covers each cohort’s full tested gene-set family; complete P/q values and result identifiers are in Supplementary Table S4.

Displayed numerical labels are rounded; full-precision values are preserved in the accompanying result tables.

Figure 3. Single-cell mapping of SQLE expression across malignant, stromal and immune cell populations.

a–d, Cell-type annotations and SQLE expression on identical UMAP coordinates within GSE72056 (A, B; 4,645 cells) and GSE115978 New-derived samples (C, D; 2,987 cells). All cells are retained, including 416 unclassified non-malignant and 132 unresolved-status discovery cells. Coordinates and relative positions were unchanged. The New-derived maps contain 17 source sample labels, including repeat sampling documented in the source clinical records.

Zero-expression cells are light grey (#E3E5E7); non-zero expression follows the numerical purple scale, with higher values drawn last. Units are log2(TPM/10 + 1) and RSEM-derived log1p(CPM), respectively. Dataset-specific scales do not permit direct comparison of absolute expression.

e, SQLE, HMGCR, FDFT1, LSS and DHCR24. Dot area represents the percentage of cells with expression > 0; color represents native-scale mean expression. SQLE is emphasized. Blank rows indicate annotation categories absent from that dataset, not imputed zeros. The complete eight-gene DotPlot is Supplementary Figure S4.

f, All eligible paired compartment summaries with at least 10 cells per compartment: 10 discovery tumors and 8 New-derived samples. Comparators are annotated T cells in GSE72056 and CD8+ T cells in New-derived samples. Lines join the same tumor/sample; coral circles denote malignant cells and blue triangles the comparator. Seven of eight New-derived contrasts were positive; Mel103 had the opposite direction. The eight New-derived labels map to distinct source-assigned donor identifiers and exclude the documented shared Mel75 donor. Each paired observation represents one tumor/sample.

Delta is the median malignant-minus-comparator detection difference in percentage points: 36.8 (bootstrap 95% CI 22.2–52.1) and 16.4 (9.74–20.6), respectively. P values use two-sided paired Wilcoxon signed-rank tests; BH q retains the 18 dataset/metric/threshold-test family. Median bootstrap CIs and Wilcoxon tests address different estimands. Labels are rounded; full-precision values and every pair are retained in Supplementary Table S5.

The 15-gene program comparison is in Supplementary Figure S3. The New-derived result remains non-significant (P = 0.109375; BH q = 0.138557).

Figure 4. Exploratory associations of SQLE expression with survival and anti-PD-1 response.

a, Four frozen continuous-SQLE Cox models in exactly 382 TCGA patients with 189 events: unadjusted; clinical; clinical plus purity; and clinical, purity and immune-score adjustment. Clinical covariates are age, sex, pathological stage and primary/metastatic sample type. Points and intervals show the HR per expression SD and 95% CI on a logarithmic axis; the dashed reference is HR=1. P and original BH q are retained. The supplied survival endpoint and unresolved diagnosis-to-biopsy timing limit clinical interpretation.

b, Baseline continuous-SQLE single-exposure logistic models in Riaz, Hugo and Liu, with 49/25/115 patients and 10/13/46 responses, respectively. Points and intervals show OR per cohort-specific expression SD and Wald 95% CI on a logarithmic axis; the dashed reference is OR=1. Cohort-specific normalization and baseline exclusions are defined in Methods. P and q are original frozen values. The Hugo FPKM sensitivity is retained in Supplementary Figure S6C. These are exploratory treated-cohort associations, not a validated predictive biomarker or evidence of independent prognostic utility; no pooled HR or OR is displayed.
