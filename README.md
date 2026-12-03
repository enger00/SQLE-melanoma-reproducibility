# SQLE melanoma reproducibility materials

Public repository for an unpublished transcriptomic study by Qin Wu, Zhaohui Deng and Yun Yi.

Repository: https://github.com/enger00/SQLE-melanoma-reproducibility

Audited public baseline: bcbc2d2e318e43cfb1bc290154504a23adf60c19. v1.0.0 is the fixed release for this submission candidate. Its source identity is resolved by the release tag. The final submission candidate is V27.1 for Scientific Reports, Article.

The study examines SQLE-associated cholesterol biosynthesis transcriptional programs, context-dependent immune associations and single-cell expression mapping. The primary 15-gene score excludes SQLE. TCGA expression, adjusted correlation and Cox populations comprise 441, 384 and 382 patients, respectively.

## Reproducibility evidence

1. File integrity of the pinned public snapshot has been checked.
2. Frozen-data figure generation has been tested in the recorded Windows/R environment.
3. Core statistical models were re-executed locally using exact historical inputs. Numerical comparisons, model-family q values, CI and selection checks are documented in replay/core_reanalysis_comparison.csv. Several workflows begin at preserved annotation, selected-gene or clinical exports. Full upstream reconstruction remains incomplete. See REMAINING_GAPS.csv.

The original public commands remain python run.py verify and python run.py figures --pdf-only --out outputs/pdf_check. They verify files and reproduce frozen displays. The statistical replay is separately documented, including the local project layout it requires.

## Donor provenance and scope

The 17 New-derived labels include Mel129PA/PB from donor Mel129. Eight main paired labels map to eight distinct source donor identifiers and exclude the documented shared Mel75 donor. The GEO New Mel75 / publisher Mel75.1 alias remains qualified. DONOR_PROVENANCE.md details the source clinical table. New-derived remains an exploratory comparison. Detection differences were positive in seven of eight New-derived pairs, with Mel103 reversed. The New-derived program comparison remains non-significant (P=0.109375; BH q=0.138557).

## Sources, software and rights

SOURCE_INPUT_SHA256.csv records project-relative paths, available historical versions, public accessions/URLs and checksums. SOFTWARE_INSTALLATION.md and the recorded environments describe dependencies. Large matrices, clinical originals, licensed software/font resources and pathology images are outside this proposed repository patch.

Author-owned files in MIT_LICENSED_FILES.csv are licensed under MIT, as defined by LICENSE and LICENSING_SCOPE.md. THIRD_PARTY_RIGHTS.md describes upstream boundaries. Third-party data/software retain their own terms. No DOI or published article is claimed. Frozen results are preserved and all negative findings remain included.


## Core replay and journal figures

replay/core_reanalysis_comparison.csv contains 22,634 comparisons from ten successful commands. REMAINING_GAPS.csv preserves six upstream limitations and the Liu archive mismatch. replay/dependency_hash_checks.csv retains the unused xCell cache mismatch.

The executed analysis blocks are under replay/scripts/. replay/run_reproduction.py and replay/compare_results.py document the tested historical project layout. They require hashed external inputs and the original resource manifests. They are not a portable installation or raw-sequencing workflow. See replay/RUNNING.md.

figures/journal/ holds lower-case-panel journal variants. Original figures remain under figures/. Only panel tags and two letter-range annotations changed. Pixels outside those areas were identical. See replay/label_only_validation.csv.
