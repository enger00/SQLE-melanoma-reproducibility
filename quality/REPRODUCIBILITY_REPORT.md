# Reproducibility checks — 2026-12-02

## Program integrity checks

All 258 selected source copies/adaptations were checked against their recorded source hashes. Original source files are unchanged. Frozen input copies remain byte-identical; original/adapted code is explicitly distinguished. All Python source parses without execution. Files are below the GitHub browser single-file limit; upload batches are provided.

An independent R PDF-only export test succeeded and created 39 PDFs, including standalone panels, using the public entry point. 123 staged CSV inputs match their frozen originals. An initial wrapper failure (nested input directory not recursively copied) was fixed in the wrapper only; the successful attempt and environment are recorded. Approved artwork in figures/ was not overwritten. Render-time warnings are retained in smoke logs.

## Scientific evidence retention checks

The verify command checks the actual 441-patient scatter, 4,645/2,987 frozen cell maps and annotations, 416 unclassified discovery cells, SQLE-excluded primary15 definition, all 12 displayed GSEA combinations including uncertain/opposite results, and the New-derived negative program comparison. These are stored-evidence retention checks, not new hypothesis tests, independent patient validation, causal proof or a fresh audit of every raw-data transformation.

## Limits and unfinished work

Full raw-data inferential replay was not run. Some input origins are incomplete, historical versions are NR, third-party gene-set/package resources require separate access, and dynamic input dependencies need manual inspection. The 600-dpi full-device export branch was retained from the approved code but not rerun during packaging; delivered approved PNG/TIFF/SVG/PDF artwork is unchanged. Cross-platform rendering has not been tested. Arial is required; no proprietary font is bundled.

No code reuse license was granted, per author instruction. No manuscript, ethics approval, funding application, private correspondence or unverified histology is included. The automated file/pattern checks are not legal, institutional, ethics or comprehensive privacy certification. No remote repository was created or published and no DOI is claimed.

## Release integrity

FILE_MANIFEST.csv lists repository-relative paths, sizes and SHA256; SHA256SUMS.txt includes that manifest and excludes itself. The manifest excludes itself and SHA256SUMS.txt to avoid circular hashes. outputs/ and cache files are never part of this release. Source scientific IDs and numerical CSV fields are not rewritten. New wrapper/source-generation code and metadata do not alter frozen estimates.

Subsequent replay is documented in root CORE_STATISTICAL_REPLAY.md and replay/. Upstream reconstruction remains incomplete.
