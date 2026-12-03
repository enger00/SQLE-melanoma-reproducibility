# Software and installation

This replay used R 4.6.1 and Python 3.14 on Windows. Exact installed package versions are in R_versions.csv and python_packages.txt. Analysis seeds remained 20261201. The original sequence of random draws was retained for GSEA and bootstrap inference.

Install the recorded survival, fgsea, BiocParallel and EPIC versions in a separate R library, and the recorded NumPy, SciPy, pandas, statsmodels and Excel-reading dependencies in a Python environment. Obtain MCP-counter and xCell source/reference resources identified by the recorded hashes. Obtain the Hallmark and Reactome MSigDB2025.1.Hs GMTs and verify their checksums before running.

replay/run_reproduction.py stages hash-matching historical inputs into independent_work before executing the old analysis blocks. It expects the documented project layout and local resources. This is a tested local replay, not a portable installation resolver or complete raw-sequencing pipeline. Do not replace unavailable historical versions with current downloads without recording a separate review.
