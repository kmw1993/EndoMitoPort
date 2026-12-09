# Reproducible environment

Environment audit date: 2026-08-03

Detected:

- Python 3.13.13
- R 4.4.1
- Git 2.45.2.windows.1
- Python packages available: pandas, numpy, scikit-learn
- Python package absent at audit: scanpy

The first milestone intentionally avoids installing large analysis stacks or downloading large matrices before cohort roles are frozen. Later execution should use a dedicated locked environment rather than the global interpreter.

Recommended environments:

- Python: scanpy, anndata, scvi-tools, decoupler, muon, spatialdata, squidpy, pandas, numpy, scipy, scikit-learn, statsmodels, pyarrow.
- R: edgeR, limma, DESeq2, muscat, dreamlet, metafor, variancePartition, coloc, TwoSampleMR, fgsea, Seurat, SingleCellExperiment.

Every data file must be recorded in `data-catalog/file-manifest.csv` with SHA256. Every script must write its parameters, timestamp, git commit when available, and software versions to `logs/`.
