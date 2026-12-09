# EndoMitoPort

Donor-aware benchmark of endothelial mitochondrial transcriptomic modules across public single-cell and single-nucleus cohorts. Version 1.0.0.

The repository contains the complete analysis code, prespecified configuration files, frozen gene-module definitions, package versions and the scripts that reproduce the tables and figures of the manuscript.

## Repository layout

| Directory | Contents |
|---|---|
| `scripts/` | All R and Python scripts: public-data download and checksum auditing, single-cell preprocessing, endothelial cell identification and auditing, module scoring, donor-level pseudobulk aggregation, portability and reliability benchmarks, unsupervised model comparison (PCA, NMF and module-score reconstruction), negative-control and projection analyses, figure rendering and manuscript/number validation. |
| `gene-modules/` | Frozen module library v1.0.0 in four synchronized formats (`modules-v1.0.0.gmt`, `.csv`, `.json`, `frozen_module_members_v1.csv`), the source register (`module_sources_v1.csv`), the overlap audit (`module_overlap_audit_v1.csv`), the freeze validation record (`freeze_validation_v1.json`) and the frozen-module readme. |
| `protocol/` | Prespecified analysis configuration (`analysis-config.yaml`: random seed, donor-level splitting with 60/20/20 partitions and leave-one-donor-out for small cohorts), frozen cohort roles, per-cohort freeze records (JSON), the study charter, the donor-aware portability checklist and the full run manifest (`run-manifest.csv`). |
| `data-catalog/` | Dataset inventory with GEO accession links, processed-file URLs, donor counts, cohort roles and per-file SHA256 download manifest (`file-manifest.csv`), exclusion register, search strategies and quality scoring. |
| `metadata/` | Sample-to-donor mapping (`samples.csv`, with the biological-independence flag for every library) and the metadata dictionary. |
| `environment/` | Environment audit: interpreter versions (Python 3.13.13, R 4.4.1, Git 2.45.2), package availability at audit time and the recommended package stacks for Python (scanpy, anndata, scvi-tools, decoupler, muon, squidpy, pandas, numpy, scipy, scikit-learn, statsmodels) and R (edgeR, limma, DESeq2, muscat, dreamlet, metafor, variancePartition, fgsea, Seurat, SingleCellExperiment). |
| `reports/` | Figure-by-figure source-data guide, independent diagnostic figure guide and the reporting-checklist mapping. |

## Reproducing the analysis

1. Install Python 3.13 and R 4.4 (or later), then the package stacks listed in `environment/README.md`.
2. Download the public GEO data with `scripts/download_public_file.py` (records cohort, URL, size and SHA256 in `data-catalog/file-manifest.csv`) and audit the downloads with `scripts/audit_downloaded_data.py`.
3. Follow the stages in order with the parameters in `protocol/analysis-config.yaml`; the stage map with per-step artifacts and verification status is `protocol/run-manifest.csv`.
4. Reproduce the final tables, figures and manuscript artifacts in one step:

   ```bash
   python scripts/reproduce_delivery.py --with-analyses
   ```

   This reruns the stage-4 reliability benchmark (`scripts/benchmark_module_reliability.R`) and the stage-5 unsupervised model benchmark (`scripts/benchmark_unsupervised_models.R`), rebuilds the manuscripts, renders the benchmark figures and the study-flow figure, and runs the number-validation and checkpoint-validation scripts.

5. Validate the delivered numbers at any time with `scripts/validate_manuscript_numbers.py`, `scripts/validate_submission_manuscript.py` and `scripts/validate_benchmark_checkpoints.py`.

Every figure's source-data table is documented in `reports/figure-source-data-guide.md`.

## Module library

The 16 planned biological classes are expanded into 19 direction-explicit scoring modules (for example, ROS generation versus ROS detoxification, procoagulant activation versus antithrombotic protection) so that opposing processes are scored separately rather than averaged. Each module row carries the gene list, expected direction, evidence type, source URLs or DOIs and the interpretation boundaries. Members were frozen before outcome analysis; `freeze_validation_v1.json` records the freeze check.

## Data availability

All cohorts analyzed are public GEO datasets; accession numbers, donor counts, roles and processed-file URLs are in `data-catalog/datasets.csv`.

## License

Released under the MIT License (see `LICENSE`).
