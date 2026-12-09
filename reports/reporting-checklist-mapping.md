# Reporting checklist mapping

## Scope

This mapping adapts the minimum-information principles of the minSCe reporting guidelines for a secondary public-data, donor-aware single-cell computational benchmark. TRIPOD and TRIPOD+AI are not treated as governing checklists because this study does not develop a clinical prediction model. The unsupervised reconstruction analysis is reported with analogous transparency for data partitioning, preprocessing, hyperparameter selection and external evaluation.

Reference guideline:

- Füllgrabe A, George N, Green M, et al. Guidelines for reporting single-cell RNA-seq experiments. Nature Biotechnology. 2020;38:1384–1386. doi:10.1038/s41587-020-00744-z.

## Study identification and design

| Item | Status | Location or action |
|---|---|---|
| State the scientific question | Complete | Abstract; Introduction; `protocol/research-charter.md` |
| Distinguish discovery, replication and cross-etiology roles | Complete | Methods; `data-catalog/frozen-cohort-roles.csv` |
| Identify independent biological units | Complete | Methods: donor is the minimum independent unit |
| Describe prospective freezing and hypothesis downgrade | Complete | Methods; Results; stage checkpoints |
| State prohibited causal and organelle-level claims | Complete | Methods; Discussion; `protocol/research-charter.md` |

## Public dataset provenance

| Item | Status | Location or action |
|---|---|---|
| Repository accession | Complete | `data-catalog/datasets.csv` |
| Disease, organ and vascular bed | Complete | `data-catalog/datasets.csv` |
| Assay type | Complete | `data-catalog/datasets.csv` |
| Case and control donor counts | Complete | `data-catalog/datasets.csv`; Methods |
| Download URL and access status | Complete | `data-catalog/datasets.csv` |
| Download integrity and checksum | Complete | `results/download-audit.json` |
| Original cohort publication citation | In progress | Add verified citations from the cohort-publication mapping |
| Donor and sample metadata | Complete where public | `metadata/`; cohort-specific result folders |
| Explain unusable donor provenance | Complete | GSE131778 boundary in Methods and Results |

## Cell-level preprocessing

| Item | Status | Location or action |
|---|---|---|
| Input matrix type | Complete | Methods; dataset catalog and preprocessing scripts |
| Gene, count and mitochondrial-fraction thresholds | Complete | Methods |
| Explain interpretation of mitochondrial transcript fraction | Complete | Methods and claim boundary |
| Endothelial positive and exclusion markers | Complete | Methods; frozen annotation protocol |
| Report donor-level endothelial cell counts | Complete | cohort-specific coverage CSV files |
| Retain failed permissive gate | Complete | Results and audit folders |
| Report low-coverage donors and thresholds | Complete | Methods and Results |

## Annotation and integration

| Item | Status | Location or action |
|---|---|---|
| Normalization and variable-feature strategy | Complete | Methods |
| Dimensionality reduction and component count | Complete | Methods |
| Integration method and grouping variable | Complete | Methods: Harmony by donor |
| Restrict corrected values to annotation | Complete | Methods |
| Clustering resolutions and selected resolution | Complete | Methods |
| Cluster stability metric | Complete | Methods |
| Donor dominance audit | Complete | Results |
| Cell-type marker sets and confidence | Complete | frozen annotation protocol and Methods |
| Separate identity from activation | Complete | Methods |

## Module representation

| Item | Status | Location or action |
|---|---|---|
| Freeze module membership before outcome testing | Complete | `gene-modules/`; Methods |
| Report module count and unique genes | Complete | Methods and Results |
| Cite module source databases and literature | In progress | Add verified database and mechanistic references |
| Separate opposing biological directions | Complete | Methods |
| Audit shared genes | Complete | reliability results |
| Report module coverage | Complete | cohort-specific scoring results |
| Compare scoring methods | Complete | reliability benchmark |
| State that scores are transcriptomic proxies | Complete | Abstract, Methods and Discussion |

## Statistical analysis

| Item | Status | Location or action |
|---|---|---|
| Use donor-level pseudobulk | Complete | Methods |
| Preserve paired donor structure | Complete | GSE159677 analysis |
| Report effect-size estimator | Complete | Methods: Hedges g or paired difference |
| Describe multiple-testing correction | Complete | Methods |
| Bootstrap donors rather than cells | Complete | Methods |
| Perform donor and gene influence analysis | Complete | reliability benchmark |
| Report small-cohort limitations | Complete | Limitations |

## External validation and negative controls

| Item | Status | Location or action |
|---|---|---|
| Keep replication data untouched | Complete | frozen GSE210248 protocol |
| Preserve feature and threshold definitions | Complete | Methods |
| Report direction concordance and vector correlation | Complete | Results |
| Distinguish replication from cross-etiology testing | Complete | Methods and Results |
| Match random modules by expression | Complete | Methods and Results |
| Preserve pairing in label permutations | Complete | Methods and Results |
| Block donor-unresolved data from inference | Complete | GSE131778 boundary |

## Unsupervised modeling

| Item | Status | Location or action |
|---|---|---|
| Define model input and sample count | Complete | Methods and Results |
| Use complete external cohort holdout | Complete | Methods |
| Fit scaling only on training data | Complete | Methods and frozen protocol |
| Select rank only within training donors | Complete | Methods |
| Report candidate hyperparameters | Complete | ranks 1–6 |
| Compare simple baseline | Complete | training mean and PCA |
| Compare matched random features | Complete | 500 random subspaces per fold |
| Define primary and supportive metrics | Complete | Methods |
| Preserve primary endpoint after observing results | Complete | Results |
| Avoid disease-classifier interpretation | Complete | Methods and Discussion |

## Reproducibility and availability

| Item | Status | Location or action |
|---|---|---|
| Record software and versions | Complete | Methods; session-info files |
| Record random seed | Complete | seed 260803 |
| Provide analysis scripts | Complete | `scripts/` |
| Provide structured source data | Complete | `results/` and figure guide |
| Provide editable figures | Complete | SVG and PDF files |
| Provide file digests | Complete | `results/delivery/artifact-manifest.csv` |
| Validate manuscript numbers | Complete | `results/delivery/manuscript-number-validation.json` |
| Provide repository release DOI or URL | Pending | Required after repository deposition |

## Ethics and declarations

| Item | Status | Location or action |
|---|---|---|
| Explain use of public de-identified data | Needs explicit sentence | Add after journal selection if required |
| Funding statement | Complete | No specific grant statement |
| Competing interests | Complete | No competing interests statement |
| Author contributions | Pending user input | Requires confirmed author roles |
| Affiliations and corresponding author | Pending user input | Requires confirmed names and institutions |
| Acknowledgements | Pending user input | Requires project-specific information |

## Submission-critical open items

1. Insert verified literature and cohort-publication citations.
2. Select a target journal and apply its article-type limits.
3. Add author names, affiliations, ORCID identifiers and contributions.
4. Deposit code and portable outputs in a public repository and add a persistent URL or DOI.
5. Complete journal-specific editorial, ethics and data-availability forms.
