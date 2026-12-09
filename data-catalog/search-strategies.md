# Reproducible data search strategy

Search date: 2026-08-03

## Repositories

NCBI GEO/SRA/BioProject, EMBL-EBI ArrayExpress/BioStudies, Human Cell Atlas, CELLxGENE, Broad Single Cell Portal, Zenodo, GWAS Catalog, GTEx Portal, eQTL Catalogue, LINCS/CLUE and publication data-availability sections.

## Query families

Use each disease term with `(single cell OR single nucleus OR scRNA-seq OR snRNA-seq)` and separately with `(spatial transcriptomics OR spatial proteomics OR imaging mass cytometry)` plus `human`, `data`, and `accession`.

- Atherosclerosis: `atherosclerosis`, `carotid plaque`, `coronary artery`, `aorta`, `symptomatic plaque`.
- Ischemic heart: `myocardial infarction`, `ischemic cardiomyopathy`, `ischemic heart`, `infarct border zone`.
- Heart failure: `heart failure`, `HFpEF`, `HFrEF`, `dilated cardiomyopathy`, `failing heart`.
- Pulmonary vascular: `pulmonary arterial hypertension`, `pulmonary hypertension`, `pulmonary artery endothelial`.
- Perturbation: each candidate gene plus `CRISPR`, `Perturb-seq`, `knockdown`, `knockout`, `LINCS`, `L1000`, `endothelial`.
- Genetics: each outcome plus `GWAS summary statistics`; `artery eQTL`, `vascular eQTL`, `endothelial eQTL`, `single-cell eQTL`.

## Inclusion rules

Primary discovery/validation cohorts require human primary tissue, donor-resolved metadata, at least three independent donors per relevant group, accessible counts or a processed expression object, and sufficient endothelial representation. Cultured cells are excluded from primary state discovery but may validate perturbation direction. Adjacent tissue is not relabeled as a healthy donor control.

## Verification rule

An accession is marked `verified` only when opened at the repository or explicitly stated in the article data-availability section. Search snippets alone are insufficient. Donor count distinguishes biological donors from samples, libraries, regions and technical replicates. Uncertain values remain blank and receive a verification action rather than an inferred value.

## Search log

Initial verified queries identified GEO `GSE159677`, `GSE253903`, `GSE247238`, `GSE224273`, `GSE210248`, `GSE185479`; Broad Single Cell Portal `SCP1849`, `SCP1303`, `SCP3342`; HCA project `e9f36305-d857-44a3-93f0-df4e6007dc97`; and the Human Vascular Cell Atlas. Full decisions are in `datasets.csv` and `frozen-cohort-roles.csv`.
