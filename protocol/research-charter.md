# Research charter

Version: 1.0.0  
Frozen: 2026-08-03  
Status: prospective computational protocol

## Primary question

Do reproducible endothelial mitochondrial stress states exist across human cardiovascular diseases, and are they consistently coupled to endothelial barrier failure, inflammation, or procoagulant programs across independent donors, cohorts, platforms, vascular beds, and spatial pathological niches?

## Scope

Primary disease contexts are human atherosclerosis, ischemic myocardial disease, heart failure, and pulmonary arterial hypertension. The project uses public single-cell or single-nucleus transcriptomics, spatial omics, human genetics, and real perturbation resources. Analyses use human primary tissues for biological discovery; cultured cells may only support perturbation-direction validation.

## Primary endpoints

1. At least one frozen endothelial mitochondrial state is reproduced in two independent cohorts and is directionally consistent across at least three disease contexts or two vascular beds.
2. The state is not explained by donor quality, mitochondrial transcript fraction, platform, batch, or cell abundance.
3. The state is spatially enriched in a prespecified pathological niche using a formal spatial null model.
4. At least one regulator has convergent state-network, real-perturbation, and human-genetic support without evidence of broad mitochondrial shutdown or generic cytotoxicity.

## Secondary endpoints

- Disease-specific and vascular-bed-specific state branches.
- A minimal frozen state-mapping panel.
- Nuclear-mitochondrial coordination and mtDNA innate-immune coupling.
- Drug signatures predicted to reverse harmful states across contexts.

## Evidence vocabulary

- Discovery: unsupervised program or candidate generation.
- Association: statistical covariation without causal interpretation.
- Prediction: performance in donors not used for training or selection.
- Causal support: convergent genetics, temporality, negative controls, or quasi-experimental evidence.
- Experimental causality: intervention plus rescue/epistasis in a biological system. This public-data study cannot claim experimental causality unless an included external experiment directly provides it for the same mechanism and context.

## Claims permitted

- A reproducible endothelial mitochondrial stress state was discovered or validated.
- The state is associated with barrier, inflammatory, or procoagulant programs.
- The state is enriched in a defined spatial pathological niche.
- A candidate has convergent computational, perturbational, or human-genetic support.
- A virtual perturbation predicts a state shift.

## Claims prohibited

- Direct proof of endothelial mitoxyperiosis or mitoxyperilysis.
- Direct proof of mitochondria-plasma membrane contact or local membrane oxidation from transcriptomic spots or cells.
- Endothelial origin of circulating mtDNA without source-resolved evidence.
- Experimental causality from virtual knockout, trajectory, MR, docking, or signature reversal.
- Therapeutic efficacy from computational drug prioritization.

## Statistical unit and leakage policy

The donor is the minimum independent unit. All cells, nuclei, sections, regions, time points, and technical replicates from a donor remain in one split. Feature selection, normalization estimates, integration parameters, state number, state genes, weights, medoids, thresholds, imputation, and model choice are learned only in training data and frozen before testing. External cohorts are never used to select models or thresholds.

## Continue criteria

Proceed with the cross-disease design only if at least three disease contexts have donor-resolved single-cell or single-nucleus data, at least two disease contexts have independent replication cohorts, and at least one spatial dataset is accessible. A primary state must satisfy the primary endpoints above.

## Downgrade rules

- If a state replicates only across arterial and cardiac microvascular beds, retitle as a vascular-bed comparative study.
- If a state is stable only within one disease, retitle as a disease-specific endothelial mitochondrial study.
- If no state survives donor-level and negative-control analyses, stop state claims and publish only a benchmark/resource if independently valuable.
- If real perturbation support is absent, virtual perturbation remains exploratory and is excluded from the title and main causal narrative.

## Prespecified analysis hierarchy

Donor-level pseudobulk is primary. Cell-level mixed models are supportive. Cross-cohort synthesis uses random-effects meta-analysis. Trajectory and velocity are directional models only. Spatial claims require structure-preserving null models. Genetics requires colocalization before shared-causal-variant language.

## Declarations

Funding: This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.

Competing interests: The authors declare no competing interests.
