# Donor-aware portability checklist for endothelial mitochondrial state studies

Version 1.0

## A. Data provenance

- Report the number of independent donors, not only cells, libraries, sections or regions.
- Keep every library, region and technical replicate from one donor in the same analysis partition.
- Do not use a pooled processed matrix for donor-level inference unless every cell has a trustworthy donor identifier.
- Distinguish healthy controls, patient-matched adjacent tissue and alternative disease tissue.
- Freeze discovery, replication, cross-etiology and exploratory cohort roles before outcome analysis.

## B. Endothelial identity

- Audit permissive endothelial gates against leukocyte, fibroblast, mural and epithelial markers.
- Report endothelial cell counts for every donor.
- Prespecify a minimum donor-level endothelial-cell threshold.
- Separate blood vascular and lymphatic endothelial cells.
- Separate vascular identity from activation state; do not force every cluster into a mutually exclusive disease state.
- Quantify donor dominance in every cluster.
- Use batch or donor correction only for annotation or visualization when appropriate; estimate disease effects from uncorrected donor-level counts.
- Repeat primary findings under at least one independent cell-definition strategy.

## C. Module construction and scoring

- Construct gene modules from evidence external to the analysis cohorts.
- Freeze module members before testing disease effects.
- Split processes with opposing directions, such as ROS generation versus detoxification and procoagulant activation versus antithrombotic protection.
- Report module gene detection and coverage in every cohort.
- Audit overlapping genes explicitly.
- Compare at least one simple score with alternative scoring methods.
- Do not label a transcriptomic module as a direct measure of respiration, morphology, mtDNA release, mitophagy flux or cell death.

## D. Statistical units and uncertainty

- Use donor or donor-by-subtype pseudobulk as the primary inferential unit.
- Use paired models for matched regions.
- Bootstrap donors, not cells.
- Report effect sizes and confidence intervals, especially in cohorts with fewer than five donors per group.
- Perform leave-one-donor and leave-one-gene sensitivity analyses.
- Report whether effect direction changes after cell-gate refinement.
- Correct for multiple testing across all frozen modules.

## E. External validation

- Keep the external cohort completely out of feature selection, scaling, rank selection and threshold tuning.
- Report direction concordance and effect-rank correlation, not only significance.
- Do not redefine the state in the replication cohort.
- Treat a different disease etiology as cross-etiology testing, not equivalent replication.
- If the replication cohort lacks the original contrast, label projection as portability rather than disease-effect validation.
- Do not use cells as independent replicates when donor provenance is missing.

## F. Negative controls

- Compare state projection against expression-level-matched random gene modules.
- Use label permutation that preserves donor pairing and tissue structure.
- Perform module- and gene-deletion influence analyses.
- Compare learned low-dimensional bases with matched-rank random subspaces.
- Verify that apparent portability exceeds simple training-mean and principal-component baselines.

## G. Model complexity

- Select model rank only within training donors.
- Use complete cohort holdout when claiming cross-dataset portability.
- Compare PCA or another simple baseline before NMF, deep generative models or graph models.
- Evaluate full-vector reconstruction and module-specific correlation separately.
- Do not change the primary metric because another model wins a supportive metric.
- Avoid a disease classifier when donor numbers cannot support reliable held-out performance.
- Do not call latent factors biological states without independent replication and interpretable loadings.

## H. Claim ladder

### Transcriptomic measurement

Permitted when module coverage and scoring reliability are documented.

### Within-cohort association

Requires donor-level effects and uncertainty.

### External portability

Requires frozen mapping to a completely unseen cohort and matched negative controls.

### Human genetic support

Requires appropriate eQTL or QTL data, colocalization and alternative-gene assessment.

### Experimental causality

Requires biological intervention and appropriate rescue or epistasis. Virtual knockout, trajectory, MR and state reconstruction do not meet this standard.

### Organelle-level mechanism

Requires direct functional or spatial assays. Transcriptomic modules cannot prove mitochondrial cristae morphology, mitochondria-plasma membrane contact, local lipid oxidation, mtDNA release or mitoxyperiosis.

## I. Minimum reporting table

For every analysis cohort, report:

- accession and publication;
- organ and vascular bed;
- disease definition;
- donor counts by group;
- libraries and regions per donor;
- assay type and chemistry;
- endothelial annotation method;
- endothelial cells per donor;
- cell-gate sensitivity result;
- module coverage;
- primary statistical model;
- frozen versus exploratory role;
- external-validation status;
- limitations preventing stronger claims.
