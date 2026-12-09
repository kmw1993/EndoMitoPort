# Revised manuscript framework

## Working title

**Limited portability of endothelial mitochondrial transcriptomic states across human vascular single-cell cohorts**

Alternative resource-oriented title:

**A donor-aware benchmark of endothelial mitochondrial state portability in human vascular disease**

## Central question

How reliably do biologically curated mitochondrial and endothelial transcriptomic modules transport across public cardiovascular single-cell cohorts when cell identity, donor structure, vascular bed, processing pipeline and matched negative controls are handled prospectively?

## Core contribution

This is no longer a claim that one conserved disease mechanism has been discovered. The contribution is a reproducible, donor-aware benchmark showing where endothelial mitochondrial transcriptomic state inference succeeds, where it fails, and which analysis choices create apparently coherent but non-portable signals.

## Primary findings currently supported

1. A permissive marker gate produces substantial leukocyte contamination in whole-lung datasets and materially changes mitochondrial-module effect estimates.
2. Donor-unaware clustering creates donor-dominated endothelial states; donor-corrected annotation reduces but does not eliminate this problem.
3. Nineteen prospectively frozen mitochondrial and vascular-function modules do not show coherent PAH effect transport from GSE169471 to GSE210248.
4. A PHPF cohort is modestly aligned with PAH discovery but not with independent PAH replication, demonstrating that agreement with one discovery cohort is insufficient.
5. Apparent arterial plaque-state portability to GSE155512 does not exceed expression-matched random module behavior.
6. Public processed matrices can be unusable for donor-level inference when barcode-to-donor provenance is absent, as in the currently available GSE131778 matrix.
7. OXPHOS and antithrombotic protection are the only three-way direction-consistent pulmonary modules, but both are strongly cell-gate sensitive and therefore cannot yet be treated as robust conserved states.

## Results structure

### Result 1: Prospective benchmark design and frozen evidence hierarchy

- Public human vascular cohorts and independent donor structure.
- Frozen 19-module library.
- Discovery, replication, cross-etiology and negative-control roles.
- Prohibited leakage and causal claims.

### Result 2: Cell-definition choices materially alter endothelial mitochondrial inference

- Permissive versus strict endothelial gates.
- Leukocyte and other contaminant audits.
- Gate-induced changes in Hedges g.
- Low-coverage donor consequences.

### Result 3: Donor effects dominate naive endothelial state discovery

- Version 1 cluster failure.
- Harmony donor-corrected identity-only clustering.
- Separation of vascular identity and functional state.
- Residual donor-dominated clusters and exclusion rules.

### Result 4: PAH mitochondrial module effects fail independent transport

- GSE169471 discovery.
- Frozen GSE210248 replication.
- Three prespecified cell sets and cell-count sensitivity analysis.
- Effect-rank anticorrelation and absent FDR-supported replication.

### Result 5: Cross-etiology PHPF analysis does not rescue a conserved pulmonary state

- GSE228643 donor-level effects.
- Comparison with both discovery and independent replication.
- Two three-way direction-consistent but gate-sensitive modules.

### Result 6: Nominal arterial state projection fails matched negative controls

- GSE159677 paired discovery.
- GSE155512 plaque-only projection boundary.
- Leave-one-module-out instability.
- Expression-matched random module libraries.
- Exact paired-label configurations.

### Result 7: A practical portability and reporting standard

- Minimum donor provenance.
- Frozen cell definition.
- Donor-level pseudobulk.
- External replication before mechanistic naming.
- Matched random modules and label permutations.
- Explicit distinction among transcriptomic state, organelle function and causal mechanism.

## Planned main figures

1. Benchmark design, data provenance and frozen analysis hierarchy.
2. Endothelial purity and donor-dominance audit.
3. Cross-cohort pulmonary effect heatmap and gate sensitivity.
4. GSE210248 independent replication across prespecified cell sets.
5. PHPF cross-etiology comparison and three-way direction matrix.
6. Arterial projection, leave-one-module-out influence and matched random null.
7. Module reliability matrix across purity, direction, coverage and negative controls.
8. Recommended donor-aware workflow and claim ladder.

## Claims permitted

- Transcriptomic mitochondrial module effects are dataset- and cell-definition-dependent.
- Independent donor-level effect directions show limited portability across the tested cohorts.
- Matched negative controls are necessary because coherent module projection can arise from expression structure alone.
- The benchmark identifies minimum requirements for robust public single-cell vascular inference.

## Claims prohibited

- Mitochondrial biology is unimportant in vascular disease.
- The absence of transcriptomic portability disproves organelle-level mechanisms.
- Any tested cohort demonstrates mitoxyperiosis.
- A module score measures mitochondrial morphology, respiration, mtDNA release or cell death directly.
- Failure to replicate one public-data signal proves biological absence.

## Target positioning

The revised project is a methods/resource and reproducibility study rather than a primary mechanistic discovery paper. A realistic target depends on completing broader cohort benchmarking and a reusable analysis package. Suitable journal families may include computational biology, cardiovascular systems biology and single-cell methods venues. Journal selection should occur after the reliability matrix and reproducible workflow are complete.
