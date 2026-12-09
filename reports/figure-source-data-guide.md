# Figure and source-data guide

## Figure 0: Study flow

Rendered files:

- `figures/study-flow/figure0-study-flow.svg`

Format:

- Native editable SVG with vector text, boxes and arrows.

Content:

- Dataset and module foundation;
- cell-identity audit;
- failed pulmonary replication;
- failed arterial matched-null validation;
- prospective downgrade decision;
- positive covariance-reconstruction result;
- model-complexity and reusable-resource conclusions.

The text and numerical labels are deterministic and editable. This is a conceptual workflow figure and has no plotted source-data table.

## Figure 1: Portability benchmark

Rendered files:

- `figures/portability-benchmark/figure1-portability-benchmark.png`
- `figures/portability-benchmark/figure1-portability-benchmark.pdf`

Generation script:

- `scripts/plot_portability_benchmark.R`

Source data:

- `results/portability-benchmark/figure1-effect-heatmap-source.csv`
- `results/portability-benchmark/figure1-arterial-null-source.csv`
- `results/portability-benchmark/module-portability-benchmark.csv`
- `results/arterial-projection-negative-controls/negative-control-summary.csv`

Panels:

- A: 19 module Hedges g values in PAH discovery, independent PAH replication and PHPF cross-etiology testing;
- B: cell-gate sensitivity against external PAH effect size and direction status;
- C: matched random-module distribution for arterial projection with the observed value marked.

Interpretation boundary:

- Effect heatmaps are donor-level transcriptomic contrasts, not direct mitochondrial function.
- Arterial projection is portability, not disease-effect replication.

## Figure 2: Internal reliability versus external portability

Rendered files:

- `figures/module-reliability-benchmark/figure2-module-reliability.png`
- `figures/module-reliability-benchmark/figure2-module-reliability.pdf`

Generation script:

- `scripts/plot_module_reliability.R`

Source data:

- `results/module-reliability-benchmark/figure2-reliability-heatmap-source.csv`
- `results/module-reliability-benchmark/figure2-cohort-summary-source.csv`
- `results/module-reliability-benchmark/module-reliability-portability-classification.csv`
- `results/module-reliability-benchmark/cohort-module-reliability.csv`

Panels:

- A: internal reliability score against external pulmonary portability, with point size representing cell-gate sensitivity;
- B: donor-bootstrap and gene-jackknife direction stability by cohort and module;
- C: fraction of modules meeting method agreement, technical stability and shared-gene-deletion stability in each cohort.

Interpretation boundary:

- Technical reliability measures precision and construction sensitivity; it does not establish biological truth or external validity.

## Figure 3: Unsupervised model benchmark

Rendered files:

- `figures/unsupervised-model-benchmark/figure3-unsupervised-model-benchmark.png`
- `figures/unsupervised-model-benchmark/figure3-unsupervised-model-benchmark.pdf`

Generation script:

- `scripts/plot_unsupervised_model_benchmark.R`

Source data:

- `results/unsupervised-model-benchmark/figure3-outer-performance-source.csv`
- `results/unsupervised-model-benchmark/figure3-random-comparison-source.csv`
- `results/unsupervised-model-benchmark/figure3-module-correlation-source.csv`
- `results/unsupervised-model-benchmark/outer-cohort-performance.csv`
- `results/unsupervised-model-benchmark/random-subspace-summary.csv`
- `results/unsupervised-model-benchmark/module-reconstruction-summary.csv`

Panels:

- A: normalized external vector RMSE for the training mean, PCA and NMF in each completely held-out cohort;
- B: PCA improvement over the training mean compared with the matched-rank random-subspace 95th percentile;
- C: PCA versus NMF median per-module external reconstruction correlation.

Interpretation boundary:

- Figure 3 tests transport of module covariance structure. It does not test disease classification, disease-effect direction or biological state causality.

## Reproduction

Run the following scripts from the project root:

```bash
Rscript scripts/plot_portability_benchmark.R
Rscript scripts/plot_module_reliability.R
Rscript scripts/plot_unsupervised_model_benchmark.R
python scripts/build_delivery_manifest.py
python scripts/validate_benchmark_checkpoints.py
```

The artifact manifest in `results/delivery/artifact-manifest.csv` records SHA256 digests for portable project files.
