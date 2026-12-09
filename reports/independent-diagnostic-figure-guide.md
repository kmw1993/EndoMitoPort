# Independent diagnostic figure guide

These are new, unnumbered submission-grade composites. They do not replace or renumber existing figures and are not inserted into the manuscript.

## Scoring methods and donor bootstrap

Rendered files:

- `figures/independent-diagnostic-figures/scoring-methods-and-donor-bootstrap.png`
- `figures/independent-diagnostic-figures/scoring-methods-and-donor-bootstrap.pdf`

Panels:

- A: observed effect direction for all three scoring methods, 19 modules, and four cohorts;
- B: pairwise scoring-method Spearman and direction agreement;
- C: all donor-bootstrap direction-stability values across methods and modules;
- D: primary mean log-CPM donor-bootstrap heatmap with zero-spanning bootstrap ranges identified.

Source data:

- `results/independent-diagnostic-figures/scoring-method-effects-source.csv`
- `results/independent-diagnostic-figures/scoring-method-pairwise-consistency-source.csv`
- `results/independent-diagnostic-figures/donor-bootstrap-all-methods-source.csv`
- `results/independent-diagnostic-figures/donor-bootstrap-primary-heatmap-source.csv`

## Gene jackknife and shared-gene deletion

Rendered files:

- `figures/independent-diagnostic-figures/gene-jackknife-and-shared-gene-deletion.png`
- `figures/independent-diagnostic-figures/gene-jackknife-and-shared-gene-deletion.pdf`

Panels:

- A: all 1,208 single-gene deletion effect drifts;
- B: module-level jackknife direction stability by cohort;
- C: base versus shared-gene-deleted effects, including direction reversals and the number of removed shared genes.

Source data:

- `results/independent-diagnostic-figures/gene-jackknife-all-deletions-source.csv`
- `results/independent-diagnostic-figures/gene-jackknife-module-summary-source.csv`
- `results/independent-diagnostic-figures/shared-gene-deletion-source.csv`

## Model diagnostics and reconstruction

Rendered files:

- `figures/independent-diagnostic-figures/model-selection-random-subspaces-and-reconstruction.png`
- `figures/independent-diagnostic-figures/model-selection-random-subspaces-and-reconstruction.pdf`

Panels:

- A: selected donor-grouped inner rank and inner NRMSE for PCA and NMF in every outer holdout;
- B: all 2,000 matched-rank random-subspace results, with observed PCA and random 95th percentile marked;
- C: module-level reconstruction correlation for each model, module, and outer holdout;
- D: median module-level reconstruction correlation across outer holdouts.

Source data:

- `results/independent-diagnostic-figures/model-inner-selected-rank-source.csv`
- `results/independent-diagnostic-figures/model-random-subspace-all-iterations-source.csv`
- `results/independent-diagnostic-figures/model-module-reconstruction-all-folds-source.csv`
- `results/independent-diagnostic-figures/model-module-reconstruction-summary-source.csv`

## Reproduction and validation

From the project root:

```bash
Rscript scripts/plot_independent_diagnostic_figures.R
python scripts/validate_independent_diagnostic_figures.py --rerender
```

The validator checks expected row counts, source-to-export row fidelity, PNG and PDF signatures, non-empty artifacts, and identical source-data SHA256 hashes across two consecutive rerenders. Its machine-readable report is `results/independent-diagnostic-figures/validation-report.json`.

Caption drafts are in `reports/independent-diagnostic-figure-captions.md`. R package and platform details are in `results/independent-diagnostic-figures/session-info.txt`.
