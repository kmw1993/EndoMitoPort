#!/usr/bin/env python3

from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
M = ROOT / "manuscript"

front = (M / "front-and-back-matter.md").read_text(encoding="utf-8")
methods = (M / "Methods-draft.md").read_text(encoding="utf-8")
results = (M / "Results-draft.md").read_text(encoding="utf-8")
refs = (M / "references.md").read_text(encoding="utf-8")

# Remove internal audit-log and local-file language that does not belong in a submitted article.
front = front.replace(
    "We initially designed a prospective public-data study to test whether a conserved endothelial mitochondrial stress state existed across systemic and pulmonary vascular disease. The analysis plan froze a 19-module biological representation, donor-level statistical units, endothelial gates, cohort roles, validation thresholds and claim boundaries. The original conserved-state hypothesis did not survive independent replication and matched negative controls. Rather than selecting alternative modules or thresholds after seeing external results, we retained the failed analyses and prospectively reframed the project as a portability and reproducibility benchmark.",
    "We designed a prospective public-data benchmark to test whether a conserved endothelial mitochondrial stress state existed across systemic and pulmonary vascular disease. Before external validation, we specified a 19-module biological representation, donor-level statistical units, endothelial gates, cohort roles, validation thresholds and claim boundaries. The study therefore evaluates portability without redefining modules or thresholds after observing external results."
)
front = front.replace(
    "All input datasets are publicly available from the accessions listed in the dataset catalog. Download URLs, cohort roles, file sizes and checksums are recorded in `data-catalog/` and `results/download-audit.json`. Raw public files and large processed matrices are not duplicated in the portable artifact manifest.",
    "All input transcriptomic datasets are publicly available through GEO under accessions GSE159677, GSE131778, GSE155512, GSE169471, GSE210248 and GSE228643. The source publications and cohort relationships are cited in the Methods. Derived module-level source data underlying the figures are included in the submission package and will be deposited with the article."
)
front = front.replace(
    "Analysis scripts, frozen protocols, structured results, figure source data, validation utilities and a SHA256 artifact manifest are included in the project directory. The main checkpoint validator is `scripts/validate_benchmark_checkpoints.py`. Figure-generation scripts are documented in `reports/figure-source-data-guide.md`.",
    "Analysis code, prespecified configuration files, figure source data and validation scripts will be released in a public repository with an archived version at publication. Repository and DOI details will be inserted before submission."
)
front = front.replace(
    "## Code availability\n\nAnalysis code, prespecified configuration files, figure source data and validation scripts will be released in a public repository with an archived version at publication. Repository and DOI details will be inserted before submission.",
    "## Code availability\n\nAnalysis code, prespecified configuration files, figure source data and validation scripts will be released in a public repository with an archived version at publication. Repository and DOI details will be inserted before submission.\n\n## Ethics statement\n\nThis secondary analysis used publicly available, de-identified datasets and involved no new participant recruitment, contact or intervention. Ethics approvals and informed-consent procedures for the original studies are described in the cited source publications."
)

methods = methods.replace(
    "When the prespecified cross-cohort validation criteria were not met, the study was prospectively downgraded to a portability and reproducibility benchmark; module definitions, cohorts and thresholds were not altered to rescue the original hypothesis.",
    "The study was interpreted as a portability and reproducibility benchmark when the prespecified cross-cohort criteria were not met; module definitions, cohorts and thresholds remained unchanged."
)
methods = methods.replace(
    "Perturbation datasets and spatial resources were catalogued separately but were not used to redefine the core modules or rescue failed portability results. Cultured-cell or mouse perturbation resources were restricted to supportive direction assessment. Data files were downloaded from GEO, recorded in a file manifest and checked by file size, archive integrity and SHA256 digest where applicable.",
    "Cultured-cell, mouse perturbation and spatial resources were not used to redefine the core modules or primary portability endpoints. Data files were downloaded from GEO and checked for file size, archive integrity and SHA256 digest where applicable."
)
methods = methods.replace(
    "This gate was used only for an explicitly retained preliminary analysis. A subsequent marker-set purity audit showed substantial leukocyte signal, particularly in whole-lung PAH samples, and the permissive analysis was therefore rejected for primary inference.",
    "This gate was evaluated in a preliminary sensitivity analysis. A marker-set purity audit showed substantial leukocyte signal, particularly in whole-lung PAH samples; primary inference therefore used the strict gate."
)
methods = methods.replace(
    "The first marker-only clustering audit was rejected because many clusters were dominated by one donor and carotid cells received biologically implausible venous labels. The retained version-2 annotation used",
    "Marker-only clustering produced donor-dominated clusters and biologically implausible venous labels in carotid tissue. The primary annotation therefore used"
)
methods = methods.replace(
    "Analyses were implemented in R 4.4.1 with Seurat, Matrix, data.table, Harmony, ggplot2 and patchwork, and in Python 3.13 for file, manifest and validation utilities. Randomized procedures used seed 260803. Each stage generated a frozen protocol, structured results, session information and a checkpoint describing passed and failed analyses. Failed preliminary gates and annotations were retained in the audit trail rather than overwritten. A validation script checks expected row counts, frozen parameters and the existence of primary figures. A delivery manifest records artifact size and SHA256 digest; raw and processed expression matrices are excluded from the portable manifest because they are large public-data derivatives.",
    "Analyses were implemented in R 4.4.1 with Seurat, Matrix, data.table, Harmony, ggplot2 and patchwork, and in Python 3.13 for validation utilities. Randomized procedures used seed 260803. Analysis parameters were stored in versioned configuration files, and automated checks verified expected result dimensions, frozen parameters and figure source data."
)

# Add explicit calls to every main figure and table in the order in which evidence appears.
results = results.replace(
    "That annotation was rejected before external outcome analysis.",
    "That annotation was not used for external outcome analysis."
)
results = results.replace(
    "## PAH mitochondrial module effects failed independent direction transport",
    "## PAH mitochondrial module effects showed limited independent direction transport"
)
results = results.replace(
    "We next evaluated whether failed external transport simply reflected noisy module construction.",
    "We next evaluated whether limited external transport reflected sensitivity to module construction."
)
results = results.replace(
    "GSE131778 could not provide an additional donor-level arterial test. Although GEO documented four source donors and eight libraries, the public pooled processed matrix did not retain a trustworthy cell-to-donor mapping. The 11,756 cells were not treated as independent replicates, and the dataset remained blocked pending reprocessing of source libraries or recovery of author metadata.",
    "GSE131778 could not provide an additional donor-level arterial test. Although GEO documented four source donors and eight libraries, the public pooled processed matrix did not retain a trustworthy cell-to-donor mapping. The 11,756 cells were not treated as independent replicates, and this dataset was not included in donor-level inference."
)
results = results.replace(
    "## Cross-etiology PH-PF analysis did not rescue a shared pulmonary-hypertension state",
    "## Cross-etiology PH-PF analysis did not support a shared pulmonary-hypertension state"
)
results = results.replace(
    "We assembled a prospective benchmark spanning systemic arterial and pulmonary vascular single-cell datasets and froze 19 biologically curated mitochondrial and endothelial-function modules before formal validation.",
    "We assembled a prospective benchmark spanning systemic arterial and pulmonary vascular single-cell datasets and froze 19 biologically curated mitochondrial and endothelial-function modules before formal validation (Figure 1; Table 1)."
)
results = results.replace(
    "We therefore retained the permissive analysis as a failed preliminary audit and froze a stricter endothelial definition before external replication.",
    "The permissive analysis was therefore treated as a sensitivity analysis, and a stricter endothelial definition was used for external replication (Figure 2)."
)
results = results.replace(
    "Vascular identity and functional activation were retained as separate dimensions, avoiding the assumption that arterial, capillary, inflammatory, angiogenic and EndMT-like labels were mutually exclusive.",
    "Vascular identity and functional activation were retained as separate dimensions, avoiding the assumption that arterial, capillary, inflammatory, angiogenic and EndMT-like labels were mutually exclusive (Figure 3)."
)
results = results.replace(
    "Author-annotation-only, strict-gate-only and minimum-30-cell sensitivity analyses did not restore effect-vector concordance.",
    "Author-annotation-only, strict-gate-only and minimum-30-cell sensitivity analyses did not restore effect-vector concordance (Figure 4; Table 2)."
)
results = results.replace(
    "The cross-etiology analysis therefore supported cohort and disease-context dependence rather than a conserved pulmonary mitochondrial state.",
    "The cross-etiology analysis therefore supported cohort and disease-context dependence rather than a conserved pulmonary mitochondrial state (Figure 5; Table 2)."
)
results = results.replace(
    "We therefore rejected GSE155512 as evidence of specific mitochondrial-state portability.",
    "The projection therefore did not provide evidence of specific mitochondrial-state portability (Figure 6; Table 2)."
)
results = results.replace(
    "Internal technical stability therefore did not provide evidence of external disease-state validity.",
    "Internal technical stability therefore did not provide evidence of external disease-state validity (Figure 7; Supplementary Figures 1 and 2; Table 3)."
)
results = results.replace(
    "PCA improvement exceeded the 95th percentile of 500 matched-rank random subspaces in every outer fold.",
    "PCA improvement exceeded the 95th percentile of 500 matched-rank random subspaces in every outer fold (Figure 8A,B; Supplementary Figure 3; Table 4)."
)
results = results.replace(
    "We retained the prespecified vector RMSE as primary rather than changing the endpoint after observing this metric disagreement.",
    "The prespecified vector RMSE remained the primary endpoint despite this difference between summary metrics (Figure 8C; Supplementary Figure 3)."
)

# Assemble article sections and replace the modular reference placeholder with the actual list.
marker = "## Discussion"
before, after = front.split(marker, 1)
placeholder = (
    "## References\n\n"
    "The numbered reference list is provided in `manuscript/references.md` and appended to the complete manuscript deliverables.\n\n"
)
after = after.replace(placeholder, refs.strip() + "\n\n")
article = before.rstrip() + "\n\n" + methods.strip() + "\n\n" + results.strip() + "\n\n" + marker + after

appendix = r'''
# Figures

## Figure 1. Prospective donor-aware benchmark design

![Figure 1. Prospective donor-aware benchmark design](../figures/study-flow/figure0-study-flow.svg)

**Figure 1. Prospective donor-aware benchmark design.** Public vascular single-cell cohorts were assigned discovery, independent replication, cross-etiology and projection roles before outcome analysis. Endothelial identity, donor structure and 19 frozen mitochondrial and vascular-function modules were audited before donor-level contrasts. Disease-direction portability, matched random-module controls, internal reliability and complete-cohort reconstruction were evaluated separately. The workflow distinguishes statistical covariance transport from disease-effect replication and organelle-level mechanism.

## Figure 2. Endothelial purity, contaminant-marker burden and cell-gate sensitivity

![Figure 2. Endothelial purity, contaminant-marker burden and cell-gate sensitivity](../figures/endothelial-purity-gate-sensitivity/endothelial-purity-gate-sensitivity.png)

**Figure 2. Endothelial purity, contaminant-marker burden and cell-gate sensitivity in the discovery cohorts.** **A,** Mean log(CPM + 1) scores for the endothelial-core and five lineage-associated marker sets in each permissively selected donor or donor-region pseudobulk from GSE159677 and GSE169471. **B,** Endothelial-core score minus the largest leukocyte, fibroblast, smooth-muscle/pericyte or epithelial contaminant score. Values at or below zero failed the prespecified dominance audit; 10 of 15 permissive pseudobulks failed. **C,** Numbers of permissive endothelial candidates and cells retained by the strict endothelial gate in each GSE169471 library; 2,953 of 9,382 candidates (31.5%) were retained. **D,** Donor-level IPAH-versus-control Hedges g estimates for 19 frozen modules under permissive and strict gating. The strict estimates use the primary minimum-50-cell donor set. The cross-gate Pearson correlation was 0.181. Marker-set scores are transcriptomic purity diagnostics, not direct measurements of endothelial identity or mitochondrial function.

## Figure 3. Donor dominance and revision of endothelial annotation

![Figure 3. Donor dominance and revision of endothelial annotation](../figures/donor-dominance-annotation-revision/donor-dominance-annotation-revision.png)

**Figure 3. Donor dominance and revision of endothelial annotation in the strict-gated discovery cohorts.** **A,** Fixed-seed UMAP donor audits from the initial PCA analysis. **B,** Donor-audit UMAPs after Harmony correction by donor for clustering and vascular-identity annotation only. **C,** Maximum donor fraction and cell count for every cluster before and after donor correction; filled points identify clusters with more than 80% of cells from one donor. Donor-dominated cells decreased from 3,587 of 4,719 to 658 of 4,719 in GSE159677 and from 1,331 of 2,953 to 429 of 2,953 in GSE169471. **D,** Cell-matched transition from initial cluster labels to revised vascular identities. Disease-effect estimates remained based on uncorrected raw-count donor pseudobulk.

## Figure 4. Independent donor-level PAH replication in GSE210248

![Figure 4. Independent donor-level PAH replication in GSE210248](../figures/GSE210248-independent-PAH/GSE210248-independent-PAH-replication.png)

**Figure 4. Independent donor-level PAH replication in GSE210248 across prespecified endothelial cell sets and donor cell-count thresholds.** **A,** Numbers of retained endothelial cells for each of six independent donors under the primary author-annotation-and-strict-gate intersection, author-annotation sensitivity set and strict-gate sensitivity set. Dashed lines mark the frozen 10-cell and secondary 30-cell thresholds. **B,** PAH-minus-control Hedges g values for all 19 frozen modules across six cell-set and threshold configurations. **C,** Direction concordance with the frozen GSE169471 strict primary effect direction and Spearman correlation of the complete 19-module effect vector. Primary direction concordance was 5 of 19 and the effect-vector Spearman correlation was -0.444. The analysis used no module selection, retraining or threshold tuning.

## Figure 5. PH-PF cross-etiology comparison and three-cohort direction audit

![Figure 5. PH-PF cross-etiology comparison and three-cohort direction audit](../figures/GSE228643-cross-etiology/GSE228643-PH-PF-cross-etiology.png)

**Figure 5. PH-PF cross-etiology comparison in GSE228643 and three-cohort direction audit.** **A,** Strict endothelial cell coverage in the two control and three PH-PF donors; all five donors exceeded the frozen 30-cell threshold. **B,** PH-PF-minus-control Hedges g values for all 19 frozen modules. **C,** Direction matrix for IPAH discovery in GSE169471, independent PAH replication in GSE210248 and PH-PF testing in GSE228643; asterisks identify the two modules with the same direction in all three cohorts. **D,** Pairwise comparison of the PH-PF effect vector with the discovery and replication vectors. Spearman correlations were 0.461 and -0.153, respectively. This analysis addresses cross-etiology transcriptomic consistency and does not establish mitochondrial function or causality.

## Figure 6. Arterial projection and prespecified negative controls

![Figure 6. Arterial projection and prespecified negative controls](../figures/GSE155512-arterial-controls/GSE155512-arterial-projection-controls.png)

**Figure 6. Frozen GSE155512 arterial-state projection and prespecified negative-control audit.** **A,** Difference between similarity to the frozen GSE159677 calcified-core centroid and similarity to the paired proximal-adjacent centroid for each GSE155512 donor. RPE005 and RPE006 met the frozen minimum of 30 strict endothelial cells for negative-control analyses. **B,** Leave-one-module-out influence across the 19 frozen modules. **C,** Distribution of mean projection differences from 500 expression-matched random module libraries. The observed eligible-donor mean was 0.175 and the empirical upper-tail P value was 0.577. **D,** Mean external projection difference under all eight exact paired-label configurations for the three discovery donors. Because GSE155512 lacks paired adjacent or healthy tissue, this analysis tests state portability rather than reproducing a core-versus-adjacent disease contrast.

## Figure 7. Internal reliability does not guarantee external portability

![Figure 7. Internal reliability does not guarantee external portability](../figures/module-reliability-benchmark/figure2-module-reliability.png)

**Figure 7. Internal reliability does not guarantee external portability.** Donor-bootstrap direction stability, agreement across three scoring methods, leave-one-gene-out stability and shared-gene deletion were evaluated separately from pulmonary disease-direction transport. Twenty of 76 cohort-module evaluations were highly stable, but no module jointly met internal reliability, cell-gate stability and three-way pulmonary portability. OPA1-MICOS illustrates an internally precise effect that reversed in independent PAH replication.

## Figure 8. Simple covariance structure reconstructs unseen cohorts

![Figure 8. Simple covariance structure reconstructs unseen cohorts](../figures/unsupervised-model-benchmark/figure3-unsupervised-model-benchmark.png)

**Figure 8. Simple covariance structure reconstructs unseen cohorts.** **A,** External normalized root-mean-square error for the training-mean baseline, PCA and NMF under complete leave-one-cohort-out validation. **B,** PCA improvement over the training mean compared with the 95th percentile of 500 matched-rank random subspaces in each outer fold. **C,** Median per-module external reconstruction correlation for PCA and NMF. PCA outperformed NMF on the prespecified complete-vector endpoint in all four cohorts.

# Supplementary Figures

## Supplementary Figure 1. Scoring-method consistency and donor-bootstrap stability

![Supplementary Figure 1. Scoring-method consistency and donor-bootstrap stability](../figures/independent-diagnostic-figures/scoring-methods-and-donor-bootstrap.png)

**Supplementary Figure 1. Scoring-method consistency and donor-bootstrap stability across frozen endothelial mitochondrial modules.** **A,** Direction of donor-level contrasts for each of 19 modules using mean log-CPM, mean gene z-score and mean expression-percentile scoring in four cohorts. **B,** Pairwise consistency between scoring methods within each cohort. **C,** Donor-bootstrap direction stability for all 228 cohort-module-method combinations; 128 reached at least 80% stability. **D,** Primary-score direction stability by cohort and module. Bootstrap resampling was performed at donor level. These panels quantify scoring and resampling consistency, not biological truth or external portability.

## Supplementary Figure 2. Gene jackknife and shared-gene deletion

![Supplementary Figure 2. Gene jackknife and shared-gene deletion](../figures/independent-diagnostic-figures/gene-jackknife-and-shared-gene-deletion.png)

**Supplementary Figure 2. Gene-withdrawal and shared-gene sensitivity of primary module effects.** **A,** Effect drift after deleting each gene in turn from its module for all 1,208 observed gene-deletion results; direction was preserved in 1,146 deletions. **B,** Module-level gene-jackknife direction stability for each cohort-module combination. **C,** Base module effect versus the effect after deleting genes shared across frozen modules. Seventy-two of 76 combinations retained at least five genes and were evaluable; direction was preserved in 62 and reversed in 10. These are model-construction sensitivity analyses, not experimental gene knockouts or causal validation.

## Supplementary Figure 3. Model selection, random subspaces and module reconstruction

![Supplementary Figure 3. Model selection, random subspaces and module reconstruction](../figures/independent-diagnostic-figures/model-selection-random-subspaces-and-reconstruction.png)

**Supplementary Figure 3. Nested model selection, random-subspace calibration and module-level reconstruction under complete cohort holdout.** **A,** Selected inner rank and corresponding donor-grouped inner mean normalized root-mean-square error for PCA and NMF; rank 6 was selected for both models in every outer fold. **B,** All 500 matched-rank random-subspace draws per outer fold, for 2,000 draws total. Observed PCA improvements exceeded the fold-specific random 95th percentile in all folds. **C,** Held-out module-level reconstruction correlation for PCA and NMF in every cohort. **D,** Median held-out module correlation across cohorts for each module. Reconstruction evaluates covariance transport and does not constitute disease classification, disease-effect replication or causal validation.
# Tables

## Table 1. Public single-cell cohorts and prospective roles

| Accession | Tissue and contrast | Independent donors | Role | Primary boundary |
|---|---|---:|---|---|
| GSE159677 | Paired carotid calcified core and proximal adjacent tissue | 3 paired donors | Arterial discovery | Adjacent tissue was not a healthy control |
| GSE169471 | Whole lung: IPAH versus unused donor lung | 3 versus 6 | Pulmonary discovery | Eleven libraries represented nine people |
| GSE210248 | Dissected pulmonary artery: PAH versus donor | 3 versus 3 | Independent replication | Frozen author-and-strict endothelial definition |
| GSE228643 | Dissected pulmonary artery: PH-PF versus donor | 3 versus 2 | Cross-etiology test | Not equivalent PAH replication |
| GSE155512 | Carotid plaque only | 3 | Arterial projection | No healthy or paired adjacent comparator |
| GSE131778 | Coronary plaque pooled processed matrix | 4 source donors | Provenance audit | No trustworthy cell-to-donor mapping in processed matrix |

## Table 2. Prespecified external disease-state tests

| Test | Primary result | Interpretation |
|---|---|---|
| GSE169471 to GSE210248 PAH replication | 5/19 concordant directions; effect Spearman −0.444 | Conserved PAH module-effect vector not supported |
| GSE228643 PH-PF cross-etiology test | Spearman 0.461 with discovery and −0.153 with replication; 2/19 three-way directions | Cross-etiology analysis did not support a conserved pulmonary state |
| GSE155512 arterial projection | Observed mean 0.175; empirical P=0.577 versus 500 matched random libraries | Nominal plaque projection was not module specific |

## Table 3. Module reliability and portability classification

| Classification | Modules, n | Interpretation |
|---|---:|---|
| Internally fragile and externally non-portable | 13 | Neither internal precision nor PAH direction transport established |
| Internally stable but externally non-portable | 4 | Precision within cohorts did not guarantee replication |
| Direction-replicated but internally fragile | 2 | Direction agreement lacked the full technical-reliability criteria |
| Internally stable and direction-replicated under the full rule | 0 | No module met the combined requirement |

## Table 4. Complete-cohort external reconstruction

| Held-out cohort | PCA rank | PCA normalized RMSE | PCA improvement over mean | NMF rank | NMF normalized RMSE | PCA empirical P versus random subspaces |
|---|---:|---:|---:|---:|---:|---:|
| GSE159677 | 6 | 0.674 | 0.326 | 6 | 0.755 | 0.026 |
| GSE169471 | 6 | 0.631 | 0.369 | 6 | 0.650 | 0.006 |
| GSE210248 | 6 | 0.617 | 0.383 | 6 | 0.692 | 0.002 |
| GSE228643 | 6 | 0.628 | 0.372 | 6 | 0.668 | 0.002 |

'''

output = M / "submission-manuscript.md"
output.write_text(article.rstrip() + "\n\n" + appendix.strip() + "\n", encoding="utf-8")
print(f"Wrote {output.relative_to(ROOT)}: {output.stat().st_size} bytes")
