#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
rel_dir <- file.path(root, "results", "independent-diagnostic-figures")
model_dir <- file.path(root, "results", "unsupervised-model-benchmark")
input_rel_dir <- file.path(root, "results", "module-reliability-benchmark")
fig_dir <- file.path(root, "figures", "independent-diagnostic-figures")
dir.create(rel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

module_labels <- c(
  EMMA_OXPHOS_RC_V1 = "OXPHOS", EMMA_TCA_CARBON_V1 = "TCA",
  EMMA_MITO_CA_HOMEOSTASIS_V1 = "Mito Ca2+", EMMA_ROS_GENERATION_V1 = "ROS generation",
  EMMA_ROS_DETOX_V1 = "ROS detox", EMMA_GSH_COQ_DEFENSE_V1 = "GSH/CoQ",
  EMMA_LIPID_PEROX_SUSCEPTIBILITY_V1 = "Lipid-perox", EMMA_CRISTAE_MICOS_V1 = "OPA1-MICOS",
  EMMA_PHB_COMPLEX_AXIS_V1 = "PHB axis", EMMA_MTDNA_NUCLEOID_V1 = "Nucleoid",
  EMMA_MTDNA_MAINTENANCE_V1 = "mtDNA maintenance", EMMA_MOMP_PERMEABILITY_V1 = "MOMP",
  EMMA_MITO_DYNAMICS_TRANSPORT_V1 = "Dynamics", EMMA_MITOPHAGY_QC_V1 = "Mitophagy",
  EMMA_AUTOPHAGY_LYSOSOME_V1 = "Autophagy", EMMA_INNATE_MTDNA_IMMUNITY_V1 = "Innate immunity",
  EMMA_ENDOTHELIAL_BARRIER_V1 = "Barrier", EMMA_ENDOTHELIAL_PROCOAG_ACTIVATION_V1 = "Procoagulant",
  EMMA_ENDOTHELIAL_ANTITHROMBOTIC_V1 = "Antithrombotic"
)
cohort_labels <- c(
  GSE159677 = "Carotid paired\nGSE159677", GSE169471 = "IPAH discovery\nGSE169471",
  GSE210248 = "PAH replication\nGSE210248", GSE228643 = "PHPF\nGSE228643"
)
method_labels <- c(
  mean_log_cpm = "Mean log-CPM", mean_gene_z = "Mean gene z-score",
  mean_expression_percentile = "Mean expression percentile"
)
cohort_order <- names(cohort_labels)
module_order <- unname(module_labels)
method_order <- unname(method_labels)

base_theme <- theme_minimal(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.5),
    plot.subtitle = element_text(size = 8.5, color = "grey30"),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 8.5),
    legend.position = "bottom"
  )

write_source <- function(x, filename) {
  setcolorder(x, names(x))
  fwrite(x, file.path(rel_dir, filename), bom = FALSE)
}

save_figure <- function(plot, stem, width, height) {
  ggsave(file.path(fig_dir, paste0(stem, ".png")), plot, width = width, height = height,
         units = "in", dpi = 300, bg = "white")
  ggsave(file.path(fig_dir, paste0(stem, ".pdf")), plot, width = width, height = height,
         units = "in", device = cairo_pdf, bg = "white")
}

# Figure set 1: scoring-method agreement and donor-bootstrap stability.
effects <- fread(file.path(input_rel_dir, "module-effects-three-methods.csv"), encoding = "UTF-8")
effects[, `:=`(
  module_label = factor(unname(module_labels[module_id]), levels = rev(module_order)),
  cohort_label = factor(unname(cohort_labels[cohort_id]), levels = unname(cohort_labels)),
  method_label = factor(unname(method_labels[method]), levels = method_order),
  effect_direction = factor(fifelse(effect > 0, "Positive", fifelse(effect < 0, "Negative", "Zero")),
                            levels = c("Negative", "Zero", "Positive"))
)]
method_panel <- effects[, .(cohort_id, cohort_label, module_id, module_label, method, method_label,
                            effect, effect_direction)]
setorder(method_panel, cohort_id, module_id, method)
write_source(method_panel, "scoring-method-effects-source.csv")

pairs <- combn(names(method_labels), 2, simplify = FALSE)
method_cor <- rbindlist(lapply(cohort_order, function(cohort) {
  wide <- dcast(effects[cohort_id == cohort], module_id ~ method, value.var = "effect")
  rbindlist(lapply(pairs, function(pair) {
    data.table(
      cohort_id = cohort,
      method_1 = pair[1], method_2 = pair[2],
      method_pair = paste(unname(method_labels[pair]), collapse = " vs "),
      spearman_rho = cor(wide[[pair[1]]], wide[[pair[2]]], method = "spearman"),
      direction_agreement_fraction = mean(sign(wide[[pair[1]]]) == sign(wide[[pair[2]]])),
      modules = nrow(wide)
    )
  }))
}))
method_cor[, cohort_label := factor(unname(cohort_labels[cohort_id]), levels = unname(cohort_labels))]
method_cor[, method_pair := factor(method_pair, levels = unique(method_cor$method_pair))]
setorder(method_cor, cohort_id, method_pair)
write_source(method_cor, "scoring-method-pairwise-consistency-source.csv")

bootstrap <- fread(file.path(input_rel_dir, "donor-bootstrap-reliability.csv"))
bootstrap[, `:=`(
  cohort_label = factor(unname(cohort_labels[cohort_id]), levels = unname(cohort_labels)),
  method_label = factor(unname(method_labels[method]), levels = method_order),
  module_label = factor(unname(module_labels[module_id]), levels = rev(module_order))
)]
bootstrap_panel <- bootstrap[, .(cohort_id, cohort_label, method, method_label, module_id, module_label,
                                  observed_effect, bootstrap_median, bootstrap_q025, bootstrap_q975,
                                  bootstrap_direction_stability, bootstrap_crosses_zero)]
setorder(bootstrap_panel, cohort_id, method, module_id)
write_source(bootstrap_panel, "donor-bootstrap-all-methods-source.csv")
bootstrap_primary <- bootstrap_panel[method == "mean_log_cpm"]
write_source(bootstrap_primary, "donor-bootstrap-primary-heatmap-source.csv")

p1a <- ggplot(method_panel, aes(method_label, module_label, fill = effect_direction)) +
  geom_tile(color = "white", linewidth = 0.18) +
  facet_wrap(~cohort_label, nrow = 1) +
  scale_fill_manual(values = c(Negative = "#3B6FB6", Zero = "#E8E8E8", Positive = "#C44E52"), drop = FALSE) +
  labs(x = NULL, y = NULL, fill = "Effect direction",
       title = "Three scoring methods: direction of every donor-level module contrast") +
  base_theme + theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7.5), panel.grid = element_blank())

p1b <- ggplot(method_cor, aes(method_pair, cohort_label, fill = spearman_rho)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("rho %.2f\n%.0f%% dir.", spearman_rho,
                                100 * direction_agreement_fraction)), size = 2.55, lineheight = 0.95) +
  scale_fill_gradient2(low = "#B54A4A", mid = "#F7F7F7", high = "#287D78", midpoint = 0,
                       limits = c(-1, 1), name = "Spearman rho") +
  labs(x = NULL, y = NULL, title = "Pairwise rank and direction agreement",
       subtitle = "Each cell uses all 19 frozen modules") +
  base_theme + theme(axis.text.x = element_text(angle = 25, hjust = 1), panel.grid = element_blank())

p1c <- ggplot(bootstrap_panel, aes(method_label, bootstrap_direction_stability, color = method_label)) +
  geom_hline(yintercept = 0.8, linetype = 2, color = "grey55", linewidth = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.10, linewidth = 0.45) +
  geom_point(aes(group = module_id), position = position_jitter(width = 0.12, height = 0, seed = 260804),
             size = 1.15, alpha = 0.65) +
  facet_wrap(~cohort_label, nrow = 1) +
  scale_color_manual(values = c("#2B6CB0", "#D18700", "#238B72"), guide = "none") +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = percent_format()) +
  labs(x = NULL, y = "Bootstrap direction stability", title = "Donor-bootstrap stability across all methods and modules",
       subtitle = "Dashed line marks the prespecified 80% technical-stability component") +
  base_theme + theme(axis.text.x = element_text(angle = 28, hjust = 1, size = 7.5))

p1d <- ggplot(bootstrap_primary, aes(cohort_label, module_label, fill = bootstrap_direction_stability)) +
  geom_tile(color = "white", linewidth = 0.18) +
  geom_tile(data = bootstrap_primary[bootstrap_crosses_zero == TRUE], fill = NA,
            color = "#171717", linewidth = 0.65, show.legend = FALSE) +
  scale_fill_gradient(low = "#F3E4C6", high = "#176B63", limits = c(0, 1), labels = percent_format(),
                      name = "Direction stability") +
  labs(x = NULL, y = NULL, title = "Primary mean log-CPM donor-bootstrap map",
       subtitle = "Black borders identify empirical bootstrap ranges spanning zero") +
  base_theme + theme(axis.text.x = element_text(angle = 25, hjust = 1), panel.grid = element_blank())

figure1 <- (p1a / p1b / p1c / p1d) +
  plot_annotation(
    title = "Scoring-method consistency and donor-bootstrap stability",
    subtitle = "All panels use the frozen 19-module benchmark and observed donor-level results",
    tag_levels = "A",
    theme = theme(plot.title = element_text(size = 16, face = "bold"),
                  plot.subtitle = element_text(size = 10), plot.tag = element_text(face = "bold", size = 12))
  )
save_figure(figure1, "scoring-methods-and-donor-bootstrap", 15.5, 18)

# Figure set 2: gene jackknife and shared-gene deletion.
jackknife <- fread(file.path(input_rel_dir, "gene-jackknife-results.csv.gz"))
jackknife[, `:=`(
  cohort_label = factor(unname(cohort_labels[cohort_id]), levels = unname(cohort_labels)),
  module_label = factor(unname(module_labels[module_id]), levels = rev(module_order)),
  abs_effect_drift = abs(effect_drift)
)]
jack_source <- jackknife[, .(cohort_id, cohort_label, module_id, module_label, removed_gene, base_effect,
                             jackknife_effect, effect_drift, abs_effect_drift, direction_preserved)]
setorder(jack_source, cohort_id, module_id, removed_gene)
write_source(jack_source, "gene-jackknife-all-deletions-source.csv")

jack_summary <- jackknife[, .(
  genes_jackknifed = .N,
  direction_stability = mean(direction_preserved),
  median_abs_effect_drift = median(abs_effect_drift),
  max_abs_effect_drift = max(abs_effect_drift),
  most_influential_gene = removed_gene[which.max(abs_effect_drift)]
), by = .(cohort_id, cohort_label, module_id, module_label)]
setorder(jack_summary, cohort_id, module_id)
write_source(jack_summary, "gene-jackknife-module-summary-source.csv")

shared <- fread(file.path(input_rel_dir, "shared-gene-deletion-results.csv"))
shared[, `:=`(
  cohort_label = factor(unname(cohort_labels[cohort_id]), levels = unname(cohort_labels)),
  module_label = factor(unname(module_labels[module_id]), levels = rev(module_order)),
  evaluable = !is.na(independent_effect),
  direction_status = factor(fifelse(is.na(direction_preserved), "Not evaluable",
                                    fifelse(direction_preserved, "Preserved", "Reversed")),
                            levels = c("Preserved", "Reversed", "Not evaluable")),
  shared_genes_removed = base_genes - independent_genes
)]
shared_source <- shared[, .(cohort_id, cohort_label, module_id, module_label, base_genes, independent_genes,
                            shared_genes_removed, base_effect, independent_effect, effect_drift,
                            direction_preserved, evaluable, direction_status)]
setorder(shared_source, cohort_id, module_id)
write_source(shared_source, "shared-gene-deletion-source.csv")

p2a <- ggplot(jack_source, aes(cohort_label, effect_drift, color = direction_preserved)) +
  geom_hline(yintercept = 0, color = "grey55", linewidth = 0.35) +
  geom_boxplot(aes(group = cohort_label), color = "grey30", fill = "white", outlier.shape = NA,
               width = 0.48, linewidth = 0.4) +
  geom_point(position = position_jitter(width = 0.16, height = 0, seed = 260804), size = 0.85, alpha = 0.55) +
  scale_color_manual(values = c(`TRUE` = "#287D78", `FALSE` = "#C44E52"),
                     labels = c(`TRUE` = "Direction preserved", `FALSE` = "Direction reversed"),
                     name = NULL) +
  labs(x = NULL, y = "Jackknife effect drift", title = "Every single-gene deletion",
       subtitle = "All 1,208 observed gene-withdrawal contrasts are shown") +
  base_theme + theme(axis.text.x = element_text(angle = 20, hjust = 1))

p2b <- ggplot(jack_summary, aes(cohort_label, module_label, fill = direction_stability)) +
  geom_tile(color = "white", linewidth = 0.25) +
  scale_fill_gradient(low = "#F3E4C6", high = "#176B63", limits = c(0, 1), labels = percent_format(),
                      name = "Direction stability") +
  labs(x = NULL, y = NULL, title = "Module-level gene-jackknife direction stability") +
  base_theme + theme(axis.text.x = element_text(angle = 25, hjust = 1), panel.grid = element_blank())

p2c <- ggplot(shared_source[evaluable == TRUE], aes(base_effect, independent_effect, color = direction_status)) +
  geom_hline(yintercept = 0, color = "grey75", linewidth = 0.35) +
  geom_vline(xintercept = 0, color = "grey75", linewidth = 0.35) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50", linewidth = 0.45) +
  geom_point(aes(size = shared_genes_removed), alpha = 0.78) +
  facet_wrap(~cohort_label, nrow = 1, scales = "free") +
  scale_color_manual(values = c(Preserved = "#287D78", Reversed = "#C44E52", `Not evaluable` = "grey60"),
                     drop = FALSE, name = "Direction after deletion") +
  scale_size_continuous(range = c(1.5, 5), name = "Shared genes removed") +
  labs(x = "Base mean log-CPM effect", y = "Effect after deleting genes shared across modules",
       title = "Shared-gene deletion preserves or reverses observed module direction",
       subtitle = sprintf("%d of %d cohort-module combinations were evaluable with at least five independent genes",
                          sum(shared_source$evaluable), nrow(shared_source))) +
  base_theme + theme(axis.text.x = element_text(angle = 20, hjust = 1))

figure2 <- (p2a / p2b / p2c) +
  plot_annotation(
    title = "Gene-withdrawal and shared-gene sensitivity",
    subtitle = "Primary mean log-CPM effects; construction sensitivity is not experimental causal validation",
    tag_levels = "A",
    theme = theme(plot.title = element_text(size = 16, face = "bold"),
                  plot.subtitle = element_text(size = 10), plot.tag = element_text(face = "bold", size = 12))
  )
save_figure(figure2, "gene-jackknife-and-shared-gene-deletion", 15.5, 14.5)

# Figure set 3: selected inner ranks, full random-subspace nulls, and module reconstruction.
inner <- fread(file.path(model_dir, "inner-rank-selection.csv"))
inner[, `:=`(
  cohort_label = factor(unname(cohort_labels[held_out_cohort]), levels = unname(cohort_labels)),
  model_label = factor(toupper(model), levels = c("PCA", "NMF"))
)]
inner_source <- inner[, .(held_out_cohort, cohort_label, model, model_label, rank, inner_mean_nrmse, inner_samples)]
setorder(inner_source, held_out_cohort, model)
write_source(inner_source, "model-inner-selected-rank-source.csv")

random_null <- fread(file.path(model_dir, "random-subspace-null.csv.gz"))
random_summary <- fread(file.path(model_dir, "random-subspace-summary.csv"))
random_null <- merge(random_null, random_summary[, .(held_out_cohort, random_q95, random_mean, empirical_p)],
                     by = "held_out_cohort", all.x = TRUE, sort = FALSE)
random_null[, cohort_label := factor(unname(cohort_labels[held_out_cohort]), levels = unname(cohort_labels))]
random_source <- random_null[, .(held_out_cohort, cohort_label, iteration, rank,
                                 random_improvement_over_mean, observed_pca_improvement,
                                 random_mean, random_q95, empirical_p)]
setorder(random_source, held_out_cohort, iteration)
write_source(random_source, "model-random-subspace-all-iterations-source.csv")

feature <- fread(file.path(model_dir, "feature-reconstruction.csv"))[model %in% c("pca", "nmf")]
feature[, `:=`(
  cohort_label = factor(unname(cohort_labels[held_out_cohort]), levels = unname(cohort_labels)),
  model_label = factor(toupper(model), levels = c("PCA", "NMF")),
  module_label = factor(unname(module_labels[module_id]), levels = rev(module_order))
)]
feature_source <- feature[, .(held_out_cohort, cohort_label, model, model_label, module_id, module_label,
                              feature_correlation, feature_rmse)]
setorder(feature_source, held_out_cohort, model, module_id)
write_source(feature_source, "model-module-reconstruction-all-folds-source.csv")

module_summary <- fread(file.path(model_dir, "module-reconstruction-summary.csv"))
module_summary[, `:=`(
  model_label = factor(toupper(model), levels = c("PCA", "NMF")),
  module_label = factor(unname(module_labels[module_id]), levels = rev(module_order))
)]
module_summary_source <- module_summary[, .(model, model_label, module_id, module_label, cohorts_with_finite,
                                            median_feature_correlation, mean_feature_rmse,
                                            positive_correlation_cohorts)]
setorder(module_summary_source, model, module_id)
write_source(module_summary_source, "model-module-reconstruction-summary-source.csv")

p3a <- ggplot(inner_source, aes(model_label, cohort_label, fill = inner_mean_nrmse)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("rank %d\nNRMSE %.3f\nn = %d", rank, inner_mean_nrmse, inner_samples)),
            size = 2.75, lineheight = 0.95) +
  scale_fill_gradient(low = "#E7F2EF", high = "#B85C4A", name = "Inner mean\nNRMSE") +
  labs(x = NULL, y = NULL, title = "Donor-grouped inner selection",
       subtitle = "Displayed ranks are the selected minima retained for each outer cohort holdout") +
  base_theme + theme(panel.grid = element_blank())

p3b <- ggplot(random_source, aes(random_improvement_over_mean)) +
  geom_histogram(bins = 30, fill = "#8CA0B3", color = "white", linewidth = 0.2) +
  geom_vline(aes(xintercept = random_q95), linetype = 2, color = "#4C5967", linewidth = 0.55) +
  geom_vline(aes(xintercept = observed_pca_improvement), color = "#C44E52", linewidth = 0.75) +
  facet_wrap(~cohort_label, nrow = 1, scales = "free_y") +
  labs(x = "Improvement over training-mean baseline", y = "Random subspaces",
       title = "Complete matched-rank random-subspace distributions",
       subtitle = "All 500 draws per outer fold (2,000 total); dashed = random 95th percentile, red = observed PCA") +
  base_theme + theme(axis.text.x = element_text(angle = 20, hjust = 1))

p3c <- ggplot(feature_source, aes(cohort_label, module_label, fill = feature_correlation)) +
  geom_tile(color = "white", linewidth = 0.18) +
  facet_wrap(~model_label, nrow = 1) +
  scale_fill_gradient2(low = "#B54A4A", mid = "#F7F7F7", high = "#287D78", midpoint = 0,
                       limits = c(-1, 1), na.value = "grey80", name = "Held-out feature\ncorrelation") +
  labs(x = NULL, y = NULL, title = "Module-level reconstruction in every held-out cohort",
       subtitle = "Correlation is calculated across held-out donor-level samples; grey denotes undefined correlation") +
  base_theme + theme(axis.text.x = element_text(angle = 25, hjust = 1), panel.grid = element_blank())

p3d <- ggplot(module_summary_source, aes(median_feature_correlation, module_label, color = model_label)) +
  geom_vline(xintercept = 0, color = "grey70", linewidth = 0.4) +
  geom_line(aes(group = module_label), color = "grey75", linewidth = 0.5) +
  geom_point(size = 2.3) +
  scale_color_manual(values = c(PCA = "#287D78", NMF = "#D18700"), name = NULL) +
  scale_x_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5)) +
  labs(x = "Median held-out module correlation across cohorts", y = NULL,
       title = "Cross-cohort module reconstruction summary") +
  base_theme

figure3 <- ((p3a | p3b) / p3c / p3d) +
  plot_layout(heights = c(0.85, 1.35, 1.2), widths = c(0.8, 1.7)) +
  plot_annotation(
    title = "Nested model selection, random-subspace calibration, and module reconstruction",
    subtitle = "Complete cohort holdout; reconstruction transport does not imply disease prediction or causal validity",
    tag_levels = "A",
    theme = theme(plot.title = element_text(size = 16, face = "bold"),
                  plot.subtitle = element_text(size = 10), plot.tag = element_text(face = "bold", size = 12))
  )
save_figure(figure3, "model-selection-random-subspaces-and-reconstruction", 16, 17)

session <- capture.output(sessionInfo())
writeLines(session, file.path(rel_dir, "session-info.txt"), useBytes = TRUE)
cat("Created 3 independent figure sets, 11 panel source-data CSV files, PNG/PDF outputs, and session info.\n")
