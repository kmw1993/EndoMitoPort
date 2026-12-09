#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
input_dir <- file.path(root, "results", "GSE210248-replication")
source_dir <- file.path(root, "results", "submission-figure-source-data", "GSE210248-independent-PAH")
figure_dir <- file.path(root, "figures", "GSE210248-independent-PAH")
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

short_labels <- c(
  EMMA_OXPHOS_RC_V1 = "OXPHOS", EMMA_TCA_CARBON_V1 = "TCA/carbon",
  EMMA_MITO_CA_HOMEOSTASIS_V1 = "Mito Ca2+", EMMA_ROS_GENERATION_V1 = "ROS generation",
  EMMA_ROS_DETOX_V1 = "ROS detox", EMMA_GSH_COQ_DEFENSE_V1 = "GSH/CoQ defence",
  EMMA_LIPID_PEROX_SUSCEPTIBILITY_V1 = "Lipid-perox susceptibility",
  EMMA_CRISTAE_MICOS_V1 = "OPA1-MICOS", EMMA_PHB_COMPLEX_AXIS_V1 = "PHB axis",
  EMMA_MTDNA_NUCLEOID_V1 = "mtDNA nucleoid", EMMA_MTDNA_MAINTENANCE_V1 = "mtDNA maintenance",
  EMMA_MOMP_PERMEABILITY_V1 = "MOMP/permeability",
  EMMA_MITO_DYNAMICS_TRANSPORT_V1 = "Dynamics/transport", EMMA_MITOPHAGY_QC_V1 = "Mitophagy QC",
  EMMA_AUTOPHAGY_LYSOSOME_V1 = "Autophagy/lysosome",
  EMMA_INNATE_MTDNA_IMMUNITY_V1 = "Innate mtDNA immunity",
  EMMA_ENDOTHELIAL_BARRIER_V1 = "Endothelial barrier",
  EMMA_ENDOTHELIAL_PROCOAG_ACTIVATION_V1 = "Procoagulant activation",
  EMMA_ENDOTHELIAL_ANTITHROMBOTIC_V1 = "Antithrombotic protection"
)
cell_labels <- c(
  primary_author_and_strict = "Author + strict",
  sensitivity_author = "Author annotation",
  sensitivity_strict = "Strict gate"
)
analysis_labels <- c(
  all_donors_minimum_10 = "Minimum 10 cells",
  secondary_minimum_30_cells = "Minimum 30 cells"
)

coverage <- fread(file.path(input_dir, "cell-set-donor-coverage.csv"))
effects <- fread(file.path(input_dir, "replication-effects.csv"))
summary_table <- fread(file.path(input_dir, "replication-summary.csv"))
stopifnot(nrow(coverage) == 18L, uniqueN(coverage$cell_set) == 3L, uniqueN(coverage$donor_id) == 6L)
stopifnot(nrow(effects) == 114L, uniqueN(effects$module_id) == 19L)
stopifnot(nrow(summary_table) == 6L, all(summary_table$modules_tested == 19L))

coverage[, `:=`(
  cell_set_label = unname(cell_labels[cell_set]),
  donor_order = factor(donor_id, levels = c("Donor_1", "Donor_2", "Donor_3", "PAH_1", "PAH_2", "PAH_3"))
)]
effects[, `:=`(
  module_label = unname(short_labels[module_id]),
  cell_set_label = unname(cell_labels[cell_set]),
  analysis_label = unname(analysis_labels[analysis_set])
)]
summary_table[, `:=`(
  cell_set_label = unname(cell_labels[cell_set]),
  analysis_label = unname(analysis_labels[analysis_set])
)]
stopifnot(!anyNA(effects$module_label), !anyNA(effects$cell_set_label), !anyNA(effects$analysis_label))

primary_order <- effects[cell_set == "primary_author_and_strict" & analysis_set == "all_donors_minimum_10"][order(hedges_g), module_label]
effects[, module_label := factor(module_label, levels = primary_order)]
effects[, configuration := factor(
  paste(cell_set_label, analysis_label, sep = "\n"),
  levels = as.vector(outer(unname(cell_labels), unname(analysis_labels), paste, sep = "\n"))
)]
coverage[, cell_set_label := factor(cell_set_label, levels = unname(cell_labels))]
summary_table[, configuration := factor(
  paste(cell_set_label, analysis_label, sep = "\n"),
  levels = levels(effects$configuration)
)]

summary_long <- melt(
  summary_table,
  id.vars = c("cell_set", "analysis_set", "cell_set_label", "analysis_label", "configuration", "modules_tested", "modules_direction_concordant"),
  measure.vars = c("concordance_fraction", "effect_correlation"),
  variable.name = "metric", value.name = "value"
)
summary_long[, metric_label := factor(metric,
  levels = c("concordance_fraction", "effect_correlation"),
  labels = c("Direction concordance", "Spearman effect correlation")
)]

coverage_export <- copy(coverage)
effects_export <- copy(effects)
summary_export <- copy(summary_long)
effects_export[, configuration := gsub("\\n", " | ", as.character(configuration))]
summary_export[, configuration := gsub("\\n", " | ", as.character(configuration))]
fwrite(coverage_export, file.path(source_dir, "panel-A-donor-cell-coverage.csv"))
fwrite(effects_export, file.path(source_dir, "panel-B-module-effects.csv"))
fwrite(summary_export, file.path(source_dir, "panel-C-replication-summary.csv"))

condition_colors <- c(control = "#3B6FB6", PAH = "#C44536")
p1 <- ggplot(coverage, aes(donor_order, cells, fill = condition)) +
  geom_col(width = 0.72) +
  geom_hline(yintercept = 10, linetype = 3, color = "#444444") +
  geom_hline(yintercept = 30, linetype = 2, color = "#444444") +
  facet_wrap(~cell_set_label, nrow = 1) +
  scale_y_log10(breaks = c(10, 30, 100, 300, 1000)) +
  scale_fill_manual(values = condition_colors, labels = c(control = "Control", PAH = "PAH")) +
  labs(x = NULL, y = "Endothelial cells per donor (log scale)", fill = NULL,
       title = "A  Prespecified cell sets and donor coverage",
       subtitle = "Horizontal lines mark the frozen 10-cell primary and 30-cell secondary thresholds") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"), legend.position = "bottom")

p2 <- ggplot(effects, aes(configuration, module_label, fill = pmax(pmin(hedges_g, 3), -3))) +
  geom_tile(color = "white", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", hedges_g)), size = 2.15) +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#C44536", midpoint = 0,
                       limits = c(-3, 3), name = "Hedges g\n(clipped)") +
  labs(x = NULL, y = NULL, title = "B  Independent PAH-minus-control effects across all frozen modules",
       subtitle = "No module selection, retraining, or threshold tuning") +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1, size = 7.5),
        axis.text.y = element_text(size = 8), plot.title = element_text(face = "bold"), legend.position = "right")

p3 <- ggplot(summary_long, aes(configuration, value, color = cell_set_label)) +
  geom_hline(data = data.table(metric_label = factor("Spearman effect correlation", levels = levels(summary_long$metric_label))),
             aes(yintercept = 0), inherit.aes = FALSE, color = "grey70") +
  geom_point(size = 3) +
  geom_text(aes(label = ifelse(metric == "concordance_fraction",
                               sprintf("%d/19", modules_direction_concordant), sprintf("%.2f", value))),
            nudge_y = 0.055, size = 2.8, show.legend = FALSE) +
  facet_wrap(~metric_label, scales = "free_y", nrow = 1) +
  scale_color_manual(values = setNames(c("#2A8C82", "#7A5AA6", "#D58A2A"), unname(cell_labels))) +
  labs(x = NULL, y = "Observed value", color = NULL,
       title = "C  Replication direction and effect-vector agreement",
       subtitle = "Concordance is defined against the frozen GSE169471 strict primary direction") +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 7.5), strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"), legend.position = "bottom")

combined <- p1 / p2 / p3 + plot_layout(heights = c(0.9, 2.2, 0.9)) +
  plot_annotation(
    title = "GSE210248: independent donor-level PAH replication under prespecified cell definitions",
    subtitle = "Three frozen endothelial cell sets evaluated at prespecified donor cell-count thresholds",
    theme = theme(plot.title = element_text(size = 15, face = "bold"), plot.subtitle = element_text(size = 10))
  )

ggsave(file.path(figure_dir, "GSE210248-independent-PAH-replication.png"), combined,
       width = 15, height = 17, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "GSE210248-independent-PAH-replication.pdf"), combined,
       width = 15, height = 17, device = cairo_pdf, bg = "white")
