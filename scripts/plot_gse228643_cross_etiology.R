#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
input_dir <- file.path(root, "results", "GSE228643-cross-etiology")
source_dir <- file.path(root, "results", "submission-figure-source-data", "GSE228643-cross-etiology")
figure_dir <- file.path(root, "figures", "GSE228643-cross-etiology")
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

coverage <- fread(file.path(input_dir, "donor-coverage.csv"))
effects <- fread(file.path(input_dir, "cross-etiology-effects.csv"))
summary_table <- fread(file.path(input_dir, "cross-etiology-summary.csv"))
stopifnot(nrow(coverage) == 5L, sum(coverage$condition == "PHPF") == 3L, sum(coverage$condition == "control") == 2L)
stopifnot(nrow(effects) == 38L, uniqueN(effects$module_id) == 19L, uniqueN(effects$analysis_set) == 2L)
stopifnot(nrow(summary_table) == 2L, all(summary_table$modules_tested == 19L))

coverage[, donor_order := factor(donor_id, levels = c("Donor_4", "Donor_5", "PHPF_1", "PHPF_2", "PHPF_3"))]
primary <- effects[analysis_set == "primary_minimum_30_cells"]
primary[, module_label := unname(short_labels[module_id])]
stopifnot(!anyNA(primary$module_label), nrow(primary) == 19L)
primary_order <- primary[order(hedges_g), module_label]
primary[, module_label := factor(module_label, levels = primary_order)]

three_cohort <- melt(
  primary,
  id.vars = c("module_id", "module_label", "three_way_same_direction"),
  measure.vars = c("discovery_g", "replication_g", "hedges_g"),
  variable.name = "cohort", value.name = "hedges_g"
)
three_cohort[, cohort_label := factor(cohort,
  levels = c("discovery_g", "replication_g", "hedges_g"),
  labels = c("IPAH discovery\nGSE169471", "PAH replication\nGSE210248", "PH-PF\nGSE228643")
)]
three_cohort[, direction := fifelse(hedges_g > 0, "Positive", fifelse(hedges_g < 0, "Negative", "Zero"))]

pairwise <- rbindlist(list(
  primary[, .(comparison = "PH-PF vs IPAH discovery", x = discovery_g, y = hedges_g)],
  primary[, .(comparison = "PH-PF vs PAH replication", x = replication_g, y = hedges_g)]
))
pairwise[, comparison := factor(comparison, levels = c("PH-PF vs IPAH discovery", "PH-PF vs PAH replication"))]

three_cohort_export <- copy(three_cohort)
three_cohort_export[, cohort_label := gsub("\\n", " | ", as.character(cohort_label))]
fwrite(coverage, file.path(source_dir, "panel-A-donor-coverage.csv"))
fwrite(primary, file.path(source_dir, "panel-B-primary-cross-etiology-effects.csv"))
fwrite(three_cohort_export, file.path(source_dir, "panel-C-three-cohort-direction-matrix.csv"))
fwrite(pairwise, file.path(source_dir, "panel-D-pairwise-effect-correlations.csv"))
fwrite(summary_table, file.path(source_dir, "cross-etiology-summary.csv"))

condition_colors <- c(control = "#3B6FB6", PHPF = "#C44536")
p1 <- ggplot(coverage, aes(donor_order, strict_cells, fill = condition)) +
  geom_col(width = 0.72) +
  geom_hline(yintercept = 30, linetype = 2, color = "#444444") +
  geom_text(aes(label = strict_cells), vjust = -0.35, size = 3) +
  scale_fill_manual(values = condition_colors, labels = c(control = "Control", PHPF = "PH-PF")) +
  expand_limits(y = max(coverage$strict_cells) * 1.12) +
  labs(x = NULL, y = "Strict endothelial cells", fill = NULL,
       title = "A  GSE228643 donor coverage",
       subtitle = "All five donors exceed the frozen 30-cell primary threshold") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), axis.text.x = element_text(angle = 35, hjust = 1),
        plot.title = element_text(face = "bold"), legend.position = "bottom")

p2 <- ggplot(primary, aes(hedges_g, module_label, color = hedges_g > 0)) +
  geom_vline(xintercept = 0, color = "grey65") +
  geom_segment(aes(x = 0, xend = hedges_g, yend = module_label), linewidth = 0.65) +
  geom_point(size = 2.7) +
  scale_color_manual(values = c(`TRUE` = "#C44536", `FALSE` = "#3B6FB6"), guide = "none") +
  labs(x = "PH-PF minus control Hedges g", y = NULL,
       title = "B  Cross-etiology PH-PF effects",
       subtitle = "Primary strict gate; 3 PH-PF and 2 control donors") +
  theme_minimal(base_size = 9) +
  theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 8))

p3 <- ggplot(three_cohort, aes(cohort_label, module_label, fill = direction)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = ifelse(three_way_same_direction, "*", "")), size = 5, fontface = "bold") +
  scale_fill_manual(values = c(Negative = "#3B6FB6", Zero = "white", Positive = "#C44536"), name = "Effect direction") +
  labs(x = NULL, y = NULL, title = "C  Three-cohort direction matrix",
       subtitle = "Asterisks mark the 2 of 19 modules with the same direction in all three cohorts") +
  theme_minimal(base_size = 9) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold"), axis.text.y = element_text(size = 8),
        plot.title = element_text(face = "bold"), legend.position = "bottom")

rho_labels <- summary_table[analysis_set == "primary_minimum_30_cells",
  c(sprintf("Spearman rho = %.2f", spearman_discovery), sprintf("Spearman rho = %.2f", spearman_replication))]
label_table <- data.table(
  comparison = factor(c("PH-PF vs IPAH discovery", "PH-PF vs PAH replication"), levels = levels(pairwise$comparison)),
  label = rho_labels
)
p4 <- ggplot(pairwise, aes(x, y)) +
  geom_hline(yintercept = 0, color = "grey75") + geom_vline(xintercept = 0, color = "grey75") +
  geom_point(size = 2.5, color = "#2A8C82") +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7, color = "#444444") +
  geom_text(data = label_table, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.3, size = 3.1) +
  facet_wrap(~comparison, nrow = 1) +
  labs(x = "Comparator-cohort Hedges g", y = "PH-PF Hedges g",
       title = "D  Pairwise effect-vector agreement") +
  theme_minimal(base_size = 9) +
  theme(strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))

combined <- (p1 | p2) / (p3 | p4) + plot_layout(widths = c(0.82, 1.18), heights = c(0.9, 1.7)) +
  plot_annotation(
    title = "GSE228643: PH-PF cross-etiology comparison and three-cohort direction audit",
    subtitle = "Frozen 19-module donor-level effects; no retraining, module selection, or threshold tuning",
    theme = theme(plot.title = element_text(size = 15, face = "bold"), plot.subtitle = element_text(size = 10))
  )

ggsave(file.path(figure_dir, "GSE228643-PH-PF-cross-etiology.png"), combined,
       width = 16, height = 13, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "GSE228643-PH-PF-cross-etiology.pdf"), combined,
       width = 16, height = 13, device = cairo_pdf, bg = "white")
