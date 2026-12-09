#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
projection_dir <- file.path(root, "results", "GSE155512-arterial-projection")
control_dir <- file.path(root, "results", "arterial-projection-negative-controls")
source_dir <- file.path(root, "results", "submission-figure-source-data", "GSE155512-arterial-controls")
figure_dir <- file.path(root, "figures", "GSE155512-arterial-controls")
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

coverage <- fread(file.path(projection_dir, "donor-coverage.csv"))
projection <- fread(file.path(projection_dir, "projection-results.csv"))
lomo <- fread(file.path(projection_dir, "leave-one-module-out-projection.csv"))
observed <- fread(file.path(control_dir, "observed-projection.csv"))
null <- fread(file.path(control_dir, "expression-matched-null.csv.gz"))
null_means <- unique(null[, .(iteration, mean_delta)])
null_summary <- fread(file.path(control_dir, "negative-control-summary.csv"))
permutation <- fread(file.path(control_dir, "paired-label-permutations.csv"))
stopifnot(nrow(coverage) == 3L, nrow(projection) == 3L, nrow(lomo) == 57L)
stopifnot(nrow(null_means) == 500L, null_summary$iterations == 500L, null_summary$eligible_donors == 2L)
stopifnot(uniqueN(permutation$permutation) == 8L, nrow(permutation) == 16L)

projection_source <- merge(projection, coverage, by = "donor_id")
projection_source[, eligible_30_cells := qc_marker_strict_cells >= 30]
lomo[, omitted_module_label := unname(short_labels[omitted_module])]
stopifnot(!anyNA(lomo$omitted_module_label))
lomo_source <- merge(lomo, projection[, .(donor_id, full_model_delta = delta_core_minus_adjacent)], by = "donor_id")
lomo_source[, change_from_full := delta_core_minus_adjacent - full_model_delta]
module_influence <- lomo_source[, .(
  maximum_absolute_change = max(abs(change_from_full)),
  minimum_delta = min(delta_core_minus_adjacent),
  maximum_delta = max(delta_core_minus_adjacent),
  donors_nonpositive = sum(delta_core_minus_adjacent <= 0)
), by = .(omitted_module, omitted_module_label)]
setorder(module_influence, maximum_absolute_change)
module_influence[, omitted_module_label := factor(omitted_module_label, levels = omitted_module_label)]

# expand.grid in the analysis varies the first discovery donor fastest.
config <- as.data.table(expand.grid(
  GSE159677_P1 = c(FALSE, TRUE),
  GSE159677_P2 = c(FALSE, TRUE),
  GSE159677_P3 = c(FALSE, TRUE)
))
config[, permutation := .I]
config[, configuration := sprintf(
  "P1 %s; P2 %s; P3 %s",
  ifelse(GSE159677_P1, "swapped", "original"),
  ifelse(GSE159677_P2, "swapped", "original"),
  ifelse(GSE159677_P3, "swapped", "original")
)]
permutation_source <- merge(permutation, config, by = "permutation", all.x = TRUE)
stopifnot(!anyNA(permutation_source$configuration))
permutation_source[, configuration := factor(configuration, levels = config$configuration)]
permutation_means <- unique(permutation_source[, .(permutation, configuration, mean_delta, observed_labeling)])

fwrite(projection_source, file.path(source_dir, "panel-A-arterial-projection.csv"))
fwrite(lomo_source, file.path(source_dir, "panel-B-leave-one-module-out.csv"))
fwrite(module_influence, file.path(source_dir, "panel-B-module-influence-summary.csv"))
fwrite(null_means, file.path(source_dir, "panel-C-expression-matched-random-modules.csv"))
fwrite(null_summary, file.path(source_dir, "panel-C-negative-control-summary.csv"))
fwrite(permutation_source, file.path(source_dir, "panel-D-exact-paired-label-configurations.csv"))

p1 <- ggplot(projection_source, aes(donor_id, delta_core_minus_adjacent, fill = eligible_30_cells)) +
  geom_hline(yintercept = 0, color = "grey55") +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("%.3f", delta_core_minus_adjacent)), vjust = -0.45, size = 3.1) +
  geom_text(aes(y = 0, label = sprintf("%d cells", qc_marker_strict_cells)), vjust = 1.4, size = 2.8) +
  scale_fill_manual(values = c(`TRUE` = "#2A8C82", `FALSE` = "#B7B7B7"),
                    labels = c(`TRUE` = "Eligible (at least 30 cells)", `FALSE` = "Below threshold"), name = NULL) +
  expand_limits(y = max(projection_source$delta_core_minus_adjacent) * 1.3) +
  labs(x = "External donor", y = "Core-minus-adjacent similarity delta",
       title = "A  Frozen arterial state projection",
       subtitle = "All donors shown; negative-control eligibility required at least 30 strict endothelial cells") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"), legend.position = "bottom")

p2 <- ggplot(module_influence, aes(maximum_absolute_change, omitted_module_label,
                                   color = donors_nonpositive > 0, size = donors_nonpositive)) +
  geom_point() +
  scale_color_manual(values = c(`TRUE` = "#C44536", `FALSE` = "#2A8C82"),
                     labels = c(`TRUE` = "At least one nonpositive delta", `FALSE` = "All deltas positive"), name = NULL) +
  scale_size_continuous(range = c(2.2, 5), breaks = 0:3, name = "Donors nonpositive") +
  labs(x = "Maximum absolute change from full projection", y = "Omitted frozen module",
       title = "B  Leave-one-module-out influence",
       subtitle = "Each point summarizes omission of one frozen module across the three donors") +
  theme_minimal(base_size = 9) +
  theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 8), legend.position = "bottom")

p3 <- ggplot(null_means, aes(mean_delta)) +
  geom_histogram(bins = 35, fill = "#7A8FA6", color = "white") +
  geom_vline(xintercept = null_summary$observed_mean_delta, color = "#C44536", linewidth = 1.1) +
  annotate("text", x = null_summary$observed_mean_delta, y = Inf,
           label = sprintf("Observed = %.3f\nEmpirical P = %.3f", null_summary$observed_mean_delta,
                           null_summary$empirical_p_mean_greater),
           hjust = -0.05, vjust = 1.2, color = "#C44536", size = 3.1) +
  labs(x = "Mean core-minus-adjacent projection delta", y = "Random module libraries",
       title = "C  500 expression-matched random-module libraries",
       subtitle = "Same-size gene-by-gene expression-decile matching; frozen module genes excluded") +
  theme_minimal(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))

p4 <- ggplot(permutation_means, aes(mean_delta, configuration, color = observed_labeling)) +
  geom_vline(xintercept = 0, color = "grey70") +
  geom_segment(aes(x = 0, xend = mean_delta, yend = configuration), color = "grey70") +
  geom_point(size = 3.1) +
  geom_text(aes(label = sprintf("%.3f", mean_delta)), nudge_x = 0.045 * sign(permutation_means$mean_delta), size = 2.7) +
  scale_color_manual(values = c(`TRUE` = "#C44536", `FALSE` = "#3B6FB6"),
                     labels = c(`TRUE` = "Observed labeling", `FALSE` = "Alternative exact configuration"), name = NULL) +
  labs(x = "Mean projection delta across eligible external donors", y = NULL,
       title = "D  All 8 exact paired-label configurations",
       subtitle = "Core and adjacent labels independently swapped within each of three discovery donors") +
  theme_minimal(base_size = 8.5) +
  theme(plot.title = element_text(face = "bold"), axis.text.y = element_text(size = 7.2), legend.position = "bottom")

combined <- (p1 | p2) / (p3 | p4) + plot_layout(widths = c(0.9, 1.1), heights = c(1, 1)) +
  plot_annotation(
    title = "GSE155512: frozen arterial projection and prespecified negative-control audit",
    subtitle = "Projection, leave-one-module-out influence, matched random modules, and exact paired-label configurations",
    theme = theme(plot.title = element_text(size = 15, face = "bold"), plot.subtitle = element_text(size = 10))
  )

ggsave(file.path(figure_dir, "GSE155512-arterial-projection-controls.png"), combined,
       width = 16, height = 13, dpi = 300, bg = "white")
ggsave(file.path(figure_dir, "GSE155512-arterial-projection-controls.pdf"), combined,
       width = 16, height = 13, device = cairo_pdf, bg = "white")
