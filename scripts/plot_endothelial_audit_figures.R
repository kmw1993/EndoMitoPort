#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(grid)
  library(patchwork)
  library(png)
  library(ragg)
  library(scales)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
set.seed(260804)

fig1_dir <- file.path(root, "figures", "endothelial-purity-gate-sensitivity")
res1_dir <- file.path(root, "results", "endothelial-purity-gate-sensitivity-figure")
fig2_dir <- file.path(root, "figures", "donor-dominance-annotation-revision")
res2_dir <- file.path(root, "results", "donor-dominance-annotation-revision-figure")
invisible(lapply(c(fig1_dir, res1_dir, fig2_dir, res2_dir), dir.create,
  recursive = TRUE, showWarnings = FALSE))

assert_columns <- function(x, required, source) {
  missing <- setdiff(required, names(x))
  if (length(missing)) stop(source, " is missing columns: ", paste(missing, collapse = ", "))
}

read_checked <- function(path, required = character(), expected_rows = NULL) {
  if (!file.exists(path)) stop("Missing input: ", path)
  x <- fread(path)
  assert_columns(x, required, path)
  if (!is.null(expected_rows) && nrow(x) != expected_rows) {
    stop(path, " has ", nrow(x), " rows; expected ", expected_rows)
  }
  x
}

pretty_label <- function(x) {
  x <- gsub("_", " ", x, fixed = TRUE)
  tools::toTitleCase(x)
}

short_pb <- function(x) {
  x <- sub("^GSE159677_", "", x)
  x <- sub("^GSE169471_", "", x)
  gsub("__", " | ", x, fixed = TRUE)
}

module_label <- function(x) {
  x <- sub("^EMMA_", "", x)
  x <- sub("_V1$", "", x)
  gsub("_", " ", x, fixed = TRUE)
}

base_theme <- theme_classic(base_size = 9, base_family = "sans") +
  theme(
    plot.title = element_text(face = "bold", size = 10.5, margin = margin(b = 6)),
    axis.title = element_text(face = "bold", size = 9),
    axis.text = element_text(color = "#222222", size = 7.5),
    legend.title = element_text(face = "bold", size = 8),
    legend.text = element_text(size = 7),
    strip.background = element_rect(fill = "#F1F3F5", color = "#4A4A4A", linewidth = 0.35),
    strip.text = element_text(face = "bold", size = 8),
    plot.margin = margin(7, 8, 7, 8)
  )

theme_set(base_theme)

save_figure <- function(plot, png_path, pdf_path, width, height) {
  agg_png(png_path, width = width, height = height, units = "in", res = 320,
    background = "white", scaling = 1)
  print(plot)
  dev.off()
  cairo_pdf(pdf_path, width = width, height = height, family = "sans",
    bg = "white", onefile = TRUE)
  print(plot)
  dev.off()
}

write_caption <- function(lines, path) {
  writeLines(lines, path, useBytes = TRUE)
}

make_validation <- function(paths, expected_rows = rep(NA_integer_, length(paths))) {
  out <- rbindlist(lapply(seq_along(paths), function(i) {
    path <- paths[[i]]
    exists <- file.exists(path)
    rows <- if (exists && grepl("[.]csv$", path, ignore.case = TRUE)) nrow(fread(path)) else NA_integer_
    bytes <- if (exists) as.numeric(file.info(path)$size) else NA_real_
    expected <- expected_rows[[i]]
    passed <- exists && bytes > 0 && (is.na(expected) || identical(as.integer(rows), as.integer(expected)))
    data.table(
      artifact = normalizePath(path, winslash = "/", mustWork = FALSE),
      exists = exists,
      rows = rows,
      expected_rows = expected,
      bytes = bytes,
      passed = passed
    )
  }))
  if (!all(out$passed)) stop("Artifact validation failed")
  out
}

# Figure 1: permissive candidate purity and strict-gate sensitivity.
purity_path <- file.path(root, "results", "endothelial-purity-audit", "pseudobulk-purity-summary.csv")
set_path <- file.path(root, "results", "endothelial-purity-audit", "marker-set-scores.csv")
gate_path <- file.path(root, "results", "strict-endothelial-gate", "GSE169471-library-gate-audit.csv")
permissive_path <- file.path(root, "results", "discovery-module-scoring", "GSE169471-case-control-module-effects.csv")
strict_path <- file.path(root, "results", "strict-endothelial-module-scoring", "GSE169471-strict-effects.csv")

purity <- read_checked(purity_path,
  c("cohort_id", "pseudobulk_id", "endothelial_core", "endothelial_minus_max_contaminant", "dominant_contaminant"), 15)
marker_sets <- read_checked(set_path,
  c("cohort_id", "pseudobulk_id", "marker_set", "genes_present", "score_log_cpm_mean", "detected_fraction"), 90)
gate <- read_checked(gate_path,
  c("cohort_id", "library_id", "donor_id", "condition", "qc_cells", "permissive_candidates", "strict_cells"), 11)
permissive <- read_checked(permissive_path, c("module_id", "module_name", "hedges_g"), 19)
strict_all <- read_checked(strict_path, c("module_id", "module_name", "analysis_set", "hedges_g"), 38)
strict <- strict_all[analysis_set == "primary_minimum_50_cells"]
if (nrow(strict) != 19) stop("Strict primary effect table must contain 19 modules")

effect <- merge(
  permissive[, .(module_id, module_name, permissive_hedges_g = hedges_g)],
  strict[, .(module_id, strict_hedges_g = hedges_g)],
  by = "module_id", all = TRUE
)
if (nrow(effect) != 19 || anyNA(effect[, .(permissive_hedges_g, strict_hedges_g)])) {
  stop("Permissive and strict module effects did not merge one-to-one")
}
effect[, module_label := module_label(module_id)]
effect[, direction_concordant := sign(permissive_hedges_g) == sign(strict_hedges_g)]
gate[, retention_fraction := strict_cells / permissive_candidates]
gate[, library_label := paste0(donor_id, " / ", library_id)]
purity[, pseudobulk_label := short_pb(pseudobulk_id)]
purity[, passes_dominance_audit := endothelial_minus_max_contaminant > 0]
marker_sets[, pseudobulk_label := short_pb(pseudobulk_id)]
marker_sets[, marker_set_label := factor(pretty_label(marker_set), levels = rev(c(
  "Endothelial Core", "Leukocyte", "Fibroblast", "Smooth Muscle Pericyte", "Epithelial", "Lymphatic Endothelial"
)))]

cohort_order <- c("GSE159677", "GSE169471")
pb_order <- purity[order(factor(cohort_id, cohort_order), endothelial_minus_max_contaminant), pseudobulk_label]
marker_sets[, pseudobulk_label := factor(pseudobulk_label, levels = pb_order)]
purity[, pseudobulk_label := factor(pseudobulk_label, levels = pb_order)]

fwrite(marker_sets, file.path(res1_dir, "panel-a-marker-set-scores-source.csv"))
fwrite(purity, file.path(res1_dir, "panel-b-purity-margin-source.csv"))
fwrite(gate, file.path(res1_dir, "panel-c-gate-retention-source.csv"))
fwrite(effect, file.path(res1_dir, "panel-d-module-effect-sensitivity-source.csv"))

p1a <- ggplot(marker_sets, aes(marker_set_label, pseudobulk_label, fill = score_log_cpm_mean)) +
  geom_tile(color = "white", linewidth = 0.25) +
  facet_grid(cohort_id ~ ., scales = "free_y", space = "free_y") +
  scale_fill_gradientn(colors = c("#F7FBFF", "#9ECAE1", "#3182BD", "#08306B"),
    name = "Mean log(CPM + 1)") +
  labs(title = "A  Marker-set expression in permissive pseudobulk", x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "right")

contaminant_colors <- c(
  epithelial = "#E69F00", fibroblast = "#009E73", leukocyte = "#D55E00",
  smooth_muscle_pericyte = "#7B3294"
)
p1b <- ggplot(purity, aes(endothelial_minus_max_contaminant, pseudobulk_label,
    color = dominant_contaminant, shape = passes_dominance_audit)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#555555", linewidth = 0.45) +
  geom_segment(aes(x = 0, xend = endothelial_minus_max_contaminant, yend = pseudobulk_label),
    linewidth = 0.6, color = "#B8B8B8") +
  geom_point(size = 2.4, stroke = 0.5) +
  facet_grid(cohort_id ~ ., scales = "free_y", space = "free_y") +
  scale_color_manual(values = contaminant_colors, labels = pretty_label, name = "Largest contaminant set") +
  scale_shape_manual(values = c(`FALSE` = 4, `TRUE` = 16), labels = c("Failed", "Passed"),
    name = "Endothelial dominance") +
  labs(
    title = sprintf("B  Endothelial-core dominance (%d/%d permissive pseudobulk failed)",
      sum(!purity$passes_dominance_audit), nrow(purity)),
    x = "Endothelial-core score minus largest contaminant score", y = NULL
  ) +
  theme(legend.position = "bottom")

gate_long <- melt(gate,
  id.vars = c("cohort_id", "library_id", "donor_id", "condition", "library_label", "retention_fraction"),
  measure.vars = c("permissive_candidates", "strict_cells"),
  variable.name = "gate", value.name = "cells")
gate_long[, gate := factor(gate, levels = c("permissive_candidates", "strict_cells"),
  labels = c("Permissive candidate", "Strict endothelial"))]
gate_order <- gate[order(retention_fraction), library_label]
gate_long[, library_label := factor(library_label, levels = gate_order)]
p1c <- ggplot(gate_long, aes(cells, library_label, color = gate, shape = gate)) +
  geom_line(aes(group = library_label), color = "#BDBDBD", linewidth = 0.55) +
  geom_point(size = 2.3) +
  scale_x_log10(labels = label_number(big.mark = ","), expand = expansion(mult = c(0.05, 0.12))) +
  scale_color_manual(values = c("Permissive candidate" = "#999999", "Strict endothelial" = "#0072B2")) +
  scale_shape_manual(values = c("Permissive candidate" = 1, "Strict endothelial" = 16)) +
  labs(
    title = sprintf("C  Library-level gate retention (%s to %s cells; %.1f%% retained)",
      format(sum(gate$permissive_candidates), big.mark = ",", scientific = FALSE),
      format(sum(gate$strict_cells), big.mark = ",", scientific = FALSE),
      100 * sum(gate$strict_cells) / sum(gate$permissive_candidates)),
    x = "Cells (log10 scale)", y = NULL, color = NULL, shape = NULL
  ) +
  theme(legend.position = "bottom")

r_gate <- cor(effect$permissive_hedges_g, effect$strict_hedges_g)
axis_lim <- max(abs(c(effect$permissive_hedges_g, effect$strict_hedges_g))) * 1.12
p1d <- ggplot(effect, aes(permissive_hedges_g, strict_hedges_g, color = direction_concordant)) +
  geom_hline(yintercept = 0, color = "#B8B8B8", linewidth = 0.4) +
  geom_vline(xintercept = 0, color = "#B8B8B8", linewidth = 0.4) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#555555", linewidth = 0.45) +
  geom_point(size = 2.2) +
  geom_text_repel(aes(label = module_label), size = 2.15, family = "sans", max.overlaps = Inf,
    box.padding = 0.22, point.padding = 0.12, segment.size = 0.25, seed = 260804) +
  annotate("label", x = -Inf, y = Inf, hjust = -0.05, vjust = 1.15,
    label = sprintf("Pearson r = %.3f", r_gate), size = 2.8) +
  coord_fixed(xlim = c(-axis_lim, axis_lim), ylim = c(-axis_lim, axis_lim), clip = "off") +
  scale_color_manual(values = c(`TRUE` = "#0072B2", `FALSE` = "#D55E00"),
    labels = c(`TRUE` = "Concordant", `FALSE` = "Discordant"), name = "Effect direction") +
  labs(
    title = "D  PAH module effects are gate-sensitive",
    x = "Permissive gate Hedges g (rejected sensitivity analysis)",
    y = "Strict gate Hedges g (primary analysis)"
  ) +
  theme(legend.position = "bottom")

figure1 <- (p1a | p1b) / (p1c | p1d) +
  plot_layout(heights = c(1.05, 1), guides = "keep") +
  plot_annotation(
    title = "Endothelial purity, contaminant-marker burden and cell-gate sensitivity",
    subtitle = "Discovery cohorts; all values are reproduced from existing audit and donor-level module-effect tables",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, family = "sans"),
      plot.subtitle = element_text(size = 9.5, color = "#444444", family = "sans"),
      plot.margin = margin(8, 8, 8, 8)
    )
  )

fig1_png <- file.path(fig1_dir, "endothelial-purity-gate-sensitivity.png")
fig1_pdf <- file.path(fig1_dir, "endothelial-purity-gate-sensitivity.pdf")
save_figure(figure1, fig1_png, fig1_pdf, 15.5, 11.5)

caption1 <- c(
  "# Figure caption draft",
  "",
  "**Endothelial purity, contaminant-marker burden and cell-gate sensitivity in the discovery cohorts.**",
  "(A) Mean log(CPM + 1) scores for the endothelial-core and five lineage-associated marker sets in each permissively selected donor or donor-region pseudobulk from GSE159677 and GSE169471. Scores are means across the genes present in each predefined marker set. (B) Endothelial-core dominance, calculated as the endothelial-core score minus the largest score among the leukocyte, fibroblast, smooth-muscle/pericyte and epithelial contaminant sets. Values at or below zero failed the prespecified dominance audit; 10 of 15 permissive pseudobulk samples failed. Point color identifies the largest contaminant set. (C) Numbers of permissive endothelial candidates and cells retained by the strict endothelial gate in each GSE169471 library. The strict gate required detection of at least two endothelial-positive genes and at least one endothelial anchor, while permitting no more than one detected gene from each leukocyte, fibroblast, mural and epithelial exclusion set. Across libraries, 2,953 of 9,382 permissive candidates (31.5%) were retained. (D) Donor-level IPAH-versus-control Hedges g estimates for 19 frozen mitochondrial modules under permissive and strict gating. The strict estimates use the primary minimum-50-cell donor set; the permissive estimates are shown only as a rejected sensitivity analysis. The cross-gate Pearson correlation was 0.181. Dashed diagonal indicates equality; color indicates effect-direction concordance.",
  "",
  "Interpretation boundary: marker-set scores are transcriptomic purity diagnostics, not direct measurements of endothelial identity or mitochondrial function. The permissive gate did not pass the purity audit and is not used for primary disease inference."
)
write_caption(caption1, file.path(res1_dir, "figure-caption-draft.md"))

# Figure 2: donor dominance before correction and annotation revision.
cohorts <- c("GSE159677", "GSE169471")
composition <- rbindlist(lapply(cohorts, function(cohort) {
  v1 <- read_checked(file.path(root, "results", "discovery-endothelial-annotation",
    paste0(cohort, "-cluster-composition-audit.csv")),
    c("cohort_id", "cluster", "cells", "maximum_donor_fraction", "donor_entropy"))
  v2 <- read_checked(file.path(root, "results", "discovery-endothelial-annotation-v2",
    paste0(cohort, "-cluster-composition-v2.csv")),
    c("cohort_id", "cluster", "cells", "maximum_donor_fraction", "donor_entropy"))
  v1[, annotation_stage := "Naive PCA / annotation v1"]
  v2[, annotation_stage := "Harmony / annotation v2"]
  rbindlist(list(v1, v2), fill = TRUE)
}), fill = TRUE)
composition[, donor_dominated := maximum_donor_fraction > 0.80]
composition[, cluster_id := as.character(cluster)]

transitions <- rbindlist(lapply(cohorts, function(cohort) {
  v1 <- read_checked(file.path(root, "results", "discovery-endothelial-annotation",
    paste0(cohort, "-cell-annotations.csv.gz")), c("cell_id", "consensus_subtype_v1"))
  v2 <- read_checked(file.path(root, "results", "discovery-endothelial-annotation-v2",
    paste0(cohort, "-cell-annotations-v2.csv.gz")), c("cell_id", "vascular_identity_v2"))
  if (anyDuplicated(v1$cell_id) || anyDuplicated(v2$cell_id)) stop("Duplicated cell IDs in ", cohort)
  joined <- merge(v1[, .(cell_id, annotation_v1 = consensus_subtype_v1)],
    v2[, .(cell_id, annotation_v2 = vascular_identity_v2)], by = "cell_id", all = TRUE)
  if (nrow(joined) != nrow(v1) || anyNA(joined)) stop("Cell-level v1/v2 matching failed for ", cohort)
  tab <- joined[, .(cells = .N), by = .(annotation_v1, annotation_v2)]
  tab[, fraction_within_v1 := cells / sum(cells), by = annotation_v1]
  tab[, cohort_id := cohort]
  tab
}))

umap_assets <- rbindlist(lapply(cohorts, function(cohort) {
  data.table(
    cohort_id = cohort,
    annotation_stage = c("Naive PCA / annotation v1", "Harmony / annotation v2"),
    image_path = c(
      file.path(root, "figures", "discovery-endothelial-annotation", paste0(cohort, "-donor-umap.png")),
      file.path(root, "figures", "discovery-endothelial-annotation-v2", paste0(cohort, "-donor-v2.png"))
    ),
    generation_script = c("scripts/annotate_discovery_endothelium.R", "scripts/annotate_discovery_endothelium_v2.R"),
    random_seed = 260803L,
    reduction = c("PCA", "Harmony")
  )
}))
if (any(!file.exists(umap_assets$image_path))) stop("One or more audited UMAP images are missing")
umap_assets[, bytes := as.numeric(file.info(image_path)$size)]
umap_assets[, image_path := normalizePath(image_path, winslash = "/", mustWork = TRUE)]

fwrite(umap_assets, file.path(res2_dir, "panels-a-b-umap-asset-provenance.csv"))
fwrite(composition, file.path(res2_dir, "panel-c-donor-dominance-source.csv"))
fwrite(transitions, file.path(res2_dir, "panel-d-annotation-transition-source.csv"))

raster_plot <- function(path, title) {
  image <- readPNG(path)
  ggplot() +
    annotation_custom(rasterGrob(image, interpolate = TRUE), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(title = title) +
    theme_void(base_family = "sans") +
    theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5, margin = margin(b = 3)),
      plot.margin = margin(2, 2, 2, 2))
}

naive_pair <- wrap_plots(
  raster_plot(file.path(root, "figures", "discovery-endothelial-annotation", "GSE159677-donor-umap.png"), "GSE159677"),
  raster_plot(file.path(root, "figures", "discovery-endothelial-annotation", "GSE169471-donor-umap.png"), "GSE169471"),
  nrow = 1
) + plot_annotation(title = "A  Naive PCA UMAPs reveal donor-structured clusters",
  theme = theme(plot.title = element_text(face = "bold", size = 11, family = "sans")))

harmony_pair <- wrap_plots(
  raster_plot(file.path(root, "figures", "discovery-endothelial-annotation-v2", "GSE159677-donor-v2.png"), "GSE159677"),
  raster_plot(file.path(root, "figures", "discovery-endothelial-annotation-v2", "GSE169471-donor-v2.png"), "GSE169471"),
  nrow = 1
) + plot_annotation(title = "B  Donor-corrected Harmony UMAP audit",
  theme = theme(plot.title = element_text(face = "bold", size = 11, family = "sans")))

stage_colors <- c("Naive PCA / annotation v1" = "#D55E00", "Harmony / annotation v2" = "#0072B2")
summary_dom <- composition[, .(
  dominated_cells = sum(cells[donor_dominated]), total_cells = sum(cells),
  dominated_clusters = sum(donor_dominated), total_clusters = .N
), by = .(cohort_id, annotation_stage)]
summary_dom[, label := sprintf("%d/%d cells (%.1f%%)", dominated_cells, total_cells,
  100 * dominated_cells / total_cells)]

p2c <- ggplot(composition, aes(maximum_donor_fraction, cells, color = annotation_stage,
    shape = donor_dominated)) +
  geom_vline(xintercept = 0.80, linetype = "dashed", color = "#555555", linewidth = 0.45) +
  geom_point(size = 2.3, alpha = 0.85, position = position_jitter(width = 0, height = 8, seed = 260804)) +
  facet_wrap(~ cohort_id, scales = "free_y") +
  scale_color_manual(values = stage_colors, name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c("No", "Yes"),
    name = ">80% from one donor") +
  scale_x_continuous(labels = label_percent(accuracy = 1), limits = c(0, 1.02)) +
  scale_y_continuous(labels = label_number(big.mark = ",")) +
  labs(title = "C  Donor dominance decreases after donor correction",
    subtitle = paste(summary_dom$cohort_id, sub(" / annotation.*", "", summary_dom$annotation_stage),
      summary_dom$label, collapse = "; "),
    x = "Maximum donor fraction within cluster", y = "Cells in cluster") +
  theme(legend.position = "bottom", plot.subtitle = element_text(size = 6.8, color = "#444444"))

transitions[, annotation_v1_label := pretty_label(annotation_v1)]
transitions[, annotation_v2_label := pretty_label(annotation_v2)]
p2d <- ggplot(transitions, aes(annotation_v2_label, annotation_v1_label, fill = fraction_within_v1)) +
  geom_tile(color = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%d\n%.0f%%", cells, 100 * fraction_within_v1)), size = 2.15,
    color = ifelse(transitions$fraction_within_v1 >= 0.55, "white", "#222222")) +
  facet_wrap(~ cohort_id, scales = "free") +
  scale_fill_gradientn(colors = c("#F7FBFF", "#6BAED6", "#08306B"), labels = label_percent(),
    name = "Fraction within\nv1 label") +
  labs(title = "D  Cell-matched annotation revision (v1 to v2)",
    x = "Revised vascular identity (v2)", y = "Initial mixed identity/state label (v1)") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "bottom")

figure2 <- naive_pair / harmony_pair / (p2c | p2d) +
  plot_layout(heights = c(1, 1, 1.15)) +
  plot_annotation(
    title = "Donor dominance and revision of endothelial annotation",
    subtitle = "Strict-gated discovery endothelial cells; Harmony was used only for clustering and vascular-identity annotation",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, family = "sans"),
      plot.subtitle = element_text(size = 9.5, color = "#444444", family = "sans"),
      plot.margin = margin(8, 8, 8, 8)
    )
  )

fig2_png <- file.path(fig2_dir, "donor-dominance-annotation-revision.png")
fig2_pdf <- file.path(fig2_dir, "donor-dominance-annotation-revision.pdf")
save_figure(figure2, fig2_png, fig2_pdf, 15.5, 18)

caption2 <- c(
  "# Figure caption draft",
  "",
  "**Donor dominance and revision of endothelial annotation in the strict-gated discovery cohorts.**",
  "(A) Existing deterministic UMAP audits from the initial analysis, generated from the first 20 principal components after regression of library size and mitochondrial percentage and colored by donor. Several naive clusters were dominated by a single donor. (B) Existing deterministic donor-audit UMAPs after Harmony correction by donor (theta = 1, lambda = 1; 20 dimensions), with clustering performed at resolution 0.4. Harmony was used only for clustering and vascular-identity annotation. (C) Maximum donor fraction and cell count for every cluster before and after donor correction. Filled points identify clusters in which more than 80% of cells came from one donor. Donor-dominated cells decreased from 3,587 of 4,719 to 658 of 4,719 in GSE159677 and from 1,331 of 2,953 to 429 of 2,953 in GSE169471. Cluster identifiers are stage-specific and are not treated as matched across analyses. (D) Cell-matched transition from initial cluster labels (v1) to revised vascular identities (v2). All 4,719 GSE159677 cells and all 2,953 GSE169471 cells matched uniquely by cell identifier. The revision separated vascular identity from activation-state scores, removed VWF, VCAM1 and PLVAP from the venous/postcapillary identity set, standardized identity scores across clusters, and collapsed biologically unresolved carotid non-arterial vascular labels to blood-vascular unclassified. Tiles show cell counts and the percentage of each v1 label assigned to each v2 identity.",
  "",
  "Interpretation boundary: donor correction supports clustering and annotation only. All disease-effect estimates in the project remain based on uncorrected raw-count donor pseudobulk. The UMAP panels are embedded from the existing fixed-seed analysis outputs because the original scripts did not export UMAP coordinates; no coordinates were inferred from raster images."
)
write_caption(caption2, file.path(res2_dir, "figure-caption-draft.md"))

validation1_path <- file.path(res1_dir, "artifact-validation.csv")
validation1 <- make_validation(
  c(fig1_png, fig1_pdf,
    file.path(res1_dir, "panel-a-marker-set-scores-source.csv"),
    file.path(res1_dir, "panel-b-purity-margin-source.csv"),
    file.path(res1_dir, "panel-c-gate-retention-source.csv"),
    file.path(res1_dir, "panel-d-module-effect-sensitivity-source.csv"),
    file.path(res1_dir, "figure-caption-draft.md")),
  c(NA, NA, 90, 15, 11, 19, NA)
)
fwrite(validation1, validation1_path)

validation2_path <- file.path(res2_dir, "artifact-validation.csv")
validation2 <- make_validation(
  c(fig2_png, fig2_pdf,
    file.path(res2_dir, "panels-a-b-umap-asset-provenance.csv"),
    file.path(res2_dir, "panel-c-donor-dominance-source.csv"),
    file.path(res2_dir, "panel-d-annotation-transition-source.csv"),
    file.path(res2_dir, "figure-caption-draft.md")),
  c(NA, NA, 4, nrow(composition), nrow(transitions), NA)
)
fwrite(validation2, validation2_path)

cat("Figure 1 PNG:", fig1_png, "\n")
cat("Figure 1 PDF:", fig1_pdf, "\n")
cat("Figure 2 PNG:", fig2_png, "\n")
cat("Figure 2 PDF:", fig2_pdf, "\n")
cat("Figure 1 source rows: A=90, B=15, C=11, D=19\n")
cat("Figure 2 source rows: A/B=4, C=", nrow(composition), ", D=", nrow(transitions), "\n", sep = "")
cat("All artifact checks passed.\n")
