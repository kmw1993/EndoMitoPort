#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
processed <- file.path(root, "data", "processed")
out <- file.path(root, "results", "strict-endothelial-module-scoring")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

module_table <- fread(file.path(root, "gene-modules", "modules-v1.0.0.csv"), encoding = "UTF-8")
modules <- setNames(strsplit(module_table$genes_pipe, "\\|"), module_table$machine_id)
module_names <- setNames(module_table$natural_name, module_table$machine_id)
cell_counts <- fread(file.path(root, "results", "strict-endothelial-gate", "strict-endothelial-cell-counts.csv"))

score_pb <- function(path, cohort) {
  counts <- readRDS(path)
  lib <- Matrix::colSums(counts)
  log_cpm <- log1p(t(t(counts) / lib) * 1e6)
  rbindlist(lapply(names(modules), function(id) {
    genes <- intersect(modules[[id]], rownames(log_cpm))
    detected <- Matrix::colSums(counts[genes, , drop = FALSE] > 0)
    data.table(
      cohort_id = cohort, pseudobulk_id = colnames(counts), module_id = id,
      module_name = unname(module_names[[id]]),
      score_log_cpm_mean = as.numeric(Matrix::colMeans(log_cpm[genes, , drop = FALSE])),
      genes_present = length(genes), genes_detected = as.integer(detected),
      detection_fraction = as.numeric(detected / length(genes)), library_size = as.numeric(lib)
    )
  }))
}

arterial <- score_pb(file.path(processed, "GSE159677-strict-endothelial-pseudobulk.rds"), "GSE159677")
arterial[, donor_id := sub("__.*", "", pseudobulk_id)]
arterial[, region := sub(".*__", "", pseudobulk_id)]
arterial <- merge(arterial, cell_counts[cohort_id == "GSE159677", .(pseudobulk_id, strict_cells)], by = "pseudobulk_id")

pah <- score_pb(file.path(processed, "GSE169471-strict-endothelial-pseudobulk.rds"), "GSE169471")
pah[, donor_id := pseudobulk_id]
pah <- merge(pah, cell_counts[cohort_id == "GSE169471", .(pseudobulk_id, condition, strict_cells)], by = "pseudobulk_id")

arterial_effect <- function(x) {
  wide <- dcast(x, donor_id + module_id + module_name ~ region, value.var = "score_log_cpm_mean")
  wide[, difference := calcified_core - proximal_adjacent]
  wide[, .(
    n_donors = .N, mean_difference = mean(difference), median_difference = median(difference),
    direction_consistency = max(mean(difference > 0), mean(difference < 0)),
    exact_sign_p = if (all(difference != 0)) 2 * pbinom(min(sum(difference > 0), sum(difference < 0)), .N, 0.5) else NA_real_
  ), by = .(module_id, module_name)]
}

pah_effect <- function(x, analysis_set) {
  x[, {
    case <- score_log_cpm_mean[condition == "IPAH"]
    control <- score_log_cpm_mean[condition == "control"]
    pooled_sd <- sqrt(((length(case) - 1) * var(case) + (length(control) - 1) * var(control)) / (length(case) + length(control) - 2))
    d <- ifelse(is.finite(pooled_sd) && pooled_sd > 0, (mean(case) - mean(control)) / pooled_sd, NA_real_)
    correction <- 1 - 3 / (4 * (length(case) + length(control)) - 9)
    list(
      analysis_set = analysis_set, n_case = length(case), n_control = length(control),
      mean_case = mean(case), mean_control = mean(control), mean_difference = mean(case) - mean(control),
      hedges_g = d * correction,
      wilcoxon_p = tryCatch(wilcox.test(case, control, exact = FALSE)$p.value, error = function(e) NA_real_)
    )
  }, by = .(module_id, module_name)]
}

arterial_effects <- arterial_effect(arterial)
pah_primary <- pah_effect(pah[strict_cells >= 50], "primary_minimum_50_cells")
pah_all <- pah_effect(pah, "sensitivity_all_donors")
pah_effects <- rbindlist(list(pah_primary, pah_all))

scores <- rbindlist(list(arterial, pah), fill = TRUE)
fwrite(scores, file.path(out, "strict-donor-module-scores.csv"))
fwrite(arterial_effects, file.path(out, "GSE159677-strict-paired-effects.csv"))
fwrite(pah_effects, file.path(out, "GSE169471-strict-effects.csv"))

coverage <- scores[, .(
  pseudobulks = uniqueN(pseudobulk_id), minimum_detection_fraction = min(detection_fraction),
  median_detection_fraction = median(detection_fraction), minimum_strict_cells = as.numeric(min(strict_cells))
), by = .(cohort_id, module_id, module_name)]
fwrite(coverage, file.path(out, "coverage-audit.csv"))

write_json(list(
  status = "complete", module_version = "1.0.0 frozen", gate = "strict_endothelial_v1",
  arterial_design = "three-donor paired core versus proximal adjacent",
  pah_primary_rule = "exclude donors with fewer than 50 strict endothelial cells, prespecified quality threshold",
  pah_primary_donors = unique(pah[strict_cells >= 50, donor_id]),
  pah_sensitivity_donors = unique(pah$donor_id),
  interpretation = "Transcriptomic module effects in marker-defined endothelial cells; final cluster/reference annotation remains required"
), file.path(out, "analysis-audit.json"), pretty = TRUE, auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
