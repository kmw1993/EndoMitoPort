#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
set.seed(260803)

processed_root <- file.path(root, "data", "processed")
result_root <- file.path(root, "results", "discovery-module-scoring")
dir.create(result_root, recursive = TRUE, showWarnings = FALSE)

module_table <- fread(file.path(root, "gene-modules", "modules-v1.0.0.csv"), encoding = "UTF-8")
modules <- setNames(strsplit(module_table$genes_pipe, "\\|"), module_table$machine_id)
module_names <- setNames(module_table$natural_name, module_table$machine_id)

extract_candidate_counts <- function(object) {
  keep <- object$qc_primary & object$endothelial_candidate
  if (!any(keep)) stop("No endothelial candidates in object")
  GetAssayData(object, assay = "RNA", layer = "counts")[, keep, drop = FALSE]
}

aggregate_sparse <- function(counts, groups) {
  groups <- factor(groups, levels = unique(groups))
  design <- sparseMatrix(
    i = seq_along(groups), j = as.integer(groups), x = 1,
    dims = c(length(groups), nlevels(groups)),
    dimnames = list(colnames(counts), levels(groups))
  )
  counts %*% design
}

score_modules <- function(pseudobulk_counts, cohort_id) {
  library_sizes <- Matrix::colSums(pseudobulk_counts)
  log_cpm <- log1p(t(t(pseudobulk_counts) / library_sizes) * 1e6)
  rows <- lapply(names(modules), function(module_id) {
    genes <- intersect(modules[[module_id]], rownames(log_cpm))
    if (!length(genes)) stop("No genes detected for module: ", module_id)
    scores <- Matrix::colMeans(log_cpm[genes, , drop = FALSE])
    detected <- Matrix::colSums(pseudobulk_counts[genes, , drop = FALSE] > 0)
    data.table(
      cohort_id = cohort_id,
      pseudobulk_id = colnames(pseudobulk_counts),
      module_id = module_id,
      module_name = unname(module_names[[module_id]]),
      score_log_cpm_mean = as.numeric(scores),
      genes_present = length(genes),
      genes_detected = as.integer(detected),
      detection_fraction = as.numeric(detected / length(genes)),
      library_size = as.numeric(library_sizes)
    )
  })
  rbindlist(rows)
}

process_gse159677 <- function() {
  object <- readRDS(file.path(processed_root, "GSE159677-qc.rds"))
  keep <- object$qc_primary & object$endothelial_candidate
  counts <- extract_candidate_counts(object)
  groups <- paste(object$donor_id[keep], object$region[keep], sep = "__")
  pb <- aggregate_sparse(counts, groups)
  saveRDS(pb, file.path(processed_root, "GSE159677-endothelial-candidate-pseudobulk.rds"), compress = TRUE)
  meta <- unique(data.table(
    pseudobulk_id = groups,
    donor_id = object$donor_id[keep],
    condition = object$condition[keep],
    region = object$region[keep]
  ))
  cell_counts <- as.data.table(table(pseudobulk_id = groups))
  meta <- merge(meta, cell_counts, by = "pseudobulk_id", all.x = TRUE)
  setnames(meta, "N", "candidate_cells")
  scores <- merge(score_modules(pb, "GSE159677"), meta, by = "pseudobulk_id", all.x = TRUE)
  rm(object, counts, pb); gc()
  scores
}

process_gse169471 <- function() {
  files <- list.files(processed_root, pattern = "^GSE169471-GSM[0-9]+-qc[.]rds$", full.names = TRUE)
  if (length(files) != 11) stop("Expected 11 GSE169471 library checkpoints, found ", length(files))
  donor_counts <- list()
  donor_meta <- list()
  candidate_cells <- integer()
  for (file in files) {
    object <- readRDS(file)
    keep <- object$qc_primary & object$endothelial_candidate
    counts <- extract_candidate_counts(object)
    donor <- unique(object$donor_id[keep])
    if (length(donor) != 1) stop("Expected one donor per library: ", basename(file))
    summed <- Matrix::rowSums(counts)
    if (donor %in% names(donor_counts)) donor_counts[[donor]] <- donor_counts[[donor]] + summed else donor_counts[[donor]] <- summed
    candidate_cells[[donor]] <- ifelse(donor %in% names(candidate_cells), candidate_cells[[donor]], 0L) + ncol(counts)
    donor_meta[[donor]] <- data.table(
      pseudobulk_id = donor,
      donor_id = donor,
      condition = unique(object$condition[keep]),
      region = "whole_lung"
    )
    rm(object, counts, summed); gc()
  }
  pb <- do.call(cbind, donor_counts)
  pb <- as(pb, "dgCMatrix")
  colnames(pb) <- names(donor_counts)
  saveRDS(pb, file.path(processed_root, "GSE169471-endothelial-candidate-pseudobulk.rds"), compress = TRUE)
  meta <- rbindlist(donor_meta)
  meta[, candidate_cells := as.integer(candidate_cells[pseudobulk_id])]
  scores <- merge(score_modules(pb, "GSE169471"), meta, by = "pseudobulk_id", all.x = TRUE)
  rm(pb); gc()
  scores
}

paired_effects <- function(scores) {
  wide <- dcast(scores, donor_id + module_id + module_name ~ region, value.var = "score_log_cpm_mean")
  wide[, difference_core_minus_adjacent := calcified_core - proximal_adjacent]
  wide[, .(
    comparison = "calcified_core_minus_proximal_adjacent",
    n_donors = .N,
    mean_difference = mean(difference_core_minus_adjacent),
    median_difference = median(difference_core_minus_adjacent),
    sd_difference = sd(difference_core_minus_adjacent),
    direction_consistency = max(mean(difference_core_minus_adjacent > 0), mean(difference_core_minus_adjacent < 0)),
    exact_sign_p = if (.N > 0 && all(difference_core_minus_adjacent != 0)) 2 * pbinom(min(sum(difference_core_minus_adjacent > 0), sum(difference_core_minus_adjacent < 0)), .N, 0.5) else NA_real_
  ), by = .(module_id, module_name)]
}

case_control_effects <- function(scores) {
  scores[, {
    case <- score_log_cpm_mean[condition == "IPAH"]
    ctrl <- score_log_cpm_mean[condition == "control"]
    pooled_sd <- sqrt(((length(case) - 1) * var(case) + (length(ctrl) - 1) * var(ctrl)) / (length(case) + length(ctrl) - 2))
    d <- ifelse(is.finite(pooled_sd) && pooled_sd > 0, (mean(case) - mean(ctrl)) / pooled_sd, NA_real_)
    correction <- 1 - 3 / (4 * (length(case) + length(ctrl)) - 9)
    list(
      comparison = "IPAH_minus_control",
      n_case = length(case),
      n_control = length(ctrl),
      mean_case = mean(case),
      mean_control = mean(ctrl),
      mean_difference = mean(case) - mean(ctrl),
      hedges_g = d * correction,
      wilcoxon_p = tryCatch(wilcox.test(case, ctrl, exact = FALSE)$p.value, error = function(e) NA_real_)
    )
  }, by = .(module_id, module_name)]
}

arterial_scores <- process_gse159677()
pah_scores <- process_gse169471()
all_scores <- rbindlist(list(arterial_scores, pah_scores), fill = TRUE)
arterial_effects <- paired_effects(arterial_scores)
pah_effects <- case_control_effects(pah_scores)

fwrite(all_scores, file.path(result_root, "donor-pseudobulk-module-scores.csv"))
fwrite(arterial_effects, file.path(result_root, "GSE159677-paired-module-effects.csv"))
fwrite(pah_effects, file.path(result_root, "GSE169471-case-control-module-effects.csv"))

coverage <- all_scores[, .(
  pseudobulks = uniqueN(pseudobulk_id),
  minimum_detection_fraction = min(detection_fraction),
  median_detection_fraction = median(detection_fraction),
  minimum_candidate_cells = as.numeric(min(candidate_cells)),
  median_candidate_cells = as.numeric(median(candidate_cells))
), by = .(cohort_id, module_id, module_name)]
fwrite(coverage, file.path(result_root, "module-coverage-audit.csv"))

write_json(list(
  status = "complete",
  generated_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  analysis_unit = "donor-region pseudobulk for GSE159677; donor pseudobulk for GSE169471",
  candidate_gate = "qc_primary AND endothelial_candidate; permissive gate pending final annotation sensitivity analysis",
  normalization = "log1p CPM from summed raw counts",
  module_version = "1.0.0 frozen",
  arterial_pseudobulks = uniqueN(arterial_scores$pseudobulk_id),
  pah_donors = uniqueN(pah_scores$donor_id),
  modules = length(modules),
  claim_boundary = "Discovery-scale transcriptomic module effects; not direct mitochondrial function or causality"
), file.path(result_root, "analysis-audit.json"), pretty = TRUE, auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(result_root, "session-info.txt"))
