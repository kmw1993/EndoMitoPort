#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
processed <- file.path(root, "data", "processed")
out <- file.path(root, "results", "endothelial-purity-audit")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

marker_sets <- list(
  endothelial_core = c("PECAM1", "VWF", "CDH5", "KDR", "ENG", "ESAM", "RAMP2", "EPAS1", "EMCN", "PLVAP"),
  leukocyte = c("PTPRC", "LST1", "TYROBP", "FCER1G", "CTSS", "AIF1"),
  fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "COL3A1", "PDGFRA"),
  smooth_muscle_pericyte = c("ACTA2", "TAGLN", "MYL9", "RGS5", "CSPG4", "MCAM"),
  epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7"),
  lymphatic_endothelial = c("PROX1", "PDPN", "FLT4", "CCL21", "LYVE1")
)

score_one <- function(path, cohort) {
  counts <- readRDS(path)
  lib <- Matrix::colSums(counts)
  log_cpm <- log1p(t(t(counts) / lib) * 1e6)
  result <- rbindlist(lapply(names(marker_sets), function(set_id) {
    genes <- intersect(marker_sets[[set_id]], rownames(log_cpm))
    data.table(
      cohort_id = cohort,
      pseudobulk_id = colnames(counts),
      marker_set = set_id,
      genes_present = length(genes),
      score_log_cpm_mean = as.numeric(Matrix::colMeans(log_cpm[genes, , drop = FALSE])),
      detected_fraction = as.numeric(Matrix::colSums(counts[genes, , drop = FALSE] > 0) / length(genes))
    )
  }))
  gene_rows <- rbindlist(lapply(unique(unlist(marker_sets)), function(gene) {
    if (!gene %in% rownames(log_cpm)) return(NULL)
    data.table(
      cohort_id = cohort,
      pseudobulk_id = colnames(counts),
      gene = gene,
      log_cpm = as.numeric(log_cpm[gene, ])
    )
  }))
  list(sets = result, genes = gene_rows)
}

arterial <- score_one(file.path(processed, "GSE159677-endothelial-candidate-pseudobulk.rds"), "GSE159677")
pah <- score_one(file.path(processed, "GSE169471-endothelial-candidate-pseudobulk.rds"), "GSE169471")
sets <- rbindlist(list(arterial$sets, pah$sets))
genes <- rbindlist(list(arterial$genes, pah$genes))
wide <- dcast(sets, cohort_id + pseudobulk_id ~ marker_set, value.var = "score_log_cpm_mean")
wide[, endothelial_minus_max_contaminant := endothelial_core - pmax(leukocyte, fibroblast, smooth_muscle_pericyte, epithelial)]
wide[, dominant_contaminant := apply(.SD, 1, function(x) names(x)[which.max(x)]), .SDcols = c("leukocyte", "fibroblast", "smooth_muscle_pericyte", "epithelial")]

fwrite(sets, file.path(out, "marker-set-scores.csv"))
fwrite(genes, file.path(out, "marker-gene-logcpm.csv"))
fwrite(wide, file.path(out, "pseudobulk-purity-summary.csv"))
write_json(list(
  status = "complete",
  rule = "Candidate pseudobulk should retain endothelial-core dominance; this audit cannot replace cell-level cluster annotation.",
  pseudobulks = nrow(wide),
  minimum_endothelial_margin = min(wide$endothelial_minus_max_contaminant),
  nonpositive_margin_count = sum(wide$endothelial_minus_max_contaminant <= 0)
), file.path(out, "audit.json"), pretty = TRUE, auto_unbox = TRUE)
