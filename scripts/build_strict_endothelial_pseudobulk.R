#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
processed <- file.path(root, "data", "processed")
out <- file.path(root, "results", "strict-endothelial-gate")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

positive <- c("PECAM1", "VWF", "CDH5", "KDR", "EMCN", "ENG", "ESAM", "PLVAP", "RAMP2", "EPAS1")
anchor <- c("PECAM1", "CDH5", "CLDN5", "ESAM", "KDR", "EMCN", "ENG")
leukocyte <- c("PTPRC", "LST1", "TYROBP", "FCER1G", "AIF1")
fibroblast <- c("COL1A1", "COL1A2", "DCN", "LUM", "COL3A1")
mural <- c("ACTA2", "TAGLN", "MYL9", "RGS5", "CSPG4")
epithelial <- c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7")

present_detected <- function(counts, genes) {
  genes <- intersect(genes, rownames(counts))
  if (!length(genes)) return(rep(0L, ncol(counts)))
  Matrix::colSums(counts[genes, , drop = FALSE] > 0)
}

strict_gate <- function(object) {
  counts <- GetAssayData(object, assay = "RNA", layer = "counts")
  pos_n <- present_detected(counts, positive)
  anchor_n <- present_detected(counts, anchor)
  leuk_n <- present_detected(counts, leukocyte)
  fibro_n <- present_detected(counts, fibroblast)
  mural_n <- present_detected(counts, mural)
  epi_n <- present_detected(counts, epithelial)
  keep <- object$qc_primary & pos_n >= 2 & anchor_n >= 1 & leuk_n <= 1 & fibro_n <= 1 & mural_n <= 1 & epi_n <= 1
  list(
    keep = keep,
    audit = data.table(
      cell = colnames(object), pos_n = pos_n, anchor_n = anchor_n,
      leuk_n = leuk_n, fibro_n = fibro_n, mural_n = mural_n, epi_n = epi_n,
      strict_endothelial = keep
    )
  )
}

aggregate_sparse <- function(counts, groups) {
  groups <- factor(groups, levels = unique(groups))
  design <- sparseMatrix(i = seq_along(groups), j = as.integer(groups), x = 1,
    dims = c(length(groups), nlevels(groups)), dimnames = list(colnames(counts), levels(groups)))
  counts %*% design
}

process_arterial <- function() {
  object <- readRDS(file.path(processed, "GSE159677-qc.rds"))
  gate <- strict_gate(object)
  counts <- GetAssayData(object, assay = "RNA", layer = "counts")[, gate$keep, drop = FALSE]
  groups <- paste(object$donor_id[gate$keep], object$region[gate$keep], sep = "__")
  pb <- aggregate_sparse(counts, groups)
  saveRDS(pb, file.path(processed, "GSE159677-strict-endothelial-pseudobulk.rds"), compress = TRUE)
  summary <- data.table(cohort_id = "GSE159677", pseudobulk_id = names(table(groups)), strict_cells = as.integer(table(groups)))
  rm(object, counts, pb); gc()
  summary
}

process_pah <- function() {
  files <- list.files(processed, pattern = "^GSE169471-GSM[0-9]+-qc[.]rds$", full.names = TRUE)
  donors <- list(); cell_n <- integer(); conditions <- character()
  library_audit <- list()
  for (file in files) {
    object <- readRDS(file)
    gate <- strict_gate(object)
    donor <- unique(object$donor_id)
    counts <- GetAssayData(object, assay = "RNA", layer = "counts")[, gate$keep, drop = FALSE]
    summed <- Matrix::rowSums(counts)
    if (donor %in% names(donors)) donors[[donor]] <- donors[[donor]] + summed else donors[[donor]] <- summed
    cell_n[[donor]] <- ifelse(donor %in% names(cell_n), cell_n[[donor]], 0L) + ncol(counts)
    conditions[[donor]] <- unique(object$condition)
    library_audit[[length(library_audit) + 1]] <- data.table(
      cohort_id = "GSE169471", library_id = unique(object$sample_id), donor_id = donor,
      condition = unique(object$condition), qc_cells = sum(object$qc_primary),
      permissive_candidates = sum(object$endothelial_candidate), strict_cells = ncol(counts)
    )
    rm(object, counts, summed); gc()
  }
  pb <- as(do.call(cbind, donors), "dgCMatrix")
  colnames(pb) <- names(donors)
  saveRDS(pb, file.path(processed, "GSE169471-strict-endothelial-pseudobulk.rds"), compress = TRUE)
  fwrite(rbindlist(library_audit), file.path(out, "GSE169471-library-gate-audit.csv"))
  data.table(cohort_id = "GSE169471", pseudobulk_id = names(donors), condition = conditions[names(donors)], strict_cells = as.integer(cell_n[names(donors)]))
}

summary <- rbindlist(list(process_arterial(), process_pah()), fill = TRUE)
fwrite(summary, file.path(out, "strict-endothelial-cell-counts.csv"))
write_json(list(
  status = "complete",
  gate_name = "strict_endothelial_v1",
  positive_rule = "at least 2 positive genes and at least 1 endothelial anchor",
  exclusion_rule = "at most 1 detected gene from each contaminant class",
  positive = positive, anchor = anchor, leukocyte = leukocyte,
  fibroblast = fibroblast, mural = mural, epithelial = epithelial,
  minimum_cells_per_pseudobulk = min(summary$strict_cells),
  pseudobulks_below_50_cells = sum(summary$strict_cells < 50)
), file.path(out, "gate-audit.json"), pretty = TRUE, auto_unbox = TRUE)
