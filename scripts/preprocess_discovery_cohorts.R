#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
cohort <- if (length(args)) args[[1]] else "all"
root <- normalizePath(file.path(dirname(sub("--file=", "", commandArgs()[grep("--file=", commandArgs())])), ".."), mustWork = TRUE)
raw_root <- file.path(root, "data", "raw")
out_root <- file.path(root, "data", "processed")
result_root <- file.path(root, "results")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

qc_bounds <- list(min_features = 200, max_features = 7500, max_counts = 50000, max_mito_percent = 30)
endothelial_positive <- c("PECAM1", "VWF", "CDH5", "KDR", "EMCN", "ENG", "ESAM", "PLVAP", "RAMP2", "EPAS1")
endothelial_negative <- c("PTPRC", "EPCAM", "COL1A1", "COL1A2", "DCN", "ACTA2", "TAGLN")

add_qc <- function(object) {
  object[["percent.mt"]] <- PercentageFeatureSet(object, pattern = "^MT-")
  object$qc_primary <- object$nFeature_RNA >= qc_bounds$min_features &
    object$nFeature_RNA <= qc_bounds$max_features &
    object$nCount_RNA <= qc_bounds$max_counts &
    object$percent.mt <= qc_bounds$max_mito_percent
  object
}

find_endothelial_candidates <- function(object) {
  keep <- which(object$qc_primary)
  object <- subset(object, cells = colnames(object)[keep])
  object <- NormalizeData(object, verbose = FALSE)
  present_pos <- intersect(endothelial_positive, rownames(object))
  present_neg <- intersect(endothelial_negative, rownames(object))
  pos <- Matrix::colMeans(GetAssayData(object, assay = "RNA", layer = "data")[present_pos, , drop = FALSE])
  neg <- Matrix::colMeans(GetAssayData(object, assay = "RNA", layer = "data")[present_neg, , drop = FALSE])
  object$endothelial_marker_score <- pos - neg
  object$endothelial_positive_detected <- Matrix::colSums(GetAssayData(object, assay = "RNA", layer = "counts")[present_pos, , drop = FALSE] > 0)
  # This is a permissive candidate gate, not the final cell annotation.
  object$endothelial_candidate <- object$endothelial_positive_detected >= 2 & object$endothelial_marker_score > 0
  object
}

summarize_object <- function(object, cohort_id, sample_id, donor_id, condition, region) {
  data.frame(
    cohort_id = cohort_id,
    sample_id = sample_id,
    donor_id = donor_id,
    condition = condition,
    region = region,
    cells_loaded = ncol(object),
    cells_primary_qc = sum(object$qc_primary),
    endothelial_candidates = sum(object$endothelial_candidate),
    median_features_primary = median(object$nFeature_RNA[object$qc_primary]),
    median_counts_primary = median(object$nCount_RNA[object$qc_primary]),
    median_mito_primary = median(object$percent.mt[object$qc_primary]),
    stringsAsFactors = FALSE
  )
}

process_gse159677 <- function() {
  cohort_id <- "GSE159677"
  archive <- file.path(raw_root, cohort_id, "GSE159677_AGGREGATEMAPPED-tisCAR6samples_featurebcmatrixfiltered.tar.gz")
  temp <- tempfile("gse159677_")
  dir.create(temp)
  on.exit(unlink(temp, recursive = TRUE), add = TRUE)
  utils::untar(archive, exdir = temp)
  counts <- Read10X(file.path(temp, "outs", "filtered_feature_bc_matrix"), gene.column = 2)
  if (is.list(counts)) counts <- counts[["Gene Expression"]]
  object <- CreateSeuratObject(counts, project = cohort_id, min.cells = 0, min.features = 0)
  suffix <- sub(".*-", "", colnames(object))
  map <- data.frame(
    suffix = as.character(1:6),
    sample_id = paste0("GSM483752", 3:8),
    donor_id = rep(paste0("GSE159677_P", 1:3), each = 2),
    region = rep(c("calcified_core", "proximal_adjacent"), 3),
    stringsAsFactors = FALSE
  )
  idx <- match(suffix, map$suffix)
  if (anyNA(idx)) stop("Unmapped GSE159677 barcode suffix")
  object$sample_id <- map$sample_id[idx]
  object$donor_id <- map$donor_id[idx]
  object$condition <- "atherosclerosis"
  object$region <- map$region[idx]
  object <- add_qc(object)
  object <- find_endothelial_candidates(object)
  saveRDS(object, file.path(out_root, "GSE159677-qc.rds"), compress = FALSE)
  summaries <- do.call(rbind, lapply(unique(object$sample_id), function(sample_id) {
    cells <- colnames(object)[object$sample_id == sample_id]
    x <- subset(object, cells = cells)
    summarize_object(x, cohort_id, sample_id, unique(x$donor_id), unique(x$condition), unique(x$region))
  }))
  fwrite(summaries, file.path(result_root, "GSE159677-qc-summary.csv"))
  summaries
}

parse_gse169471 <- function(member) {
  bits <- strsplit(sub("_raw_feature_bc_matrix.h5$", "", basename(member)), "_")[[1]]
  gsm <- bits[[1]]
  donor_raw <- bits[[2]]
  donor <- if (donor_raw == "SC31D") "SC31" else if (donor_raw %in% c("SC155", "SC156")) "SC156" else donor_raw
  condition <- if (bits[[3]] == "IPAH") "IPAH" else "control"
  region <- if (grepl("CONlow", member)) "whole_lung_lower" else if (grepl("CONup", member)) "whole_lung_upper" else "whole_lung"
  list(sample_id = gsm, donor_id = donor, condition = condition, region = region)
}

process_gse169471 <- function() {
  cohort_id <- "GSE169471"
  archive <- file.path(raw_root, cohort_id, "GSE169471_RAW.tar")
  members <- utils::untar(archive, list = TRUE)
  members <- members[grepl("\\.h5$", members)]
  summaries <- list()
  for (member in members) {
    meta <- parse_gse169471(member)
    object_path <- file.path(out_root, paste0(cohort_id, "-", meta$sample_id, "-qc.rds"))
    if (file.exists(object_path)) {
      message("Reusing checkpoint: ", basename(object_path))
      object <- readRDS(object_path)
    } else {
      temp <- tempfile("gse169471_")
      dir.create(temp)
      utils::untar(archive, files = member, exdir = temp)
      h5_path <- file.path(temp, member)
      counts <- Read10X_h5(h5_path, use.names = TRUE, unique.features = TRUE)
      if (is.list(counts)) counts <- counts[["Gene Expression"]]
      object <- CreateSeuratObject(counts, project = cohort_id, min.cells = 0, min.features = 0)
      object$sample_id <- meta$sample_id
      object$donor_id <- meta$donor_id
      object$condition <- meta$condition
      object$region <- meta$region
      object <- add_qc(object)
      # Raw 10x matrices contain all called and empty droplets; remove clear empty droplets
      # before normalization while preserving a permissive disease-state QC boundary.
      object <- subset(object, subset = nFeature_RNA >= 100)
      object <- find_endothelial_candidates(object)
      saveRDS(object, object_path, compress = FALSE)
      unlink(temp, recursive = TRUE)
      rm(counts)
    }
    summaries[[length(summaries) + 1]] <- summarize_object(
      object, cohort_id, meta$sample_id, meta$donor_id, meta$condition, meta$region
    )
    rm(object)
    gc()
  }
  summary <- do.call(rbind, summaries)
  fwrite(summary, file.path(result_root, "GSE169471-qc-summary.csv"))
  summary
}

all_summaries <- list()
if (cohort %in% c("all", "GSE159677")) all_summaries[["GSE159677"]] <- process_gse159677()
if (cohort %in% c("all", "GSE169471")) all_summaries[["GSE169471"]] <- process_gse169471()
combined <- do.call(rbind, all_summaries)
fwrite(combined, file.path(result_root, paste0("discovery-preprocessing-", cohort, "-summary.csv")))
writeLines(capture.output(sessionInfo()), file.path(result_root, paste0("discovery-preprocessing-", cohort, "-session-info.txt")))
write_json(
  list(
    cohort = cohort,
    qc_bounds = qc_bounds,
    endothelial_positive = endothelial_positive,
    endothelial_negative = endothelial_negative,
    summary = combined
  ),
  file.path(result_root, paste0("discovery-preprocessing-", cohort, "-audit.json")),
  pretty = TRUE,
  auto_unbox = TRUE
)
