#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
processed <- file.path(root, "data", "processed")
out <- file.path(root, "results", "discovery-endothelial-annotation")
fig_out <- file.path(root, "figures", "discovery-endothelial-annotation")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_out, recursive = TRUE, showWarnings = FALSE)
set.seed(260803)

strict_markers <- list(
  positive = c("PECAM1", "VWF", "CDH5", "KDR", "EMCN", "ENG", "ESAM", "PLVAP", "RAMP2", "EPAS1"),
  anchor = c("PECAM1", "CDH5", "CLDN5", "ESAM", "KDR", "EMCN", "ENG"),
  leukocyte = c("PTPRC", "LST1", "TYROBP", "FCER1G", "AIF1"),
  fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "COL3A1"),
  mural = c("ACTA2", "TAGLN", "MYL9", "RGS5", "CSPG4"),
  epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7")
)

subtype_markers <- list(
  arterial = c("EFNB2", "SOX17", "GJA5", "GJA4", "DLL4", "HEY1", "FBLN5", "SEMA3G"),
  capillary_general = c("RGCC", "CA4", "EDNRB", "EMCN", "GPIHBP1", "BTNL9", "PECAM1"),
  capillary_aerocyte = c("EDNRB", "TBX2", "FOXP2", "SOSTDC1", "KDR", "PECAM1"),
  venous_postcapillary = c("ACKR1", "NR2F2", "SELP", "VWF", "VCAM1", "PLVAP"),
  lymphatic = c("PROX1", "PDPN", "FLT4", "CCL21", "LYVE1"),
  angiogenic = c("ESM1", "APLN", "ANGPT2", "KDR", "PGF", "CXCR4"),
  inflammatory_activated = c("SELE", "VCAM1", "ICAM1", "CX3CL1", "CCL2", "IL6", "ANGPT2"),
  proliferating = c("MKI67", "TOP2A", "CENPF", "UBE2C", "TYMS", "PCNA"),
  endmt_like = c("VIM", "TAGLN", "ACTA2", "COL1A1", "COL3A1", "SNAI1", "SNAI2", "FN1")
)

present_detected <- function(counts, genes) {
  genes <- intersect(genes, rownames(counts))
  if (!length(genes)) return(rep(0L, ncol(counts)))
  Matrix::colSums(counts[genes, , drop = FALSE] > 0)
}

strict_keep <- function(object) {
  counts <- GetAssayData(object, assay = "RNA", layer = "counts")
  object$qc_primary &
    present_detected(counts, strict_markers$positive) >= 2 &
    present_detected(counts, strict_markers$anchor) >= 1 &
    present_detected(counts, strict_markers$leukocyte) <= 1 &
    present_detected(counts, strict_markers$fibroblast) <= 1 &
    present_detected(counts, strict_markers$mural) <= 1 &
    present_detected(counts, strict_markers$epithelial) <= 1
}

load_cohort <- function(cohort) {
  if (cohort == "GSE159677") {
    object <- readRDS(file.path(processed, "GSE159677-qc.rds"))
    object <- subset(object, cells = colnames(object)[strict_keep(object)])
    object$analysis_group <- object$region
    return(object)
  }
  files <- list.files(processed, pattern = "^GSE169471-GSM[0-9]+-qc[.]rds$", full.names = TRUE)
  objects <- lapply(files, function(file) {
    x <- readRDS(file)
    subset(x, cells = colnames(x)[strict_keep(x)])
  })
  object <- merge(objects[[1]], y = objects[-1], add.cell.ids = basename(files), merge.data = FALSE)
  object <- JoinLayers(object)
  object$analysis_group <- object$condition
  object
}

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  choose2 <- function(x) x * (x - 1) / 2
  n <- sum(tab)
  if (n < 2) return(NA_real_)
  index <- sum(choose2(tab))
  row_sum <- sum(choose2(rowSums(tab)))
  col_sum <- sum(choose2(colSums(tab)))
  expected <- row_sum * col_sum / choose2(n)
  maximum <- (row_sum + col_sum) / 2
  if (maximum == expected) return(1)
  (index - expected) / (maximum - expected)
}

entropy_normalized <- function(x) {
  p <- prop.table(table(x))
  if (length(p) <= 1) return(0)
  -sum(p * log(p)) / log(length(p))
}

score_marker_sets <- function(object) {
  data <- GetAssayData(object, assay = "RNA", layer = "data")
  for (label in names(subtype_markers)) {
    genes <- intersect(subtype_markers[[label]], rownames(data))
    object[[paste0("subtype_score_", label)]] <- Matrix::colMeans(data[genes, , drop = FALSE])
  }
  object
}

annotate_clusters <- function(object, cohort) {
  score_cols <- paste0("subtype_score_", names(subtype_markers))
  meta <- as.data.table(object[[]], keep.rownames = "cell_id")
  cluster_scores <- meta[, lapply(.SD, mean), by = .(cluster = seurat_clusters), .SDcols = score_cols]
  labels <- names(subtype_markers)
  values <- as.matrix(cluster_scores[, ..score_cols])
  best <- max.col(values, ties.method = "first")
  sorted <- t(apply(values, 1, sort, decreasing = TRUE))
  cluster_scores[, proposed_label := labels[best]]
  cluster_scores[, confidence_margin := sorted[, 1] - sorted[, 2]]
  cluster_scores[, annotation_confidence := fifelse(confidence_margin >= 0.20, "high", fifelse(confidence_margin >= 0.08, "moderate", "low"))]

  # Lymphatic and EndMT-like clusters remain flagged rather than silently treated as blood vascular endothelial subtypes.
  label_map <- setNames(cluster_scores$proposed_label, cluster_scores$cluster)
  conf_map <- setNames(cluster_scores$annotation_confidence, cluster_scores$cluster)
  object$consensus_subtype_v1 <- unname(label_map[as.character(object$seurat_clusters)])
  object$annotation_confidence_v1 <- unname(conf_map[as.character(object$seurat_clusters)])

  composition <- as.data.table(object[[]], keep.rownames = "cell_id")[, .(
    cells = .N,
    donors = uniqueN(donor_id),
    donor_entropy = as.numeric(entropy_normalized(donor_id)),
    group_entropy = as.numeric(entropy_normalized(analysis_group)),
    maximum_donor_fraction = as.numeric(max(prop.table(table(donor_id)))),
    maximum_group_fraction = as.numeric(max(prop.table(table(analysis_group)))),
    median_features = as.numeric(median(nFeature_RNA)),
    median_mito_percent = as.numeric(median(percent.mt))
  ), by = .(cluster = seurat_clusters, consensus_subtype_v1, annotation_confidence_v1)]
  composition[, cohort_id := cohort]
  setcolorder(composition, "cohort_id")

  list(object = object, cluster_scores = cluster_scores, composition = composition)
}

run_cohort <- function(cohort) {
  object <- load_cohort(cohort)
  object <- NormalizeData(object, verbose = FALSE)
  object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 2500, verbose = FALSE)
  excluded <- grep("^MT-|^RPS|^RPL", VariableFeatures(object), value = TRUE)
  VariableFeatures(object) <- setdiff(VariableFeatures(object), excluded)
  object <- ScaleData(object, vars.to.regress = c("nCount_RNA", "percent.mt"), verbose = FALSE)
  object <- RunPCA(object, npcs = 30, verbose = FALSE)
  object <- FindNeighbors(object, dims = 1:20, verbose = FALSE)
  for (resolution in c(0.2, 0.4, 0.6)) {
    object <- FindClusters(object, resolution = resolution, random.seed = 260803, verbose = FALSE)
  }
  object$seurat_clusters <- object[["RNA_snn_res.0.4"]][, 1]
  Idents(object) <- object$seurat_clusters
  object <- RunUMAP(object, dims = 1:20, seed.use = 260803, verbose = FALSE)
  object <- score_marker_sets(object)
  annotated <- annotate_clusters(object, cohort)
  object <- annotated$object

  stability <- data.table(
    cohort_id = cohort,
    comparison = c("resolution_0.2_vs_0.4", "resolution_0.4_vs_0.6"),
    adjusted_rand_index = c(
      adjusted_rand(object[["RNA_snn_res.0.2"]][, 1], object[["RNA_snn_res.0.4"]][, 1]),
      adjusted_rand(object[["RNA_snn_res.0.4"]][, 1], object[["RNA_snn_res.0.6"]][, 1])
    )
  )

  meta_cols <- c("sample_id", "donor_id", "condition", "region", "analysis_group", "nCount_RNA", "nFeature_RNA", "percent.mt", "seurat_clusters", "consensus_subtype_v1", "annotation_confidence_v1", paste0("subtype_score_", names(subtype_markers)))
  metadata <- as.data.table(object[[]][, meta_cols], keep.rownames = "cell_id")
  fwrite(metadata, file.path(out, paste0(cohort, "-cell-annotations.csv.gz")))
  fwrite(annotated$cluster_scores, file.path(out, paste0(cohort, "-cluster-marker-scores.csv")))
  fwrite(annotated$composition, file.path(out, paste0(cohort, "-cluster-composition-audit.csv")))
  fwrite(stability, file.path(out, paste0(cohort, "-clustering-stability.csv")))

  cluster_means <- AverageExpression(object, assays = "RNA", layer = "data", group.by = "seurat_clusters", verbose = FALSE)$RNA
  saveRDS(cluster_means, file.path(out, paste0(cohort, "-cluster-average-expression.rds")), compress = TRUE)

  p1 <- DimPlot(object, reduction = "umap", group.by = "consensus_subtype_v1", label = TRUE, repel = TRUE) + ggtitle(paste(cohort, "consensus subtype v1"))
  p2 <- DimPlot(object, reduction = "umap", group.by = "donor_id") + ggtitle(paste(cohort, "donor audit"))
  ggsave(file.path(fig_out, paste0(cohort, "-subtype-umap.png")), p1, width = 8, height = 6, dpi = 160)
  ggsave(file.path(fig_out, paste0(cohort, "-donor-umap.png")), p2, width = 8, height = 6, dpi = 160)

  list(
    cells = ncol(object), donors = uniqueN(object$donor_id), clusters = uniqueN(object$seurat_clusters),
    low_confidence_clusters = sum(annotated$cluster_scores$annotation_confidence == "low"),
    donor_dominated_clusters = sum(annotated$composition$maximum_donor_fraction > 0.80),
    group_dominated_clusters = sum(annotated$composition$maximum_group_fraction > 0.90),
    minimum_ari = min(stability$adjusted_rand_index),
    subtype_counts = as.list(table(object$consensus_subtype_v1))
  )
}

results <- list(GSE159677 = run_cohort("GSE159677"), GSE169471 = run_cohort("GSE169471"))
write_json(list(
  status = "complete",
  clustering = list(variable_features = 2500, excluded_features = "MT and ribosomal", regressors = c("nCount_RNA", "percent.mt"), pca_dimensions = 20, primary_resolution = 0.4, audit_resolutions = c(0.2, 0.6), random_seed = 260803),
  annotation_version = "consensus_subtype_v1_marker_cluster_based",
  subtype_markers = subtype_markers,
  confidence_rule = "cluster top-minus-second marker score: high >=0.20; moderate >=0.08; low <0.08",
  caveat = "Marker-cluster annotation is not yet external reference mapping; lymphatic and EndMT-like labels are flags requiring sensitivity exclusion.",
  results = results
), file.path(out, "annotation-audit.json"), pretty = TRUE, auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
