#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(harmony)
  library(Matrix)
  library(data.table)
  library(jsonlite)
  library(ggplot2)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
processed <- file.path(root, "data", "processed")
out <- file.path(root, "results", "discovery-endothelial-annotation-v2")
fig_out <- file.path(root, "figures", "discovery-endothelial-annotation-v2")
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

identity_markers <- list(
  arterial = c("EFNB2", "SOX17", "GJA5", "GJA4", "DLL4", "HEY1", "SEMA3G", "FBLN5"),
  capillary_general = c("RGCC", "CA4", "EMCN", "GPIHBP1", "BTNL9", "KDR"),
  capillary_aerocyte = c("EDNRB", "TBX2", "FOXP2", "SOSTDC1", "CA4"),
  venous_postcapillary = c("ACKR1", "NR2F2", "SELP"),
  lymphatic = c("PROX1", "PDPN", "FLT4", "CCL21", "LYVE1")
)

state_markers <- list(
  inflammatory_activated = c("SELE", "VCAM1", "ICAM1", "CX3CL1", "CCL2", "IL6", "ANGPT2"),
  angiogenic = c("ESM1", "APLN", "ANGPT2", "KDR", "PGF", "CXCR4"),
  proliferating = c("MKI67", "TOP2A", "CENPF", "UBE2C", "TYMS", "PCNA"),
  endmt_like = c("VIM", "TAGLN", "ACTA2", "COL1A1", "COL3A1", "SNAI1", "SNAI2", "FN1"),
  quiescent_antithrombotic = c("KLF2", "KLF4", "NOS3", "THBD", "PROCR", "TFPI", "TEK", "ROBO4")
)

present_detected <- function(counts, genes) {
  genes <- intersect(genes, rownames(counts))
  if (!length(genes)) return(rep(0L, ncol(counts)))
  Matrix::colSums(counts[genes, , drop = FALSE] > 0)
}

strict_keep <- function(object) {
  counts <- GetAssayData(object, assay = "RNA", layer = "counts")
  object$qc_primary & present_detected(counts, strict_markers$positive) >= 2 &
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
  tab <- table(a, b); choose2 <- function(x) x * (x - 1) / 2; n <- sum(tab)
  index <- sum(choose2(tab)); row_sum <- sum(choose2(rowSums(tab))); col_sum <- sum(choose2(colSums(tab)))
  expected <- row_sum * col_sum / choose2(n); maximum <- (row_sum + col_sum) / 2
  if (maximum == expected) return(1); (index - expected) / (maximum - expected)
}

entropy_normalized <- function(x) {
  p <- prop.table(table(x)); if (length(p) <= 1) return(0)
  as.numeric(-sum(p * log(p)) / log(length(p)))
}

add_scores <- function(object, marker_sets, prefix) {
  data <- GetAssayData(object, assay = "RNA", layer = "data")
  for (label in names(marker_sets)) {
    genes <- intersect(marker_sets[[label]], rownames(data))
    object[[paste0(prefix, label)]] <- Matrix::colMeans(data[genes, , drop = FALSE])
  }
  object
}

assign_identity <- function(cluster_scores, cohort) {
  score_cols <- paste0("identity_score_", names(identity_markers))
  values <- as.matrix(cluster_scores[, ..score_cols])
  # Standardize each identity score across clusters so broadly expressed endothelial genes cannot dominate.
  z <- apply(values, 2, function(x) if (sd(x) > 0) as.numeric(scale(x)) else rep(0, length(x)))
  colnames(z) <- names(identity_markers)
  top <- max.col(z, ties.method = "first")
  sorted <- t(apply(z, 1, sort, decreasing = TRUE))
  labels <- colnames(z)[top]
  margin <- sorted[, 1] - sorted[, 2]

  # Systemic carotid plaque contains blood vascular endothelium but cannot reliably resolve capillary/venous identity.
  if (cohort == "GSE159677") {
    labels[labels %in% c("capillary_general", "capillary_aerocyte", "venous_postcapillary")] <- "blood_vascular_unclassified"
  }
  labels[margin < 0.35] <- "blood_vascular_unclassified"
  data.table(cluster = cluster_scores$cluster, vascular_identity_v2 = labels,
    identity_margin_z = as.numeric(margin), identity_confidence_v2 = fifelse(margin >= 0.8, "high", fifelse(margin >= 0.35, "moderate", "low")))
}

run_cohort <- function(cohort) {
  object <- load_cohort(cohort)
  object <- NormalizeData(object, verbose = FALSE)
  object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 2500, verbose = FALSE)
  VariableFeatures(object) <- setdiff(VariableFeatures(object), grep("^MT-|^RPS|^RPL", VariableFeatures(object), value = TRUE))
  object <- ScaleData(object, vars.to.regress = c("nCount_RNA", "percent.mt"), verbose = FALSE)
  object <- RunPCA(object, npcs = 30, verbose = FALSE)
  object <- RunHarmony(object, group.by.vars = "donor_id", reduction.use = "pca", dims.use = 1:20,
    theta = 1, lambda = 1, max.iter.harmony = 20, plot_convergence = FALSE, verbose = FALSE)
  object <- FindNeighbors(object, reduction = "harmony", dims = 1:20, verbose = FALSE)
  for (resolution in c(0.2, 0.4, 0.6)) object <- FindClusters(object, resolution = resolution, random.seed = 260803, verbose = FALSE)
  object$seurat_clusters <- object[["RNA_snn_res.0.4"]][, 1]
  Idents(object) <- object$seurat_clusters
  object <- RunUMAP(object, reduction = "harmony", dims = 1:20, seed.use = 260803, verbose = FALSE)
  object <- add_scores(object, identity_markers, "identity_score_")
  object <- add_scores(object, state_markers, "state_score_")

  score_cols <- c(paste0("identity_score_", names(identity_markers)), paste0("state_score_", names(state_markers)))
  meta <- as.data.table(object[[]], keep.rownames = "cell_id")
  cluster_scores <- meta[, lapply(.SD, mean), by = .(cluster = seurat_clusters), .SDcols = score_cols]
  identity <- assign_identity(cluster_scores, cohort)
  cluster_scores <- merge(cluster_scores, identity, by = "cluster")
  label_map <- setNames(cluster_scores$vascular_identity_v2, cluster_scores$cluster)
  conf_map <- setNames(cluster_scores$identity_confidence_v2, cluster_scores$cluster)
  object$vascular_identity_v2 <- unname(label_map[as.character(object$seurat_clusters)])
  object$identity_confidence_v2 <- unname(conf_map[as.character(object$seurat_clusters)])

  meta <- as.data.table(object[[]], keep.rownames = "cell_id")
  composition <- meta[, .(
    cells = .N, donors = uniqueN(donor_id), donor_entropy = entropy_normalized(donor_id),
    group_entropy = entropy_normalized(analysis_group), maximum_donor_fraction = as.numeric(max(prop.table(table(donor_id)))),
    maximum_group_fraction = as.numeric(max(prop.table(table(analysis_group)))), median_features = as.numeric(median(nFeature_RNA)),
    median_mito_percent = as.numeric(median(percent.mt))
  ), by = .(cluster = seurat_clusters, vascular_identity_v2, identity_confidence_v2)]
  composition[, cohort_id := cohort]; setcolorder(composition, "cohort_id")

  stability <- data.table(cohort_id = cohort, comparison = c("resolution_0.2_vs_0.4", "resolution_0.4_vs_0.6"),
    adjusted_rand_index = c(adjusted_rand(object[["RNA_snn_res.0.2"]][, 1], object[["RNA_snn_res.0.4"]][, 1]),
      adjusted_rand(object[["RNA_snn_res.0.4"]][, 1], object[["RNA_snn_res.0.6"]][, 1])))

  metadata_cols <- c("sample_id", "donor_id", "condition", "region", "analysis_group", "nCount_RNA", "nFeature_RNA", "percent.mt",
    "seurat_clusters", "vascular_identity_v2", "identity_confidence_v2", score_cols)
  fwrite(as.data.table(object[[]][, metadata_cols], keep.rownames = "cell_id"), file.path(out, paste0(cohort, "-cell-annotations-v2.csv.gz")))
  fwrite(cluster_scores, file.path(out, paste0(cohort, "-cluster-scores-v2.csv")))
  fwrite(composition, file.path(out, paste0(cohort, "-cluster-composition-v2.csv")))
  fwrite(stability, file.path(out, paste0(cohort, "-clustering-stability-v2.csv")))

  p1 <- DimPlot(object, group.by = "vascular_identity_v2", label = TRUE, repel = TRUE) + ggtitle(paste(cohort, "vascular identity v2"))
  p2 <- DimPlot(object, group.by = "donor_id") + ggtitle(paste(cohort, "Harmony donor audit"))
  ggsave(file.path(fig_out, paste0(cohort, "-identity-v2.png")), p1, width = 8, height = 6, dpi = 160)
  ggsave(file.path(fig_out, paste0(cohort, "-donor-v2.png")), p2, width = 8, height = 6, dpi = 160)

  list(cells = ncol(object), donors = uniqueN(object$donor_id), clusters = uniqueN(object$seurat_clusters),
    minimum_ari = min(stability$adjusted_rand_index), donor_dominated_clusters = sum(composition$maximum_donor_fraction > 0.8),
    donor_dominated_cells = sum(composition$cells[composition$maximum_donor_fraction > 0.8]),
    low_confidence_clusters = sum(cluster_scores$identity_confidence_v2 == "low"), identity_counts = as.list(table(object$vascular_identity_v2)))
}

results <- list(GSE159677 = run_cohort("GSE159677"), GSE169471 = run_cohort("GSE169471"))
write_json(list(status = "complete", annotation_version = "v2_harmony_two_axis",
  clustering_use = "Harmony donor correction is used only for clustering and vascular identity annotation; all disease effect estimates use uncorrected raw-count donor pseudobulk.",
  harmony = list(group = "donor_id", theta = 1, lambda = 1, dimensions = 20),
  identity_markers = identity_markers, state_markers = state_markers,
  identity_rule = "cluster-level identity scores standardized across clusters; top identity retained if z-margin >=0.35; carotid non-arterial blood vascular labels collapsed to unclassified",
  state_rule = "continuous independent state scores; no forced discrete state assignment",
  results = results), file.path(out, "annotation-v2-audit.json"), pretty = TRUE, auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
