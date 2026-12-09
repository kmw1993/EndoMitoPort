#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
raw_archive <- file.path(root, "data", "raw", "GSE155512", "GSE155512_RAW.tar")
processed <- file.path(root, "data", "processed")
out <- file.path(root, "results", "GSE155512-arterial-projection")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

module_table <- fread(file.path(root, "gene-modules", "modules-v1.0.0.csv"), encoding = "UTF-8")
modules <- setNames(strsplit(module_table$genes_pipe, "\\|"), module_table$machine_id)
module_names <- setNames(module_table$natural_name, module_table$machine_id)
strict_markers <- list(
  positive = c("PECAM1", "VWF", "CDH5", "KDR", "EMCN", "ENG", "ESAM", "PLVAP", "RAMP2", "EPAS1"),
  anchor = c("PECAM1", "CDH5", "CLDN5", "ESAM", "KDR", "EMCN", "ENG"),
  leukocyte = c("PTPRC", "LST1", "TYROBP", "FCER1G", "AIF1"),
  fibroblast = c("COL1A1", "COL1A2", "DCN", "LUM", "COL3A1"),
  mural = c("ACTA2", "TAGLN", "MYL9", "RGS5", "CSPG4"),
  epithelial = c("EPCAM", "KRT8", "KRT18", "KRT19", "KRT7")
)

row_detected <- function(counts, genes) {
  genes <- intersect(genes, rownames(counts)); if (!length(genes)) return(rep(0L, ncol(counts)))
  Matrix::colSums(counts[genes, , drop = FALSE] > 0)
}

strict_gate <- function(counts) {
  nfeature <- Matrix::colSums(counts > 0); ncount <- Matrix::colSums(counts)
  mt <- grep("^MT-", rownames(counts)); pct <- if (length(mt)) Matrix::colSums(counts[mt, , drop = FALSE]) / ncount * 100 else rep(0, ncol(counts))
  keep <- nfeature >= 200 & nfeature <= 7500 & ncount <= 50000 & pct <= 30 &
    row_detected(counts, strict_markers$positive) >= 2 & row_detected(counts, strict_markers$anchor) >= 1 &
    row_detected(counts, strict_markers$leukocyte) <= 1 & row_detected(counts, strict_markers$fibroblast) <= 1 &
    row_detected(counts, strict_markers$mural) <= 1 & row_detected(counts, strict_markers$epithelial) <= 1
  list(keep = keep, nfeature = nfeature, ncount = ncount, percent_mito = pct)
}

score_vector <- function(count_vector, donor_id) {
  lib <- sum(count_vector); log_cpm <- log1p(count_vector / lib * 1e6)
  rbindlist(lapply(names(modules), function(id) {
    genes <- intersect(modules[[id]], names(log_cpm))
    data.table(donor_id = donor_id, module_id = id, module_name = unname(module_names[[id]]),
      score_log_cpm_mean = mean(log_cpm[genes]), genes_present = length(genes),
      detection_fraction = mean(count_vector[genes] > 0), library_size = lib)
  }))
}

temp <- tempfile("gse155512_"); dir.create(temp); on.exit(unlink(temp, recursive = TRUE), add = TRUE)
utils::untar(raw_archive, exdir = temp)
files <- list.files(temp, pattern = "matrix[.]txt[.]gz$", full.names = TRUE)
if (length(files) != 3) stop("Expected three donor matrices")
all_scores <- list(); coverage <- list(); pseudobulk <- list()
for (file in files) {
  donor_id <- sub("_matrix.*", "", sub("^GSM[0-9]+_", "", basename(file)))
  dt <- fread(file, sep = "\t", header = TRUE, check.names = FALSE)
  genes <- dt[[1]]; dt[[1]] <- NULL
  dense <- as.matrix(dt); storage.mode(dense) <- "numeric"; rownames(dense) <- genes
  counts <- as(dense, "dgCMatrix"); rm(dt, dense); gc()
  gate <- strict_gate(counts)
  selected <- counts[, gate$keep, drop = FALSE]
  pb <- Matrix::rowSums(selected); names(pb) <- rownames(selected)
  pseudobulk[[donor_id]] <- pb
  all_scores[[donor_id]] <- score_vector(pb, donor_id)
  coverage[[donor_id]] <- data.table(donor_id = donor_id, total_cells = ncol(counts), qc_marker_strict_cells = sum(gate$keep),
    median_features_strict = if (sum(gate$keep)) median(gate$nfeature[gate$keep]) else NA_real_,
    median_mito_strict = if (sum(gate$keep)) median(gate$percent_mito[gate$keep]) else NA_real_)
  rm(counts, selected, pb, gate); gc()
}

scores <- rbindlist(all_scores); coverage <- rbindlist(coverage)
fwrite(scores, file.path(out, "donor-module-scores.csv")); fwrite(coverage, file.path(out, "donor-coverage.csv"))
saveRDS(pseudobulk, file.path(processed, "GSE155512-strict-endothelial-pseudobulk-list.rds"), compress = TRUE)

# Discovery-only centroids from strict endothelial donor-region scores.
discovery <- fread(file.path(root, "results", "strict-endothelial-module-scoring", "strict-donor-module-scores.csv"))[cohort_id == "GSE159677"]
discovery[, z_discovery := as.numeric(scale(score_log_cpm_mean)), by = module_id]
centroids <- discovery[, .(centroid_z = mean(z_discovery)), by = .(region, module_id)]
centroid_wide <- dcast(centroids, module_id ~ region, value.var = "centroid_z")
setorder(centroid_wide, module_id)

projection <- scores[, {
  current <- .SD[match(centroid_wide$module_id, module_id)]
  x <- rank(current$score_log_cpm_mean, ties.method = "average")
  core <- rank(centroid_wide$calcified_core, ties.method = "average")
  adjacent <- rank(centroid_wide$proximal_adjacent, ties.method = "average")
  sim_core <- cor(x, core, method = "pearson")
  sim_adj <- cor(x, adjacent, method = "pearson")
  list(similarity_core = sim_core, similarity_adjacent = sim_adj, delta_core_minus_adjacent = sim_core - sim_adj)
}, by = donor_id]

# Leave-one-module-out sensitivity checks the projection is not driven by one module.
lomo <- rbindlist(lapply(unique(scores$donor_id), function(donor) {
  x0 <- scores[donor_id == donor][match(centroid_wide$module_id, module_id)]$score_log_cpm_mean
  rbindlist(lapply(seq_len(nrow(centroid_wide)), function(j) {
    keep <- setdiff(seq_len(nrow(centroid_wide)), j)
    x <- rank(x0[keep]); core <- rank(centroid_wide$calcified_core[keep]); adjacent <- rank(centroid_wide$proximal_adjacent[keep])
    data.table(donor_id = donor, omitted_module = centroid_wide$module_id[j],
      delta_core_minus_adjacent = cor(x, core) - cor(x, adjacent))
  }))
}))
fwrite(centroids, file.path(out, "frozen-discovery-centroids.csv"))
fwrite(projection, file.path(out, "projection-results.csv"))
fwrite(lomo, file.path(out, "leave-one-module-out-projection.csv"))

write_json(list(status = "complete", donors = nrow(coverage), strict_cells = as.list(setNames(coverage$qc_marker_strict_cells, coverage$donor_id)),
  minimum_cells = min(coverage$qc_marker_strict_cells), projection_rule = "protocol/arterial-replication-projection-freeze.json",
  all_donors_positive_delta = all(projection$delta_core_minus_adjacent > 0),
  leave_one_module_out_all_positive = all(lomo$delta_core_minus_adjacent > 0),
  claim_boundary = "State portability only; replication cohorts have no adjacent or healthy comparator."),
  file.path(out, "projection-audit.json"), pretty = TRUE, auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
