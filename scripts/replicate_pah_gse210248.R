#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(jsonlite)
})

script_arg <- commandArgs()[grep("--file=", commandArgs())]
root <- normalizePath(file.path(dirname(sub("--file=", "", script_arg)), ".."), mustWork = TRUE)
raw_root <- file.path(root, "data", "raw", "GSE210248")
processed <- file.path(root, "data", "processed")
out <- file.path(root, "results", "GSE210248-replication")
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

present_detected <- function(counts, genes) {
  genes <- intersect(genes, rownames(counts))
  if (!length(genes)) return(rep(0L, ncol(counts)))
  Matrix::colSums(counts[genes, , drop = FALSE] > 0)
}

strict_gate <- function(counts, nfeature, ncount, pct_mito) {
  qc <- nfeature >= 200 & nfeature <= 7500 & ncount <= 50000 & pct_mito <= 30
  qc & present_detected(counts, strict_markers$positive) >= 2 &
    present_detected(counts, strict_markers$anchor) >= 1 &
    present_detected(counts, strict_markers$leukocyte) <= 1 &
    present_detected(counts, strict_markers$fibroblast) <= 1 &
    present_detected(counts, strict_markers$mural) <= 1 &
    present_detected(counts, strict_markers$epithelial) <= 1
}

aggregate_sparse <- function(counts, groups) {
  groups <- factor(groups, levels = unique(groups))
  design <- sparseMatrix(i = seq_along(groups), j = as.integer(groups), x = 1,
    dims = c(length(groups), nlevels(groups)), dimnames = list(colnames(counts), levels(groups)))
  counts %*% design
}

score_modules <- function(counts, cell_set) {
  lib <- Matrix::colSums(counts)
  log_cpm <- log1p(t(t(counts) / lib) * 1e6)
  rbindlist(lapply(names(modules), function(id) {
    genes <- intersect(modules[[id]], rownames(log_cpm))
    detected <- Matrix::colSums(counts[genes, , drop = FALSE] > 0)
    data.table(cell_set = cell_set, donor_id = colnames(counts), module_id = id,
      module_name = unname(module_names[[id]]), score_log_cpm_mean = as.numeric(Matrix::colMeans(log_cpm[genes, , drop = FALSE])),
      genes_present = length(genes), genes_detected = as.integer(detected), detection_fraction = as.numeric(detected / length(genes)),
      library_size = as.numeric(lib))
  }))
}

effect_table <- function(scores, coverage, analysis_set) {
  x <- merge(scores, coverage[, .(cell_set, donor_id, condition, cells)], by = c("cell_set", "donor_id"))
  if (analysis_set == "secondary_minimum_30_cells") x <- x[cells >= 30]
  result <- x[, {
    case <- score_log_cpm_mean[condition == "PAH"]
    ctrl <- score_log_cpm_mean[condition == "control"]
    if (length(case) < 2 || length(ctrl) < 2) return(list(n_case = length(case), n_control = length(ctrl), mean_difference = NA_real_, hedges_g = NA_real_, wilcoxon_p = NA_real_))
    pooled <- sqrt(((length(case)-1)*var(case)+(length(ctrl)-1)*var(ctrl))/(length(case)+length(ctrl)-2))
    d <- ifelse(is.finite(pooled) && pooled > 0, (mean(case)-mean(ctrl))/pooled, NA_real_)
    correction <- 1 - 3/(4*(length(case)+length(ctrl))-9)
    list(n_case = length(case), n_control = length(ctrl), mean_difference = mean(case)-mean(ctrl), hedges_g = d*correction,
      wilcoxon_p = wilcox.test(case, ctrl, exact = FALSE)$p.value)
  }, by = .(cell_set, module_id, module_name)]
  result[, analysis_set := analysis_set]
  setcolorder(result, c("cell_set", "analysis_set"))
  result
}

temp <- tempfile("gse210248_"); dir.create(temp); on.exit(unlink(temp, recursive = TRUE), add = TRUE)
utils::untar(file.path(raw_root, "GSE210248_Human_PA_Integrated.tar.gz"), exdir = temp)
counts <- Read10X(file.path(temp, "Human_PA_Integrated"), gene.column = 2)
if (is.list(counts)) counts <- counts[["Gene Expression"]]
meta <- fread(file.path(raw_root, "GSE210248_Human_PA_Metadata.csv.gz"), sep = ";", dec = ",")
setnames(meta, 1, "cell_id")
if (anyDuplicated(meta$cell_id)) stop("Duplicate metadata cell IDs")
if (!setequal(colnames(counts), meta$cell_id)) stop("Count matrix and metadata barcodes do not match")
meta <- meta[match(colnames(counts), cell_id)]
if (any(meta$cell_id != colnames(counts))) stop("Metadata order mismatch")

pct_mito <- if (max(meta$percent.mito, na.rm = TRUE) <= 1) meta$percent.mito * 100 else meta$percent.mito
strict <- strict_gate(counts, meta$nFeature_RNA, meta$nCount_RNA, pct_mito)
author_endo <- grepl("^Endo", meta$Cell_annotation)
sets <- list(primary_author_and_strict = author_endo & strict, sensitivity_author = author_endo, sensitivity_strict = strict)
condition_map <- ifelse(meta$disease == "PAH", "PAH", "control")

coverage <- rbindlist(lapply(names(sets), function(set_id) {
  keep <- sets[[set_id]]
  data.table(cell_set = set_id, donor_id = names(table(meta$new.ident[keep])), cells = as.integer(table(meta$new.ident[keep])))
}))
all_donors <- CJ(cell_set = names(sets), donor_id = unique(meta$new.ident))
coverage <- merge(all_donors, coverage, by = c("cell_set", "donor_id"), all.x = TRUE)
coverage[is.na(cells), cells := 0L]
donor_conditions <- unique(data.table(donor_id = meta$new.ident, condition = condition_map))
coverage <- merge(coverage, donor_conditions, by = "donor_id", all.x = TRUE)
fwrite(coverage, file.path(out, "cell-set-donor-coverage.csv"))

score_list <- list()
for (set_id in names(sets)) {
  keep <- sets[[set_id]]
  pb <- aggregate_sparse(counts[, keep, drop = FALSE], meta$new.ident[keep])
  saveRDS(pb, file.path(processed, paste0("GSE210248-", set_id, "-pseudobulk.rds")), compress = TRUE)
  score_list[[set_id]] <- score_modules(pb, set_id)
}
scores <- rbindlist(score_list)
fwrite(scores, file.path(out, "donor-module-scores.csv"))

effects <- rbindlist(list(effect_table(scores, coverage, "all_donors_minimum_10"), effect_table(scores, coverage, "secondary_minimum_30_cells")), fill = TRUE)
effects[, fdr := p.adjust(wilcoxon_p, method = "BH"), by = .(cell_set, analysis_set)]

# Compare only with the frozen GSE169471 strict primary direction.
discovery <- fread(file.path(root, "results", "strict-endothelial-module-scoring", "GSE169471-strict-effects.csv"))
discovery <- discovery[analysis_set == "primary_minimum_50_cells", .(module_id, discovery_mean_difference = mean_difference, discovery_hedges_g = hedges_g)]
effects <- merge(effects, discovery, by = "module_id", all.x = TRUE)
effects[, direction_concordant := is.finite(mean_difference) & sign(mean_difference) == sign(discovery_mean_difference)]
fwrite(effects, file.path(out, "replication-effects.csv"))

summary <- effects[, .(
  modules_tested = sum(is.finite(mean_difference)), modules_direction_concordant = sum(direction_concordant, na.rm = TRUE),
  concordance_fraction = mean(direction_concordant, na.rm = TRUE), effect_correlation = cor(mean_difference, discovery_mean_difference, use = "complete.obs", method = "spearman")
), by = .(cell_set, analysis_set)]
fwrite(summary, file.path(out, "replication-summary.csv"))

write_json(list(status = "complete", count_cells = ncol(counts), genes = nrow(counts), donors = uniqueN(meta$new.ident),
  barcode_match = TRUE, strict_gate_version = "strict_endothelial_v1", replication_freeze = "protocol/GSE210248-replication-freeze.json",
  primary_cell_set = "primary_author_and_strict", primary_analysis = "all_donors_minimum_10",
  interpretation = "Independent donor-level transcriptomic direction replication; no retraining and no causal interpretation."),
  file.path(out, "replication-audit.json"), pretty = TRUE, auto_unbox = TRUE)
writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
