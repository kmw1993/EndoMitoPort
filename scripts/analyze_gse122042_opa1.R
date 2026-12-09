#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(fgsea)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) normalizePath(args[[1]], mustWork = TRUE) else normalizePath(".", mustWork = TRUE)
input <- file.path(root, "data", "raw", "GSE122042", "GSE122042_control_vs_comparison.deseq.counts.csv.gz")
module_file <- file.path(root, "gene-modules", "modules-v1.0.0.csv")
outdir <- file.path(root, "results", "GSE122042")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

counts <- read.csv(gzfile(input), row.names = 1, check.names = FALSE)
stopifnot(ncol(counts) == 6L, all(counts >= 0), all(abs(as.matrix(counts) - round(as.matrix(counts))) < 1e-8))

# GEO declares three control and three OPA1-silenced biological replicates.
condition <- factor(c(rep("control", 3), rep("siOPA1", 3)), levels = c("control", "siOPA1"))
sample_metadata <- data.frame(sample_id = colnames(counts), condition = condition, stringsAsFactors = FALSE)
write.csv(sample_metadata, file.path(outdir, "sample-metadata.csv"), row.names = FALSE)

y <- DGEList(counts = counts, group = condition)
keep <- filterByExpr(y, group = condition)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)
design <- model.matrix(~ condition)
v <- voom(y, design, plot = FALSE)
fit <- eBayes(lmFit(v, design), trend = TRUE, robust = TRUE)
de <- topTable(fit, coef = "conditionsiOPA1", number = Inf, sort.by = "P")
de$gene_symbol <- rownames(de)
de <- de[, c("gene_symbol", setdiff(colnames(de), "gene_symbol"))]
write.csv(de, file.path(outdir, "differential-expression.csv"), row.names = FALSE)

modules <- read.csv(module_file, check.names = FALSE, fileEncoding = "UTF-8-BOM")
pathways <- setNames(lapply(modules$genes_pipe, function(x) unique(strsplit(x, "\\|", fixed = FALSE)[[1]])), modules$machine_id)
rank_stat <- fit$t[, "conditionsiOPA1"]
names(rank_stat) <- rownames(fit$t)
rank_stat <- sort(rank_stat[is.finite(rank_stat) & !duplicated(names(rank_stat))], decreasing = TRUE)
set.seed(260803)
fg <- fgseaMultilevel(pathways = pathways, stats = rank_stat, minSize = 5, maxSize = 100)
fg <- as.data.frame(fg)
fg$leadingEdge <- vapply(fg$leadingEdge, paste, collapse = "|", FUN.VALUE = character(1))
fg <- fg[order(fg$padj, -abs(fg$NES)), ]
write.csv(fg, file.path(outdir, "frozen-module-enrichment.csv"), row.names = FALSE)

module_summary <- do.call(rbind, lapply(seq_len(nrow(modules)), function(i) {
  genes <- pathways[[modules$machine_id[[i]]]]
  observed <- intersect(genes, de$gene_symbol)
  z <- de$t[match(observed, de$gene_symbol)]
  data.frame(
    machine_id = modules$machine_id[[i]],
    natural_name = modules$natural_name[[i]],
    genes_frozen = length(genes),
    genes_observed = length(observed),
    median_t = if (length(z)) median(z, na.rm = TRUE) else NA_real_,
    fraction_up_siOPA1 = if (length(z)) mean(z > 0, na.rm = TRUE) else NA_real_,
    stringsAsFactors = FALSE
  )
}))
module_summary <- merge(module_summary, fg[, c("pathway", "NES", "pval", "padj")], by.x = "machine_id", by.y = "pathway", all.x = TRUE, sort = FALSE)
write.csv(module_summary, file.path(outdir, "frozen-module-summary.csv"), row.names = FALSE)

opa1_row <- de[de$gene_symbol == "OPA1", , drop = FALSE]
qc <- list(
  dataset = "GSE122042",
  comparison = "siOPA1 versus control",
  samples = ncol(counts),
  genes_input = nrow(counts),
  genes_tested = nrow(de),
  library_sizes = as.list(colSums(counts)),
  opa1_logFC = if (nrow(opa1_row)) unname(opa1_row$logFC[[1]]) else NA_real_,
  opa1_FDR = if (nrow(opa1_row)) unname(opa1_row$adj.P.Val[[1]]) else NA_real_,
  inference_boundary = "Cultured HUVEC perturbation validates direction only and is not primary-tissue experimental causality for vascular disease."
)
json_lines <- c(
  "{",
  sprintf('  "dataset": "%s",', qc$dataset),
  sprintf('  "comparison": "%s",', qc$comparison),
  sprintf('  "samples": %d,', qc$samples),
  sprintf('  "genes_input": %d,', qc$genes_input),
  sprintf('  "genes_tested": %d,', qc$genes_tested),
  sprintf('  "opa1_logFC": %.8g,', qc$opa1_logFC),
  sprintf('  "opa1_FDR": %.8g,', qc$opa1_FDR),
  sprintf('  "inference_boundary": "%s"', qc$inference_boundary),
  "}"
)
writeLines(json_lines, file.path(outdir, "qc-summary.json"))
writeLines(capture.output(sessionInfo()), file.path(outdir, "session-info.txt"))

cat(sprintf("Completed GSE122042: %d genes tested; OPA1 logFC %.3f, FDR %.3g; %d frozen modules scored.\n", nrow(de), qc$opa1_logFC, qc$opa1_FDR, nrow(module_summary)))
