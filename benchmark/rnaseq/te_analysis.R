# Translation efficiency from Ribo-seq + RNA-seq CDS counts (Phase 6 validation; env clips4u-bench).
#   Rscript te_analysis.R <dataset_dir> <te_ref/cds_tx.tsv> <tx2gene.tsv> [min_count=10]
# <dataset_dir>/samples.tsv (riboseq_counts.py: sample, assay RNA|Ribo, perturbation) + <sample>/cds_counts.tsv.
# DESeq2 on both assays together, design ~ assay + group + assay:group (deltaTE, Chothani et al. 2019): the
# interaction assayRibo:group<pert> is the change of ribosome occupancy beyond the change of mRNA = delta TE.
# Also each assay alone (~ group): RNA (mRNA level) and Ribo (footprints). Genes kept with >= min_count reads in
# at least (smallest group) samples of EACH assay. Writes de_TE_<pert>.tsv, de_RNA_<pert>.tsv, de_Ribo_<pert>.tsv
# in the format of de_analysis.R (gene, baseMean, log2FC, log2FC_shrunk (apeglm), lfcSE, pvalue, padj, name,
# type); baseMean of the TE table = mean normalised RNA count (expression matching in knockdown_validation.py).
suppressMessages({library(DESeq2); library(apeglm)})
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
cds <- read.delim(args[2], stringsAsFactors = FALSE)
t2g <- read.delim(args[3], header = FALSE, col.names = c("tx", "gene", "name", "type"))
min_count <- if (length(args) >= 4) as.integer(args[4]) else 10L
s <- read.delim(file.path(dir, "samples.tsv"), stringsAsFactors = FALSE)
cnt <- sapply(s$sample, function(x) {
  d <- read.delim(file.path(dir, x, "cds_counts.tsv"))
  setNames(d$counts, d$gene)
})
s$assay <- relevel(factor(s$assay), ref = "RNA")
s$group <- relevel(factor(make.names(s$perturbation)), ref = "control")
rownames(s) <- s$sample
mg <- min(table(s$group[s$assay == "RNA"]), table(s$group[s$assay == "Ribo"]))
keep <- rowSums(cnt[, s$assay == "RNA"] >= min_count) >= mg & rowSums(cnt[, s$assay == "Ribo"] >= min_count) >= mg
cnt <- cnt[keep, ]
cat(sprintf("%d genes with >= %d reads in >= %d samples of each assay\n", nrow(cnt), min_count, mg))
ann <- t2g[!duplicated(t2g$gene), c("gene", "name", "type")]
write_de <- function(r, sh, bm, file) {
  out <- data.frame(gene = rownames(r), baseMean = bm[rownames(r)], log2FC = r$log2FoldChange,
                    log2FC_shrunk = sh$log2FoldChange, lfcSE = r$lfcSE, pvalue = r$pvalue, padj = r$padj)
  out <- merge(out, ann, by = "gene", all.x = TRUE)
  out <- out[order(out$pvalue), ]
  write.table(out, file, sep = "\t", quote = FALSE, row.names = FALSE)
  sprintf("%d genes, %d padj<0.05 (%d up, %d down)", nrow(out), sum(out$padj < 0.05, na.rm = TRUE),
          sum(out$padj < 0.05 & out$log2FC > 0, na.rm = TRUE), sum(out$padj < 0.05 & out$log2FC < 0, na.rm = TRUE))
}
# per assay
bm_rna <- NULL
fits <- list()
for (as in c("RNA", "Ribo")) {
  ss <- s[s$assay == as, ]
  dds <- DESeqDataSetFromMatrix(cnt[, ss$sample], colData = ss, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  fits[[as]] <- dds
  if (as == "RNA") bm_rna <- setNames(rowMeans(counts(dds, normalized = TRUE)), rownames(dds))
}
dds <- DESeqDataSetFromMatrix(cnt[, s$sample], colData = s, design = ~ assay + group + assay:group)
dds <- DESeq(dds, quiet = TRUE)
cat("coefficients:", paste(resultsNames(dds), collapse = ", "), "\n")
for (g in setdiff(levels(s$group), "control")) {
  for (as in c("RNA", "Ribo")) {
    coef <- paste0("group_", g, "_vs_control")
    r <- results(fits[[as]], name = coef)
    sh <- lfcShrink(fits[[as]], coef = coef, type = "apeglm", quiet = TRUE)
    msg <- write_de(r, sh, bm_rna, file.path(dir, sprintf("de_%s_%s.tsv", as, g)))
    cat(sprintf("%s %s: %s\n", as, g, msg))
  }
  coef <- paste0("assayRibo.group", g)
  r <- results(dds, name = coef)
  sh <- lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
  msg <- write_de(r, sh, bm_rna, file.path(dir, sprintf("de_TE_%s.tsv", g)))
  cat(sprintf("TE %s: %s\n", g, msg))
}
