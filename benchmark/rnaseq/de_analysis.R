# Gene-level differential expression of a knockdown RNA-seq dataset (Phase 6 validation; env clips4u-bench).
#   Rscript de_analysis.R <dataset_dir> <tx2gene.tsv> [min_count=10]
# <dataset_dir>/samples.tsv (quantify_rnaseq.py) + <dataset_dir>/<GSM>/quant.sf. tximport (gene level,
# countsFromAbundance = "no", lengthScale offsets), DESeq2 ~ group (~ batch + group when samples.tsv has a
# batch column with more than one level) with control as reference; one contrast
# per perturbation (e.g. PUM1+PUM2 siRNA vs control). Writes <dataset_dir>/de_<perturbation>.tsv with
# baseMean, log2FC (MLE), log2FC_shrunk (apeglm), lfcSE, pvalue, padj, gene_name, gene_type.
suppressMessages({library(DESeq2); library(tximport); library(apeglm)})
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]; t2g <- read.delim(args[2], header = FALSE, col.names = c("tx", "gene", "name", "type"))
min_count <- if (length(args) >= 3) as.integer(args[3]) else 10L
s <- read.delim(file.path(dir, "samples.tsv"), stringsAsFactors = FALSE)
s$group <- ifelse(s$condition == "control", "control", make.names(s$perturbation))
files <- setNames(file.path(dir, s$sample, "quant.sf"), s$sample)
txi <- tximport(files, type = "salmon", tx2gene = t2g[, c("tx", "gene")])
s$group <- relevel(factor(s$group), ref = "control")
# batch (samples.tsv column, from the manifest) enters the model when it has more than one level
use_batch <- "batch" %in% names(s) && length(unique(na.omit(s$batch[s$batch != ""]))) > 1
if (use_batch) s$batch <- factor(s$batch)
dds <- DESeqDataSetFromTximport(txi, colData = s, design = if (use_batch) ~ batch + group else ~ group)
cat(sprintf("design: %s\n", if (use_batch) "~ batch + group" else "~ group"))
dds <- dds[rowSums(counts(dds) >= min_count) >= min(table(s$group)), ]
dds <- DESeq(dds, quiet = TRUE)
ann <- t2g[!duplicated(t2g$gene), c("gene", "name", "type")]
for (g in setdiff(levels(s$group), "control")) {
  coef <- paste0("group_", g, "_vs_control")
  r <- results(dds, name = coef)
  sh <- lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
  out <- data.frame(gene = rownames(r), baseMean = r$baseMean, log2FC = r$log2FoldChange,
                    log2FC_shrunk = sh$log2FoldChange, lfcSE = r$lfcSE, pvalue = r$pvalue, padj = r$padj)
  out <- merge(out, ann, by = "gene", all.x = TRUE)
  out <- out[order(out$pvalue), ]
  write.table(out, file.path(dir, paste0("de_", g, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("%s: %d genes tested, %d padj<0.05 (%d up, %d down)\n", g, nrow(out), sum(out$padj < 0.05, na.rm = TRUE),
              sum(out$padj < 0.05 & out$log2FC > 0, na.rm = TRUE), sum(out$padj < 0.05 & out$log2FC < 0, na.rm = TRUE)))
}
