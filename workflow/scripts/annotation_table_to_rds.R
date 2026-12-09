# Convert a CLIPs4U annotation table (build_annotation_table.py) into the GRanges
# RDS object used by annot_groups_and_clusters.R.
# Usage: Rscript annotation_table_to_rds.R <table.tsv.gz> <output.rds>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: Rscript annotation_table_to_rds.R <table.tsv.gz> <output.rds>")

suppressMessages({
  library(data.table)
  library(GenomicRanges)
})

# decompress with gzip (fread would need the R.utils package for .gz files)
tab <- fread(cmd = paste("gzip -dc", shQuote(args[1])), sep = "\t", colClasses = "character", na.strings = NULL)
cols <- c("seqnames", "start", "end", "strand", "gene_id", "gene_name", "gene_type",
          "transcript_type", "source", "exon_starts", "exon_ends")
missing <- setdiff(cols, colnames(tab))
if (length(missing) > 0) stop("missing columns: ", paste(missing, collapse = ", "))

gr <- GRanges(
  seqnames = tab$seqnames,
  ranges = IRanges(start = as.integer(tab$start), end = as.integer(tab$end)),
  strand = tab$strand,
  type = rep("gene", nrow(tab)),
  gene_id = tab$gene_id,
  transcript_id = tab$gene_id,
  gene_name = tab$gene_name,
  gene_type = tab$gene_type,
  transcript_type = tab$transcript_type,
  source = tab$source,
  exon_starts = tab$exon_starts,
  exon_ends = tab$exon_ends
)
saveRDS(gr, args[2])
cat(length(gr), "features saved to", args[2], "\n")
