# Convert a GTF file into the GRanges RDS object used by the annotation step.
# Usage: Rscript prepareAnnotFilesFromGtf.R <annotation.gtf> <output.rds>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript prepareAnnotFilesFromGtf.R <annotation.gtf> <output.rds>")
}

suppressMessages(library(rtracklayer))

gtf <- rtracklayer::import.gff(args[1])
cat("gtf file successfully loaded\n")
saveRDS(gtf, args[2])
cat(args[2], "saved\n")
