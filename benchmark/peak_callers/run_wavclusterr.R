# wavClusteR (Comoglio et al. 2015) on a CLIPs4U alignment (Phase 6 benchmark).
#   Rscript run_wavclusterr.R <sorted.bam> <genome.fa> <out.bed> [minCov=10] [cores=4] [substitution=TC]
# Env: clips4u-bench (wavClusteR from Bioconductor). The BAM needs MD tags and no soft clipping (CLIPs4U
# alignments qualify). wavClusteR expects a BSgenome for getSeq(genome, chr, start, end, as.character=TRUE);
# FaGenome wraps an indexed FASTA (extended reference with small-RNA contigs) instead.
suppressMessages(library(wavClusteR))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: run_wavclusterr.R <sorted.bam> <genome.fa> <out.bed> [minCov] [cores] [substitution]")
bam_path <- args[1]; fasta <- args[2]; out_bed <- args[3]
min_cov <- if (length(args) >= 4) as.integer(args[4]) else 10L
cores <- if (length(args) >= 5) as.integer(args[5]) else 4L
subst <- if (length(args) >= 6) args[6] else "TC"
ref_base <- substr(subst, 1, 1)

setClass("FaGenome", representation(fa = "FaFile"))
setMethod("getSeq", "FaGenome", function(x, names, start, end, as.character = FALSE, ...) {
  s <- Rsamtools::scanFa(x@fa, GenomicRanges::GRanges(names, IRanges::IRanges(start, end)))
  if (as.character) as.character(s) else s
})

t0 <- Sys.time()
bam <- readSortedBam(bam_path)
cov <- coverage(bam)
ct <- getAllSub(bam, minCov = min_cov, cores = cores)
model <- fitMixtureModel(ct, substitution = subst)
support <- getExpInterval(model, bayes = TRUE)
hc <- getHighConfSub(ct, support = support, substitution = subst)
cl <- getClusters(highConfSub = hc, coverage = cov, sortedBam = bam, cores = cores, threshold = 2)
genome <- new("FaGenome", fa = Rsamtools::FaFile(fasta))
fcl <- filterClusters(clusters = cl, highConfSub = hc, coverage = cov, model = model, genome = genome,
                      refBase = ref_base, minWidth = 12)
exportClusters(fcl, filename = out_bed, trackname = "wavClusteR", description = "wavClusteR")
cat(sprintf("wavClusteR: %d clusters, support [%.3f, %.3f], %.1f min\n", length(fcl), support$supportStart,
            support$supportEnd, as.numeric(difftime(Sys.time(), t0, units = "mins"))), file = stderr())
