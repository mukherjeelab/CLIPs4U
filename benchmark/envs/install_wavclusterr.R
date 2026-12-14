# wavClusteR is in Bioconductor (2.48.0, release 3.22) but not in bioconda.
options(repos = c(CRAN = "https://cloud.r-project.org"))
BiocManager::install("wavClusteR", update = FALSE, ask = FALSE)
library(wavClusteR)
cat("wavClusteR", as.character(packageVersion("wavClusteR")), "\n")
