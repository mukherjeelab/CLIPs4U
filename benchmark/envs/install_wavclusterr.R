# wavClusteR is in Bioconductor (2.40.0 with R 4.4 / Bioconductor 3.20) but not in bioconda.
options(repos = c(CRAN = "https://cloud.r-project.org"))
BiocManager::install("wavClusteR", update = FALSE, ask = FALSE)
library(wavClusteR)
cat("wavClusteR", as.character(packageVersion("wavClusteR")), "\n")
