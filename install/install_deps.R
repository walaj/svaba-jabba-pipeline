# R packages for JaBbA and gGnome. Rerunnable: installs only what is missing; prints what is still missing at the end.
options(repos = c(CRAN = "https://cloud.r-project.org"), Ncpus = 12, timeout = 3600)
Sys.setenv(R_REMOTES_NO_ERRORS_FROM_WARNINGS = "true")
inst <- function(p) setdiff(p, rownames(installed.packages()))
cran <- c("remotes","devtools","igraph","optparse","gplots","Matrix","data.table","testthat","slam",
          "squash","iotools","readr","seqminer","pbmcapply","reshape2","jsonlite","R6","arrow","RColorBrewer","R.utils","stringr","plyr","ggplot2")
if (length(inst(cran))) install.packages(inst(cran))
bioc <- c("GenomeInfoDb","DNAcopy","S4Vectors","GenomicRanges","rtracklayer","VariantAnnotation",
          "MatrixGenerics","Rsamtools","BiocGenerics","IRanges","Biostrings","BSgenome","GenomicAlignments","rhdf5","fishHook")
b <- inst(bioc); b <- setdiff(b, "fishHook")
if (length(b)) BiocManager::install(b, update = FALSE, ask = FALSE)
if (length(inst("copynumber"))) install.packages("https://bioconductor.org/packages/3.15/bioc/src/contrib/copynumber_1.36.0.tar.gz", repos = NULL, type = "source")
if (length(inst("sequenza"))) remotes::install_url("https://cran.r-project.org/src/contrib/Archive/sequenza/sequenza_3.0.0.tar.gz", upgrade = "never")
## gGnome and JaBbA come from the walaj forks (branch svaba-jabba), which carry the fixes this
## pipeline needs. JaBbA is built without CPLEX; set GUROBI_HOME first (see INSTALL.md).
for (r in c("mskilab-org/gUtils","mskilab-org/gTrack","mskilab-org/gChain","mskilab-org/bamUtils",
            "walaj/gGnome@svaba-jabba","walaj/JaBbA@svaba-jabba")) {
  pkg <- sub("@.*", "", basename(r))
  if (length(inst(pkg))) tryCatch(remotes::install_github(r, upgrade = "never", dependencies = TRUE), error = function(e) message("FAILED ", r, ": ", conditionMessage(e)))
}
print(inst(c(cran, b, "copynumber","sequenza","gUtils","gTrack","gChain","bamUtils","gGnome","JaBbA")))
