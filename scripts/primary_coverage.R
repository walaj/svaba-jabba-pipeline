# Keep the primary chromosomes (1-22, X, Y, with or without "chr") of a svaba coverage file.
#   Rscript primary_coverage.R <id>.jabba.cov.txt.gz <out.rds>
# Needed when `svaba run` was not limited to those contigs (01_svaba.sh limits it already):
# a genome-wide hg38 run writes bins for every alt and decoy contig too.
suppressMessages({library(data.table); library(gUtils); library(GenomicRanges)})
a <- commandArgs(TRUE)
d <- fread(a[1]); n <- nrow(d)
d <- d[grepl("^(chr)?([0-9]+|X|Y)$", seqnames)]
saveRDS(dt2gr(d), a[2])
cat(n, "bins in,", nrow(d), "on primary chromosomes, written to", a[2], "\n")
