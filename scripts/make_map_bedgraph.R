# Convert a fragCounter mappability track (GRanges .rds with a `score` column, e.g. mskilab's
# map1000.rds) to the bedGraph that `svaba run --jabba-map` reads.
#   curl -O https://mskilab.s3.amazonaws.com/hg19/GCMAP/gcmap.19/map1000.rds
#   Rscript make_map_bedgraph.R map1000.rds map1000.hg19.bedgraph.gz
suppressMessages({library(GenomicRanges); library(data.table)})
a <- commandArgs(TRUE)
m <- readRDS(a[1])
d <- data.table(chr = as.character(seqnames(m)), start = start(m) - 1L, end = end(m), score = m$score)
d <- d[!is.na(score)]
options(scipen = 100)
fwrite(d, a[2], sep = "\t", col.names = FALSE)
cat(nrow(d), "intervals written to", a[2], "\n")
