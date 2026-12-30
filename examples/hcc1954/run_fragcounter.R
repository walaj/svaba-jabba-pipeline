# GC/mappability-corrected 1kb coverage for HCC1954 (tumor-only), written in the form jba reads.
suppressMessages({library(fragCounter); library(data.table); library(GenomicRanges)})
W <- path.expand("~/data/jabba_test")
out <- file.path(W, "cov"); dir.create(out, showWarnings = FALSE)
cov <- fragCounter(bam = file.path(W, "bam/HCC1954.bam"), window = 1000,
                   gc.rds.dir = file.path(W, "gcmap"), map.rds.dir = file.path(W, "gcmap"),
                   minmapq = 20, paired = TRUE, outdir = out)
cov <- cov[as.character(seqnames(cov)) %in% c(1:22, "X", "Y")]
cov$ratio <- cov$reads.corrected / mean(cov$reads.corrected, na.rm = TRUE)
saveRDS(cov, file.path(out, "HCC1954.cov.rds"))
cat("bins:", length(cov), " NA:", sum(is.na(cov$ratio)), "\n"); print(summary(cov$ratio))
cat("FRAG_DONE\n")
