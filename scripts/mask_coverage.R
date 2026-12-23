# Prepare a coverage file for JaBbA: keep the primary chromosomes and blank out the stray bins
# in regions that have almost no usable coverage.
#   Rscript mask_coverage.R <coverage> <out.rds> [--blacklist FILE] [--window 1000000] [--min-frac 0.5] [--pad 100000]
# <coverage>   svaba <id>.jabba.cov.txt.gz, or an .rds GRanges with a `ratio` column
# --blacklist  the coverage blacklist that will be given to JaBbA (.rds GRanges or BED).
#              Default: JaBbA's hg19 one. For hg38: resources/hg38.blacklist.coverage.bed
# Writes <out.rds> (give it to 03_jabba.sh) and <out>.lowdata.bed: the blacklist plus the
# low-data windows, to pass to 02_filter_junctions.R as --blacklist.
#
# Why: a bin is usable when it has a value and is outside the blacklist. In pericentromeres
# and acrocentric short arms nearly every bin is unusable, and the few that survive sit on
# satellite repeats with depth many times normal. JaBbA fits those few bins and the empty
# segment next to them inherits the value: on HCC1954, 40 bins at 20-240x just past the end
# of the chr16 blacklist block came out at 128 copies, and the 18 Mb segment beside them,
# with no usable bins at all, took the same number. So any window (default 1 Mb) with under
# --min-frac of its bins usable is blanked entirely, and every low-data or blacklisted stretch
# of 1 Mb or more is widened by --pad on each side to take the edge bins with it. JaBbA then
# has no coverage there and carries the neighbouring copy number across.
suppressMessages({library(JaBbA); library(gUtils); library(GenomicRanges); library(data.table)})
a <- commandArgs(TRUE)
opt <- list(blacklist = system.file("extdata", "hg19.blacklist.coverage.rds", package = "JaBbA"), window = "1000000", `min-frac` = "0.5", pad = "100000")
i <- 3
while (i <= length(a)) { k <- sub("^--", "", a[i]); stopifnot(k %in% names(opt), i < length(a)); opt[[k]] <- a[i + 1]; i <- i + 2 }
win <- as.numeric(opt$window); minfrac <- as.numeric(opt$`min-frac`)
nochr <- function(x) sub("^chr", "", x)
cv <- if (grepl("\\.rds$", a[1])) readRDS(a[1]) else dt2gr(fread(a[1]))
n0 <- length(cv)
cv <- cv[grepl("^(chr)?([0-9]+|X|Y)$", as.character(seqnames(cv)))]
cv <- GenomeInfoDb::keepSeqlevels(cv, unique(as.character(seqnames(cv))))
bl <- if (grepl("\\.rds$", opt$blacklist)) readRDS(opt$blacklist) else dt2gr(fread(opt$blacklist, select = 1:3, col.names = c("seqnames", "start", "end")))
bl <- reduce(GRanges(nochr(as.character(seqnames(bl))), ranges(bl)))
chr <- as.character(seqnames(cv))
usable <- is.finite(cv$ratio) & !(GRanges(nochr(chr), ranges(cv)) %over% bl)
d <- data.table(chr = chr, w = floor((start(cv) - 1) / win), usable = usable)
ws <- d[, .(n = .N, frac = mean(usable)), by = .(chr, w)]
low <- ws[frac < minfrac]
lowgr <- reduce(GRanges(nochr(low$chr), IRanges(low$w * win + 1, (low$w + 1) * win)))
all <- reduce(c(bl[as.character(seqnames(bl)) %in% unique(nochr(chr))], lowgr))
big <- all[width(all) >= 1e6]
pad <- as.numeric(opt$pad)
all <- reduce(c(all, GRanges(seqnames(big), IRanges(pmax(1, start(big) - pad), end(big) + pad))))
## blank every bin in a low-data window or in the padding (the blacklist itself is left to JaBbA)
mask <- reduce(c(lowgr, GRanges(seqnames(big), IRanges(pmax(1, start(big) - pad), end(big) + pad))))
islow <- GRanges(nochr(chr), ranges(cv)) %over% mask
stray <- sum(usable & islow)
cv$ratio[islow] <- NA
saveRDS(cv, a[2])
bed <- sub("\\.rds$", ".lowdata.bed", a[2])
fwrite(data.table(as.character(seqnames(all)), start(all) - 1, end(all)), bed, sep = "\t", col.names = FALSE)
cat(n0, "bins in,", length(cv), "on primary chromosomes;", sum(usable), "usable;", nrow(low), "of", nrow(ws),
    "windows low-data (", round(sum(width(lowgr)) / 1e6), "Mb ) ;", stray, "usable bins blanked in them and their padding\n")
cat(a[2], "\n", bed, "\n", sep = "")
