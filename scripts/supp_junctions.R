# Supplementary junctions for JaBbA's loose-end rescue (jba --j.supp, with --iterate).
#   Rscript supp_junctions.R <id>.bps.sorted.dedup.txt.gz --blacklist <id>.cov.lowdata.bed
#                            [--sample t001] [--min-alt 4] [--span 10000] [--out STEM]
# Reads svaba's unfiltered breakpoint table and writes <STEM>.supp.bps.txt.gz: every SV row,
# whatever svaba's filter says, that
#   - has at least --min-alt variant reads in the tumor (--sample; default the only tumor) and
#     none in any normal,
#   - joins two chromosomes, or spans >= --span bp, or is a fold-back inversion of any size
#     (both ends on the same strand): the junctions that can explain a lasting copy change,
#   - has neither end in the blacklist / low-data regions.
# JaBbA holds these back (tier 3) and brings one in only when an end of it lies at a loose end
# of the previous pass, so weak calls cannot enter the model on their own. Needs the walaj
# JaBbA and gGnome branches, which read the filtered rows of a table given as --j.supp.
suppressMessages({library(data.table); library(GenomicRanges)})
a <- commandArgs(TRUE)
opt <- list(span = "10000", blacklist = NA, sample = NA, `min-alt` = "4", out = NA)
inp <- a[1]; i <- 2
while (i <= length(a)) { k <- sub("^--", "", a[i]); stopifnot(k %in% names(opt), i < length(a)); opt[[k]] <- a[i + 1]; i <- i + 2 }
d <- fread(inp, sep = "\t", header = TRUE, quote = "", colClasses = "character"); nm <- names(d); n0 <- nrow(d)
tc <- grep("^t[0-9]{3}_", nm, value = TRUE); nc <- grep("^n[0-9]{3}_", nm, value = TRUE)
if (!length(nc)) stop("no normal BAM column: without a normal, germline junctions cannot be told apart")
if (!is.na(opt$sample)) tc <- grep(paste0("^", opt$sample, "_"), tc, value = TRUE)
if (length(tc) != 1) stop("give --sample: the table has ", length(tc), " matching tumor columns")
ad <- function(col) { x <- suppressWarnings(as.numeric(tstrsplit(d[[col]], ":", fixed = TRUE, keep = 2)[[1]])); x[is.na(x)] <- 0; x }
nad <- Reduce(`+`, lapply(nc, ad))
sp <- as.numeric(d$span); far <- d[[1]] != d$chr2 | sp >= as.numeric(opt$span); fold <- d[[1]] == d$chr2 & d$strand1 == d$strand2
keep <- d$type != "INDEL" & ad(tc) >= as.numeric(opt$`min-alt`) & nad == 0 & (far | fold)
if (!is.na(opt$blacklist)) {
  bl <- if (grepl("\\.rds$", opt$blacklist)) readRDS(opt$blacklist) else { b <- fread(opt$blacklist, select = 1:3); GRanges(b[[1]], IRanges(b[[2]], b[[3]])) }
  bl <- GRanges(sub("^chr", "", as.character(seqnames(bl))), ranges(bl))
  inbl <- function(chr, pos) GRanges(sub("^chr", "", chr), IRanges(as.integer(pos), width = 1)) %over% bl
  keep <- keep & !(inbl(d[[1]], d$pos1) | inbl(d$chr2, d$pos2))
}
d <- d[which(keep), ]
stem <- if (is.na(opt$out)) sub("\\.bps.*$", "", inp) else opt$out
if (!is.na(opt$sample)) stem <- paste0(stem, ".", opt$sample)
out <- paste0(stem, ".supp.bps.txt.gz"); fwrite(d, out, sep = "\t", quote = FALSE)
cat("rows in:", n0, " supplementary junctions:", nrow(d), " of them PASS:", sum(d$conf == "PASS"), " fold-backs under span:", sum(fold[which(keep)] & !far[which(keep)]), "\n", out, "\n")
