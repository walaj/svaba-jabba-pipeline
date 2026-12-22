# Choose the junctions JaBbA gets.
#   Rscript 02_filter_junctions.R <junctions> [--span 10000] [--blacklist FILE]
#                                 [--sample t002] [--min-alt 2] [--out STEM]
# <junctions> is either
#   a breakend VCF from `svaba tovcf --always-bnd` (<id>.sv.bnd.vcf), or
#   a svaba breakpoint table (<id>.bps.sorted.dedup.pass[.somatic].txt.gz), which JaBbA reads
#   directly through walaj/gGnome. Only its PASS, non-indel rows are junctions.
# Writes two files (VCF in -> .vcf out; table in -> .bps.txt.gz out):
#   <STEM>.min10kb.*        junctions spanning >= --span bp, or interchromosomal
#   <STEM>.min10kb.nobl.*   the same, minus junctions with either end in the coverage blacklist.
#                           This is the file to give JaBbA.
# --sample (tables only): keep junctions with at least --min-alt variant-supporting reads in
#   that BAM (t001, t002, ... in `svaba run -t` order). Use it when several tumors were called
#   jointly, so each tumor's JaBbA run gets the junctions seen in that tumor.
# --blacklist: .rds GRanges or BED. Default is JaBbA's hg19 one; for hg38 use
#   resources/hg38.blacklist.coverage.bed. "chr" prefixes are ignored when matching.
# Why the blacklist step: coverage is NA there, so a blacklisted end is unconstrained. Junctions
# fully inside ran to the copy-number cap, and one-ended ones pushed amplicon copy number into
# pericentromeric segments.
suppressMessages({library(JaBbA); library(gUtils); library(GenomicRanges); library(data.table)})
a <- commandArgs(TRUE)
opt <- list(span = "10000", blacklist = system.file("extdata", "hg19.blacklist.coverage.rds", package = "JaBbA"),
            sample = NA, `min-alt` = "2", out = NA)
inp <- a[1]; i <- 2
while (i <= length(a)) { k <- sub("^--", "", a[i]); stopifnot(k %in% names(opt), i < length(a)); opt[[k]] <- a[i + 1]; i <- i + 2 }
span <- as.numeric(opt$span); tag <- sprintf("min%gkb", span / 1000)
nochr <- function(x) sub("^chr", "", x)
bl <- if (grepl("\\.rds$", opt$blacklist)) readRDS(opt$blacklist) else gUtils::dt2gr(fread(opt$blacklist, select = 1:3, col.names = c("seqnames", "start", "end")))
bl <- GRanges(nochr(as.character(seqnames(bl))), ranges(bl))
inbl <- function(chr, pos) GRanges(nochr(chr), IRanges(as.integer(pos), width = 1)) %over% bl

if (grepl("bps[^/]*\\.txt(\\.gz)?$", inp)) {
  ## ---- svaba breakpoint table
  stem <- if (is.na(opt$out)) sub("\\.bps.*$", "", inp) else opt$out
  d <- fread(inp, sep = "\t", header = TRUE, quote = "", colClasses = "character")
  nm <- names(d); n0 <- nrow(d)
  d <- d[which(d$type != "INDEL" & d$conf == "PASS"), ]; n1 <- nrow(d)
  if (!is.na(opt$sample)) {
    sc <- grep(paste0("^", opt$sample, "_"), nm, value = TRUE)
    if (length(sc) != 1) stop("no single column for sample ", opt$sample, " in ", inp)
    ad <- as.numeric(tstrsplit(d[[sc]], ":", fixed = TRUE, keep = 2)[[1]])
    d <- d[which(ad >= as.numeric(opt$`min-alt`)), ]; stem <- paste0(stem, ".", opt$sample)
  }
  n2 <- nrow(d)
  keep <- d[[1]] != d$chr2 | as.numeric(d$span) >= span      # computed outside d[...]: `span` is also a column
  d <- d[which(keep), ]; n3 <- nrow(d)
  out1 <- paste0(stem, ".", tag, ".bps.txt.gz"); out2 <- paste0(stem, ".", tag, ".nobl.bps.txt.gz")
  fwrite(d, out1, sep = "\t", quote = FALSE)
  keep <- !(inbl(d[[1]], d$pos1) | inbl(d$chr2, d$pos2))
  d <- d[which(keep), ]
  fwrite(d, out2, sep = "\t", quote = FALSE)
  cat("rows in:", n0, " SV junctions (PASS):", n1, if (!is.na(opt$sample)) paste0(" seen in ", opt$sample, ": ", n2),
      " after span filter:", n3, " dropped (an end in blacklist):", n3 - nrow(d), " out:", nrow(d), "\n")
} else {
  ## ---- breakend VCF
  if (!is.na(opt$sample)) stop("--sample needs a breakpoint table, not a VCF")
  stem <- if (is.na(opt$out)) sub("\\.vcf$", "", inp) else opt$out
  lines <- readLines(inp); hdr <- grepl("^#", lines); rec <- lines[!hdr]; f <- strsplit(rec, "\t")
  info <- sapply(f, `[`, 8)
  ev <- sub(".*EVENT=([^;]+).*", "\\1", info)
  sp <- as.numeric(sub(".*SPAN=(-?[0-9]+).*", "\\1", info))        # -1 = interchromosomal
  big <- unique(ev[sp == -1 | sp >= span])
  rec1 <- rec[ev %in% big]; ev1 <- ev[ev %in% big]; f1 <- f[ev %in% big]
  out1 <- paste0(stem, ".", tag, ".vcf"); out2 <- paste0(stem, ".", tag, ".nobl.vcf")
  writeLines(c(lines[hdr], rec1), out1)
  drop <- unique(ev1[inbl(sapply(f1, `[`, 1), sapply(f1, `[`, 2))])
  writeLines(c(lines[hdr], rec1[!ev1 %in% drop]), out2)
  cat("junctions in:", length(unique(ev)), " after span filter:", length(big),
      " dropped (an end in blacklist):", length(drop), " out:", length(big) - length(drop), "\n")
}
cat(out2, "\n")
