# Choose the junctions JaBbA gets.
#   Rscript 02_filter_junctions.R <in.sv.bnd.vcf> [min_span=10000] [blacklist.rds]
# Writes next to the input:
#   <in>.min<span>.vcf        junctions spanning >= min_span bp, or interchromosomal
#   <in>.min<span>.nobl.vcf   the same, minus junctions with either end in JaBbA's coverage
#                             blacklist. This is the file to give JaBbA.
# Why the blacklist step: coverage is NA there, so a blacklisted end is unconstrained. Junctions
# fully inside ran to the copy-number cap, and one-ended ones pushed amplicon copy number into
# pericentromeric segments. The default blacklist is JaBbA's hg19 one.
suppressMessages({library(JaBbA); library(gUtils); library(GenomicRanges)})
a <- commandArgs(TRUE)
inp <- a[1]; span <- if (length(a) > 1) as.numeric(a[2]) else 10000
blf <- if (length(a) > 2) a[3] else system.file("extdata", "hg19.blacklist.coverage.rds", package = "JaBbA")
stem <- sub("\\.vcf$", "", inp); tag <- sprintf("min%gkb", span / 1000)
lines <- readLines(inp); hdr <- grepl("^#", lines); rec <- lines[!hdr]; f <- strsplit(rec, "\t")
info <- sapply(f, `[`, 8)
ev <- sub(".*EVENT=([^;]+).*", "\\1", info)
sp <- as.numeric(sub(".*SPAN=(-?[0-9]+).*", "\\1", info))        # -1 = interchromosomal
big <- unique(ev[sp == -1 | sp >= span])
rec1 <- rec[ev %in% big]; ev1 <- ev[ev %in% big]; f1 <- f[ev %in% big]
writeLines(c(lines[hdr], rec1), paste0(stem, ".", tag, ".vcf"))
bl <- readRDS(blf); bl <- GRanges(as.character(seqnames(bl)), ranges(bl))
gr <- GRanges(sapply(f1, `[`, 1), IRanges(as.integer(sapply(f1, `[`, 2)), width = 1))
drop <- unique(ev1[gr %over% bl])
writeLines(c(lines[hdr], rec1[!ev1 %in% drop]), paste0(stem, ".", tag, ".nobl.vcf"))
cat("junctions in:", length(unique(ev)), " after span filter:", length(big),
    " dropped (an end in blacklist):", length(drop), " out:", length(big) - length(drop), "\n")
cat(paste0(stem, ".", tag, ".nobl.vcf"), "\n")
