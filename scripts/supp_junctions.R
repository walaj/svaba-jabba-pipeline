# Supplementary junctions for JaBbA's loose-end rescue (jba --j.supp, with --iterate).
#   Rscript supp_junctions.R <id>.bps.sorted.dedup.txt.gz --blacklist <id>.cov.lowdata.bed
#                            [--sample t001] [--min-alt 4] [--span 10000] [--out STEM]
#                            [--loose <first-pass jabba dir> [--window auto] [--fdr 0.1]]
# Reads svaba's unfiltered breakpoint table and writes <STEM>.supp.bps.txt.gz: every SV row,
# whatever svaba's filter says, that
#   - has at least --min-alt variant reads in the tumor (--sample; default the only tumor) and
#     none in any normal,
#   - joins two chromosomes, or spans >= --span bp, or is a fold-back inversion of any size
#     (both ends on the same strand): the junctions that can explain a lasting copy change,
#   - has neither end in the blacklist / low-data regions.
# With --loose (a finished JaBbA run without --j.supp) the set is then cut to what that sample
# supports. Candidates are grouped by class (two chromosomes / same chromosome / small
# fold-back) and by svaba filter (PASS / filtered). For each group and read threshold the
# script counts the candidates with an end within --window of a loose end, on the matching
# side, and the count expected by chance: the same count with the loose ends slid 25-500 kb
# either way. Going from the most reads down, a group is kept to the lowest threshold at which
# chance / found is still <= --fdr; a group that never gets there is dropped. A clean library
# keeps nearly everything; one flooded with artefact calls keeps little or nothing. Candidates
# at a junction JaBbA already had are left out of the counts. --window auto (the default) does
# this at 1 kb and at 3 kb and takes the window that leaves the most matches beyond chance; the
# choice is written to <STEM>.supp.window.txt, which 03_jabba.sh passes on as --rescue.window.
# JaBbA holds these back (tier 3) and brings one in only when an end of it lies at a loose end
# of the previous pass, so weak calls cannot enter the model on their own. Needs the walaj
# JaBbA and gGnome branches, which read the filtered rows of a table given as --j.supp.
suppressMessages({library(data.table); library(GenomicRanges)})
ladder <- c(4, 6, 8, 10, 12, 15, 20, 30); shifts <- c(-(20:1), 1:20) * 25000
a <- commandArgs(TRUE)
opt <- list(span = "10000", blacklist = NA, sample = NA, `min-alt` = "4", out = NA, loose = NA, window = "auto", fdr = "0.1")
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
d <- d[which(keep), ]; fb <- (fold & !far)[which(keep)]; n.cand <- nrow(d)
stem <- if (is.na(opt$out)) sub("\\.bps.*$", "", inp) else opt$out
if (!is.na(opt$sample)) stem <- paste0(stem, ".", opt$sample)
if (!is.na(opt$loose)) {
  suppressMessages(library(gGnome)); cap <- as.numeric(opt$fdr); nochr <- function(x) sub("^chr", "", as.character(x))
  n <- readRDS(file.path(opt$loose, "jabba.simple.gg.rds"))$nodes$dt
  L <- rbind(n[loose.cn.left > 0, .(chr = nochr(seqnames), lpos = start, side = "left")], n[loose.cn.right > 0, .(chr = nochr(seqnames), lpos = end, side = "right")])
  u <- unlist(readRDS(file.path(opt$loose, "jabba.simple.rds"))$junctions); G <- data.table(chr = nochr(seqnames(u)), a = start(u) - 1000, b = start(u) + 1000)
  J <- data.table(jid = seq_len(nrow(d)), ad = ad(tc), cls = fifelse(d[[1]] != d$chr2, "two chromosomes", fifelse(fb, "small fold-back", "same chromosome")),
                  conf = fifelse(d$conf == "PASS", "PASS", "filtered"))
  # svaba strand '+': the segment lies left of the position, so it can only answer a right-hand loose end
  E <- rbind(data.table(jid = J$jid, chr = nochr(d[[1]]), pos = as.integer(d$pos1), want = fifelse(d$strand1 == "+", "right", "left")),
             data.table(jid = J$jid, chr = nochr(d$chr2), pos = as.integer(d$pos2), want = fifelse(d$strand2 == "+", "right", "left")))
  J[, given := jid %in% E[G, on = .(chr, pos >= a, pos <= b), nomatch = 0, jid]]
  calib <- function(w) {
    hit <- function(sh) unique(E[L[, .(chr, a = lpos + sh - w, b = lpos + sh + w, side)], on = .(chr, pos >= a, pos <= b, want == side), nomatch = 0, jid])
    Jw <- copy(J); Jw[, found := jid %in% hit(0)]; Jw[, chance := tabulate(unlist(lapply(shifts, hit)), nrow(Jw)) / length(shifts)]
    cal <- Jw[given == FALSE, { r <- rbindlist(lapply(ladder, function(a) data.table(min.reads = a, candidates = sum(ad >= a), found = sum(found & ad >= a), chance = round(sum(chance[ad >= a]), 2))))
        ok <- r$chance <= cap * r$found & (r$found > 0 | r$chance < 0.5); stop.at <- max(c(0, which(!ok)))   # the lowest threshold with every higher one passing
        r[, kept := seq_len(.N) > stop.at & rev(cummax(rev(found))) > 0]; r }, by = .(class = cls, filter = conf)]
    thr <- cal[kept == TRUE, .(min.reads = min(min.reads)), by = .(class, filter)]
    k <- merge(thr, cal, by = c("class", "filter", "min.reads"))[, .(class, filter, min.reads, candidates, found, chance)]
    list(w = w, cal = cbind(window = w, cal), kept = k, net = sum(k$found - k$chance)) }
  # auto: the window that leaves the most matches beyond chance; the narrower one on a tie
  R <- lapply(if (opt$window == "auto") c(1000, 3000) else as.numeric(opt$window), calib)
  for (r in R) cat("window", r$w, ": kept groups", nrow(r$kept), " found", sum(r$kept$found), " chance", sum(r$kept$chance), "\n")
  best <- R[[which.max(sapply(R, `[[`, "net"))]]; w <- best$w
  J[best$kept, thr := i.min.reads, on = .(cls = class, conf = filter)]; sel <- J[, !is.na(thr) & ad >= thr]
  fwrite(rbindlist(lapply(R, `[[`, "cal")), paste0(stem, ".supp.calibration.tsv"), sep = "\t")
  cat("loose ends:", nrow(L), " rescue window:", w, " cap:", cap, "\nkept:\n")
  if (nrow(best$kept)) print(best$kept, row.names = FALSE) else cat("  nothing: no group of candidates sits at loose ends more often than chance\n")
  writeLines(as.character(w), paste0(stem, ".supp.window.txt"))
  d <- d[which(sel), ]; fb <- fb[which(sel)]
}
out <- paste0(stem, ".supp.bps.txt.gz"); fwrite(d, out, sep = "\t", quote = FALSE)
cat("rows in:", n0, " candidates:", n.cand, " supplementary junctions:", nrow(d), " of them PASS:", sum(d$conf == "PASS"), " fold-backs under span:", sum(fb), "\n", out, "\n")
