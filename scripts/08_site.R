# Add one sample to the SV browser site: a static page that puts the pgv graph, the purity /
# ploidy diagnostics, JaBbA's own plots and svaba's breakpoint explorer side by side.
#   Rscript 08_site.R <id> <jabba_out_dir> <coverage.rds> <site_dir> [--hets F] [--bps F]
#                     [--desc "text"] [--ref hg19|hg38] [--pgv-id ID] [--pgv URL] [--focus N]
# <site_dir>   created if missing; holds index.html, samples.json, svaba/, data/<id>/
# --hets       svaba's <id>.jabba.hets.txt.gz: adds the allele plots and the fit surface
# --bps        svaba breakpoint table (bps.txt.gz) to open in the breakpoint explorer
# --pgv-id     the sample's id in pgv (default <id>); --pgv is the viewer's index.html URL,
#              absolute or relative to the site (default ../pgv/index.html)
# --focus      most pictures of amplified or junction-rich regions to draw (default 50)
# Run 04_events.R and node_support.R on <jabba_out_dir> first to have events and flags listed.
suppressMessages({library(gGnome); library(data.table); library(GenomicRanges); library(jsonlite)})
a <- commandArgs(TRUE)
if (length(a) < 4) stop("usage: 08_site.R <id> <jabba_out_dir> <coverage.rds> <site_dir> [options]")
ID <- a[1]; J <- normalizePath(a[2]); covf <- normalizePath(a[3]); site <- a[4]
opt <- function(k, d = NULL) { i <- match(k, a); if (is.na(i)) d else a[i + 1] }
hetsf <- opt("--hets"); bpsf <- opt("--bps"); descr <- opt("--desc", "svaba + JaBbA"); ref <- opt("--ref", "hg19")
pgvid <- opt("--pgv-id", ID); pgvurl <- opt("--pgv", "../pgv/index.html")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
out <- file.path(site, "data", ID); dir.create(out, recursive = TRUE, showWarnings = FALSE)
nochr <- function(x) sub("^chr", "", as.character(x))

## ---- segments: JaBbA's copy number, with the depth ratio and allele balance behind each ----
gg <- readRDS(file.path(J, "jabba.simple.gg.rds"))
purity <- gg$meta$purity; ploidy <- gg$meta$ploidy
n <- gg$nodes$dt[, .(node.id, seqnames = as.character(seqnames), start, end, cn)]
ngr <- GRanges(n$seqnames, IRanges(n$start, n$end))
cv <- readRDS(covf); cv <- cv[!is.na(cv$ratio) & is.finite(cv$ratio)]
cgr <- GRanges(nochr(seqnames(cv)), IRanges(mid(ranges(cv)), width = 1))
h <- findOverlaps(cgr, ngr, select = "first")
st <- data.table(i = h, r = cv$ratio)[!is.na(i), .(ratio = median(r), bins = .N), by = i]
n[st$i, c("ratio", "bins") := .(st$ratio, st$bins)]
n[, width := end - start + 1]
n[, ratio := ratio / n[!is.na(ratio) & bins >= 50, weighted.mean(ratio, width)]]   # genome mean = 1, as JaBbA scales it
has.hets <- !is.null(hetsf)
if (has.hets) {
  ht <- fread(hetsf)
  ht <- ht[ref.count.n + alt.count.n >= 2 & pmin(alt.frac.n, 1 - alt.frac.n) > 0.2 & ref.count.t + alt.count.t > 0]  # JaBbA's het rule
  ht[, b := alt.count.t / (alt.count.t + ref.count.t)]
  hh <- findOverlaps(GRanges(nochr(ht$seqnames), IRanges(ht$start, width = 1)), ngr, select = "first")
  ## the segment's allele fraction as JaBbA takes it: top of the density of (b, 1 - b), folded
  bf <- data.table(i = hh, b = ht$b)[!is.na(i), .(baf = if (.N >= 30) {
    d <- density(c(b, 1 - b)); x <- d$x[which.max(d$y)]; min(x, 1 - x) } else NA_real_, sites = .N), by = i]
  n[bf$i, c("baf", "sites") := .(bf$baf, bf$sites)]
} else n[, c("baf", "sites") := .(NA_real_, 0L)]
big <- n[!is.na(cn) & !is.na(ratio) & width >= 1e6 & bins >= 200]

## ---- expected values at a purity p and ploidy tau ----
exp.ratio <- function(k, p, tau) (p * k + 2 * (1 - p)) / (p * tau + 2 * (1 - p))
exp.baf <- function(k, m, p) (p * m + (1 - p)) / (p * k + 2 * (1 - p))
png2 <- function(f, w = 1500, h = 950) { png(file.path(out, f), w, h, res = 160); par(mar = c(4.2, 4.2, 2.6, 1), mgp = c(2.4, 0.7, 0), las = 1, cex.axis = 0.85) }
ink <- "#1f2a44"; accent <- "#c2410c"; soft <- "#8a94a6"
ttl <- sprintf("%s   purity %.2f, ploidy %.2f", ID, purity, ploidy)

xl <- quantile(rep(big$ratio, pmax(1, round(big$width / 1e6))), c(0.002, 0.998)); xl <- xl + c(-0.08, 0.08) * diff(xl)
ks <- 0:40; kx <- exp.ratio(ks, purity, ploidy); keep <- kx > xl[1] & kx < xl[2]

fit <- NULL
if (has.hets && nrow(big[!is.na(baf)]) >= 10) {
  ab <- big[!is.na(baf) & sites >= 100]
  ## 2. allele plot: depth against allele balance, with the points whole allele counts predict
  png2("pp_alleles.png")
  plot(NA, xlim = xl, ylim = c(max(0, min(ab$baf) - 0.06), 0.52), xlab = "Segment depth ratio (genome mean = 1)", ylab = "Minor-allele fraction at het SNPs", main = ttl, cex.main = 1, bty = "l")
  for (k in ks[keep]) for (m in 0:floor(k / 2)) {
    x <- exp.ratio(k, purity, ploidy); y <- exp.baf(k, m, purity)
    points(x, y, pch = 21, cex = 1.9, col = accent, bg = "white", lwd = 1.2)
    if (sum(keep) <= 9) text(x, y, paste0(k - m, "+", m), pos = 3, offset = 0.55, cex = 0.62, col = accent)
  }
  points(ab$ratio, ab$baf, pch = 16, cex = 0.35 + sqrt(ab$width / 1e6) / 5, col = adjustcolor(ink, 0.45))
  mtext("circles: expected for major+minor copies; dots: segments, sized by length", side = 3, line = 0.1, cex = 0.7, col = soft, adj = 1)
  dev.off()

  ## 3. fit surface (the idea of ASCAT's "sunrise" plot). At each purity / ploidy, every whole
  ## major+minor state predicts a depth and an allele fraction; a segment's score is how well the
  ## states explain it, averaged over the K states in the range the data span (so a lattice so
  ## fine that anything fits pays log K per segment). Not JaBbA's or Sequenza's own likelihood:
  ## an independent look at the same data. sr and sb are assumed segment-level noise.
  ps <- seq(0.05, 1, by = 0.01); ts <- seq(1.5, 7, by = 0.05); w <- ab$width / sum(ab$width)
  sr <- 0.01 + 0.015 * ab$ratio; sb <- 0.02; rr <- range(ab$ratio) + c(-0.05, 0.05)
  st <- CJ(k = 0:60, m = 0:30)[m <= k / 2]
  d <- sapply(ts, function(tau) sapply(ps, function(p) {
    er <- exp.ratio(st$k, p, tau); ok <- er > rr[1] & er < rr[2]
    if (!any(ok)) return(50)
    er <- er[ok]; eb <- exp.baf(st$k[ok], st$m[ok], p)
    q <- exp(-0.5 * (outer(ab$ratio, er, "-") / sr)^2 - 0.5 * (outer(ab$baf, eb, "-") / sb)^2)
    sum(w * pmin(50, -log(rowSums(q) / sum(ok) + 1e-300)))
  }))                                                   # rows purity, columns ploidy
  best <- which(d == min(d), arr.ind = TRUE)[1, ]
  at <- function(p, tau) d[which.min(abs(ps - p)), which.min(abs(ts - tau))]
  fit <- list(best_purity = ps[best[1]], best_ploidy = ts[best[2]], best_distance = signif(min(d), 3),
              jabba_distance = signif(at(purity, ploidy), 3), segments = nrow(ab), mb = round(sum(ab$width) / 1e6))
  png2("pp_surface.png", 1500, 1050)
  z <- t(d); zl <- c(min(z), min(z) + 12)
  image(ts, ps, pmin(z, zl[2]), col = hcl.colors(40, "Blues 3"), zlim = zl, xlab = "Ploidy", ylab = "Purity", main = ttl, cex.main = 1)
  contour(ts, ps, z, levels = min(d) + c(1, 3), add = TRUE, drawlabels = FALSE, col = "white", lwd = 1)
  points(ts[best[2]], ps[best[1]], pch = 21, cex = 2, lwd = 2, col = "white", bg = ink)
  points(ploidy, purity, pch = 4, cex = 2, lwd = 3, col = accent)
  legend("topright", c("JaBbA's choice", "best score"), pch = c(4, 21), pt.lwd = c(3, 2), col = c(accent, "white"), pt.bg = c(NA, ink), bg = "#ffffffcc", box.col = NA, cex = 0.8)
  mtext("darker = whole major+minor copy numbers explain the segments better", side = 3, line = 0.1, cex = 0.7, col = soft, adj = 1)
  dev.off()
}

## 1. depth levels: where segments sit, against the levels whole copy numbers predict; a second
## panel does the same for the best-scoring purity / ploidy when it differs from JaBbA's
br <- seq(xl[1], xl[2], length.out = 161)
hw <- big[ratio > xl[1] & ratio < xl[2], .(mb = sum(width) / 1e6), by = .(bin = findInterval(ratio, br))]
alt <- !is.null(fit) && (abs(fit$best_purity - purity) > 0.02 || abs(fit$best_ploidy - ploidy) > 0.15)
png2("pp_levels.png", 1500, if (alt) 1300 else 900)
if (alt) par(mfrow = c(2, 1))
lev <- function(p, tau, what, col) {
  plot(NA, xlim = xl, ylim = c(0, max(hw$mb) * 1.12), xlab = "Segment depth ratio (genome mean = 1)", ylab = "Genome at this depth (Mb)",
       main = sprintf("%s   %s: purity %.2f, ploidy %.2f", ID, what, p, tau), cex.main = 1, bty = "l")
  x <- exp.ratio(ks, p, tau); k <- x > xl[1] & x < xl[2]
  abline(v = x[k], col = col, lty = 2, lwd = 1)
  rect(br[hw$bin], 0, br[hw$bin + 1], hw$mb, col = ink, border = NA)
  lab <- if (sum(k) > 14) ks[k] %% 2 == 0 else rep(TRUE, sum(k))
  text(x[k][lab], max(hw$mb) * 1.08, ks[k][lab], col = col, cex = 0.8, font = 2)
  mtext("dashed: depth expected for 0, 1, 2 ... copies", side = 3, line = 0.1, cex = 0.7, col = soft, adj = 1)
}
lev(purity, ploidy, "JaBbA", accent)
if (alt) lev(fit$best_purity, fit$best_ploidy, "best score on the fit surface", "#1d4ed8")
dev.off()

## ---- files: JaBbA's own plots and tables, the breakpoint table ----
cp <- function(f, to = basename(f)) if (file.exists(f)) { file.copy(f, file.path(out, to), overwrite = TRUE); to } else NULL
files <- list(ppfit = cp(file.path(J, "karyograph.rds.ppfit.png"), "jabba.ppfit.png"),
              inputdata = cp(file.path(J, "karyograph.rds.inputdata.png"), "jabba.inputdata.png"),
              graph = cp(file.path(J, "jabba.simple.png")), varmean = cp(file.path(J, "var.mean.loess.pdf"), "jabba.var.mean.loess.pdf"),
              seg = cp(file.path(J, "jabba.seg")), cnv = cp(file.path(J, "jabba.simple.cnv.vcf")),
              junctions = cp(file.path(J, "junctions.txt"), "jabba.junctions.txt"),
              bps = if (!is.null(bpsf)) cp(bpsf, paste0(ID, ".bps.txt.gz")),
              levels = "pp_levels.png", alleles = if (!is.null(fit)) "pp_alleles.png", surface = if (!is.null(fit)) "pp_surface.png")
fwrite(n[, .(seqnames, start, end, cn, ratio = signif(ratio, 4), bins, baf = signif(baf, 3), het.sites = sites)], file.path(out, "segments.tsv"), sep = "\t")
files$segments <- "segments.tsv"

## crop the blank border JaBbA's plotting leaves around a picture, keeping `pad` pixels
trim.png <- function(f, pad = 12) {
  if (!requireNamespace("png", quietly = TRUE) || !file.exists(f)) return(invisible())
  im <- png::readPNG(f); ch <- if (length(dim(im)) == 3) seq_len(min(3, dim(im)[3])) else 1
  ink <- if (length(dim(im)) == 3) apply(im[, , ch, drop = FALSE] < 0.98, c(1, 2), any) else im < 0.98
  r <- range(which(rowSums(ink) > 0)); k <- range(which(colSums(ink) > 0))
  if (!all(is.finite(c(r, k)))) return(invisible())
  r <- c(max(1, r[1] - pad), min(nrow(ink), r[2] + pad)); k <- c(max(1, k[1] - pad), min(ncol(ink), k[2] + pad))
  png::writePNG(if (length(dim(im)) == 3) im[r[1]:r[2], k[1]:k[2], , drop = FALSE] else im[r[1]:r[2], k[1]:k[2]], f)
}
for (f in c(files$ppfit, files$inputdata)) trim.png(file.path(out, f))

## ---- JaBbA-style pictures, one per chromosome and one per "focus" region ----
## Focus regions: stretches amplified well above the genome's average, and clusters of ends of
## junctions JaBbA used. Ranked by amplification and junction count; at most --focus (50) drawn.
nfocus <- as.integer(opt("--focus", "50"))
pics <- tryCatch({
  suppressMessages({library(JaBbA); library(gTrack); library(gUtils)})
  win <- getFromNamespace(".plot_windows", "JaBbA"); alpha <- getFromNamespace("alpha", "JaBbA")
  j <- readRDS(file.path(J, "jabba.simple.rds")); kag <- readRDS(file.path(J, "karyograph.rds"))
  cc <- GRanges(nochr(seqnames(cv)), ranges(cv), ratio = cv$ratio); cc <- cc[as.character(seqnames(cc)) %in% seqlevels(kag$segstats)]
  cc <- gr.fix(cc, kag$segstats) %$% kag$segstats[, "ncn"]
  cc$cn <- rel2abs(cc, purity = j$purity, ploidy = j$ploidy, field = "ratio", field.ncn = "ncn")
  jun <- j$junctions; values(jun)$col <- ifelse(values(jun)$cn > 0, "red", alpha("gray", 0.2))
  seg <- j$segstats[as.character(strand(j$segstats)) == "+" & !is.na(j$segstats$cn)]
  draw <- function(w, f, wd = 1800, ht = 900) {
    top <- max(c(5, seg$cn[seg %over% w]), na.rm = TRUE) * 1.15
    g <- j$gtrack; g$y1 <- top
    b <- cc[cc %over% w]; if (length(b) > 2e4) b <- b[sort(sample(length(b), 2e4))]
    td <- gTrack(b, y.field = "cn", col = alpha("black", 0.25), name = "Cov", y0 = 0, y1 = max(top, quantile(b$cn, 0.999, na.rm = TRUE)))
    png(file.path(out, f), wd, ht, res = 110)
    ## no legend boxes (the page explains the colours): they sit in a band of their own above the tracks
    ok <- tryCatch({ plot(if (is.null(j$agtrack)) c(td, g) else c(j$agtrack, td, g), windows = w, links = jun, legend.params = list(plot = FALSE)); TRUE }, error = function(e) FALSE)
    dev.off(); if (!ok) unlink(file.path(out, f)) else trim.png(file.path(out, f)); ok
  }
  dir.create(file.path(out, "chr"), showWarnings = FALSE); dir.create(file.path(out, "focus"), showWarnings = FALSE)
  unlink(list.files(file.path(out, "focus"), full.names = TRUE))
  W <- win(j$segstats, "cn", 1)
  genome <- if (draw(W, "genome.png", 2600, 1100)) "genome.png"
  chr <- Filter(Negate(is.null), lapply(seq_along(W), function(i) { f <- sprintf("chr/%s.png", as.character(seqnames(W))[i]); if (draw(W[i], f)) list(chr = as.character(seqnames(W))[i], file = f) }))
  ## focus regions
  ok.chr <- as.character(seqnames(W)); sl <- seqlengths(W)[ok.chr]
  amp.cut <- max(2 * ploidy, ploidy + 4)
  amp <- seg[seg$cn >= amp.cut & as.character(seqnames(seg)) %in% ok.chr]
  e <- gg$edges$dt[type == "ALT" & cn > 0]
  nn <- gg$nodes$dt[, .(node.id, seqnames = as.character(seqnames), start, end)]
  ends <- rbind(nn[match(e$n1, node.id), .(seqnames, pos = ifelse(e$n1.side == "left", start, end))],
                nn[match(e$n2, node.id), .(seqnames, pos = ifelse(e$n2.side == "left", start, end))])[seqnames %in% ok.chr]
  bp <- GRanges(ends$seqnames, IRanges(ends$pos, width = 1))
  cl <- reduce(bp + 5e5); cl <- cl[countOverlaps(cl, bp) >= 4]                 # >= 4 junction ends, gaps under 1 Mb
  reg <- reduce(c(granges(amp) + 2e5, cl), min.gapwidth = 1)
  focus <- list()
  if (length(reg)) {
    pad <- pmax(2e5, 0.15 * width(reg))
    reg <- GRanges(seqnames(reg), IRanges(pmax(1, start(reg) - pad), pmin(sl[as.character(seqnames(reg))], end(reg) + pad)))
    reg <- reduce(reg)
    o <- findOverlaps(reg, seg); mx <- tapply(seg$cn[subjectHits(o)], queryHits(o), max)
    reg$maxcn <- 0; reg$maxcn[as.integer(names(mx))] <- mx
    reg$ends <- countOverlaps(reg, bp)
    reg$score <- reg$ends + 10 * pmax(0, reg$maxcn / amp.cut - 1) + 5 * (reg$maxcn >= amp.cut)
    reg <- reg[order(-reg$score)]; reg <- head(reg, nfocus)
    for (i in seq_along(reg)) {
      f <- sprintf("focus/%02d.png", i)
      if (draw(reg[i], f)) focus[[length(focus) + 1]] <- list(file = f, chr = as.character(seqnames(reg))[i], start = start(reg)[i], end = end(reg)[i],
        max_cn = reg$maxcn[i], junction_ends = reg$ends[i], amplified = reg$maxcn[i] >= amp.cut)
    }
  }
  list(chr = chr, focus = focus, amp_cut = amp.cut, genome = genome)
}, error = function(e) { cat("per-chromosome and focus pictures skipped:", conditionMessage(e), "\n"); NULL })

if (!is.null(pics$genome)) files$graph <- pics$genome else trim.png(file.path(out, files$graph))

## ---- summary ----
e <- gg$edges$dt; nd <- gg$nodes$dt
evf <- file.path(J, "events.gg.rds"); ev <- if (file.exists(evf)) readRDS(evf)$meta$events
sup <- file.path(J, "node.support.tsv"); sp <- if (file.exists(sup)) fread(sup)
jin <- tryCatch(length(readRDS(file.path(J, "junctions.rds"))), error = function(e) NA)
cnshare <- n[!is.na(cn), .(mb = sum(width) / 1e6), by = cn][order(cn)]
s <- list(id = ID, description = descr, reference = ref, pgv_id = pgvid, updated = format(Sys.Date()),
          purity = purity, ploidy = ploidy, purity_ploidy_source = if (has.hets) "JaBbA (Sequenza, with hets)" else "JaBbA",
          junctions_in = jin, junctions_used = sum(e$type == "ALT" & e$cn > 0, na.rm = TRUE),
          loose_ends = sum(nd$loose.cn.left > 0, na.rm = TRUE) + sum(nd$loose.cn.right > 0, na.rm = TRUE),
          segments = nrow(nd), max_cn = max(nd$cn, na.rm = TRUE),
          lowdata_segments = if (!is.null(sp)) sum(sp$lowdata) else NA,
          lowdata_mb = if (!is.null(sp)) round(sp[lowdata == TRUE, sum(end - start + 1)] / 1e6) else NA,
          events = if (!is.null(ev) && nrow(ev)) ev[, .N, by = type][order(-N)] else list(),
          cn_share = cnshare[, .(cn, mb = round(mb, 1))], fit = fit, chr_plots = pics$chr, focus_plots = pics$focus, focus_amp_cut = pics$amp_cut, files = Filter(Negate(is.null), files))
write_json(s, file.path(out, "summary.json"), auto_unbox = TRUE, digits = 6, null = "null")

## ---- site shell: page, svaba's breakpoint explorer, sample list ----
file.copy(file.path(here, "..", "site", "index.html"), file.path(site, "index.html"), overwrite = TRUE)
docs <- Sys.getenv("SVABA_DOCS", file.path(dirname(dirname(Sys.getenv("SVABA", "svaba"))), "docs"))
if (file.exists(file.path(docs, "bps_explorer.html"))) {
  dir.create(file.path(site, "svaba"), showWarnings = FALSE)
  x <- readLines(file.path(docs, "bps_explorer.html"), warn = FALSE)
  ## storage buckets refuse unknown query parameters, so take them after "#" as well
  x <- sub("new URLSearchParams(window.location.search)", "new URLSearchParams(window.location.search || window.location.hash.replace(/^#/, \"\"))", x, fixed = TRUE)
  writeLines(x, file.path(site, "svaba", "bps_explorer.html"))
  for (f in c("truth_store.js", "styles.css")) if (file.exists(file.path(docs, f))) file.copy(file.path(docs, f), file.path(site, "svaba", f), overwrite = TRUE)
} else cat("svaba docs not found (set SVABA_DOCS): breakpoint explorer not copied\n")
lf <- file.path(site, "samples.json")
L <- if (file.exists(lf)) read_json(lf) else list(pgv = pgvurl, samples = list())
L$pgv <- pgvurl; L$samples <- Filter(function(z) z$id != ID, L$samples)
L$samples[[length(L$samples) + 1]] <- s[c("id", "description", "reference", "purity", "ploidy", "junctions_in", "junctions_used", "loose_ends", "updated")]
L$samples <- L$samples[order(sapply(L$samples, `[[`, "id"))]
write_json(L, lf, auto_unbox = TRUE, digits = 6, pretty = TRUE)
cat(sprintf("%s: purity %.2f ploidy %.2f; %d segments >= 1 Mb plotted%s\n", ID, purity, ploidy, nrow(big),
            if (!is.null(fit)) sprintf("; surface minimum at %.2f / %.2f (score %.3g, JaBbA's %.3g)", fit$best_purity, fit$best_ploidy, fit$best_distance, fit$jabba_distance) else ""))
