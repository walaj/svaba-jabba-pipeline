# Redraw JaBbA's summary pictures (jabba.png, jabba.simple.png, karyograph.rds.inputdata.png) for a
# finished run, with the plot windows of the current JaBbA: chromosomes 1-22, X, and Y when it
# carries signal. For runs made before walaj/JaBbA limited the plots to those chromosomes.
#   Rscript jabba_replot.R <jabba_out_dir> <coverage.rds>
suppressMessages({library(JaBbA); library(gTrack); library(gUtils); library(GenomicRanges)})
a <- commandArgs(TRUE); d <- a[1]
win <- getFromNamespace(".plot_windows", "JaBbA"); alpha <- getFromNamespace("alpha", "JaBbA")
kag <- readRDS(file.path(d, "karyograph.rds"))
cv <- readRDS(a[2]); cv <- GRanges(sub("^chr", "", as.character(seqnames(cv))), ranges(cv), ratio = cv$ratio)
cv <- cv[!is.na(cv$ratio) & as.character(seqnames(cv)) %in% seqlevels(kag$segstats)]
cv <- gr.fix(cv[sample(length(cv), min(length(cv), 5e4))], kag$segstats)
for (nm in c("jabba", "jabba.simple")) {
  j <- readRDS(file.path(d, paste0(nm, ".rds")))
  tc <- cv %$% kag$segstats[, "ncn"]
  tc$cn <- rel2abs(tc, purity = j$purity, ploidy = j$ploidy, field = "ratio", field.ncn = "ncn")
  y1 <- pmax(5, max(j$segstats$cn, na.rm = TRUE) * 1.1); j$gtrack$y1 <- y1
  td <- gTrack(tc, y.field = "cn", col = alpha("black", 0.2), name = "Cov", y1 = if (length(j$gamma) && length(j$beta)) (y1 + j$gamma) / j$beta else y1)
  jun <- j$junctions; values(jun)$col <- ifelse(values(jun)$cn > 0, "red", alpha("gray", 0.2))
  png(file.path(d, paste0(nm, ".png")), width = 2000, height = 1000)
  plot(if (is.null(j$agtrack)) c(td, j$gtrack) else c(j$agtrack, td, j$gtrack), windows = win(j$segstats, "cn", 1, jun), links = jun)
  dev.off()
}
png(file.path(d, "karyograph.rds.inputdata.png"), height = 1000, width = 1000)
plot(c(gTrack(cv, y.field = "ratio", col = alpha("black", 0.3)), gTrack(kag$segstats, y.field = "mean", angle = 0, col = "gray10", border = alpha("black", 0.2))),
     windows = win(kag$segstats, "mean", 0.1 * median(kag$segstats$mean, na.rm = TRUE), kag$junctions), links = kag$junctions, y1 = 10)
dev.off()
cat("redrawn:", d, "windows:", paste(as.character(seqnames({ jj <- readRDS(file.path(d, "jabba.simple.rds")); win(jj$segstats, "cn", 1, jj$junctions) })), collapse = " "), "\n")
