# Say how much coverage data stands behind each segment of a JaBbA graph.
#   Rscript node_support.R <jabba_out_dir> <coverage.rds from mask_coverage.R> [min_frac=0.5]
# Writes <jabba_out_dir>/node.support.tsv: one row per node with its copy number, the number of
# coverage bins in it, the share that have a value, and lowdata = TRUE when that share is under
# min_frac (nodes shorter than 5 bins are too small to judge and are never flagged).
# A low-data node's copy number was not measured: JaBbA carried it over from the
# neighbouring segments and junctions. 06_export_pgv.R labels those nodes in the viewer.
suppressMessages({library(gGnome); library(gUtils); library(GenomicRanges); library(data.table)})
a <- commandArgs(TRUE); d <- a[1]; minfrac <- if (length(a) > 2) as.numeric(a[3]) else 0.5
gg <- readRDS(file.path(d, if (file.exists(file.path(d, "events.gg.rds"))) "events.gg.rds" else "jabba.simple.gg.rds"))
nd <- gg$nodes$gr
cv <- readRDS(a[2]); cv <- GRanges(sub("^chr", "", as.character(seqnames(cv))), ranges(cv), ok = is.finite(cv$ratio))
ov <- as.data.table(findOverlaps(cv, nd, minoverlap = floor(median(width(cv)) / 2) + 1))
st <- ov[, .(bins = .N, usable = sum(cv$ok[queryHits])), by = subjectHits]
out <- data.table(node.id = nd$node.id, seqnames = as.character(seqnames(nd)), start = start(nd), end = end(nd), cn = nd$cn, bins = 0L, usable = 0L)
out[st$subjectHits, `:=`(bins = st$bins, usable = st$usable)]
out[, frac := ifelse(bins > 0, round(usable / bins, 3), NA)][, lowdata := bins >= 5 & frac < minfrac]
fwrite(out, file.path(d, "node.support.tsv"), sep = "\t")
w <- as.numeric(out$end - out$start + 1)
cat(sprintf("%d nodes, %d low-data (%.1f%% of the genome)\n", nrow(out), sum(out$lowdata), 100 * sum(w[out$lowdata]) / sum(w)))
cat(sprintf("highest copy number: %s in measured nodes, %s in low-data nodes\n",
            max(out[lowdata == FALSE]$cn, na.rm = TRUE), if (any(out$lowdata)) max(out[lowdata == TRUE]$cn, na.rm = TRUE) else "-"))
x <- out[lowdata == TRUE & is.finite(cn)][order(-cn)][1:min(5, sum(out$lowdata))]
if (nrow(x)) { cat("low-data nodes with the highest copy number:\n"); print(x[, .(seqnames, start, end, cn, bins, usable)]) }
