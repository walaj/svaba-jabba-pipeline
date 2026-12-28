# Export one sample into a pgv checkout: JaBbA graph with event annotations, walks, coverage,
# and a second graph track with every input svaba junction (used by JaBbA or not).
#   Rscript 06_export_pgv.R <id> <jabba_out_dir> <coverage> <all> <kept> <pgv_dir> [description] [ref]
# <coverage>  the file given to JaBbA (svaba .jabba.cov.txt.gz, or an .rds GRanges with `ratio`)
# <all>       junctions before the blacklist step (<stem>.min10kb.vcf or .bps.txt.gz)
# <kept>      junctions given to JaBbA (<stem>.min10kb.nobl.vcf or .bps.txt.gz)
# [ref]       pgv genome: hg19 (default) or hg38. JaBbA drops "chr" from contig names, so the
#             plain sets are the right ones; the gene track is public/genes/<ref>.arrow.
# Junctions JaBbA rescued at loose ends (in the graph but not in <kept>) are drawn purple and dashed.
# Run 04_events.R and 05_walks.R on <jabba_out_dir> first, and node_support.R to have
# segments without coverage data labelled.
suppressMessages({library(gGnome); library(gUtils); library(data.table); library(GenomicRanges); library(jsonlite)})
a <- commandArgs(TRUE)
ID <- a[1]; J <- normalizePath(a[2]); covf <- normalizePath(a[3]); allvcf <- normalizePath(a[4]); keptvcf <- normalizePath(a[5])
outdir <- normalizePath(a[6])
descr <- if (length(a) > 6) a[7] else "svaba + JaBbA"
ref <- if (length(a) > 7) a[8] else "hg19"
## gUtils needs genome boundaries to subset walks by chromosome name: take them from the graph
sl <- seqlengths(readRDS(file.path(J, "events.gg.rds"))$nodes$gr)
cs <- tempfile(fileext = ".chrom.sizes"); write.table(data.frame(names(sl), sl), cs, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
Sys.setenv(DEFAULT_GENOME = cs)
ddir <- file.path(outdir, "public/data", ID)
## pgv() wants the coverage as an rds GRanges, with the graph's contig names (no "chr")
cv <- if (grepl("\\.rds$", covf)) readRDS(covf) else gUtils::dt2gr(data.table::fread(covf))
cv <- GRanges(sub("^chr", "", as.character(seqnames(cv))), ranges(cv), ratio = cv$ratio)
cv <- cv[as.character(seqnames(cv)) %in% names(sl)]
covf <- file.path(J, "coverage.pgv.rds"); saveRDS(cv, covf)
events <- c("simple", "bfb", "chromoplexy", "chromothripsis", "del", "dm", "cpxdm", "dup", "pyrgo", "rigma", "tic", "tyfonas")

dat <- data.table(sample = ID, participant = ID,
                  graph = file.path(J, "events.gg.rds"), coverage = covf)
## start this sample from scratch inside the existing checkout (other samples are left alone)
mf <- file.path(outdir, "public/datafiles.json")
unlink(ddir, recursive = TRUE)
if (file.exists(mf)) { d0 <- fromJSON(mf, simplifyVector = FALSE); d0[[ID]] <- NULL
  if (length(d0)) write(toJSON(d0, auto_unbox = TRUE, pretty = TRUE, null = "null"), mf) else unlink(mf) }
## pgv() sets up genes, coverage (arrow) and the manifest; walks are skipped here because its
## wrapper drops every walk when the BAM header carries unplaced contigs (GL000...)
pgv(dat, outdir = outdir, ref = ref, cov.field = "ratio", annotation = events, gw.col = NA,
    append = TRUE, overwrite = TRUE, mc.cores = 4)

## rewrite the graph with a higher display cap (default 100 would flatten the ERBB2 amplicon)
gg <- readRDS(file.path(J, "events.gg.rds"))
gg$json(filename = file.path(ddir, paste0(ID, ".json")), maxcn = 400, annotations = events)

## walks, written directly (05_walks.R leaves no walks.rds when peel fails)
have.walks <- file.exists(file.path(J, "walks.rds"))
if (have.walks) {
  w <- readRDS(file.path(J, "walks.rds"))
  w$json(filename = file.path(ddir, paste0(ID, ".walks.json")), annotations = events, include.graph = FALSE)
}

## all-junctions track: every svaba junction >=10kb / interchromosomal, labelled by what JaBbA did with it
jj <- JaBbA:::read.junctions(allvcf)
used <- readRDS(file.path(J, "events.gg.rds"))$edges[type == "ALT"]$dt$EVENT
kept <- unique(values(JaBbA:::read.junctions(keptvcf))$EVENT)
ev <- values(jj)$EVENT
values(jj)$jabba <- ifelse(ev %in% used, "used", ifelse(ev %in% kept, "unused", "blacklist-filtered"))
print(table(values(jj)$jabba))
jg <- gG(juncs = jj)
nd <- jg$nodes$dt; ed <- jg$edges$dt
ints <- lapply(seq_len(nrow(nd)), function(i) list(chromosome = as.character(nd$seqnames[i]), startPoint = nd$start[i],
  endPoint = nd$end[i], iid = nd$node.id[i], y = 1, annotation = "", title = as.character(nd$node.id[i]), type = "interval", strand = "*"))
sgn <- function(n, side) ifelse(side == "left", -n, n)   # pgv: negative = left end of interval, positive = right end
alt <- ed[type == "ALT"]
con <- lapply(seq_len(nrow(alt)), function(i) list(cid = i, source = sgn(alt$n1[i], alt$n1.side[i]), sink = sgn(alt$n2[i], alt$n2.side[i]),
  title = paste0(alt$jabba[i], " | ", alt$EVDNC[i], " | span ", alt$SPAN[i]), type = "ALT", weight = 1,
  annotation = paste0("jabba=", alt$jabba[i], "|evidence=", alt$EVDNC[i], "|maxlod=", alt$MAXLOD[i], "|mapq=", alt$MAPQ[i])))
write(toJSON(list(settings = list(y_axis = list(title = "", visible = FALSE), description = "All input svaba junctions"),
                  intervals = ints, connections = con), auto_unbox = TRUE), file.path(ddir, paste0(ID, ".junctions.json")))

## pgv's hg19 layout only has 1-22,X,Y: drop intervals on other contigs (GL000..., MT), the
## connections that touch them, and any walk that visits them, or the viewer crashes
ok <- c(1:22, "X", "Y")
trim <- function(g) {
  keep <- vapply(g$intervals, function(i) i$chromosome %in% ok, logical(1))
  ids <- vapply(g$intervals[keep], function(i) as.numeric(i$iid), numeric(1))
  g$intervals <- g$intervals[keep]
  g$connections <- Filter(function(cn) all(abs(c(cn$source, cn$sink)) %in% ids), g$connections)
  g
}
## nodes whose copy number was not measured (node_support.R), labelled in the graph track
low <- if (file.exists(file.path(J, "node.support.tsv"))) fread(file.path(J, "node.support.tsv"))[lowdata == TRUE]$node.id else integer()
## junctions in the graph that were not in the set given to JaBbA came in through its loose-end
## rescue (--j.supp): drawn purple, with svaba's own filter verdict in the label
ae <- readRDS(file.path(J, "events.gg.rds"))$edges$dt[type == "ALT"]
resc <- ae[!is.na(EVENT) & !EVENT %in% kept]
cat("rescued junctions in the graph:", nrow(resc), "\n")
for (f in paste0(ID, c(".json", ".junctions.json"))) {
  g <- trim(fromJSON(file.path(ddir, f), simplifyVector = FALSE))
  if (f == paste0(ID, ".json") && nrow(resc))
    g$connections <- lapply(g$connections, function(cn) {
      k <- match(cn$cid, resc$edge.id)
      if (identical(cn$type, "ALT") && !is.na(k)) {
        cn$color <- "#a21caf"; cn$strokeWidth <- 2.2; cn$dash <- c(7, 3)   # dashed too: purple alone is lost on a purple chromosome
        cn$title <- paste0(cn$title, " | RESCUED at a loose end (svaba filter: ", resc$FILTER[k], ")")
        cn$annotation <- paste(c(if (length(cn$annotation) && nzchar(cn$annotation)) cn$annotation, "rescued"), collapse = "|")
      }
      cn })
  if (f == paste0(ID, ".json") && length(low))
    g$intervals <- lapply(g$intervals, function(i) {
      if (as.numeric(i$iid) %in% low) {
        i$title <- paste0(i$title, " | LOW DATA: copy number not measured, carried from neighbours")
        i$annotation <- paste(c(if (nzchar(i$annotation)) i$annotation, "lowdata"), collapse = "|")
      }
      i })
  write(toJSON(g, auto_unbox = TRUE, null = "null", digits = NA), file.path(ddir, f))
}
if (have.walks) {
  wj <- fromJSON(file.path(ddir, paste0(ID, ".walks.json")), simplifyVector = FALSE)
  wj$walks <- Filter(function(x) all(vapply(x$iids, function(i) i$chromosome %in% ok, logical(1))), wj$walks)
  ## gGnome writes the closing connection of a circular walk with sink = (last interval id + 1),
  ## which does not exist and crashes pgv's walk plot: point it back at the walk's first interval
  wj$walks <- lapply(wj$walks, function(x) {
    ids <- vapply(x$iids, function(i) as.numeric(i$iid), numeric(1))
    x$cids <- lapply(x$cids, function(cn) {
      for (k in c("source", "sink")) if (!is.null(cn[[k]]) && !(abs(cn[[k]]) %in% ids)) cn[[k]] <- sign(cn[[k]]) * ids[1]
      cn })
    x })
  write(toJSON(wj, auto_unbox = TRUE, null = "null", digits = NA), file.path(ddir, paste0(ID, ".walks.json")))
  cat("walks exported:", length(wj$walks), "\n")
}

## manifest: drop empty entries, show coverage, add the walk and junction tracks
d <- fromJSON(mf, simplifyVector = FALSE)
p <- Filter(length, d[[ID]]$plots)
for (i in seq_along(p)) if (p[[i]]$type == "scatterplot") p[[i]]$visible <- TRUE
if (have.walks)
  p[[length(p) + 1]] <- list(sample = ID, type = "walk", source = paste0(ID, ".walks.json"),
                             title = "Walks (gGnome peel)", visible = TRUE, tag = "walk")
p[[length(p) + 1]] <- list(sample = ID, type = "genome", source = paste0(ID, ".junctions.json"),
                           title = "All svaba junctions (>=10kb or interchromosomal)", visible = TRUE)
d[[ID]]$plots <- p
gm <- readRDS(file.path(J, "events.gg.rds"))$meta
d[[ID]]$description <- list(descr, paste0("purity=", signif(gm$purity, 3)), paste0("ploidy=", signif(gm$ploidy, 3)))
write(toJSON(d, auto_unbox = TRUE, pretty = TRUE, null = "null"), mf)
