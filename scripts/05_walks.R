# Decompose a JaBbA graph into walks with gGnome::peel (solved with Gurobi via the Gurobi fallback in walaj/gGnome).
#   Rscript 05_walks.R <jabba_out_dir>     (needs GUROBI_HOME set)
suppressMessages({library(gGnome); library(gUtils); library(data.table)})
d <- commandArgs(TRUE)[1]
gg <- readRDS(file.path(d, if (file.exists(file.path(d, "events.gg.rds"))) "events.gg.rds" else "jabba.simple.gg.rds"))
t0 <- Sys.time()
w <- tryCatch(peel(gg, verbose = TRUE, cache.path = file.path(d, "walks.partial.rds")), error = function(e) conditionMessage(e))
if (is.character(w)) {
  ## gGnome::peel fails on some graphs ("object 'sedge.id' not found"); the viewer export works without walks
  cat("peel failed, no walks written:", w, "\nWALKS_SKIPPED\n"); quit(status = 0)
}
cat("peel time:", round(difftime(Sys.time(), t0, units = "mins"), 1), "min;", length(w), "walks\n")
saveRDS(w, file.path(d, "walks.rds"))
print(w$dt[order(-wid), .(walk.id, length, wid, circular, cn)][1:15])
cat("WALKS_DONE\n")
