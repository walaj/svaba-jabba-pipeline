# Call complex SV events on a JaBbA graph, one gGnome caller at a time so one failing caller
# does not lose the rest (gGnome::events() is all-or-nothing). Saves the annotated graph.
#   Rscript 04_events.R <jabba_out_dir>
suppressMessages({library(gGnome); library(gUtils); library(data.table)})
d <- commandArgs(TRUE)[1]
gg <- readRDS(file.path(d, "jabba.simple.gg.rds"))
callers <- list(simple = simple, amp = amp, chromothripsis = chromothripsis, del = del, dup = dup,
                chromoplexy = chromoplexy, tic = tic)
for (nm in names(callers)) {
  t0 <- Sys.time()
  res <- tryCatch(callers[[nm]](gg, mark = TRUE), error = function(e) conditionMessage(e))
  if (is.character(res)) cat(sprintf("%-15s FAILED: %s\n", nm, res)) else {
    gg <- res; cat(sprintf("%-15s ok (%.0fs)\n", nm, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}
ev <- rbindlist(list(gg$meta$simple, gg$meta$chromothripsis, gg$meta$chromoplexy, gg$meta$rigma, gg$meta$pyrgo,
                     gg$meta$tic, gg$meta$amp, gg$meta$del, gg$meta$dup), fill = TRUE)
if (nrow(ev)) { ev[, ev.id := seq_len(.N)]; gg$set(events = ev); print(ev[, .N, by = type][order(-N)]) }
saveRDS(gg, file.path(d, "events.gg.rds"))
