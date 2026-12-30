#!/bin/bash
# JaBbA with the Gurobi solver.
#   PURITY=1 PLOIDY=4.5 03_jabba.sh <id> <junctions.nobl.vcf> <coverage> <outdir> [other jba options]
# <coverage> is svaba's <id>.jabba.cov.txt.gz (or a fragCounter .rds with a `ratio` column).
# Leave PURITY/PLOIDY unset to let JaBbA estimate them; check the estimate (see README).
# EPGAP: at JaBbA's default 1e-5 the HCC1954 solve never finished; 0.01 takes minutes.
source "$(dirname "$0")/_common.sh"
abspath() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
ID=$1; JUNC=$(abspath "$2"); COV=$(abspath "$3"); OUT=$(abspath "$4"); shift 4   # jba changes directory
JP=$(Rscript -e 'cat(system.file("extdata", package = "JaBbA"))' 2>/dev/null)
mkdir -p "$(dirname "$OUT")"
# --j.supp from supp_junctions.R --loose: use the rescue window it chose, unless one is given
RW=; SUPP=; prev=
for x in "$@"; do [ "$prev" = "--j.supp" ] && SUPP=$x; [ "$x" = "--rescue.window" ] && RW=given; prev=$x; done
if [ -n "$SUPP" ] && [ -z "$RW" ] && [ -s "${SUPP%.bps.txt.gz}.window.txt" ]; then
  set -- "$@" --rescue.window "$(cat "${SUPP%.bps.txt.gz}.window.txt")"; echo "rescue window $(cat "${SUPP%.bps.txt.gz}.window.txt") (from supp_junctions.R)" >&2
fi
"$JP/jba" "$JUNC" "$COV" --field ratio \
  --blacklist.coverage "${BLACKLIST:-$JP/hg19.blacklist.coverage.rds}" \
  ${PURITY:+--purity "$PURITY"} ${PLOIDY:+--ploidy "$PLOIDY"} \
  --gurobi TRUE --cores "$THREADS" --tilim "${TILIM:-3600}" --epgap "${EPGAP:-0.01}" \
  -n "$ID" -o "$OUT" -v "$@"
