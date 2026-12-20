#!/bin/bash
# svaba junctions + binned coverage for JaBbA, in one pass over the BAM(s).
#   01_svaba.sh <id> <outdir> -t tumor.bam [-t tumor2.bam] [-n normal.bam] [other svaba run options]
# Writes in <outdir>:
#   <id>.sv.bnd.vcf           junctions in breakend form, which JaBbA needs
#   <id>.jabba.cov.txt.gz     coverage (one tumor), or <id>.t001.jabba.cov.txt.gz, ... (several)
source "$(dirname "$0")/_common.sh"
ID=$1; OUT=$2; shift 2
[ -z "${REGIONS:-}" ] || REGIONS=$(cd "$(dirname "$REGIONS")" && pwd)/$(basename "$REGIONS")
abspath() { echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }
args=(); TUMOR=
while [ $# -gt 0 ]; do
  case "$1" in
    -t|-n) b=$(abspath "$2"); [ "$1" = -t ] && [ -z "$TUMOR" ] && TUMOR=$b; args+=("$1" "$b"); shift 2;;
    *) args+=("$1"); shift;;
  esac
done
[ -n "$TUMOR" ] || { echo "need at least one -t tumor.bam" >&2; exit 1; }
mkdir -p "$OUT" && cd "$OUT"
# primary chromosomes only (1-22, X, Y, with or without "chr"), unless REGIONS=<bed> is set
if [ -n "${REGIONS:-}" ]; then cp "$REGIONS" regions.bed
else awk '$1 ~ /^(chr)?([0-9]+|X|Y)$/ {print $1"\t0\t"$2}' "$REF.fai" > regions.bed; fi
"$SVABA" run "${args[@]}" -G "$REF" -a "$ID" -p "$THREADS" -k regions.bed \
  --jabba ${MAP:+--jabba-map "$MAP"}
"$SVABA" postprocess -i "$ID" -t "$THREADS" -m 2G
"$SVABA" tovcf -i "$ID.bps.sorted.dedup.txt.gz" -b "$TUMOR" -G "$REF" -a "$ID" \
  --always-bnd --plain --sv-out "$ID.sv.bnd.vcf" --indel-out /dev/null
ls -1 "$PWD/$ID.sv.bnd.vcf" "$PWD"/"$ID"*.jabba.cov.txt.gz
