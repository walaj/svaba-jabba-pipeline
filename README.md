# svaba-jabba-pipeline

From a tumor BAM to a browsable genome graph: [svaba](https://github.com/walaj/svaba)
calls the junctions and counts the read depth in one pass, [JaBbA](https://github.com/walaj/JaBbA)
fits copy number to both, [gGnome](https://github.com/walaj/gGnome) calls complex events and
walks, and [pgv](https://github.com/walaj/pgv) shows the result in a browser.

```
BAM ──svaba run --jabba──> junctions (.sv.bnd.vcf) + coverage (.jabba.cov.txt.gz)
        │                   + allele counts (.jabba.hets.txt.gz) when there is a normal
        ├─ 02 filter junctions (size, coverage blacklist)
        ├─ 03 JaBbA                -> jabba.simple.gg.rds  (graph with integer copy number)
        ├─ 04 events, 05 walks     -> events.gg.rds, walks.rds
        ├─ 06 export, 07 pgv       -> genome graph viewer, local or in a bucket
        └─ 08 site                 -> SV browser: viewer, purity/ploidy plots, JaBbA plots, breakpoints
```

No fragCounter or hetpileups run is needed: `svaba run --jabba` writes the coverage JaBbA
reads, and `--jabba-hets` the allele counts.

## Source repositories

This repo holds only the glue. The tools come from these, which are the ones to build
from and to change:

| Tool | Repository | Branch | Tested commit | What the branch adds to upstream |
|---|---|---|---|---|
| svaba | [walaj/svaba](https://github.com/walaj/svaba) | `master` | `c632bfb` | `--jabba`, `--jabba-map`, `jabba-cov`, `--jabba-hets`, `jabba-hets` |
| JaBbA | [walaj/JaBbA](https://github.com/walaj/JaBbA) (fork of mskilab-org) | `svaba-jabba` | `e6c1712` | purity/ploidy check that crashed on R >= 4.2; allele-fraction fix in the hets-based purity/ploidy fit; summary plots limited to chromosomes 1-22, X, Y; supplementary svaba junctions read with their filtered calls |
| gGnome | [walaj/gGnome](https://github.com/walaj/gGnome) (fork of mskilab-org) | `svaba-jabba` | `55f1c65` | reads svaba breakpoint tables as junctions (`pass.only = FALSE` for the filtered calls too); Gurobi fallback when built without CPLEX (walks, maxflow); coverage export NA check |
| pgv | [walaj/pgv](https://github.com/walaj/pgv) (fork of mskilab-org) | `svaba-jabba` | `ea50d7e` | viewer state kept after `#` so it works from a storage bucket; hover crash guard; remove and reset genome windows; mark chosen genes or a cancer gene set |

The gGnome branch starts from upstream commit `844c35a`, not upstream's tip: that is the
version this pipeline was tested with.

Setup is in [INSTALL.md](INSTALL.md). Then `cp config.example.sh config.sh` and edit the paths.

## Run it

`W` is a work directory, `S` a sample name.

```bash
# 1. junctions + coverage (HCC1954, 20 threads: about 14 min)
scripts/01_svaba.sh $S $W/svaba -t tumor.bam [-n normal.bam]

# 2. coverage for JaBbA: primary chromosomes, stray bins in low-data regions blanked.
#    Also writes $S.cov.lowdata.bed (blacklist + low-data windows) for the junction filter.
Rscript scripts/mask_coverage.R $W/svaba/$S.jabba.cov.txt.gz $W/svaba/$S.cov.rds
#    junctions for JaBbA: >= 10 kb or interchromosomal, neither end in those regions
Rscript scripts/02_filter_junctions.R $W/svaba/$S.sv.bnd.vcf --blacklist $W/svaba/$S.cov.lowdata.bed

# 3. JaBbA (about 12 min; most of it is segmentation)
PURITY=1 PLOIDY=4.5 scripts/03_jabba.sh $S $W/svaba/$S.sv.bnd.min10kb.nobl.vcf \
    $W/svaba/$S.cov.rds $W/jabba

# 4-5. complex events, then walks; then which segments have coverage data behind them
source config.sh
Rscript scripts/04_events.R $W/jabba
Rscript scripts/05_walks.R  $W/jabba
Rscript scripts/node_support.R $W/jabba $W/svaba/$S.cov.rds

# 6. write the sample into the pgv checkout
Rscript scripts/06_export_pgv.R $S $W/jabba $W/svaba/$S.cov.rds \
    $W/svaba/$S.sv.bnd.min10kb.vcf $W/svaba/$S.sv.bnd.min10kb.nobl.vcf $PGV_DIR "free-text description"

# 7. look at it
scripts/07_pgv.sh serve                       # http://localhost:3010/?file=$S
scripts/07_pgv.sh publish gs://my-bucket/pgv  # https://storage.googleapis.com/my-bucket/pgv/index.html#file=$S
```

pgv is a static site with no server side, so the published copy works from any machine.
The bucket path must be publicly readable.

### With a matched normal: hets, and purity and ploidy from JaBbA

Give step 1 the normal and a list of common SNPs (HapMap 3.3 is the usual one). svaba then
also writes `$S.jabba.hets.txt.gz`, and the coverage ratio is tumor over normal:

```bash
scripts/01_svaba.sh $S $W/svaba -t tumor.bam -n normal.bam --jabba-hets hapmap_3.3.b37.vcf.gz
# for BAMs of a run that exists already (HCC1954 tumor + normal, 12 threads: under a minute)
svaba jabba-hets -t tumor.bam -n normal.bam -s hapmap_3.3.b37.vcf.gz -a $S -p 12
```

With a normal the junction VCF holds germline and somatic calls together. Give step 2 the
somatic table, `$W/svaba/$S.bps.sorted.dedup.pass.somatic.txt.gz`, in place of the VCF.

Then run step 3 without `PURITY` and `PLOIDY`, with the hets file (an absolute path: `jba`
changes directory):

```bash
scripts/03_jabba.sh $S <junctions> $W/svaba/$S.cov.rds $W/jabba --hets $W/svaba/$S.jabba.hets.txt.gz
```

The log should say `Using Sequenza to estimate purity ploidy`. On HCC1954 this gave purity 1.0,
ploidy 4.6 (hand-set from the coverage levels: 1.0, 4.5).

### Rescuing junctions at loose ends

A loose end is a copy-number change with no junction to explain it. Some have a junction in
svaba's unfiltered output: on HCC1954, 26 of 62 well-supported loose ends did, 10 of them
fold-back inversions under the 10 kb cutoff of step 2. JaBbA can take such calls as a second,
held-back set and bring one in only where an end of it lies at a loose end of the previous
pass, so weak calls never enter the model on their own:

```bash
# first pass: scripts/03_jabba.sh as usual, into $W/jabba
Rscript scripts/supp_junctions.R $W/svaba/$S.bps.sorted.dedup.txt.gz --blacklist $W/svaba/$S.cov.lowdata.bed \
    --loose $W/jabba
scripts/03_jabba.sh $S <junctions> $W/svaba/$S.cov.rds $W/jabba_rescue --hets ... \
    --j.supp $W/svaba/$S.supp.bps.txt.gz --iterate 3
```

`supp_junctions.R` needs a normal (it keeps calls with reads in the tumor and none in the
normal). Each pass refits, so the run takes longer.

How many filtered calls can be trusted depends on the library. HCC1954 has about 2,000
candidates; a tumor with a library artefact can have 100,000, and then a candidate lies next
to a loose end by chance alone. `--loose` (the first-pass JaBbA folder) makes the script
measure this per sample: for each class of candidate (two chromosomes, same chromosome, small
fold-back; PASS or filtered) and each read threshold it counts the candidates at a loose end
and the number expected by chance (the same count with the loose ends slid 25-500 kb away),
and keeps a class only down to the read threshold where chance stays under 10% of what was
found (`--fdr`). The counts go to `<stem>.supp.calibration.tsv`. On HCC1954 this keeps the
small fold-backs at 4 reads; on a tumor flooded with artefact calls it keeps nothing, and the
second pass should be skipped. Without `--loose` every candidate is written.

The script also picks the rescue window. It runs the count at 1 kb and at 3 kb and takes the
one that leaves the most matches beyond chance: 3 kb on HCC1954, where the wider window finds
more fold-backs at almost no cost, 1 kb on the noisier tumors. The choice is written to
`<stem>.supp.window.txt` and `03_jabba.sh` passes it to JaBbA as `--rescue.window`; give
`--window N` to the script, or `--rescue.window N` to `03_jabba.sh`, to set it by hand.

### SV browser site

One static site per set of samples: the pgv graph, purity and ploidy diagnostics, JaBbA's
pictures (whole genome, one per chromosome, and up to 50 "focus" regions that are amplified
or junction-rich), svaba's breakpoint explorer, and the result files.

```bash
# after steps 4 to 6, once per sample; SITE is a directory next to the published pgv
Rscript scripts/08_site.R $S $W/jabba $W/svaba/$S.cov.rds $SITE --hets $W/svaba/$S.jabba.hets.txt.gz \
    --bps $W/svaba/$S.bps.sorted.dedup.pass.somatic.txt.gz --desc "free text" --ref hg19
gcloud storage rsync -r --cache-control=no-cache $SITE gs://my-bucket/svbrowser
# -> https://storage.googleapis.com/my-bucket/svbrowser/index.html
```

It expects pgv published beside it (`gs://my-bucket/pgv`; `--pgv URL` for anywhere else) and
`SVABA` exported, to find svaba's `docs/bps_explorer.html`. The purity/ploidy tab shows where
segment depths sit against the levels whole copy numbers predict, depth against allele
balance, and a purity-by-ploidy fit surface. The surface is this pipeline's own score, not
JaBbA's likelihood: it agrees with JaBbA on HCC1954, and it leans to high ploidy on noisy
samples. `scripts/jabba_replot.R` redraws JaBbA's own pictures for runs made before its plots
were limited to chromosomes 1-22, X and Y.

### Starting from an existing svaba run

No VCF is needed: JaBbA (through walaj/gGnome) reads svaba's breakpoint tables directly, and
`02_filter_junctions.R` accepts them in place of the VCF.

```bash
# coverage written by svaba before commit 58850ec: redo its GC correction first
svaba jabba-cov -i $S.t002.jabba.cov.txt.gz -o new.$S.t002.jabba.cov.txt.gz
# primary chromosomes only, low-data regions blanked (hg38 blacklist; see below)
Rscript scripts/mask_coverage.R new.$S.t002.jabba.cov.txt.gz $S.t002.cov.rds \
    --blacklist resources/hg38.blacklist.coverage.bed
# junctions seen in this tumor (>= 2 supporting reads), >= 10 kb or interchromosomal
Rscript scripts/02_filter_junctions.R $S.bps.sorted.dedup.pass.somatic.txt.gz --sample t002 \
    --blacklist $S.t002.cov.lowdata.bed
# -> $S.t002.min10kb.nobl.bps.txt.gz, which goes to 03_jabba.sh as the junctions
```

### hg38

JaBbA ships no hg38 coverage blacklist. `resources/hg38.blacklist.coverage.bed` is svaba's
high-signal blacklist (`tracks/hg38.blacklist.sorted.bed`, primary chromosomes); pass it to
`mask_coverage.R` with `--blacklist` and to step 3 as `BLACKLIST=...`. In step 6 give `hg38` as the
last argument (after the description) and put pgv's `hg38.arrow` gene track in
`public/genes/`.

### Several tumors

Give `01_svaba.sh` one `-t` per tumor. svaba calls them jointly and writes one coverage file
per tumor (`$S.t001.jabba.cov.txt.gz`, `$S.t002.jabba.cov.txt.gz`, in `-t` order), each
against the pooled normals. Run steps 3 to 6 once per tumor with its own coverage file and
output directory. The junction VCF from step 1 is the joint call set.

## Things that matter

- **Mappability track.** Set `MAP` in `config.sh` when you have one for the genome build.
  On HCC1954, JaBbA on svaba coverage with the track agreed with JaBbA on fragCounter
  coverage in 96% of 10 kb tiles (99.5% within one copy). Without it svaba estimates
  mappability from the BAM, which was weaker (88%) and gave one runaway pericentromeric
  segment. `scripts/make_map_bedgraph.R` converts fragCounter's track.
- **Purity and ploidy.** Without a hets file JaBbA estimates them from coverage alone, and
  that estimate called four osteosarcoma tumors 100% pure with a flat genome. With a normal,
  make the hets file (above) and let JaBbA estimate: right on HCC1954, and plausible but
  unconfirmed on the four tumors, where the lowest-purity one (about 10-15%) still looks
  misfit on the depth-levels plot. Without a normal, set `PURITY` and `PLOIDY` from the
  coverage levels or another caller. Either way, distrust a fit where almost no junctions
  are used, and look at the purity/ploidy tab of the site.
- **Segments with almost no coverage data** (pericentromeres, acrocentric short arms).
  After the blacklist, the few bins left there sit on satellite repeats with many times the
  normal depth. JaBbA fits those bins and the empty segment beside them inherits the value:
  an 18 Mb chr16 segment of HCC1954 came out at 127 copies because of 40 bins at its edge.
  `mask_coverage.R` blanks every 1 Mb window with under half its bins usable and 100 kb
  either side of each such stretch; on HCC1954 that segment then came out at 6. It is a
  heuristic tested on one sample: it also moved about 5% of the genome by one copy, in
  regions with good data, and it did not fix a chr14 short-arm segment that has real bins at
  twice normal depth. `node_support.R` reports which segments have no data behind their copy
  number, masked or not, and the viewer labels them "LOW DATA". Do not read a copy number
  off a flagged segment.
- **Junction filtering against the blacklist in step 2 is not optional.** Without it, segments in blacklisted
  regions ran to copy number 1000.
- **Breakend VCF.** JaBbA cannot read svaba's default symbolic alleles; step 1 converts
  with `svaba tovcf --always-bnd`.
- **Junctions under 10 kb.** Step 2 drops them, fold-back inversions included, and those do
  mark real copy-number steps. The loose-end rescue above is how they come back.
- **Build.** Tested on hg19/b37 (HCC1954) and on hg38 (four tumors of one patient, from
  step 2 on). Steps 2 and 3 default to JaBbA's hg19 blacklist; see "hg38" above.

## Tested on

HCC1954 (CCLE whole genome, hg19; `examples/hcc1954/make_bam.sh` rebuilds the tumor BAM from
SRA run SRR8639161), tumor only and with its matched normal HCC1954BL (25x of SRA run
SRR28305159), macOS on Apple silicon, R 4.5.2, Gurobi 12.0.3, Node 16.20.2. All steps were
run on the tumor/normal pair, including hets, the loose-end rescue and the site. Tumor-only
numbers are in [examples/hcc1954](examples/hcc1954). Steps 2 to 8 were also run on four
tumors of one osteosarcoma patient called jointly on hg38. For the tumor/normal pair the
somatic junctions were taken from the VCF by its SOMATIC flag; the table route described
above was used for the osteosarcoma run. Not yet run: Linux.
