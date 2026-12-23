# svaba-jabba-pipeline

From a tumor BAM to a browsable genome graph: [svaba](https://github.com/walaj/svaba)
calls the junctions and counts the read depth in one pass, [JaBbA](https://github.com/walaj/JaBbA)
fits copy number to both, [gGnome](https://github.com/walaj/gGnome) calls complex events and
walks, and [pgv](https://github.com/walaj/pgv) shows the result in a browser.

```
BAM ──svaba run --jabba──> junctions (.sv.bnd.vcf) + coverage (.jabba.cov.txt.gz)
        │
        ├─ 02 filter junctions (size, coverage blacklist)
        ├─ 03 JaBbA                -> jabba.simple.gg.rds  (graph with integer copy number)
        ├─ 04 events, 05 walks     -> events.gg.rds, walks.rds
        └─ 06 export, 07 pgv       -> static site, local or in a bucket
```

No fragCounter run is needed: `svaba run --jabba` writes the coverage JaBbA reads.

## Source repositories

This repo holds only the glue. The tools come from these, which are the ones to build
from and to change:

| Tool | Repository | Branch | Tested commit | What the branch adds to upstream |
|---|---|---|---|---|
| svaba | [walaj/svaba](https://github.com/walaj/svaba) | `master` | `58850ec` | `--jabba`, `--jabba-map`, `jabba-cov` |
| JaBbA | [walaj/JaBbA](https://github.com/walaj/JaBbA) (fork of mskilab-org) | `svaba-jabba` | `9b8d94d` | purity/ploidy check that crashed on R >= 4.2 |
| gGnome | [walaj/gGnome](https://github.com/walaj/gGnome) (fork of mskilab-org) | `svaba-jabba` | `f65764b` | reads svaba breakpoint tables as junctions; Gurobi fallback when built without CPLEX (walks, maxflow); coverage export NA check |
| pgv | [walaj/pgv](https://github.com/walaj/pgv) (fork of mskilab-org) | `svaba-jabba` | `7c14926` | viewer state kept after `#` so it works from a storage bucket; hover crash guard |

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
- **Purity and ploidy.** Without a hets file (allele counts at germline SNPs, which this
  pipeline does not yet make) JaBbA estimates them from coverage alone, and that estimate
  has been wrong on every sample tried: HCC1954, and four patient tumors it called 100%
  pure with a flat genome. Set `PURITY` and `PLOIDY` from the coverage levels or another
  caller, and distrust a fit where almost no junctions are used.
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
- **Build.** Tested on hg19/b37 (HCC1954) and on hg38 (four tumors of one patient, from
  step 2 on). Steps 2 and 3 default to JaBbA's hg19 blacklist; see "hg38" above.

## Tested on

HCC1954 (CCLE whole genome, tumor only, hg19; `examples/hcc1954/make_bam.sh` rebuilds the
BAM from SRA run SRR8639161), macOS on Apple silicon, R 4.5.2, Gurobi 12.0.3, Node 16.20.2.
Steps 2 to 6 of these scripts were run end to end on that sample, and step 1 on a 15 Mb
region of it. Numbers are in [examples/hcc1954](examples/hcc1954). Not yet run: a real
multi-tumor sample, a tumor/normal pair, hg38, or Linux.
