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
| svaba | [walaj/svaba](https://github.com/walaj/svaba) | `master` | `e0bb30b` | `--jabba`, `--jabba-map` |
| JaBbA | [walaj/JaBbA](https://github.com/walaj/JaBbA) (fork of mskilab-org) | `svaba-jabba` | `9b8d94d` | purity/ploidy check that crashed on R >= 4.2 |
| gGnome | [walaj/gGnome](https://github.com/walaj/gGnome) (fork of mskilab-org) | `svaba-jabba` | `128e8f7` | Gurobi fallback when built without CPLEX (walks, maxflow); coverage export NA check |
| pgv | [walaj/pgv](https://github.com/walaj/pgv) (fork of mskilab-org) | `svaba-jabba` | `7c14926` | viewer state kept after `#` so it works from a storage bucket; hover crash guard |

The gGnome branch starts from upstream commit `844c35a`, not upstream's tip: that is the
version this pipeline was tested with.

Setup is in [INSTALL.md](INSTALL.md). Then `cp config.example.sh config.sh` and edit the paths.

## Run it

`W` is a work directory, `S` a sample name.

```bash
# 1. junctions + coverage (HCC1954, 20 threads: about 14 min)
scripts/01_svaba.sh $S $W/svaba -t tumor.bam [-n normal.bam]

# 2. junctions for JaBbA: >= 10 kb or interchromosomal, neither end in the coverage blacklist
Rscript scripts/02_filter_junctions.R $W/svaba/$S.sv.bnd.vcf

# 3. JaBbA (about 12 min; most of it is segmentation)
PURITY=1 PLOIDY=4.5 scripts/03_jabba.sh $S $W/svaba/$S.sv.bnd.min10kb.nobl.vcf \
    $W/svaba/$S.jabba.cov.txt.gz $W/jabba

# 4-5. complex events, then walks
source config.sh
Rscript scripts/04_events.R $W/jabba
Rscript scripts/05_walks.R  $W/jabba

# 6. write the sample into the pgv checkout
Rscript scripts/06_export_pgv.R $S $W/jabba $W/svaba/$S.jabba.cov.txt.gz \
    $W/svaba/$S.sv.bnd.min10kb.vcf $W/svaba/$S.sv.bnd.min10kb.nobl.vcf $PGV_DIR "free-text description"

# 7. look at it
scripts/07_pgv.sh serve                       # http://localhost:3010/?file=$S
scripts/07_pgv.sh publish gs://my-bucket/pgv  # https://storage.googleapis.com/my-bucket/pgv/index.html#file=$S
```

pgv is a static site with no server side, so the published copy works from any machine.
The bucket path must be publicly readable.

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
- **Purity and ploidy.** JaBbA's own estimate was wrong on HCC1954; `PURITY=1 PLOIDY=4.5`
  came from reading the coverage ladder. Check `karyograph.rds.ppfit.png` in the JaBbA
  output before trusting an automatic estimate.
- **`EPGAP=0.01`** (the default in `03_jabba.sh`). At JaBbA's default of 1e-5 the Gurobi
  search grew until the machine killed it after about 70 minutes; at 1% the solve takes
  about 90 seconds.
- **Blacklist filtering in step 2 is not optional.** Without it, segments in blacklisted
  regions ran to copy number 1000.
- **Breakend VCF.** JaBbA cannot read svaba's default symbolic alleles; step 1 converts
  with `svaba tovcf --always-bnd`.
- **Build.** Everything here was run on hg19/b37 (contigs `1`..`22`, `X`, `Y`). Steps 2
  and 3 default to JaBbA's hg19 blacklist, and step 6 assumes pgv's hg19 layout.

## Tested on

HCC1954 (CCLE whole genome, tumor only, hg19; `examples/hcc1954/make_bam.sh` rebuilds the
BAM from SRA run SRR8639161), macOS on Apple silicon, R 4.5.2, Gurobi 12.0.3, Node 16.20.2.
Steps 2 to 6 of these scripts were run end to end on that sample, and step 1 on a 15 Mb
region of it. Numbers are in [examples/hcc1954](examples/hcc1954). Not yet run: a real
multi-tumor sample, a tumor/normal pair, hg38, or Linux.
