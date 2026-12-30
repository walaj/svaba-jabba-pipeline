# HCC1954

CCLE whole-genome BAM of the HCC1954 breast cancer cell line (SRA run SRR8639161, hg19/b37,
tumor only). `make_bam.sh <workdir>` rebuilds the BAM from the SRA-lite file.

Settings: `PURITY=1 PLOIDY=4.5`, `EPGAP=0.01`, 1 kb bins, mappability track from
`map1000.rds`, junctions >= 10 kb or interchromosomal with neither end in the blacklist.

Result of steps 2 to 6 of this repo's scripts on svaba coverage, next to the earlier run
that used fragCounter coverage (made with `run_fragcounter.R` here) (same junctions and settings):

| | svaba `--jabba` coverage | fragCounter coverage |
|---|---|---|
| Junctions given to JaBbA | 1,036 | 1,036 |
| Junctions used | 577 | 555 |
| Graph nodes | 1,371 | 1,323 |
| Peak copy number (ERBB2) | 314 | 315 |
| Mean copy number | 4.52 | 4.51 |
| Walks | 342 (307 shown in pgv) | 337 |
| Events | 3 chromoplexy, 6 tic, 1 dm, 1 tyfonas, 1 inv, 1 invdup | the same |

Known problems on this sample:

- gGnome's `del` and `dup` event callers fail with "NA in coercion to boolean"; `04_events.R`
  reports it and carries on with the other callers.
- These runs used a junction VCF with 3,607 junctions before filtering. The current
  `svaba tovcf` drops low-confidence SVs by default and gives 3,408 from the same svaba
  output, so a fresh run of step 1 will start from a slightly smaller set.
