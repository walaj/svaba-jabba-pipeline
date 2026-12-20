# Install

What was done on the test machine (macOS, Apple silicon). Nothing here needs `sudo`.

## svaba

```bash
git clone --recursive https://github.com/walaj/svaba && cd svaba
cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo && cmake --build build -j 8
```

Needs htslib, plus `samtools` on the PATH for `svaba postprocess`.

## Gurobi

JaBbA needs a MIP solver: CPLEX or Gurobi. This pipeline uses Gurobi, which has a free
academic license.

1. Download Gurobi 12.0.3 from gurobi.com. On macOS the `.pkg` can be unpacked without
   installing it system-wide:
   ```bash
   pkgutil --expand-full gurobi12.0.3_macos_universal2.pkg expanded
   mkdir -p ~/opt && cp -R expanded/gurobi12.0.3_macos_universal2.component.pkg/Payload/Library/gurobi1203 ~/opt/
   export GUROBI_HOME=$HOME/opt/gurobi1203/macos_universal2
   ```
2. Install its R package: `R CMD INSTALL $GUROBI_HOME/R/gurobi_12.0-3_R_4.5.0.tgz`
3. That package looks for the library under `/Library/gurobi1203`. When Gurobi lives
   somewhere else, re-point it:
   ```bash
   SO=$(Rscript -e 'cat(system.file("libs/gurobi.so", package = "gurobi"))')
   install_name_tool -change /Library/gurobi1203/macos_universal2/lib/libgurobi120.dylib \
       $GUROBI_HOME/lib/libgurobi120.dylib $SO && codesign -f -s - $SO
   ```
4. Put the license at `~/gurobi.lic`, or set `GRB_LICENSE_FILE`. Keep it out of any repo.

Check: `Rscript -e 'library(gurobi); gurobi(list(A=matrix(c(1,1),1),obj=c(1,2),modelsense="max",rhs=4,sense="<"))$objval'`

## R packages

With `GUROBI_HOME` set and `CPLEX_DIR` unset:

```bash
Rscript install/install_deps.R
```

It installs the CRAN and Bioconductor dependencies, the mskilab helper packages, and gGnome
and JaBbA from the walaj forks (branch `svaba-jabba`). It can be rerun; the last line it
prints is the list of packages still missing, which should be empty.

To work on a fork, clone it and install from the clone:

```bash
git clone -b svaba-jabba https://github.com/walaj/JaBbA && R CMD INSTALL JaBbA
git clone -b svaba-jabba https://github.com/walaj/gGnome && R CMD INSTALL gGnome
```

## pgv

pgv's build tooling (react-scripts 4) does not run on current Node, so use Node 16 next to
whatever Node is installed:

```bash
mkdir -p ~/opt && cd ~/opt
curl -O https://nodejs.org/dist/v16.20.2/node-v16.20.2-darwin-arm64.tar.gz && tar xzf node-v16.20.2-darwin-arm64.tar.gz
export PATH=~/opt/node-v16.20.2-darwin-arm64/bin:$PATH

git clone -b svaba-jabba https://github.com/walaj/pgv ~/git/pgv && cd ~/git/pgv
yarn install
curl -o public/genes/hg19.arrow https://mskilab.s3.amazonaws.com/pgv/hg19.arrow   # gene track
```

`yarn` itself can come from any Node (`npm install -g yarn`). On macOS, avoid installing
Node through Homebrew just for this: on the test machine it upgraded shared libraries that
other tools depended on.

Publishing (`scripts/07_pgv.sh publish`) needs the `gcloud` CLI, logged in, and a bucket
path that is publicly readable.

## Reference and mappability track

- hg19/b37 reference (`Homo_sapiens_assembly19.fasta`) with `bwa index` and `samtools faidx`.
- Optional, recommended: a 1 kb mappability track for `svaba run --jabba-map`.
  ```bash
  curl -O https://mskilab.s3.amazonaws.com/hg19/GCMAP/gcmap.19/map1000.rds
  Rscript scripts/make_map_bedgraph.R map1000.rds map1000.hg19.bedgraph.gz
  ```
  Then set `MAP` in `config.sh`.
