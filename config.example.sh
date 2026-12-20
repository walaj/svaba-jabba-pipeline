# Copy to config.sh and edit. Every script sources config.sh from the repo root.
SVABA=$HOME/git/svaba/build/svaba                 # built from walaj/svaba (needs --jabba)
REF=/path/to/Homo_sapiens_assembly19.fasta        # indexed with bwa and samtools faidx
THREADS=16

# Optional mappability track for svaba --jabba-map (see scripts/make_map_bedgraph.R).
# Leave empty to let svaba estimate mappability from the BAM.
MAP=

# Gurobi (JaBbA's solver, also used for walks). License at ~/gurobi.lic or GRB_LICENSE_FILE.
export GUROBI_HOME=$HOME/opt/gurobi1203/macos_universal2

# Viewer: checkout of walaj/pgv (branch svaba-jabba) and a Node 16 bin directory.
PGV_DIR=$HOME/git/pgv
NODE16_BIN=$HOME/opt/node-v16.20.2-darwin-arm64/bin
