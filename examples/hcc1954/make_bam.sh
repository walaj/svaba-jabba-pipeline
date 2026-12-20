#!/bin/bash
# Rebuild a coordinate-sorted hg19/b37 BAM for HCC1954 (CCLE WGS, SRR8639161) from the SRA-lite file.
# Aligned reads on 1-22,X,Y only; base qualities are the SRA-lite constant values.
set -euo pipefail
W=${1:?usage: make_bam.sh <workdir>}   # expects <workdir>/sra/SRR8639161.sralite; needs sra-tools, samtools
mkdir -p $W/logs
SRA=$W/sra/SRR8639161.sralite
mkdir -p $W/bam/parts
cd $W/sra
one() {
  c=$1
  sam-dump --header --aligned-region $c ./SRR8639161.sralite 2> $W/logs/samdump.$c.err \
    | samtools view -@2 -b -o $W/bam/parts/$c.bam - && touch $W/bam/parts/$c.done
}
export -f one; export W
printf "%s\n" {1..22} X Y | xargs -P 24 -I{} bash -c 'one {}'
cd $W/bam
for c in {1..22} X Y; do [ -f parts/$c.done ] || { echo "missing $c"; exit 1; }; done
samtools cat -o HCC1954.bam $(for c in {1..22} X Y; do echo parts/$c.bam; done)
samtools index -@16 HCC1954.bam
samtools quickcheck HCC1954.bam && rm -rf parts && echo BAM_DONE
