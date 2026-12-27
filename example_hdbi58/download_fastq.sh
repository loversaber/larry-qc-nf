#!/usr/bin/env bash
# LARRY libraries of HDBI58 from SRA (GEO series GSE276896), about 5 GB.
# Needs curl and fasterq-dump (sra-tools). Usage: bash download_fastq.sh [folder]
set -euo pipefail
out=${1:-fastq}
mkdir -p "$out"
cd "$out"
ena=https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR306
for run in 093/SRR30623193 092/SRR30623192 091/SRR30623191; do
    for read in 1 2; do
        file=${run#*/}_$read.fastq.gz
        [ -s "$file" ] || { curl -sSf --retry 5 -o "$file.part" "$ena/$run/$file" && mv "$file.part" "$file"; }
    done
done
# ENA has no read 1 for the day 3 library, so it comes from the SRA file:
# _1 and _2 are the index reads, _3 is read 1 and _4 is read 2
d3=SRR30623194
if [ ! -s ${d3}_4.fastq.gz ]; then
    fasterq-dump --split-files --include-technical --temp . "$d3"
    gzip -f ${d3}_*.fastq
fi
