#!/usr/bin/env bash
# HDBI58 example from the public reads to the clones, then a check against expected/.
# Usage: bash run_hdbi58.sh [nextflow options], for example
#   bash run_hdbi58.sh -profile slurm --cluster_account MY-ACCOUNT --cluster_queue icelake
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

# 1. download the LARRY reads (files already in fastq/ are kept)
bash download_fastq.sh fastq

# 2. run the pipeline
nextflow run .. --input samplesheet.csv --outdir results --title "LARRY QC: HDBI58 cord blood" "$@"

# 3. compare the clone of every cell with the expected result
if zcat expected/HDBI58_CB.cells.tsv.gz | cmp - results/clones/HDBI58_CB.cells.tsv; then
    echo "HDBI58: clones identical to expected/"
else
    echo "HDBI58: clones differ from expected/" >&2
    exit 1
fi
