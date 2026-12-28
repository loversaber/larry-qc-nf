<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo_dark.svg">
    <img src="docs/logo_light.svg" alt="larry-qc-nf" width="460">
  </picture>
</p>

A Nextflow pipeline for quality control of LARRY lentiviral barcodes in 10x single-cell RNA-seq data,
from FASTQ files to a clone for each cell.

![larry-qc-nf workflow](docs/workflow.svg)

The filters follow CBUtools and give the same result: on 22 real libraries, every barcode, UMI count and clone was
identical to the original analysis. In addition:

- the Hamming filter needs seconds and about 1 GB per library, not a full distance matrix;
- samples of one donor are called together, so a clone has the same ID at every time point;
- every cutoff is a parameter, and the report shows what each one removed.

## Install

Install [Nextflow](https://www.nextflow.io/docs/latest/install.html) (24.04 or later) and one of Docker, Singularity or
micromamba, then get the pipeline. Nextflow downloads the other tools in the first run.

```bash
git clone https://github.com/loversaber/larry-qc-nf.git
cd larry-qc-nf
```

## Software

`-profile` tells Nextflow where to get the tools. Nothing has to be downloaded by hand.

| Option | Use it when |
|---|---|
| `-profile docker` | you have Docker, e.g. on your own computer |
| `-profile singularity` | you are on a cluster, where Docker is often not allowed |
| `-profile mamba` | you have micromamba and no containers |

Docker and Singularity use the same ready-made image, `ghcr.io/loversaber/larry-qc-nf`. On a SLURM cluster, add
`slurm`, e.g. `-profile slurm,singularity`.

## Quick start

```bash
# test on simulated reads with known clones (needs Python with pandas and dnaio)
python tests/simulate_reads.py tests/data
nextflow run . -profile test,docker        # or test,singularity or test,mamba

# your data on a SLURM cluster
nextflow run . -profile slurm,singularity --input samplesheet.csv --outdir results \
    --cluster_account MY-ACCOUNT --cluster_queue MY-QUEUE
```

The samplesheet has one row per sequencing lane:

```
sample,group,timepoint,fastq_1,fastq_2,cells
d3,donor1,D3,d3_R1.fastq.gz,d3_R2.fastq.gz,d3_cells.txt
d10,donor1,D10,d10_R1.fastq.gz,d10_R2.fastq.gz,d10_cells.txt
```

`cells` (optional) lists the cells that passed expression QC. The main outputs are `report/larry_qc_report.html` and
`clones/clone_obs.tsv`, with the clone of each cell, ready to
[merge into `adata.obs`](docs/usage.md#merge-the-clones-into-adataobs). The columns `prefix` and `clone_prefix` set the names
of cells and clones. All columns, parameters and outputs are in
[docs/usage.md](docs/usage.md).

## Example

[example_hdbi58](example_hdbi58/) runs the pipeline on public cord blood data (GSE276896) and checks the result.

## Credits

- LARRY barcodes, and the idea of the read, Hamming and UMI filters: Weinreb et al., *Science* 2020
  ([code](https://github.com/AllonKleinLab/LARRY)).
- Extraction with cutadapt, the filters as implemented here and the 0.1 filter within each cell:
  [CBUtools](https://github.com/Iwo-K/cbutools) by Iwo Kucinski.
