# Example: HDBI58 cord blood

Cord blood CD34+ cells barcoded with LARRY and collected 3, 10 and 17 days after transduction. The reads are public, in GEO series
[GSE276896](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE276896) (Nature Communications 2025,
[doi:10.1038/s41467-025-63150-6](https://doi.org/10.1038/s41467-025-63150-6)), so they are not in this repository.

| Sample | Library in GEO | LARRY reads |
|---|---|---|
| `d3` | Day 3 GFP+ LARRY, GSM8508535 | SRR30623194 |
| `d10` | Day 10 GFP+ LARRY, GSM8508536 | SRR30623193 |
| `d17_gfp_high` | Day 17 GFP high LARRY, GSM8508537 | SRR30623192 |
| `d17_gfp_mid` | Day 17 GFP mid LARRY, GSM8508538 | SRR30623191 |

`cells/` has the cell barcodes that passed expression QC (20,866 cells).

## Run

Needs Nextflow, curl, `fasterq-dump` (sra-tools) and the tools in `../environment.yml` (or a container profile).

```bash
bash run_hdbi58.sh -profile slurm --cluster_account MY-ACCOUNT --cluster_queue icelake
```

[run_hdbi58.sh](run_hdbi58.sh) has three steps:

1. `download_fastq.sh` downloads the reads into `fastq/` (about 5 GB; files already there are kept).
2. `nextflow run ..` runs the pipeline on `samplesheet.csv`. All options are passed on to Nextflow, for example `-resume`.
3. The clone of every cell is compared with `expected/`, which has the main results.

The run creates the folder `results/`, which is not in the repository. Its main outputs are
`results/report/larry_qc_report.html` and `results/clones/clone_obs.tsv` (the clone of each cell, to merge into
`adata.obs`). `expected/` has copies of both.
