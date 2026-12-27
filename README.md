<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/logo_dark.svg">
    <img src="docs/logo_light.svg" alt="larry-qc-nf" width="460">
  </picture>
</p>

A Nextflow pipeline for quality control of LARRY lentiviral barcodes in 10x single-cell RNA-seq data,
from FASTQ files to a clone for each cell.

![larry-qc-nf workflow](docs/workflow.svg)

It applies the method of CBUtools (Iwo Kucinski) as used in the HDBI LARRY study, and gives the same result:
on 22 real samples, every filtered (cell, barcode) UMI count, every per-cell barcode set and every clone
number is identical to the original analysis ([VALIDATION.md](VALIDATION.md)). What is new:

- **Memory and speed.** The Hamming filter finds close barcodes with an exact segment index instead of a full
  matrix of all pairwise distances, so a sample needs about 1 GB and seconds instead of a matrix that grows
  with the square of the number of barcodes.
- **Every cutoff is a parameter**, and the report shows what each one removed.
- **Clones across samples.** All samples of a group (for example a donor and tissue at several time points)
  are called together, so a clone has one ID at every time point; cells can be limited to those that passed
  expression QC.
- **No copies of the FASTQ files.** Lanes are read in place, not concatenated first.
- **Portable.** Plain tables (Parquet, TSV) instead of pickles; conda, Docker and Singularity; SLURM and LSF
  profiles; resource retries; tests and CI on simulated reads with known clones.

## Quick start

```bash
# simulated reads with known clones (2 donors, 3 samples, 2 lanes each)
python tests/simulate_reads.py tests/data
nextflow run . -profile test,mamba
python tests/check_test_run.py results_test tests/data/truth.tsv

# your data, on a SLURM cluster
nextflow run . -profile slurm,mamba --input samplesheet.csv --outdir results \
    --cluster_account MY-ACCOUNT --cluster_queue icelake -resume
```

Nextflow 24.04 or later is needed. With `-profile docker` or `singularity`, the container
`ghcr.io/loversaber/larry-qc-nf:<version>` is used; CI builds it and publishes it for each release tag.

A real example with public data and its results is in [example_hdbi58](example_hdbi58/).

## Samplesheet

One row per lane; rows with the same `sample` are combined.

| Column | Required | Meaning |
|---|---|---|
| `sample` | yes | Name of the LARRY library |
| `group` | yes | Samples of one group are called together (e.g. a donor and tissue); clone IDs are per group |
| `fastq_1`, `fastq_2` | yes, or `counts` | Read 1 (cell barcode + UMI) and read 2 (LARRY barcode) |
| `counts` | no | `*.counts.parquet` of an earlier run; extraction is skipped (to try other cutoffs) |
| `cells` | no | Cells that passed expression QC, one barcode per line (e.g. `barcodes.tsv.gz`); others are dropped |
| `timepoint` | no | Time point of the sample (e.g. `D3`, `D10`, `D17`); clone tables and the overlap plot are then by time point |
| `prefix` | no | Prefix of the cell IDs, `<prefix>_<cell barcode>` (default: `sample`) |

## Steps and parameters

| Step | What it does | Parameters (default) |
|---|---|---|
| `EXTRACT` | cutadapt keeps reads with the barcode between both flanks, then reads whose barcode fits the pattern of fixed bases; reads are counted per (cell, barcode, UMI) | `--left_flank TTGCTAGGAGAGACCATATG`, `--right_flank ATGTCTGGATCCGATATCGC`, `--pattern NNNNTG…AGNNNN`, `--min_overlap 36`, `--trim_r1 false` |
| `FILTER` | keep (cell, barcode) pairs with enough reads; remove a barcode if a barcode with more reads in the sample is closer than `min_distance` (ties keep both); count UMIs and keep pairs with enough; in each cell, drop barcodes with fewer than `min_fraction` of the UMIs of its main barcode | `--min_reads 8`, `--min_distance 3`, `--min_umis 3`, `--min_fraction 0.1` |
| `CLONES` | cells with the same set of barcodes are one clone; clones are numbered in the sorted order of their barcode sets | |
| `REPORT` | HTML report and a summary table | `--title` |

Each `FILTER` and `CLONES` task also writes PDF figures (skip them with `--skip_plots`).

Read 1 must be exactly 28 nt (16 nt cell barcode + 12 nt UMI), as in CBUtools; with `--trim_r1`, longer
reads are cut to 28 nt.

## Outputs

```
results/
  extract/    <sample>.counts.parquet     reads per (cell, barcode, UMI)
              <sample>.extract.json       reads with flanks, with pattern, of wrong length, valid
  filter/     <sample>.umis.tsv.gz        UMIs per (cell, barcode) after all filters but dominance
              <sample>.barcodes_per_cell.tsv
              <sample>.filter.json        numbers after each filter, histograms
              <sample>.filter_qc.pdf      what each filter keeps and removes
  clones/     <group>.cells.tsv           cell_id, group, sample, (timepoint,) cbc, barcodes, n_barcodes, umis, clone
              <group>.clone_umi_matrix.h5ad   cells x Clone_1..n, values = UMIs; obs Clone_X = clone of the cell
              <group>.clone_matrix.tsv    cells per clone and sample
              <group>.clone_matrix_by_timepoint.tsv   cells per clone and time point
              <group>.clone_sizes.tsv
              <group>.barcodes_per_cell.pdf   share of cells with 1, 2, 3, ... barcodes
              <group>.clone_overlap_upset.pdf clones shared between time points (or samples)
  report/     larry_qc_report.html, larry_qc_summary.tsv
  pipeline_info/  Nextflow timeline, report and trace
```

## Development

```bash
micromamba create -f environment.yml && micromamba activate larryqc
pytest            # unit tests, including tests against the reference CBUtools functions
```

`larryqc/` is a Python package with one module per step (`extract`, `filters`, `clones`,
`report`) and a command line (`larryqc <step> --help`) that the Nextflow processes call.
`tests/reference_cbutools.py` holds copies of the CBUtools functions (MIT licence) for the tests.

## Credits

- LARRY: Weinreb et al., *Science* 2020 (github.com/AllonKleinLab/LARRY).
- Barcode extraction and filters follow CBUtools by Iwo Kucinski.
