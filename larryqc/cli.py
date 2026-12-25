"""Command line of larryqc: one subcommand for each step of the pipeline."""
import argparse
import json
from pathlib import Path

import pandas as pd

from . import __version__
from .clones import call_clones, read_cell_list, write_outputs
from .extract import LEFT_FLANK, PATTERN, RIGHT_FLANK, extract_sample
from .filters import run_filters


def value_counts(series, cap=1000):
    """Histogram as [[value, number], ...]; values above cap are added to cap."""
    v = series.clip(upper=cap).value_counts().sort_index()
    return [[int(a), int(b)] for a, b in v.items()]


def cmd_extract(a):
    counts, stats = extract_sample(sorted(a.r1), sorted(a.r2), Path("tmp_cutadapt"), cores=a.cores,
                                   strict_r1=not a.trim_r1, left=a.left_flank, right=a.right_flank,
                                   pattern=a.pattern, min_overlap=a.min_overlap)
    counts.to_parquet(f"{a.sample}.counts.parquet", index=False)
    Path(f"{a.sample}.extract.json").write_text(json.dumps({"sample": a.sample, **stats}, indent=1))


def cmd_filter(a):
    counts = pd.read_parquet(a.counts)
    pair_reads = counts.groupby(["cbc", "barcode"])["reads"].sum()
    umis, cells, steps = run_filters(counts, a.min_reads, a.min_distance, a.min_umis, a.min_fraction)
    umis.to_csv(f"{a.sample}.umis.tsv.gz", sep="\t", index=False)
    cells.to_csv(f"{a.sample}.barcodes_per_cell.tsv", sep="\t", index=False)
    hist = {"reads_per_cell_barcode": value_counts(pair_reads),
            "umis_per_cell_barcode": value_counts(umis["umis"]) if len(umis) else [],
            "barcodes_per_cell": value_counts(cells["n_barcodes"]) if len(cells) else []}
    params = {"min_reads": a.min_reads, "min_distance": a.min_distance, "min_umis": a.min_umis,
              "min_fraction": a.min_fraction}
    Path(f"{a.sample}.filter.json").write_text(json.dumps(
        {"sample": a.sample, "params": params, "steps": steps, "hist": hist}, indent=1))


def cmd_clones(a):
    if not (len(a.samples) == len(a.tables) == len(a.prefixes)):
        raise SystemExit("--samples, --tables and --prefixes need the same number of values")
    cells_files = a.cells or []
    keep = {}
    for sample, path in zip(a.samples, cells_files):
        keep[sample] = None if path in ("", "NA", "none") else read_cell_list(path)
    tables = {s: pd.read_csv(t, sep="\t") for s, t in zip(a.samples, a.tables)}
    cells = call_clones(tables, prefixes=dict(zip(a.samples, a.prefixes)), keep=keep)
    cells.insert(1, "group", a.group)
    write_outputs(cells, a.group)
    summary = {"group": a.group, "cells": int(len(cells)), "clones": int(cells["clone"].nunique()),
               "cells_in_gex_list": {s: (len(k) if k is not None else None) for s, k in keep.items()}}
    Path(f"{a.group}.clones.json").write_text(json.dumps(summary, indent=1))


def cmd_annotate(a):
    from .annotate import annotate_group
    annotate_group(a.group, a.samples, a.prefixes, a.gex, a.cells_table).write_h5ad(
        f"{a.group}.h5ad", compression="gzip")


def cmd_report(a):
    from .report import write_report
    write_report(a.extract, a.filter, a.clones, a.versions, a.title)


def main(argv=None):
    p = argparse.ArgumentParser(prog="larryqc", description=__doc__)
    p.add_argument("--version", action="version", version=f"larryqc {__version__}")
    sub = p.add_subparsers(dest="command", required=True)

    e = sub.add_parser("extract", help="FASTQ -> reads per (cell, barcode, UMI)")
    e.add_argument("--sample", required=True)
    e.add_argument("--r1", nargs="+", required=True)
    e.add_argument("--r2", nargs="+", required=True)
    e.add_argument("--cores", type=int, default=1)
    e.add_argument("--left-flank", default=LEFT_FLANK)
    e.add_argument("--right-flank", default=RIGHT_FLANK)
    e.add_argument("--pattern", default=PATTERN)
    e.add_argument("--min-overlap", type=int, default=36)
    e.add_argument("--trim-r1", action="store_true", help="accept read 1 longer than 28 nt")
    e.set_defaults(func=cmd_extract)

    f = sub.add_parser("filter", help="read, Hamming, UMI and dominance filters of one sample")
    f.add_argument("--sample", required=True)
    f.add_argument("--counts", required=True)
    f.add_argument("--min-reads", type=int, default=8)
    f.add_argument("--min-distance", type=int, default=3)
    f.add_argument("--min-umis", type=int, default=3)
    f.add_argument("--min-fraction", type=float, default=0.1)
    f.set_defaults(func=cmd_filter)

    c = sub.add_parser("clones", help="clone calling across the samples of one group")
    c.add_argument("--group", required=True)
    c.add_argument("--samples", nargs="+", required=True)
    c.add_argument("--tables", nargs="+", required=True)
    c.add_argument("--prefixes", nargs="+", required=True)
    c.add_argument("--cells", nargs="+", help="cell lists in the order of --samples; NA for none")
    c.set_defaults(func=cmd_clones)

    n = sub.add_parser("annotate", help="add the clones of one group to its expression matrices")
    n.add_argument("--group", required=True)
    n.add_argument("--samples", nargs="+", required=True)
    n.add_argument("--prefixes", nargs="+", required=True)
    n.add_argument("--gex", nargs="+", required=True)
    n.add_argument("--cells-table", required=True)
    n.set_defaults(func=cmd_annotate)

    r = sub.add_parser("report", help="HTML report of all samples and groups")
    r.add_argument("--extract", nargs="*", default=[])
    r.add_argument("--filter", nargs="+", required=True)
    r.add_argument("--clones", nargs="+", required=True)
    r.add_argument("--versions", nargs="*", default=[])
    r.add_argument("--title", default="LARRY barcode QC")
    r.set_defaults(func=cmd_report)

    a = p.parse_args(argv)
    a.func(a)


if __name__ == "__main__":
    main()
