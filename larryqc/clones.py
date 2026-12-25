"""Call clones across the samples of one group (for example a donor and tissue)."""
import gzip
from pathlib import Path

import pandas as pd


def read_cell_list(path):
    """Cell barcodes that passed expression QC: one per line, e.g. barcodes.tsv(.gz).

    A suffix such as '-1' is removed, and only the first column is used.
    """
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        return {line.split("\t")[0].split(",")[0].strip().split("-")[0] for line in handle if line.strip()}


def call_clones(cells_by_sample, prefixes=None, keep=None):
    """One row per cell; cells with the same set of barcodes are one clone.

    cells_by_sample: sample -> table of filters.assign_barcodes.
    prefixes: sample -> prefix of the cell ID (default: the sample name).
    keep: sample -> set of cell barcodes to keep, or None to keep all cells.
    Clones are numbered Clone_1, Clone_2, ... in the sorted order of their barcode sets.
    """
    parts = []
    for sample, table in cells_by_sample.items():
        t = table.copy()
        allowed = (keep or {}).get(sample)
        if allowed is not None:
            t = t[t["cbc"].isin(allowed)]
        t.insert(0, "sample", sample)
        t.insert(0, "cell_id", (prefixes or {}).get(sample, sample) + "_" + t["cbc"])
        parts.append(t)
    cells = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame(
        columns=["cell_id", "sample", "cbc", "barcodes", "n_barcodes", "umis"])
    ids = {b: f"Clone_{i}" for i, b in enumerate(sorted(cells["barcodes"].unique()), 1)}
    cells["clone"] = cells["barcodes"].map(ids)
    return cells


def clone_matrix(cells):
    """Numbers of cells: rows are clones in numerical order, columns are samples."""
    table = pd.crosstab(cells["clone"], cells["sample"])
    order = sorted(table.index, key=lambda c: int(c.split("_")[1]))
    return table.loc[order]


def clone_sizes(cells):
    """Number of clones of each size (cells per clone)."""
    sizes = cells.groupby("clone").size().value_counts().sort_index()
    return sizes.rename_axis("cells_per_clone").reset_index(name="clones")


def write_outputs(cells, group, outdir="."):
    out = Path(outdir)
    cells.to_csv(out / f"{group}.cells.tsv", sep="\t", index=False)
    clone_matrix(cells).to_csv(out / f"{group}.clone_matrix.tsv", sep="\t")
    clone_sizes(cells).to_csv(out / f"{group}.clone_sizes.tsv", sep="\t", index=False)
