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


def with_prefix(prefix, names):
    """<prefix>_<name>; a prefix that already ends with '_' does not get a second one."""
    return prefix + ("" if prefix.endswith("_") else "_") + names


def call_clones(cells_by_sample, prefixes=None, keep=None, timepoints=None):
    """One row per cell; cells with the same set of barcodes are one clone.

    cells_by_sample: sample -> table of filters.assign_barcodes.
    prefixes: sample -> prefix of the cell ID (default: the sample name).
    keep: sample -> set of cell barcodes to keep, or None to keep all cells.
    timepoints: sample -> time point (e.g. D3), added as a column.
    Clones are numbered Clone_1, Clone_2, ... in the sorted order of their barcode sets.
    """
    parts = []
    for sample, table in cells_by_sample.items():
        t = table.copy()
        allowed = (keep or {}).get(sample)
        if allowed is not None:
            t = t[t["cbc"].isin(allowed)]
        t.insert(0, "sample", sample)
        if timepoints:
            t.insert(1, "timepoint", timepoints.get(sample))
        t.insert(0, "cell_id", with_prefix((prefixes or {}).get(sample, sample), t["cbc"]))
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


def clone_obs(cells, clone_prefix, prefixes=None, keep=None):
    """One row per cell, to join to adata.obs; cells of the cell lists without a clone are included.

    Clones are named <clone_prefix>_Clone_1, ... so that names of different groups do not clash.
    """
    per_clone = cells.groupby("clone")
    obs = pd.DataFrame({
        "cell_id": cells["cell_id"],
        "larry_clone": with_prefix(clone_prefix, cells["clone"]),
        "larry_n_barcodes": cells["n_barcodes"],
        "larry_umis": cells["umis"],
        "larry_clone_size": per_clone["cell_id"].transform("size"),
    })
    timed = "timepoint" in cells and cells["timepoint"].notna().all()
    obs["larry_n_timepoints"] = per_clone["timepoint"].transform("nunique") if timed else pd.NA
    listed = [with_prefix((prefixes or {}).get(s, s), c) for s, k in (keep or {}).items() for c in sorted(k or ())]
    rest = pd.DataFrame({"cell_id": pd.Index(listed, dtype=object).difference(obs["cell_id"], sort=False)})
    for col in ["larry_n_barcodes", "larry_umis", "larry_clone_size", "larry_n_timepoints"]:
        rest[col] = pd.NA if col == "larry_n_timepoints" and not timed else 0
    obs = pd.concat([obs.astype(object), rest.astype(object)], ignore_index=True).sort_values("cell_id")
    if obs["cell_id"].duplicated().any():
        raise ValueError("Two samples give the same cell name: use a different prefix for each sample")
    return obs


def clone_umi_matrix(cells):
    """Cells x clones (Clone_1, Clone_2, ...) with the UMIs of each cell, as AnnData.

    This is the clone matrix of the original analysis; obs['Clone_X'] is the clone of each cell.
    adata.to_df() gives the same table as the notebook's clones_only_matrix.
    """
    import anndata as ad
    from scipy import sparse

    order = sorted(cells["clone"].unique(), key=lambda c: int(c.split("_")[1]))
    col = pd.Index(order).get_indexer(cells["clone"])
    x = sparse.csr_matrix((cells["umis"].to_numpy(dtype="float32"), (range(len(cells)), col)),
                          shape=(len(cells), len(order)))
    obs = cells.set_index("cell_id").drop(columns=["clone"]).assign(Clone_X=cells["clone"].to_numpy())
    var = (cells.drop_duplicates("clone").set_index("clone")[["barcodes", "n_barcodes"]].reindex(order))
    return ad.AnnData(x, obs=obs.astype({c: str for c in obs.columns if obs[c].dtype == object}), var=var)


def write_outputs(cells, group, outdir="."):
    from .plots import barcodes_per_cell_figure, clone_overlap_figure, save_pdf

    out = Path(outdir)
    cells.to_csv(out / f"{group}.cells.tsv", sep="\t", index=False)
    clone_matrix(cells).to_csv(out / f"{group}.clone_matrix.tsv", sep="\t")
    clone_sizes(cells).to_csv(out / f"{group}.clone_sizes.tsv", sep="\t", index=False)
    if cells.empty:
        return
    clone_umi_matrix(cells).write_h5ad(out / f"{group}.clone_umi_matrix.h5ad", compression="gzip")
    by = "timepoint" if "timepoint" in cells and cells["timepoint"].notna().any() else "sample"
    if by == "timepoint":
        from .plots import time_order
        table = pd.crosstab(cells["clone"], cells["timepoint"])
        table = table.reindex(columns=time_order(table.columns))
        table.loc[sorted(table.index, key=lambda c: int(c.split("_")[1]))].to_csv(
            out / f"{group}.clone_matrix_by_timepoint.tsv", sep="\t")
    save_pdf(barcodes_per_cell_figure(cells, group), out / f"{group}.barcodes_per_cell.pdf")
    save_pdf(clone_overlap_figure(cells, group, by=by), out / f"{group}.clone_overlap_upset.pdf")
