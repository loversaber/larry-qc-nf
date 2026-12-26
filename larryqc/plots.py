"""Figures of one sample (QC after each filter) and of one group (barcodes per cell, clone overlap)."""
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import LogLocator  # noqa: E402

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, REMOVED = "#257de0", "#c2c2c2"
RAMP = ["#9dc8f7", "#519ced", "#2370cd", "#0e3d7e"]
PDF_META = {"CreationDate": None}

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "axes.titlesize": 10, "axes.titlecolor": INK, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "legend.frameon": False, "figure.facecolor": "white", "pdf.fonttype": 42,
})


def _plain_log(ax, axes="xy"):
    for name in axes:
        axis = ax.xaxis if name == "x" else ax.yaxis
        lo, hi = ax.get_xlim() if name == "x" else ax.get_ylim()
        decades = np.log10(max(hi, 1)) - np.log10(max(lo, 1e-9))
        axis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0) if decades <= 3 else (1.0,)))
        axis.set_major_formatter("{x:,.0f}")
        axis.set_minor_formatter("")


def _log_hist(ax, values, color, label=None, fill=True):
    values = np.asarray(values)
    if len(values) == 0:
        return
    edges = np.unique(np.round(np.geomspace(1, max(values.max(), 2) + 1, 40)))
    counts, _ = np.histogram(values, bins=edges)
    if fill:
        ax.stairs(counts, edges, fill=True, color=color, linewidth=0, label=label)
    else:
        ax.stairs(counts, edges, color=color, linewidth=1.5, label=label)


def time_order(labels):
    """D3 < D10 < D17: sort by the first number in the label, then by the label."""
    def key(x):
        m = re.search(r"\d+", str(x))
        return (int(m.group()) if m else float("inf"), str(x))
    return sorted(labels, key=key)


def sample_qc_figure(stages, params, sample):
    """Six panels: what each filter of one sample keeps and removes (as qc_LARRY_69 in the notebook)."""
    fig, axes = plt.subplots(2, 3, figsize=(13, 7.5), layout="constrained")
    fig.suptitle(f"{sample}: LARRY barcode filters", color=INK, fontsize=12, x=0.01, ha="left")
    raw, after_reads, after_hamming = stages["raw"], stages["reads"], stages["hamming"]

    ax = axes[0, 0]
    pair_raw = raw.groupby(["cbc", "barcode"])["reads"].sum()
    _log_hist(ax, pair_raw[pair_raw < params["min_reads"]], REMOVED, "removed")
    _log_hist(ax, pair_raw[pair_raw >= params["min_reads"]], BLUE, "kept")
    ax.axvline(params["min_reads"], color=INK, linestyle="--", linewidth=1)
    ax.set(xscale="log", yscale="log", xlabel="Reads per (cell, barcode)", ylabel="(cell, barcode) pairs",
           title=f"1 · Read filter (≥ {params['min_reads']})")
    _plain_log(ax)
    ax.legend(fontsize=8)

    ax = axes[0, 1]
    barcodes = after_reads["barcode"].unique()
    rng = np.random.default_rng(0)
    if len(barcodes) > 1500:
        barcodes = rng.choice(barcodes, 1500, replace=False)
    if len(barcodes) > 1:
        arr = np.frombuffer("".join(barcodes).encode(), dtype=np.uint8).reshape(len(barcodes), -1)
        dist = np.concatenate([(arr[i + 1:] != arr[i]).sum(axis=1) for i in range(len(arr) - 1)])
        bins = np.arange(-0.5, arr.shape[1] + 1.5)
        counts, _ = np.histogram(dist, bins=bins)
        colours = [REMOVED if d < params["min_distance"] else BLUE for d in range(len(counts))]
        ax.bar(np.arange(len(counts)), counts, color=colours, width=0.9)
        ax.set_yscale("log")
        ax.set_ylim(top=counts.max() * 20)
    ax.axvline(params["min_distance"] - 0.5, color=INK, linestyle="--", linewidth=1)
    ax.set(xlabel="Hamming distance between barcodes", ylabel="Pairs of barcodes",
           title=f"2 · Hamming filter (< {params['min_distance']} removed)")
    note = f"{after_reads['barcode'].nunique() - after_hamming['barcode'].nunique():,} barcodes removed"
    if after_reads["barcode"].nunique() > 1500:
        note += "\npairs among 1,500 random barcodes"
    ax.text(0.03, 0.97, note, transform=ax.transAxes, va="top", ha="left", fontsize=8, color=INK2,
            bbox=dict(facecolor="white", edgecolor="none", pad=1))

    ax = axes[0, 2]
    before = stages["umis_before"]["umis"]
    _log_hist(ax, before[before < params["min_umis"]], REMOVED, "removed")
    _log_hist(ax, before[before >= params["min_umis"]], BLUE, "kept")
    ax.axvline(params["min_umis"], color=INK, linestyle="--", linewidth=1)
    ax.set(xscale="log", yscale="log", xlabel="UMIs per (cell, barcode)", ylabel="(cell, barcode) pairs",
           title=f"3 · UMI filter (≥ {params['min_umis']})")
    _plain_log(ax)
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    steps = [("raw", raw["barcode"].nunique()), ("reads", after_reads["barcode"].nunique()),
             ("Hamming", after_hamming["barcode"].nunique()), ("UMIs", stages["umis"]["barcode"].nunique())]
    ax.bar([s for s, _ in steps], [n for _, n in steps], color=BLUE, width=0.6)
    for i, (_, n) in enumerate(steps):
        ax.text(i, n, f"{n:,}", ha="center", va="bottom", fontsize=8, color=INK)
    ax.set(yscale="log", ylabel="Unique barcodes", title="Barcodes after each filter",
           ylim=(1, max(n for _, n in steps) * 3))
    ax.grid(axis="x", visible=False)

    ax = axes[1, 1]
    per_step = {
        "reads": after_reads.groupby("cbc")["barcode"].nunique(),
        "Hamming": after_hamming.groupby("cbc")["barcode"].nunique(),
        "UMIs": stages["umis"].groupby("cbc").size(),
        f"dominance {params['min_fraction']}": stages["cells"].set_index("cbc")["n_barcodes"],
    }
    cats = ["1", "2", "3", "4", "5+"]
    width = 0.2
    for k, ((name, s), colour) in enumerate(zip(per_step.items(), RAMP)):
        frac = [((s.clip(upper=5) == i).mean() if len(s) else 0) for i in range(1, 6)]
        ax.bar(np.arange(5) + (k - 1.5) * width, frac, width=width, color=colour, label=name)
    ax.set_xticks(np.arange(5), cats)
    ax.set(xlabel="Barcodes per cell", ylabel="Fraction of cells", ylim=(0, 1), title="Barcodes per cell after each filter")
    ax.grid(axis="x", visible=False)
    ax.legend(fontsize=8, title="after", title_fontsize=8)

    ax = axes[1, 2]
    names = ["raw", "reads", "Hamming", "UMIs", "dominance"]
    values = [raw["cbc"].nunique(), after_reads["cbc"].nunique(), after_hamming["cbc"].nunique(),
              stages["umis"]["cbc"].nunique(), len(stages["cells"])]
    ax.bar(names, values, color=BLUE, width=0.6)
    for i, n in enumerate(values):
        ax.text(i, n, f"{n:,}", ha="center", va="bottom", fontsize=8, color=INK)
    ax.set(yscale="log", ylabel="Cell barcodes with a LARRY barcode", ylim=(1, max(values) * 3),
           title="Cell barcodes after each filter\n(before the expression cell list)")
    ax.grid(axis="x", visible=False)
    return fig


def barcodes_per_cell_figure(cells, group, min_cells=10):
    """Share of cells with 1, 2, 3, ... barcodes (numbers of cells on the bars), as in the notebook."""
    counts = cells["n_barcodes"].value_counts().sort_index()
    counts = counts[counts >= min_cells]
    fig, ax = plt.subplots(figsize=(max(4.2, 0.32 * len(counts) + 1.6), 3.8), layout="constrained")
    if counts.empty:
        ax.text(0.5, 0.5, "no cells", ha="center", va="center", transform=ax.transAxes, color=INK2)
        return fig
    frac = counts / cells.shape[0]
    ax.bar(counts.index.astype(str), frac, color=BLUE, width=0.7)
    for x, (f, n) in enumerate(zip(frac, counts)):
        ax.text(x, f + 0.01, f"{n:,}", ha="center", va="bottom", fontsize=8, color=INK, rotation=90)
    ax.set(xlabel="Number of LARRY barcodes per cell", ylabel="Fraction of cells", ylim=(0, 1.12),
           title=f"{group}\n{cells.shape[0]:,} cells; numbers are cells")
    ax.grid(axis="x", visible=False)
    return fig


def clone_overlap_figure(cells, group, by="timepoint", top=20):
    """UpSet plot: clones in each combination of time points (or samples), with the cells of each clone."""
    labels = time_order(cells[by].dropna().unique()) if by == "timepoint" else sorted(cells[by].unique())
    table = pd.crosstab(cells["clone"], cells[by]).reindex(columns=labels, fill_value=0)
    present = table > 0
    combo = present.apply(lambda r: tuple(r), axis=1)
    sizes = table.sum(axis=1)
    groups = combo.value_counts().head(top)
    order = list(groups.index)

    fig = plt.figure(figsize=(max(6, 0.42 * len(order) + 3), 6.2), layout="constrained")
    grid = fig.add_gridspec(3, 1, height_ratios=[2.2, 1.6, 0.35 * len(labels) + 0.4])
    ax_cells = fig.add_subplot(grid[0])
    ax_bar = fig.add_subplot(grid[1], sharex=ax_cells)
    ax_dots = fig.add_subplot(grid[2], sharex=ax_cells)
    x = np.arange(len(order))
    rng = np.random.default_rng(0)
    for i, c in enumerate(order):
        s = sizes[combo == c].to_numpy()
        ax_cells.scatter(i + rng.uniform(-0.22, 0.22, len(s)), s, s=14, color=BLUE, alpha=0.5, linewidth=0)
    ax_cells.set(yscale="log", ylabel="Cells per clone")
    _plain_log(ax_cells, "y")
    ax_cells.set_title(f"{group}: clones shared between {'time points' if by == 'timepoint' else 'samples'}",
                       loc="left")
    ax_bar.bar(x, groups.to_numpy(), color=BLUE, width=0.6)
    for i, n in enumerate(groups):
        ax_bar.text(i, n, f"{n:,}", ha="center", va="bottom", fontsize=8, color=INK)
    ax_bar.set(ylabel="Clones")
    for i, c in enumerate(order):
        on = [j for j, v in enumerate(c) if v]
        ax_dots.scatter([i] * len(labels), range(len(labels)), s=40, color=GRID, zorder=2)
        ax_dots.scatter([i] * len(on), on, s=40, color=INK, zorder=3)
        if len(on) > 1:
            ax_dots.plot([i, i], [min(on), max(on)], color=INK, linewidth=1.5, zorder=2)
    ax_dots.set_yticks(range(len(labels)), labels)
    ax_dots.set_ylim(-0.6, len(labels) - 0.4)
    ax_dots.invert_yaxis()
    ax_dots.set_xticks([])
    for ax in (ax_cells, ax_bar):
        ax.tick_params(labelbottom=False)
        ax.grid(axis="x", visible=False)
    ax_dots.grid(False)
    ax_dots.spines[["left", "bottom"]].set_visible(False)
    return fig


def save_pdf(fig, path):
    fig.savefig(path, metadata=PDF_META)
    plt.close(fig)
