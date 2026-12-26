"""One HTML report: tables of all numbers, and static figures embedded as PNG."""
import base64
import html
import io
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import LogLocator  # noqa: E402

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600"]
RAMP = ["#9dc8f7", "#338ced", "#1b64be", "#0e3d7e"]

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2,
    "ytick.color": INK2, "axes.titlesize": 9, "axes.titlecolor": INK, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "legend.frameon": False, "figure.facecolor": "white",
})


def _plain_ticks(ax):
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        axis.set_major_formatter("{x:g}")
        axis.set_minor_formatter("")


def _png(fig):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=130, bbox_inches="tight")
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode()


def read_status_figure(ext):
    """Fraction of reads in each status, one bar per sample."""
    parts = [("valid", "valid barcode"), ("wrong_length", "wrong length"),
             ("no_pattern", "no fixed-base pattern"), ("no_flanks", "no flanks")]
    fig, ax = plt.subplots(figsize=(7, 0.32 * len(ext) + 1.2))
    left = pd.Series(0.0, index=ext.index)
    for (col, label), colour in zip(parts, SERIES):
        value = ext[col] / ext["reads"]
        ax.barh(ext.index, value, left=left, color=colour, edgecolor="white", linewidth=1, height=0.7, label=label)
        left += value
    ax.set_xlim(0, 1)
    ax.set_xlabel("Fraction of reads")
    ax.invert_yaxis()
    ax.grid(axis="y", visible=False)
    ax.legend(ncols=4, loc="upper left", bbox_to_anchor=(0, -0.5 / math.sqrt(len(ext)) - 0.08), fontsize=8)
    return _png(fig)


def histogram_grid(filters, key, threshold_key, xlabel):
    """Small multiples: one histogram per sample with the cutoff as a dashed line."""
    n = len(filters)
    cols = min(4, n)
    rows = math.ceil(n / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(2.3 * cols, 1.8 * rows), squeeze=False, sharex=True,
                             layout="constrained")
    for ax, f in zip(axes.flat, filters):
        values = f["hist"][key]
        if not values:
            ax.set(title=f["sample"], xticks=[], yticks=[])
            continue
        if values:
            x, y = map(np.array, zip(*values))
            edges = np.unique(np.round(np.geomspace(1, max(x.max(), 2) + 1, 30)))
            counts, _ = np.histogram(x, bins=edges, weights=y)
            ax.stairs(counts, edges, fill=True, color=SERIES[0], linewidth=0)
        ax.axvline(f["params"][threshold_key], color=INK, linestyle="--", linewidth=1)
        ax.set(xscale="log", yscale="log", title=f["sample"])
        _plain_ticks(ax)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    fig.supxlabel(xlabel, color=INK2, fontsize=9)
    fig.supylabel("Number of (cell, barcode) pairs", color=INK2, fontsize=9)
    return _png(fig)


def barcodes_per_cell_figure(filters):
    names = [f["sample"] for f in filters]
    fig, ax = plt.subplots(figsize=(7, 0.32 * len(names) + 1.2))
    left = pd.Series(0.0, index=names)
    for k, (label, colour) in enumerate(zip(["1", "2", "3", "4 or more"], RAMP), 1):
        frac = []
        for f in filters:
            d = dict(map(tuple, f["hist"]["barcodes_per_cell"]))
            total = sum(d.values()) or 1
            n = sum(v for b, v in d.items() if (b >= 4 if k == 4 else b == k))
            frac.append(n / total)
        frac = pd.Series(frac, index=names)
        ax.barh(names, frac, left=left, color=colour, edgecolor="white", linewidth=1, height=0.7, label=label)
        left += frac
    ax.set_xlim(0, 1)
    ax.set_xlabel("Fraction of cells with a barcode")
    ax.invert_yaxis()
    ax.grid(axis="y", visible=False)
    ax.legend(title="Barcodes per cell", ncols=4, loc="upper left",
              bbox_to_anchor=(0, -0.5 / math.sqrt(len(names)) - 0.08), fontsize=8, title_fontsize=8)
    return _png(fig)


def clone_size_figure(groups):
    n = len(groups)
    cols = min(3, n)
    rows = math.ceil(n / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(2.6 * cols, 2.2 * rows), squeeze=False, layout="constrained")
    for ax, (group, cells) in zip(axes.flat, groups.items()):
        if cells.empty:
            ax.set_title(group)
            ax.text(0.5, 0.5, "no cells", ha="center", va="center", transform=ax.transAxes, color=INK2)
            ax.set(xticks=[], yticks=[])
            continue
        sizes = cells.groupby("clone").size().value_counts().sort_index()
        ax.scatter(sizes.index, sizes.values, s=14, color=SERIES[0], edgecolor="white", linewidth=0.5)
        ax.set(xscale="log", yscale="log", title=group)
        _plain_ticks(ax)
    for ax in axes.flat[n:]:
        ax.set_visible(False)
    fig.supxlabel("Cells per clone", color=INK2, fontsize=9)
    fig.supylabel("Number of clones", color=INK2, fontsize=9)
    return _png(fig)


def sharing_tables(groups):
    """For each group: clones found in each pair of samples."""
    out = {}
    for group, cells in groups.items():
        if cells.empty:
            continue
        present = pd.crosstab(cells["clone"], cells["sample"]) > 0
        out[group] = (present.T.astype(int) @ present.astype(int))
    return out


def _table(df, floatfmt="{:.3f}"):
    def fmt(v):
        if isinstance(v, float):
            return floatfmt.format(v) if not math.isnan(v) else ""
        return html.escape(str(v))
    head = "".join(f"<th>{html.escape(str(c))}</th>" for c in [df.index.name or ""] + list(df.columns))
    body = "".join("<tr><th>" + html.escape(str(i)) + "</th>" + "".join(f"<td>{fmt(v)}</td>" for v in row) + "</tr>"
                   for i, row in zip(df.index, df.itertuples(index=False)))
    return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"


def sample_table(extracts, filters):
    rows = []
    for f in filters:
        s = f["steps"]
        row = {"sample": f["sample"]}
        e = extracts.get(f["sample"])
        if e:
            row |= {"reads": e["reads"], "valid_reads": e["valid"], "valid_fraction": e["valid"] / max(e["reads"], 1)}
        row |= {"barcodes_raw": s["raw"]["barcodes"], "barcodes_after_reads": s["reads"]["barcodes"],
                "hamming_rejected": s["hamming"]["rejected"], "hamming_ties": s["hamming"]["ties"],
                "barcodes_after_umis": s["umis"]["barcodes"], "cells_with_barcode": s["assigned"]["cells"],
                "multi_barcode_cells": s["assigned"]["multi_barcode_cells"],
                "barcode_sets": s["assigned"]["barcode_sets"]}
        rows.append(row)
    return pd.DataFrame(rows).set_index("sample")


def write_report(extract_files, filter_files, clone_files, version_files, title, out="larry_qc_report.html"):
    extracts = {e["sample"]: e for e in (json.loads(Path(p).read_text()) for p in extract_files)}
    filters = sorted((json.loads(Path(p).read_text()) for p in filter_files), key=lambda f: f["sample"])
    groups = {}
    for p in sorted(clone_files):
        cells = pd.read_csv(p, sep="\t")
        groups[str(cells["group"].iloc[0]) if len(cells) else Path(p).name.split(".")[0]] = cells

    table = sample_table(extracts, filters)
    table.to_csv("larry_qc_summary.tsv", sep="\t")
    group_table = pd.DataFrame([{"group": g, "samples": c["sample"].nunique(), "cells": len(c),
                                 "clones": c["clone"].nunique(),
                                 "clones_in_2_or_more_samples": int((c.groupby("clone")["sample"].nunique() > 1).sum())}
                                for g, c in groups.items()]).set_index("group")

    sections = [f"<h1>{html.escape(title)}</h1>"]
    params = filters[0]["params"] if filters else {}
    sections.append("<p class='sub'>Cutoffs: " + ", ".join(f"{k} = {v}" for k, v in params.items()) + "</p>")
    sections.append("<h2>Samples</h2>" + _table(table))
    if extracts:
        ext = pd.DataFrame(extracts.values()).set_index("sample").sort_index()
        ext["no_flanks"] = ext["reads"] - ext["with_flanks"]
        ext["no_pattern"] = ext["with_flanks"] - ext["with_pattern"]
        sections.append(f"<h2>Read status</h2><img src='data:image/png;base64,{read_status_figure(ext)}'>")
    if filters:
        sections.append("<h2>Reads per (cell, barcode), before the read filter</h2>"
                        f"<img src='data:image/png;base64,{histogram_grid(filters, 'reads_per_cell_barcode', 'min_reads', 'Reads')}'>")
        sections.append("<h2>UMIs per (cell, barcode), after the UMI filter</h2>"
                        f"<img src='data:image/png;base64,{histogram_grid(filters, 'umis_per_cell_barcode', 'min_umis', 'UMIs')}'>")
        sections.append(f"<h2>Barcodes per cell</h2><img src='data:image/png;base64,{barcodes_per_cell_figure(filters)}'>")
    if groups:
        sections.append("<h2>Clones</h2>" + _table(group_table))
        sections.append(f"<img src='data:image/png;base64,{clone_size_figure(groups)}'>")
        sections.append("<h2>Clones shared between samples</h2><p class='sub'>Number of clones found in both samples; "
                        "the diagonal is the number of clones of each sample.</p>")
        for g, t in sharing_tables(groups).items():
            t.index.name = g
            sections.append(_table(t))
    versions = "".join(Path(p).read_text() for p in version_files)
    if versions:
        sections.append(f"<h2>Software versions</h2><pre>{html.escape(versions)}</pre>")

    style = ("body{font-family:system-ui,sans-serif;color:#191919;max-width:1100px;margin:2em auto;padding:0 1em}"
             "h2{margin-top:2em;font-size:1.1em}.sub{color:#666}table{border-collapse:collapse;font-size:12px;"
             "margin:0.5em 0}th,td{padding:3px 8px;border-bottom:1px solid #e7e7e7;text-align:right}"
             "thead th{color:#666;font-weight:600}img{max-width:100%}pre{background:#f6f6f6;padding:1em}")
    Path(out).write_text(f"<!DOCTYPE html><html><head><meta charset='utf-8'><title>{html.escape(title)}</title>"
                         f"<style>{style}</style></head><body>{''.join(sections)}</body></html>")
