"""Filters on the (cell, barcode, UMI) read counts of one sample.

Each filter gives the same result as the matching step of CBUtools:
filter_by_reads, filter_by_hamming, count_UMI + filter_by_UMI and assign_barcodes.
"""
from collections import defaultdict

import numpy as np
import pandas as pd


def filter_reads(counts, min_reads):
    """Keep (cell, barcode) pairs with at least min_reads reads, summed over UMIs."""
    total = counts.groupby(["cbc", "barcode"])["reads"].transform("sum")
    return counts[total >= min_reads]


def _as_array(seqs):
    return np.frombuffer("".join(seqs).encode(), dtype=np.uint8).reshape(len(seqs), -1)


def hamming_neighbours(barcodes, max_mismatches, chunk=512):
    """Yield (i, j, distance) for all pairs i < j with distance <= max_mismatches.

    Two sequences with at most m mismatches share at least one of m + 1 segments
    exactly, so only pairs that share a segment are compared. This finds every pair
    that a full comparison of all against all would find.
    """
    n = len(barcodes)
    if n < 2 or max_mismatches < 1:
        return
    length = len(barcodes[0])
    if any(len(b) != length for b in barcodes):
        raise ValueError("barcodes must all have the same length")
    arr = _as_array(barcodes)
    k = min(max_mismatches + 1, length)
    bounds = [(i * length // k, (i + 1) * length // k) for i in range(k)]
    seen = set()
    for start, end in bounds:
        buckets = defaultdict(list)
        for idx, b in enumerate(barcodes):
            buckets[b[start:end]].append(idx)
        for members in buckets.values():
            if len(members) < 2:
                continue
            m = np.array(members)
            block = arr[m]
            for lo in range(0, len(m), chunk):
                dist = (block[lo:lo + chunk, None, :] != block[None, :, :]).sum(axis=2, dtype=np.int16)
                ii, jj = np.nonzero(dist <= max_mismatches)
                for p, q in zip(ii, jj):
                    a, b = int(m[lo + p]), int(m[q])
                    if a < b and (a, b) not in seen:
                        seen.add((a, b))
                        yield a, b, int(dist[p, q])


def hamming_filter(reads_per_barcode, min_distance=3):
    """Barcodes to reject: those with a barcode of more reads at distance < min_distance.

    reads_per_barcode is a Series indexed by barcode. As in CBUtools, a barcode is
    rejected even if its more abundant neighbour is itself rejected, and of two
    neighbours with the same number of reads both are kept (a tie).
    Returns (rejected set, list of tied pairs).
    """
    barcodes = reads_per_barcode.index.astype(str).tolist()
    reads = reads_per_barcode.to_numpy()
    rejected, ties = set(), []
    for i, j, _ in hamming_neighbours(barcodes, min_distance - 1):
        if reads[i] > reads[j]:
            rejected.add(barcodes[j])
        elif reads[j] > reads[i]:
            rejected.add(barcodes[i])
        else:
            ties.append((barcodes[i], barcodes[j]))
    return rejected, ties


def apply_hamming(counts, min_distance=3):
    totals = counts.groupby("barcode")["reads"].sum()
    rejected, ties = hamming_filter(totals, min_distance)
    return counts[~counts["barcode"].isin(rejected)], rejected, ties


def count_umis(counts):
    """Number of UMIs for each (cell, barcode)."""
    return counts.groupby(["cbc", "barcode"]).size().rename("umis").reset_index()


def filter_umis(umis, min_umis):
    return umis[umis["umis"] >= min_umis]


def assign_barcodes(umis, min_fraction=0.1):
    """Give each cell its set of barcodes.

    A barcode is kept if it has at least min_fraction times the UMIs of the cell's
    most abundant barcode.
    The clone label is the sorted set of barcodes joined by '-'.
    """
    if umis.empty:
        return pd.DataFrame(columns=["cbc", "barcodes", "n_barcodes", "umis"])
    top = umis.groupby("cbc")["umis"].transform("max")
    kept = umis[umis["umis"] >= min_fraction * top] if min_fraction is not None else umis
    kept = kept.sort_values(["cbc", "barcode"])
    return kept.groupby("cbc", sort=True).agg(
        barcodes=("barcode", "-".join), n_barcodes=("barcode", "size"), umis=("umis", "sum")
    ).reset_index()


def summarise(counts):
    """The numbers that CBUtools' summary() prints, for a table of read counts."""
    per_cell = counts.groupby("cbc")["barcode"].nunique()
    return {"reads": int(counts["reads"].sum()), "umis": int(len(counts)),
            "cells": int(counts["cbc"].nunique()), "barcodes": int(counts["barcode"].nunique()),
            "mean_barcodes_per_cell": float(per_cell.mean()) if len(per_cell) else 0.0}


def run_filters(counts, min_reads=8, min_distance=3, min_umis=3, min_fraction=0.1, return_stages=False):
    """All filters of one sample. Returns (UMI table, cell table, step statistics).

    With return_stages, a fourth value holds the table after each step, for the QC plots.
    """
    steps = {"raw": summarise(counts)}
    step = filter_reads(counts, min_reads)
    after_reads = step
    steps["reads"] = summarise(step)
    step, rejected, ties = apply_hamming(step, min_distance)
    steps["hamming"] = summarise(step) | {"rejected": len(rejected), "ties": len(ties)}
    umis_all = count_umis(step)
    umis = filter_umis(umis_all, min_umis)
    steps["umis"] = {"cells": int(umis["cbc"].nunique()), "barcodes": int(umis["barcode"].nunique()),
                     "pairs": int(len(umis))}
    cells = assign_barcodes(umis, min_fraction)
    steps["assigned"] = {"cells": int(len(cells)), "barcode_sets": int(cells["barcodes"].nunique()),
                         "multi_barcode_cells": int((cells["n_barcodes"] > 1).sum())}
    if return_stages:
        stages = {"raw": counts, "reads": after_reads, "hamming": step, "umis_before": umis_all,
                  "umis": umis, "cells": cells}
        return umis, cells, steps, stages
    return umis, cells, steps
