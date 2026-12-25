"""Reference copies of the CBUtools filters, used only to test larryqc against them.

From CBUtools (cbutools/CBUclasses.py and cbutools/hamming.py), with plotting removed.
Copyright (c) 2022 Iwo Kucinski. MIT License:

Permission is hereby granted, free of charge, to any person obtaining a copy of this
software and associated documentation files (the "Software"), to deal in the Software
without restriction, including without limitation the rights to use, copy, modify,
merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to the following
conditions: The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.
THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND.

assign_barcodes_examine_combination is the version used in the HDBI LARRY analysis.
"""
import numpy as np
import pandas as pd


def filter_series(series, groupby=None, labels=("CBC", "Barcode", "UMI"), min_counts=0):
    labels = list(labels)
    if groupby is None or sorted(groupby) == sorted(labels):
        return series[series >= min_counts]
    if isinstance(groupby, str):
        groupby = [groupby]
    groupby = [x for x in labels if x in groupby]
    filtered = series.groupby(groupby).sum()
    filtered = filtered[filtered >= min_counts]
    todrop = [i for i in labels if i not in groupby]
    index_sub = series.index.droplevel(level=todrop)
    return series[index_sub.isin(filtered.index)]


def hamming_distance(s1, s2):
    return sum(a != b for a, b in zip(s1, s2))


def map2d(x, y, func):
    mat = np.zeros((len(x), len(y)))
    n = 0
    for col in range(len(x)):
        n += 1
        for row in range(n):
            mat[row, col] = func(x[row], y[col])
    return mat + np.triu(mat, k=1).T


def hamming_filter(counts, min_distance=3):
    seqs = counts.index.values.astype(str)
    hdist = map2d(seqs, seqs, hamming_distance)
    toreject, ties = [], {}
    for i in range(len(seqs)):
        x = seqs[i]
        xcount = counts[x]
        below = np.nonzero(hdist[i, :] < min_distance)[0]
        below = below[below != i]
        below_counts = counts.iloc[below]
        if np.any(xcount < below_counts):
            toreject.append(x)
        elif xcount == below_counts.max():
            ties[x] = list(below_counts.index[below_counts == below_counts.max()])
    tokeep = counts.index.values[~counts.index.isin(toreject)]
    return tokeep, toreject, ties


def filter_by_hamming(series, min_distance=3):
    counts = series.groupby(["Barcode"]).sum()
    tokeep, _, _ = hamming_filter(counts, min_distance)
    return series.loc[:, tokeep, :]


def count_umi(series):
    return series.groupby(["CBC", "Barcode"]).size()


def assign_barcodes_examine_combination(series, dispr_filter=None):
    rows = []
    for i in series.index.get_level_values("CBC").unique():
        counts = series[i]
        if dispr_filter is not None:
            counts = counts[counts >= (dispr_filter * max(counts))]
        rows.append(pd.DataFrame({"Barcode_tuple": [tuple(counts.index.tolist())], "Barcode_n": len(counts),
                                  "UMI_count": counts.sum()}, index=[i]))
    df = pd.concat(rows)
    df["Barcode"] = df["Barcode_tuple"].apply(lambda x: "-".join(sorted(x)))
    return df


def qc_like_hdbi(series, min_reads=8, min_distance=3, min_umis=3, dispr_filter=0.1):
    """The steps of qc_LARRY_69 and assign_barcodes_examine_combination(bar5, 0.1)."""
    bar2 = filter_series(series, groupby=["CBC", "Barcode"], min_counts=min_reads)
    bar3 = filter_by_hamming(bar2, min_distance)
    bar4 = count_umi(bar3)
    bar5 = bar4[bar4 >= min_umis]
    return bar5, assign_barcodes_examine_combination(bar5, dispr_filter)
