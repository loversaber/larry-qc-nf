#!/usr/bin/env python3
"""Compare larryqc clone calls of one group with a saved clone matrix (cells x Clone_i, values = UMIs).

The cells of the saved matrix are used as the cell list, so this tests the clone step
(barcode sets and clone numbers), not the choice of cells.
"""
import argparse
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compare_cbutools import cbu_to_frame, load  # noqa: E402
from larryqc.clones import call_clones  # noqa: E402
from larryqc.filters import run_filters  # noqa: E402


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--group", required=True)
    p.add_argument("--matrix", required=True)
    p.add_argument("--samples", nargs="+", required=True, help="sample=prefix=bar_m.pkl")
    a = p.parse_args()
    ref = pd.read_pickle(a.matrix)
    clone_cols = [c for c in ref.columns if str(c).startswith("Clone_")]
    ref = ref[clone_cols]
    ref_clone = ref.idxmax(axis=1)
    ref_umis = ref.max(axis=1)

    tables, prefixes, keep = {}, {}, {}
    for item in a.samples:
        sample, prefix, path = item.split("=", 2)
        _, tables[sample], _ = run_filters(cbu_to_frame(load(path)))
        prefixes[sample] = prefix
        keep[sample] = {i[len(prefix) + 1:] for i in ref.index if i.startswith(prefix + "_")}
    cells = call_clones(tables, prefixes=prefixes, keep=keep).set_index("cell_id")
    same_cells = set(cells.index) == set(ref.index)
    common = cells.index.intersection(ref.index)
    print(json.dumps({
        "group": a.group, "cells": [len(cells), len(ref)], "clones": [int(cells["clone"].nunique()), len(clone_cols)],
        "same_cells": same_cells,
        "same_clone_numbers": bool((cells.loc[common, "clone"] == ref_clone[common]).all()),
        "same_umis": bool((cells.loc[common, "umis"] == ref_umis[common]).all()),
    }))


if __name__ == "__main__":
    main()
