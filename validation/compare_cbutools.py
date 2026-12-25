#!/usr/bin/env python3
"""Compare larryqc with saved CBUtools results of the same sample.

--bar-m  pickle of cbutools.get_barcodes() (CBUSeries: CBC, Barcode, UMI -> reads)
--bar5   pickle after filter_by_reads, filter_by_hamming, count_UMI and filter_by_UMI (CBSeries)
--bar6   pickle of a dict of the per-cell tables after assign_barcodes, and --bar6-key its key
Writes one JSON line with the result of each comparison.
"""
import argparse
import json
import pickle
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from larryqc.filters import run_filters  # noqa: E402


class _Series(pd.Series):
    pass


class _Unpickler(pickle.Unpickler):
    """Read CBUtools objects as plain pandas objects, without importing CBUtools."""

    def find_class(self, module, name):
        if module.startswith("cbutools"):
            return _Series
        return super().find_class(module, name)


def load(path):
    with open(path, "rb") as handle:
        return _Unpickler(handle).load()


def cbu_to_frame(bar_m):
    s = pd.Series(bar_m.to_numpy(), index=bar_m.index)
    df = s.rename("reads").reset_index()
    df.columns = ["cbc", "barcode", "umi", "reads"]
    return df


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sample", required=True)
    p.add_argument("--bar-m", required=True)
    p.add_argument("--bar5")
    p.add_argument("--bar6")
    p.add_argument("--bar6-key")
    a = p.parse_args()

    counts = cbu_to_frame(load(a.bar_m))
    start = time.time()
    umis, cells, steps = run_filters(counts, min_reads=8, min_distance=3, min_umis=3, min_fraction=0.1)
    result = {"sample": a.sample, "seconds_filters": round(time.time() - start, 1), "steps": steps}

    if a.bar5:
        ref = load(a.bar5)
        ref = pd.Series(ref.to_numpy(), index=ref.index).rename("umis").reset_index()
        ref.columns = ["cbc", "barcode", "umis"]
        mine = umis.set_index(["cbc", "barcode"])["umis"].sort_index()
        ref = ref.set_index(["cbc", "barcode"])["umis"].sort_index()
        result["bar5_pairs"] = [len(mine), len(ref)]
        result["bar5_identical"] = bool(mine.index.equals(ref.index) and (mine.to_numpy() == ref.to_numpy()).all())

    if a.bar6:
        ref = load(a.bar6)[a.bar6_key]
        ref = pd.DataFrame(ref)
        mine = cells.set_index("cbc").sort_index()
        ref = ref.sort_index()
        result["bar6_cells"] = [len(mine), len(ref)]
        same_cells = mine.index.equals(ref.index)
        result["bar6_identical"] = bool(
            same_cells
            and (mine["barcodes"].to_numpy() == ref["Barcode"].to_numpy()).all()
            and (mine["n_barcodes"].to_numpy() == ref["Barcode_n"].to_numpy()).all()
            and (mine["umis"].to_numpy() == ref["UMI_count"].to_numpy()).all()
        )
    print(json.dumps(result))


if __name__ == "__main__":
    main()
