#!/usr/bin/env python3
"""Compare larryqc extract counts with a saved cbutools.get_barcodes() pickle of the same reads."""
import argparse
import json

import pandas as pd

from compare_cbutools import cbu_to_frame, load


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--counts", required=True, help="parquet from larryqc extract")
    p.add_argument("--bar-m", required=True)
    a = p.parse_args()
    mine = pd.read_parquet(a.counts).set_index(["cbc", "barcode", "umi"])["reads"].sort_index()
    ref = cbu_to_frame(load(a.bar_m)).set_index(["cbc", "barcode", "umi"])["reads"].sort_index()
    joined = pd.concat([mine.rename("mine"), ref.rename("cbutools")], axis=1).fillna(0)
    diff = joined[joined["mine"] != joined["cbutools"]]
    print(json.dumps({"keys": [len(mine), len(ref)], "reads": [int(mine.sum()), int(ref.sum())],
                      "keys_that_differ": int(len(diff)), "identical": bool(len(diff) == 0)}))


if __name__ == "__main__":
    main()
