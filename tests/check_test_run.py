#!/usr/bin/env python3
"""Check that a pipeline run on simulated reads found the true clone of every cell."""
import sys
from pathlib import Path

import pandas as pd

results, truth = Path(sys.argv[1]), pd.read_csv(sys.argv[2], sep="\t")
called = pd.concat([pd.read_csv(p, sep="\t") for p in sorted((results / "clones").glob("*.cells.tsv"))])
called = called.set_index(["sample", "cbc"])["barcodes"].to_dict()
expected = truth.set_index(["sample", "cbc"])["barcodes"].to_dict()
wrong = {k for k in expected.keys() | called.keys() if called.get(k) != expected.get(k)}
for name in ["report/larry_qc_report.html", "report/larry_qc_summary.tsv"]:
    assert (results / name).exists(), f"missing {name}"
for kind in ["clone_umi_matrix.h5ad", "barcodes_per_cell.pdf", "clone_overlap_upset.pdf"]:
    assert len(list((results / "clones").glob(f"*.{kind}"))) == 2, f"missing {kind}"
assert list((results / "clones").glob("*.clone_matrix_by_timepoint.tsv")), "missing clone_matrix_by_timepoint.tsv"
assert len(list((results / "filter").glob("*.filter_qc.pdf"))) == 3, "missing filter_qc.pdf"
obs = pd.read_csv(results / "clones" / "clone_obs.tsv", sep="\t", index_col="cell_id")
assert obs.index.is_unique and obs["larry_clone"].notna().sum() == len(called), "clone_obs.tsv differs from cells.tsv"
if wrong:
    sys.exit(f"{len(wrong)} of {len(expected)} cells differ from the truth, e.g. {sorted(wrong)[:3]}")
print(f"all {len(expected)} cells have their true clone")
