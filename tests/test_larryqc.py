import random
import shutil

import numpy as np
import pandas as pd
import pytest

import reference_cbutools as ref
from larryqc.clones import call_clones, clone_matrix, read_cell_list
from larryqc.extract import extract_sample
from larryqc.filters import assign_barcodes, hamming_filter, hamming_neighbours, run_filters
from simulate_reads import SAMPLES, mutate, random_barcode, simulate


def brute_force_pairs(barcodes, max_mismatches):
    out = set()
    for i in range(len(barcodes)):
        for j in range(i + 1, len(barcodes)):
            d = sum(a != b for a, b in zip(barcodes[i], barcodes[j]))
            if d <= max_mismatches:
                out.add((i, j, d))
    return out


def barcode_families(rng, n_parents=30, children=6, max_changes=4):
    """Barcodes in families of close sequences, so many pairs are near each other."""
    seqs = []
    for _ in range(n_parents):
        parent = random_barcode(rng)
        seqs.append(parent)
        for _ in range(children):
            child = parent
            for _ in range(rng.randint(1, max_changes)):
                child = mutate(rng, child)
            seqs.append(child)
    return sorted(set(seqs))


@pytest.mark.parametrize("max_mismatches", [1, 2, 3, 5])
def test_neighbour_search_finds_every_close_pair(max_mismatches):
    barcodes = barcode_families(random.Random(max_mismatches))
    found = set(hamming_neighbours(barcodes, max_mismatches, chunk=7))
    assert found == brute_force_pairs(barcodes, max_mismatches)


@pytest.mark.parametrize("seed", range(5))
def test_hamming_filter_matches_cbutools(seed):
    rng = random.Random(seed)
    barcodes = barcode_families(rng)
    # small counts give many ties
    reads = pd.Series([rng.randint(1, 6) for _ in barcodes], index=barcodes)
    rejected, _ = hamming_filter(reads, min_distance=3)
    _, expected, _ = ref.hamming_filter(reads, min_distance=3)
    assert rejected == set(expected)


def random_counts(rng, n_cells=60):
    """A (cell, barcode, UMI) read table with near barcodes, ambient reads and ties."""
    pool = barcode_families(rng, n_parents=15, children=3, max_changes=2)
    rows = []
    for c in range(n_cells):
        cbc = f"CELL{c:04d}AAAAAAAA"
        for barcode in rng.sample(pool, rng.randint(1, 4)):
            for u in range(rng.choice([1, 2, 3, 3, 5, 12, 30])):
                rows.append((cbc, barcode, f"U{u:011d}", rng.randint(1, 6)))
    return pd.DataFrame(rows, columns=["cbc", "barcode", "umi", "reads"])


@pytest.mark.parametrize("seed", range(4))
def test_all_filters_match_cbutools(seed):
    counts = random_counts(random.Random(seed))
    umis, cells, _ = run_filters(counts)
    series = counts.set_index(["cbc", "barcode", "umi"])["reads"].rename_axis(["CBC", "Barcode", "UMI"]).sort_index()
    bar5, bar6 = ref.qc_like_hdbi(series)
    mine = umis.set_index(["cbc", "barcode"])["umis"].sort_index()
    assert mine.to_dict() == bar5.sort_index().to_dict()
    mine = cells.set_index("cbc")
    assert mine["barcodes"].to_dict() == bar6["Barcode"].to_dict()
    assert mine["umis"].to_dict() == bar6["UMI_count"].to_dict()
    assert mine["n_barcodes"].to_dict() == bar6["Barcode_n"].to_dict()


def test_dominance_keeps_barcodes_at_exactly_the_fraction():
    umis = pd.DataFrame({"cbc": ["c", "c", "d", "d"], "barcode": ["A", "B", "A", "B"], "umis": [30, 2, 30, 3]})
    cells = assign_barcodes(umis, 0.1).set_index("cbc")
    assert cells.loc["c", "barcodes"] == "A"
    assert cells.loc["d", "barcodes"] == "A-B"
    assert cells.loc["d", "umis"] == 33


def test_clone_numbers_follow_sorted_barcode_sets():
    cells = {"s1": pd.DataFrame({"cbc": ["X", "Y"], "barcodes": ["CCC", "AAA-GGG"], "n_barcodes": [1, 2], "umis": [5, 9]}),
             "s2": pd.DataFrame({"cbc": ["X", "Z"], "barcodes": ["AAA-GGG", "TTT"], "n_barcodes": [2, 1], "umis": [4, 4]})}
    out = call_clones(cells, prefixes={"s1": "P1", "s2": "P2"}, keep={"s1": None, "s2": {"X"}}).set_index("cell_id")
    assert out["clone"].to_dict() == {"P1_X": "Clone_2", "P1_Y": "Clone_1", "P2_X": "Clone_1"}
    assert clone_matrix(out.reset_index()).loc["Clone_1"].tolist() == [1, 1]


def test_cell_list_reads_10x_barcodes(tmp_path):
    path = tmp_path / "barcodes.tsv"
    path.write_text("AAAC-1\nGGGT-1\n")
    assert read_cell_list(path) == {"AAAC", "GGGT"}


@pytest.mark.skipif(shutil.which("cutadapt") is None, reason="cutadapt is not installed")
def test_true_clones_are_recovered_from_reads(tmp_path):
    data = simulate(tmp_path / "data")
    sheet = pd.read_csv(data / "samplesheet.csv")
    truth = pd.read_csv(data / "truth.tsv", sep="\t")
    per_sample = {}
    for sample, rows in sheet.groupby("sample"):
        counts, stats = extract_sample(sorted(rows["fastq_1"]), sorted(rows["fastq_2"]), tmp_path / sample)
        assert stats["valid"] > 0.8 * stats["with_flanks"]
        _, per_sample[sample], _ = run_filters(counts)
    for donor in ("donor1", "donor2"):
        names = [s for s, d in SAMPLES if d == donor]
        keep = {s: read_cell_list(data / f"{s}_gex" / "barcodes.tsv.gz") for s in names}
        called = call_clones({s: per_sample[s] for s in names}, keep=keep)
        called = called.set_index(["sample", "cbc"])["barcodes"].to_dict()
        expected = truth[truth["sample"].isin(names)].set_index(["sample", "cbc"])["barcodes"].to_dict()
        assert called == expected
