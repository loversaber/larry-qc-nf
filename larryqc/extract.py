"""Find LARRY barcodes in 10x reads and count reads per (cell, barcode, UMI).

The two cutadapt calls are the ones of CBUtools (Iwo Kucinski, MIT licence), so the
counts are the same as those of cbutools.get_barcodes().
"""
import json
import subprocess
from collections import Counter
from pathlib import Path

import dnaio
import pandas as pd

LEFT_FLANK = "TTGCTAGGAGAGACCATATG"
RIGHT_FLANK = "ATGTCTGGATCCGATATCGC"
PATTERN = "NNNNTGNNNNCANNNNACNNNNGANNNNGTNNNNAGNNNN"


def cutadapt_commands(r1, r2, workdir, cores=1, left=LEFT_FLANK, right=RIGHT_FLANK,
                      pattern=PATTERN, min_overlap=36):
    """Return the two cutadapt commands for one pair of FASTQ files.

    Step 1 keeps read pairs whose read 2 has the barcode between both flanks; step 2
    keeps those whose barcode fits the pattern of fixed bases.
    """
    w = Path(workdir)
    first = ["cutadapt", "-g", f"{left}...{right}",
             "-o", str(w / "bar1.fq"), "-p", str(w / "cbcumi1.fq"), str(r2), str(r1),
             "--discard-untrimmed", "--pair-filter=both",
             "--cores", str(cores), "--json", str(w / "step1.json")]
    second = ["cutadapt", "-g", f"{pattern};min_overlap={min_overlap}",
              "-o", str(w / "bar2.fq"), "-p", str(w / "cbcumi2.fq"),
              str(w / "bar1.fq"), str(w / "cbcumi1.fq"),
              "--discard-untrimmed", "--action=retain", "--pair-filter=both",
              "--cores", str(cores), "--json", str(w / "step2.json")]
    return first, second


def count_pairs(barcode_fastq, cbcumi_fastq, cb_len=16, umi_len=12, barcode_len=40, strict_r1=True):
    """Count reads for each (cell, barcode, UMI).

    With strict_r1, read 1 must be exactly cb_len + umi_len long, as in CBUtools;
    otherwise longer reads are cut to that length.
    """
    counts, wrong_length = Counter(), 0
    r1_len = cb_len + umi_len
    with dnaio.open(barcode_fastq, cbcumi_fastq) as reader:
        for bar, cbu in reader:
            seq = cbu.sequence
            if len(bar.sequence) != barcode_len or len(seq) < r1_len or (strict_r1 and len(seq) != r1_len):
                wrong_length += 1
                continue
            counts[seq[:cb_len], bar.sequence, seq[cb_len:r1_len]] += 1
    return counts, wrong_length


def counts_to_frame(counts):
    if not counts:
        return pd.DataFrame({c: pd.Series(dtype=t) for c, t in
                             [("cbc", str), ("barcode", str), ("umi", str), ("reads", "int64")]})
    keys = list(counts)
    return pd.DataFrame({"cbc": [k[0] for k in keys], "barcode": [k[1] for k in keys],
                         "umi": [k[2] for k in keys], "reads": list(counts.values())})


def extract_sample(r1_files, r2_files, workdir, cores=1, strict_r1=True, **flanks):
    """Run both cutadapt steps on each lane and add up the counts.

    Returns the counts table and a dict of read numbers.
    """
    if len(r1_files) != len(r2_files):
        raise ValueError("different numbers of R1 and R2 files")
    total, stats = Counter(), Counter()
    for lane, (r1, r2) in enumerate(zip(r1_files, r2_files)):
        w = Path(workdir) / f"lane{lane}"
        w.mkdir(parents=True, exist_ok=True)
        for cmd in cutadapt_commands(r1, r2, w, cores=cores, **flanks):
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        step1 = json.loads((w / "step1.json").read_text())["read_counts"]
        step2 = json.loads((w / "step2.json").read_text())["read_counts"]
        counts, wrong = count_pairs(w / "bar2.fq", w / "cbcumi2.fq", strict_r1=strict_r1)
        total.update(counts)
        stats["reads"] += step1["input"]
        stats["with_flanks"] += step1["output"]
        stats["with_pattern"] += step2["output"]
        stats["wrong_length"] += wrong
        for name in ("bar1.fq", "cbcumi1.fq", "bar2.fq", "cbcumi2.fq"):
            (w / name).unlink()
    stats["valid"] = sum(total.values())
    return counts_to_frame(total), dict(stats)
