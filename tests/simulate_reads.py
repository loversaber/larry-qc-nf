#!/usr/bin/env python3
"""Write small simulated 10x LARRY FASTQ files, a samplesheet and the true clones.

Each sample has infected cells (10% of clones carry two barcodes) and these sources
of noise, which the filters must remove:
- sequencing errors in read 2 (most give barcodes with too few reads);
- one ambient molecule per cell from another clone (enough reads, too few UMIs);
- in some cells, an early PCR error: a barcode one base away from the true one with
  several UMIs but fewer reads in the sample (removed by the Hamming filter);
- in some cells, a minor barcode with 3 UMIs next to about 40 (dominance filter);
- reads from cell barcodes that are not cells, and reads without a barcode.
"""
import gzip
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from larryqc.extract import LEFT_FLANK, RIGHT_FLANK  # noqa: E402

FIXED = ["TG", "CA", "AC", "GA", "GT", "AG", ""]
GENES = ["GENE1", "GENE2", "GENE3"]
SAMPLES = [("d1_day3", "donor1"), ("d1_day10", "donor1"), ("d2_day3", "donor2")]


def random_dna(rng, n):
    return "".join(rng.choices("ACGT", k=n))


def random_barcode(rng):
    return "".join(random_dna(rng, 4) + f for f in FIXED)


def mutate(rng, barcode):
    """Change one random base of the barcode (not a fixed base)."""
    free = [i for i in range(40) if i % 6 < 4]
    i = rng.choice(free)
    return barcode[:i] + rng.choice("ACGT".replace(barcode[i], "")) + barcode[i + 1:]


def add_errors(rng, seq, rate):
    return "".join(rng.choice("ACGT".replace(b, "")) if rng.random() < rate else b for b in seq)


def write_matrix(rng, folder, cells):
    """Write a small matrix folder in the format of Cell Ranger."""
    folder.mkdir(parents=True, exist_ok=True)
    entries = [(g, c, rng.randint(1, 9)) for c in range(1, len(cells) + 1) for g in range(1, len(GENES) + 1)]
    files = {
        "barcodes.tsv.gz": "".join(f"{c}-1\n" for c in cells),
        "features.tsv.gz": "".join(f"ID_{g}\t{g}\tGene Expression\n" for g in GENES),
        "matrix.mtx.gz": "%%MatrixMarket matrix coordinate integer general\n"
                         + f"{len(GENES)} {len(cells)} {len(entries)}\n"
                         + "".join(f"{g} {c} {n}\n" for g, c, n in entries),
    }
    for name, text in files.items():
        with gzip.open(folder / name, "wt") as handle:
            handle.write(text)


def molecules(rng, cell, barcode, n_umis, reads=(5, 9)):
    out = []
    for _ in range(n_umis):
        umi = random_dna(rng, 12)
        out += [(cell + umi, barcode)] * rng.randint(*reads)
    return out


def simulate(outdir, seed=1, n_cells=80, n_clones=25, error_rate=0.002, lanes=2):
    rng = random.Random(seed)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    clones = {d: [sorted(random_barcode(rng) for _ in range(2 if rng.random() < 0.1 else 1))
                  for _ in range(n_clones)] for d in ("donor1", "donor2")}
    truth, sheet = ["sample\tcbc\tbarcodes"], ["sample,group,fastq_1,fastq_2,cells,gex"]
    for sample, donor in SAMPLES:
        reads, cells = [], []
        for _ in range(n_cells):
            cell = random_dna(rng, 16)
            cells.append(cell)
            if rng.random() < 0.7:
                barcodes = rng.choice(clones[donor])
                truth.append(f"{sample}\t{cell}\t{'-'.join(barcodes)}")
                for b in barcodes:
                    reads += molecules(rng, cell, b, rng.randint(30, 50))
                roll = rng.random()
                if roll < 0.15:
                    reads += molecules(rng, cell, mutate(rng, barcodes[0]), 4, reads=(2, 3))
                elif roll < 0.3:
                    other = rng.choice([c for c in clones[donor] if c != barcodes])[0]
                    reads += molecules(rng, cell, other, 3)
            reads += [(cell + random_dna(rng, 12), rng.choice(clones[donor])[0])] * 12
        reads += [(random_dna(rng, 28), rng.choice(clones[donor])[0]) for _ in range(500)]
        reads += [(rng.choice(cells) + random_dna(rng, 12), None) for _ in range(500)]
        rng.shuffle(reads)
        gex = outdir / f"{sample}_gex"
        write_matrix(rng, gex, cells)
        per_lane = (len(reads) + lanes - 1) // lanes
        for lane in range(lanes):
            r1 = outdir / f"{sample}_L{lane + 1:03d}_R1.fastq.gz"
            r2 = outdir / f"{sample}_L{lane + 1:03d}_R2.fastq.gz"
            with gzip.open(r1, "wt") as f1, gzip.open(r2, "wt") as f2:
                for i, (seq1, b) in enumerate(reads[lane * per_lane:(lane + 1) * per_lane]):
                    body = LEFT_FLANK + b + RIGHT_FLANK if b else random_dna(rng, 80)
                    seq2 = add_errors(rng, random_dna(rng, 6) + body + random_dna(rng, 4), error_rate)
                    f1.write(f"@r{lane}_{i} 1\n{seq1}\n+\n{'I' * len(seq1)}\n")
                    f2.write(f"@r{lane}_{i} 2\n{seq2}\n+\n{'I' * len(seq2)}\n")
            sheet.append(",".join([sample, donor, str(r1.resolve()), str(r2.resolve()),
                                   str((gex / "barcodes.tsv.gz").resolve()), str(gex.resolve())]))
    (outdir / "samplesheet.csv").write_text("\n".join(sheet) + "\n")
    (outdir / "truth.tsv").write_text("\n".join(truth) + "\n")
    return outdir


if __name__ == "__main__":
    simulate(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "data")
