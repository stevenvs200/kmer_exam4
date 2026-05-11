#!/usr/bin/env python3
"""
Quick-n-dirty k-mer counter
===========================

Give me a text file with one DNA string per line and a value *k*.
I count every k-mer and record which nucleotide follows it.

Example
-------
python kmer_analyzer.py example/seqs.txt 3 output.txt
"""

import sys
from collections import defaultdict
from typing import Dict


# ── helper stuff ─────────────────────────────────────────────────────────────
def validate_sequence(seq: str, k: int) -> bool:
    """True iff *seq* is ≥ k bases and contains only A/C/G/T."""
    if len(seq) < k:
        return False
    return all(b in "ACGT" for b in seq.upper())


def count_kmers_with_context(seq: str, k: int) -> Dict[str, Dict[str, int]]:
    """
    Return {kmer: {"count": n, "next_chars": {base: freq, …}}, …}.
    Skip the final k-mer (it has no follower).
    """
    table: Dict[str, Dict[str, int]] = defaultdict(
        lambda: {"count": 0, "next_chars": defaultdict(int)}
    )

    seq = seq.upper()
    for i in range(len(seq) - k):
        kmer, nxt = seq[i : i + k], seq[i + k]
        table[kmer]["count"] += 1
        table[kmer]["next_chars"][nxt] += 1

    return table


def merge_tables(dst: Dict[str, Dict[str, int]],
                 src: Dict[str, Dict[str, int]]) -> None:
    """Add stats from *src* into *dst* (in-place)."""
    for kmer, data in src.items():
        dst[kmer]["count"] += data["count"]
        for base, freq in data["next_chars"].items():
            dst[kmer]["next_chars"][base] += freq


def write_results(stats: Dict[str, Dict[str, int]], outfile: str) -> None:
    """Write lines:  kmer total  A:freq C:freq …"""
    with open(outfile, "w") as fh:
        for kmer in sorted(stats):
            nxt_blob = " ".join(
                f"{b}:{stats[kmer]['next_chars'][b]}"
                for b in sorted(stats[kmer]["next_chars"])
            )
            fh.write(f"{kmer} {stats[kmer]['count']} {nxt_blob}\n")


# ── main pipeline ────────────────────────────────────────────────────────────
def analyze_file(seq_file: str, k: int) -> Dict[str, Dict[str, int]]:
    """Aggregate k-mer stats over every line in *seq_file*."""
    bucket: Dict[str, Dict[str, int]] = defaultdict(
        lambda: {"count": 0, "next_chars": defaultdict(int)}
    )

    with open(seq_file) as fh:
        for raw in fh:
            seq = raw.strip()
            if not validate_sequence(seq, k):
                print(f"skip: {seq[:10]}…", file=sys.stderr)
                continue
            merge_tables(bucket, count_kmers_with_context(seq, k))

    return bucket


def main() -> None:
    if len(sys.argv) != 4:
        sys.exit("Usage: python kmer_analyzer.py <sequences.txt> <k> <output.txt>")

    seq_file, k_str, out_file = sys.argv[1:]
    k = int(k_str)

    stats = analyze_file(seq_file, k)
    write_results(stats, out_file)
    print(f"👍  wrote {len(stats)} k-mers → {out_file}")


if __name__ == "__main__":
    main()
