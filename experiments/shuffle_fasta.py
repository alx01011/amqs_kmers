#!/usr/bin/env python3
"""
shuffle_fasta.py — Fisher-Yates shuffle of a FASTA file, preserving base composition.

Reads sequences from --input, concatenates them, shuffles all bases uniformly at random
(preserving exact base counts), and emits a single shuffled sequence as --output.

This produces "biologically random" negatives: same GC%, same base counts as the source,
but no long-range biological structure (codon usage, motifs, etc. destroyed).
"""

import argparse
import random
import sys


def read_fasta(path):
    seqs = []
    with open(path) as f:
        cur = []
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                    cur = []
            else:
                cur.append(line.upper())
        if cur:
            seqs.append("".join(cur))
    return seqs


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, help="Source FASTA")
    p.add_argument("--output", required=True, help="Output shuffled FASTA")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--line-width", type=int, default=80)
    args = p.parse_args()

    random.seed(args.seed)

    print(f"Reading {args.input}...", file=sys.stderr)
    seqs = read_fasta(args.input)
    concat = "".join(seqs)
    # Drop any ambiguous bases (N, etc.) since downstream k-mer extraction does too
    bases = [b for b in concat if b in "ACGT"]
    n = len(bases)
    print(f"  {n:,} valid bases (A/C/G/T)", file=sys.stderr)

    print("Shuffling...", file=sys.stderr)
    random.shuffle(bases)

    print(f"Writing {args.output}...", file=sys.stderr)
    with open(args.output, "w") as f:
        f.write(">shuffled_seq\n")
        for i in range(0, n, args.line_width):
            f.write("".join(bases[i:i + args.line_width]))
            f.write("\n")
    print("Done.", file=sys.stderr)


if __name__ == "__main__":
    main()
