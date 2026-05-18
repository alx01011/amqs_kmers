#!/usr/bin/env python3
"""
Generate synthetic FASTA files with random DNA sequences.
Useful for benchmarking at various dataset sizes.
"""

import random
import argparse
import sys

def generate_fasta(output_file, num_sequences, seq_length, seed=42):
    """
    Generate a FASTA file with random DNA sequences.

    Args:
        output_file: Path to output FASTA file
        num_sequences: Number of sequences to generate
        seq_length: Length of each sequence (or "random" for 100-10000 bp)
        seed: Random seed for reproducibility
    """
    random.seed(seed)

    dna_bases = "ACGT"

    try:
        with open(output_file, 'w') as f:
            for i in range(num_sequences):
                # Sequence ID and description
                f.write(f">seq_{i:08d} synthetic_sequence\n")

                # Generate sequence
                if seq_length == "random":
                    length = random.randint(100, 10000)
                else:
                    length = int(seq_length)

                seq = "".join(random.choice(dna_bases) for _ in range(length))

                # Write sequence in 80-char lines (FASTA standard)
                for j in range(0, len(seq), 80):
                    f.write(seq[j:j+80] + "\n")

                if (i + 1) % 1000 == 0:
                    print(f"  Generated {i + 1}/{num_sequences} sequences...", file=sys.stderr)

        print(f"Generated {num_sequences} sequences -> {output_file}", file=sys.stderr)
        return True
    except Exception as e:
        print(f"Error writing FASTA file: {e}", file=sys.stderr)
        return False


def main():
    parser = argparse.ArgumentParser(
        description="Generate synthetic FASTA files for benchmarking",
        epilog="Examples:\n"
               "  python generate_synthetic_fasta.py --output small.fa --sequences 1000 --length 500\n"
               "  python generate_synthetic_fasta.py --output medium.fa --sequences 100000 --length random\n"
               "  python generate_synthetic_fasta.py --output large.fa --sequences 1000000 --length 1000",
        formatter_class=argparse.RawDescriptionHelpFormatter
    )

    parser.add_argument("--output", "-o", required=True,
                       help="Output FASTA file path")
    parser.add_argument("--sequences", "-s", type=int, default=10000,
                       help="Number of sequences to generate (default: 10000)")
    parser.add_argument("--length", "-l", default="1000",
                       help="Sequence length: integer or 'random' for 100-10000bp (default: 1000)")
    parser.add_argument("--seed", type=int, default=42,
                       help="Random seed for reproducibility (default: 42)")

    args = parser.parse_args()

    if args.length != "random":
        try:
            int(args.length)
        except ValueError:
            print(f"Error: --length must be an integer or 'random', got '{args.length}'", file=sys.stderr)
            sys.exit(1)

    print(f"Generating synthetic FASTA:", file=sys.stderr)
    print(f"  Sequences: {args.sequences:,}", file=sys.stderr)
    print(f"  Length: {args.length}", file=sys.stderr)
    print(f"  Output: {args.output}", file=sys.stderr)

    if generate_fasta(args.output, args.sequences, args.length, args.seed):
        sys.exit(0)
    else:
        sys.exit(1)


if __name__ == "__main__":
    main()
