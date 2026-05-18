#!/usr/bin/env python3
"""Train and evaluate Sandwiched Learned Bloom Filter."""

import argparse
import sys
import struct
import random
import json
import time

def _import_slbf(use_cpp: bool):
    if use_cpp:
        try:
            from slbf_cpp import SLBF as _SLBF
            print("Using SLBF with C++ Bloom filters (slbf_cpp)", file=sys.stderr)
            return _SLBF
        except ImportError as e:
            print(f"C++ bindings not available ({e}), falling back to pure Python",
                  file=sys.stderr)
    from slbf import SLBF as _SLBF
    return _SLBF


def read_kmers_binary(path: str) -> list:
    """Read k-mers from binary file."""
    kmers = []
    with open(path, "rb") as f:
        count_bytes = f.read(8)
        if len(count_bytes) < 8:
            return kmers
        count = struct.unpack("<Q", count_bytes)[0]
        for _ in range(count):
            kmer_bytes = f.read(8)
            if len(kmer_bytes) < 8:
                break
            kmer = struct.unpack("<Q", kmer_bytes)[0]
            kmers.append(kmer)
    return kmers


def generate_non_members(keys_set: set, n: int, seed: int = 42) -> list:
    """Generate random non-member keys."""
    random.seed(seed)
    non_members = []
    while len(non_members) < n:
        val = random.getrandbits(64)
        if val not in keys_set:
            non_members.append(val)
    return non_members


def main():
    parser = argparse.ArgumentParser(description="Train Sandwiched Learned Bloom Filter")
    parser.add_argument("--kmers", required=True, help="Path to binary k-mers file")
    parser.add_argument("--output", required=True, help="Output directory for trained model")
    parser.add_argument("--threshold", type=float, default=0.5, help="Oracle decision threshold")
    parser.add_argument("--initial-fpr", type=float, default=0.01, help="Initial filter FPR")
    parser.add_argument("--backup-fpr", type=float, default=0.01, help="Backup filter FPR")
    parser.add_argument("--num-queries", type=int, default=10000, help="Number of queries for FPR test")
    parser.add_argument("--device", default="auto", help="Device: 'cuda', 'cpu', or 'auto' (default: auto)")
    parser.add_argument("--max-train-samples", type=int, default=1_000_000,
                       help="Max training samples per class (prevents OOM on huge datasets)")
    parser.add_argument("--use-cpp-bloom", action="store_true", default=True,
                       help="Use C++ Bloom filters via pybind11 (default: True)")
    parser.add_argument("--no-cpp-bloom", dest="use_cpp_bloom", action="store_false",
                       help="Use pure-Python Bloom filters")
    parser.add_argument("--negatives-file", default=None,
                       help="Optional binary k-mer file to draw training negatives from "
                            "(e.g. shuffled DNA). If unset, uses uniform-random uint64s.")

    args = parser.parse_args()

    # Auto-detect device
    import torch
    if args.device == "auto":
        device = "cuda" if torch.cuda.is_available() else "cpu"
    else:
        device = args.device

    # Test GPU compatibility, fallback to CPU if needed
    if device == "cuda":
        try:
            test_tensor = torch.zeros(10).to("cuda")
            _ = test_tensor.relu()  # Test a kernel
            print(f"Using device: cuda (GPU)", file=sys.stderr)
            print(f"GPU: {torch.cuda.get_device_name(0)}", file=sys.stderr)
            print(f"GPU Memory: {torch.cuda.get_device_properties(0).total_memory / 1e9:.1f} GB", file=sys.stderr)
        except RuntimeError as e:
            print(f"GPU incompatible, falling back to CPU", file=sys.stderr)
            print(f"(RTX 5070 requires PyTorch with CUDA 12.4+)", file=sys.stderr)
            device = "cpu"
            print(f"Using device: cpu", file=sys.stderr)
    else:
        print(f"Using device: cpu", file=sys.stderr)
    print()

    print("Loading k-mers...", file=sys.stderr)
    positive_keys = read_kmers_binary(args.kmers)

    if not positive_keys:
        print("Error: No k-mers loaded", file=sys.stderr)
        return 1

    print(f"Loaded {len(positive_keys)} k-mers", file=sys.stderr)

    keys_set = set(positive_keys)
    n_negative = min(len(positive_keys), args.max_train_samples)

    # Build the training negative pool.
    if args.negatives_file:
        # Sample from a precomputed k-mer file
        print(f"Loading negatives from {args.negatives_file}...", file=sys.stderr)
        pool = read_kmers_binary(args.negatives_file)
        # Drop any pool entries that collide with the positive set
        pool = [k for k in pool if k not in keys_set]
        if len(pool) < n_negative:
            print(f"  Warning: negatives pool has only {len(pool)} non-overlapping entries "
                  f"(< requested {n_negative}); using all of them.", file=sys.stderr)
            negative_keys_train = pool
        else:
            random.seed(42)
            negative_keys_train = random.sample(pool, n_negative)
        negatives_source = f"file:{args.negatives_file}"
        print(f"Using {len(negative_keys_train):,} negatives from {args.negatives_file} "
              f"(biologically-plausible)", file=sys.stderr)
    else:
        # Default uniform-random 64-bit non-members
        print("Generating uniform-random negative keys for training...", file=sys.stderr)
        negative_keys_train = generate_non_members(keys_set, n_negative, seed=42)
        negatives_source = "uniform_random_uint64"
        print(f"Generated {len(negative_keys_train):,} uniform-random negatives", file=sys.stderr)

    # Pick SLBF implementation (C++ Bloom backend or pure Python)
    SLBF = _import_slbf(args.use_cpp_bloom)

    # Train SLBF
    print("Training SLBF...", file=sys.stderr)
    slbf = SLBF(initial_fpr=args.initial_fpr, backup_fpr=args.backup_fpr, device=device)

    start_time = time.time()
    slbf.train(
        positive_keys=positive_keys,
        negative_keys=negative_keys_train,
        threshold=args.threshold,
        max_train_samples=args.max_train_samples,
    )
    train_time = time.time() - start_time
    print(f"Training completed in {train_time:.2f}s\n", file=sys.stderr)

    # Evaluate. Test membership (batched for GPU speed)
    print("Testing membership on positive keys...", file=sys.stderr)
    test_keys = positive_keys[:min(1000, len(positive_keys))]
    if hasattr(slbf, "reset_stats"):
        slbf.reset_stats()
    results = slbf.query_batch(test_keys)
    correct = int(results.sum())
    sensitivity = correct / len(test_keys)
    print(f"Sensitivity (on first 1000): {sensitivity:.4f}", file=sys.stderr)
    if hasattr(slbf, "get_stats_summary"):
        print("Layer breakdown (positive queries):", file=sys.stderr)
        print(slbf.get_stats_summary(), file=sys.stderr)
    pos_stats = dict(slbf.stats) if hasattr(slbf, "stats") else None

    # Evaluate false positive rate (batched)
    print("\nTesting false positive rate...", file=sys.stderr)
    negative_keys_test = generate_non_members(keys_set, args.num_queries, seed=99)

    if hasattr(slbf, "reset_stats"):
        slbf.reset_stats()
    start_time = time.time()
    fp_results = slbf.query_batch(negative_keys_test)
    query_time = time.time() - start_time
    fp_count = int(fp_results.sum())

    fpr = fp_count / len(negative_keys_test)
    qps = len(negative_keys_test) / query_time

    if hasattr(slbf, "get_stats_summary"):
        print("Layer breakdown (negative queries):", file=sys.stderr)
        print(slbf.get_stats_summary(), file=sys.stderr)
    neg_stats = dict(slbf.stats) if hasattr(slbf, "stats") else None

    print(f"False positive rate: {fpr:.6f}", file=sys.stderr)
    print(f"Queries/sec: {qps:.2e}", file=sys.stderr)

    # Save results
    print(f"\nSaving model to {args.output}...", file=sys.stderr)
    slbf.save(args.output)

    results = {
        "positive_keys": len(positive_keys),
        "train_time_s": train_time,
        "sensitivity": sensitivity,
        "fpr_measured": fpr,
        "queries_per_second": qps,
        "num_queries": args.num_queries,
        "threshold": args.threshold,
        "initial_fpr": args.initial_fpr,
        "backup_fpr": args.backup_fpr,
        "training_negatives_source": negatives_source,
        "layer_stats_positive": pos_stats,
        "layer_stats_negative": neg_stats,
    }

    with open(f"{args.output}/results.json", "w") as f:
        json.dump(results, f, indent=2)

    print("Done!", file=sys.stderr)
    print(json.dumps(results, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
