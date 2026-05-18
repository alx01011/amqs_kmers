#!/usr/bin/env python3
"""
evaluate_with_negatives.py — query a trained SLBF against three different
negative-key distributions and report FPR + layer stats for each.

Negative distributions:
  - random      : uniform random uint64s (default SLBF eval)
  - shuffled    : k-mers extracted from a shuffled-FASTA (preserves base composition)
  - cross       : k-mers from a different organism (e.g. yeast when training on chr22)
"""

import argparse
import json
import os
import random
import struct
import sys
import time

# slbf_cpp lives in <repo_root>/src/
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(_REPO_ROOT, "src"))

import torch
from slbf_cpp import SLBF


def read_kmers_binary(path):
    out = []
    with open(path, "rb") as f:
        count = struct.unpack("<Q", f.read(8))[0]
        for _ in range(count):
            out.append(struct.unpack("<Q", f.read(8))[0])
    return out


def gen_random_negatives(positive_set, n, seed=99):
    random.seed(seed)
    negs = []
    while len(negs) < n:
        v = random.getrandbits(64)
        if v not in positive_set:
            negs.append(v)
    return negs


def sample_kmer_negatives(kmer_path, positive_set, n, seed=99):
    """Pull n k-mers from kmer_path that are not in positive_set."""
    random.seed(seed)
    pool = read_kmers_binary(kmer_path)
    random.shuffle(pool)
    negs = []
    for k in pool:
        if k not in positive_set:
            negs.append(k)
            if len(negs) == n:
                break
    return negs


def evaluate(slbf, queries):
    if hasattr(slbf, "reset_stats"):
        slbf.reset_stats()
    t0 = time.time()
    results = slbf.query_batch(queries)
    dt = time.time() - t0
    fp = int(results.sum())
    return {
        "fpr_measured": fp / len(queries),
        "queries_per_second": len(queries) / dt,
        "num_queries": len(queries),
        "false_positives": fp,
        "layer_stats": dict(slbf.stats) if hasattr(slbf, "stats") else None,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--slbf-model", required=True)
    p.add_argument("--positive-kmers", required=True)
    p.add_argument("--random-output", required=True)
    p.add_argument("--shuffled-kmers")
    p.add_argument("--shuffled-output")
    p.add_argument("--cross-kmers")
    p.add_argument("--cross-output")
    p.add_argument("--num-queries", type=int, default=10000)
    p.add_argument("--device", default="auto")
    args = p.parse_args()

    device = "cuda" if (args.device == "auto" and torch.cuda.is_available()) else \
             "cpu" if args.device == "auto" else args.device

    print(f"Loading SLBF model from {args.slbf_model}...", file=sys.stderr)
    slbf = SLBF(device=device)
    slbf.load(args.slbf_model)

    print(f"Loading positive k-mers...", file=sys.stderr)
    positives = read_kmers_binary(args.positive_kmers)
    pos_set = set(positives)
    print(f"  {len(positives):,} positive keys", file=sys.stderr)

    # (a) uniform random negatives
    print(f"\n[a] Uniform-random negatives", file=sys.stderr)
    negs = gen_random_negatives(pos_set, args.num_queries)
    res = evaluate(slbf, negs)
    with open(args.random_output, "w") as f:
        json.dump(res, f, indent=2)
    print(f"    FPR: {res['fpr_measured']:.6f}    QPS: {res['queries_per_second']:.2e}", file=sys.stderr)

    # (b) shuffled DNA negatives
    if args.shuffled_kmers and args.shuffled_output:
        print(f"\n[b] Shuffled-DNA negatives", file=sys.stderr)
        negs = sample_kmer_negatives(args.shuffled_kmers, pos_set, args.num_queries)
        res = evaluate(slbf, negs)
        with open(args.shuffled_output, "w") as f:
            json.dump(res, f, indent=2)
        print(f"    FPR: {res['fpr_measured']:.6f}    QPS: {res['queries_per_second']:.2e}", file=sys.stderr)

    # (c) cross-organism negatives
    if args.cross_kmers and args.cross_output:
        print(f"\n[c] Cross-organism negatives ({args.cross_kmers})", file=sys.stderr)
        negs = sample_kmer_negatives(args.cross_kmers, pos_set, args.num_queries)
        res = evaluate(slbf, negs)
        with open(args.cross_output, "w") as f:
            json.dump(res, f, indent=2)
        print(f"    FPR: {res['fpr_measured']:.6f}    QPS: {res['queries_per_second']:.2e}", file=sys.stderr)


if __name__ == "__main__":
    main()
