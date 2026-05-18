#!/usr/bin/env python3
"""
evaluate_oracle_only.py — evaluate the SLBF's neural oracle in isolation
(skip initial Bloom and backup). Reports sensitivity / FNR / FPR across
multiple negative distributions.

The point: a trained oracle alone may have nonzero FNR (breaking the AMQ
no-false-negatives contract). And on biologically-plausible negatives the
oracle's FPR may be much higher than on uniform-random negatives, exposing
that it learned "DNA-ness" rather than the specific positive set.
"""

import argparse
import json
import os
import random
import struct
import sys

# slbf_cpp lives in <repo_root>/src/
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(_REPO_ROOT, "src"))

import numpy as np
import torch
from slbf_cpp import SLBF


def read_kmers_binary(path):
    out = []
    with open(path, "rb") as f:
        count = struct.unpack("<Q", f.read(8))[0]
        for _ in range(count):
            out.append(struct.unpack("<Q", f.read(8))[0])
    return out


def oracle_predict_batch(slbf, keys, batch_size=4096):
    """Run only the NN oracle (no Bloom layers). Returns a numpy bool array."""
    X = slbf._keys_to_features_batch(keys)
    X_t = torch.from_numpy(X).to(slbf.device)
    slbf.oracle.eval()
    preds = []
    with torch.no_grad():
        for i in range(0, len(X_t), batch_size):
            bp = slbf.oracle(X_t[i:i + batch_size])
            preds.append(bp.cpu().numpy().flatten())
    return np.concatenate(preds) >= slbf.oracle_threshold


def sample_kmer_negatives(kmer_path, positive_set, n, seed=99):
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


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--slbf-model", required=True)
    p.add_argument("--positive-kmers", required=True)
    p.add_argument("--shuffled-kmers", help="K-mers extracted from shuffled FASTA")
    p.add_argument("--cross-kmers", help="K-mers from a different organism")
    p.add_argument("--num-positive", type=int, default=10000)
    p.add_argument("--num-negative", type=int, default=10000)
    p.add_argument("--output", required=True)
    p.add_argument("--device", default="auto")
    args = p.parse_args()

    device = "cuda" if (args.device == "auto" and torch.cuda.is_available()) else \
             "cpu" if args.device == "auto" else args.device

    print(f"Loading SLBF model...", file=sys.stderr)
    slbf = SLBF(device=device)
    slbf.load(args.slbf_model)

    print(f"Loading positives...", file=sys.stderr)
    positives = read_kmers_binary(args.positive_kmers)
    pos_set = set(positives)

    # Sample positives (for FNR / sensitivity)
    random.seed(123)
    pos_sample = random.sample(positives, min(args.num_positive, len(positives)))

    print(f"Querying oracle on {len(pos_sample):,} positives...", file=sys.stderr)
    pos_preds = oracle_predict_batch(slbf, pos_sample)
    sensitivity = float(pos_preds.mean())
    fnr = 1.0 - sensitivity

    result = {
        "num_positive": len(pos_sample),
        "num_negative": args.num_negative,
        "sensitivity": sensitivity,
        "fnr": fnr,
        "false_negatives": int((~pos_preds).sum()),
        "by_negative_distribution": {},
    }

    # ─── (a) Uniform random negatives ──────────────────────────────
    print(f"\n[a] Uniform-random negatives", file=sys.stderr)
    random.seed(456)
    neg_random = []
    while len(neg_random) < args.num_negative:
        v = random.getrandbits(64)
        if v not in pos_set:
            neg_random.append(v)
    preds = oracle_predict_batch(slbf, neg_random)
    fpr_random = float(preds.mean())
    result["by_negative_distribution"]["uniform_random"] = {
        "fpr": fpr_random,
        "false_positives": int(preds.sum()),
        "num_negative": len(neg_random),
    }
    print(f"    Oracle FPR (random):           {fpr_random:.4f}", file=sys.stderr)

    # ─── (b) Shuffled-DNA negatives ────────────────────────────────
    if args.shuffled_kmers:
        print(f"\n[b] Shuffled-DNA negatives", file=sys.stderr)
        neg_shuf = sample_kmer_negatives(args.shuffled_kmers, pos_set, args.num_negative)
        preds = oracle_predict_batch(slbf, neg_shuf)
        fpr_shuf = float(preds.mean())
        result["by_negative_distribution"]["shuffled_dna"] = {
            "fpr": fpr_shuf,
            "false_positives": int(preds.sum()),
            "num_negative": len(neg_shuf),
        }
        print(f"    Oracle FPR (shuffled DNA):     {fpr_shuf:.4f}", file=sys.stderr)

    # ─── (c) Cross-organism negatives ──────────────────────────────
    if args.cross_kmers:
        print(f"\n[c] Cross-organism negatives ({args.cross_kmers})", file=sys.stderr)
        neg_cross = sample_kmer_negatives(args.cross_kmers, pos_set, args.num_negative)
        preds = oracle_predict_batch(slbf, neg_cross)
        fpr_cross = float(preds.mean())
        result["by_negative_distribution"]["cross_organism"] = {
            "fpr": fpr_cross,
            "false_positives": int(preds.sum()),
            "num_negative": len(neg_cross),
        }
        print(f"    Oracle FPR (cross-organism):   {fpr_cross:.4f}", file=sys.stderr)

    # Back-compat fields for the random distribution (old report.json shape)
    result["fpr"] = result["by_negative_distribution"]["uniform_random"]["fpr"]
    result["false_positives"] = result["by_negative_distribution"]["uniform_random"]["false_positives"]

    with open(args.output, "w") as f:
        json.dump(result, f, indent=2)
    print()
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
