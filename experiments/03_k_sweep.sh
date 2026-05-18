#!/bin/bash
# 03_k_sweep.sh — vary k for chr22 and compare filters at each k.

set -e
cd "$(dirname "$0")/.."

OUT_BASE="experiments/results/03_k_sweep"
mkdir -p "$OUT_BASE"

if [[ ! -f real_datasets/chr22.fa ]]; then
    echo "  ! chr22.fa missing; run experiments/00_setup.sh first"
    exit 1
fi

for k in 15 21 31 51; do
    out_dir="$OUT_BASE/k${k}"
    if [[ -f "$out_dir/benchmark_results.json" && -d "$out_dir/slbf_model" ]]; then
        echo "  ✓ k=$k already done; skipping"
        continue
    fi
    echo "[03] k=$k"
    ./benchmark_all_filters.sh --input real_datasets/chr22.fa --k "$k" --output-dir "$out_dir"
done

echo "[03] Aggregating..."
python3 - "$OUT_BASE" <<'PYTHON_EOF'
import json, os, sys
base = sys.argv[1]
print(f"\n=== k-value sweep summary (chr22) ===")
print(f"{'k':>3} {'Filter':<10} {'|S|':>12} {'Bits/Key':>9} {'FPR':>12} {'QPS':>10}")
print("-" * 70)
for k_dir in sorted(os.listdir(base)):
    k = k_dir.replace("k", "")
    bench = os.path.join(base, k_dir, "benchmark_results.json")
    if os.path.exists(bench):
        with open(bench) as f:
            results = json.load(f)
        for r in results:
            n_keys = ""  # not in benchmark JSON; report later if needed
            print(f"{k:>3} {r['filter']:<10} {'':>12} {r['bits_per_kmer']:>9.2f} "
                  f"{r['fpr_measured']:>12.2e} {r['queries_per_second']:>10.2e}")
    slbf = os.path.join(base, k_dir, "slbf_model", "results.json")
    if os.path.exists(slbf):
        with open(slbf) as f:
            r = json.load(f)
        print(f"{k:>3} {'slbf':<10} {r['positive_keys']:>12,} {'N/A':>9} "
              f"{r['fpr_measured']:>12.2e} {r['queries_per_second']:>10.2e}")
    print()
PYTHON_EOF
