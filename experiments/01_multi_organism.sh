#!/bin/bash
# 01_multi_organism.sh — run the full benchmark on each genome.
#
# Outputs:
#   experiments/results/01_multi_organism/<organism>/benchmark_results.json
#   experiments/results/01_multi_organism/<organism>/slbf_model/results.json

set -e
cd "$(dirname "$0")/.."

OUT_BASE="experiments/results/01_multi_organism"
mkdir -p "$OUT_BASE"

declare -A GENOMES=(
    [ecoli]="real_datasets/ecoli.fa"
    [yeast]="real_datasets/yeast.fa"
    [chr22]="real_datasets/chr22.fa"
)

for name in ecoli yeast chr22; do
    fasta="${GENOMES[$name]}"
    out_dir="$OUT_BASE/$name"

    if [[ -f "$out_dir/benchmark_results.json" && -f "$out_dir/slbf_model/results.json" ]]; then
        echo "  ✓ $name already done; skipping"
        continue
    fi
    if [[ ! -f "$fasta" ]]; then
        echo "  ! $fasta missing; run experiments/00_setup.sh first"
        continue
    fi

    echo "[01] $name ($fasta) -> $out_dir"
    ./benchmark_all_filters.sh --input "$fasta" --k 21 --output-dir "$out_dir"
done

echo "[01] Aggregating summary..."
python3 - "$OUT_BASE" <<'PYTHON_EOF'
import json, os, sys

base = sys.argv[1]
print(f"\n=== Multi-organism summary ===")
print(f"{'Organism':<10} {'Filter':<10} {'Bits/Key':>9} {'FPR target':>12} {'FPR actual':>12} {'Q/sec':>10}")
print("-" * 70)

for org in sorted(os.listdir(base)):
    org_path = os.path.join(base, org)
    if not os.path.isdir(org_path):
        continue
    bench = os.path.join(org_path, "benchmark_results.json")
    if os.path.exists(bench):
        with open(bench) as f:
            for r in json.load(f):
                print(f"{org:<10} {r['filter']:<10} {r['bits_per_kmer']:>9.2f} "
                      f"{r['fpr_target']:>12.2e} {r['fpr_measured']:>12.2e} "
                      f"{r['queries_per_second']:>10.2e}")
    slbf = os.path.join(org_path, "slbf_model", "results.json")
    if os.path.exists(slbf):
        with open(slbf) as f:
            r = json.load(f)
        print(f"{org:<10} {'slbf':<10} {'N/A':>9} "
              f"{r['initial_fpr']:>12.2e} {r['fpr_measured']:>12.2e} "
              f"{r['queries_per_second']:>10.2e}")
    print()
PYTHON_EOF
