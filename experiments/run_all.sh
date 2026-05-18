#!/bin/bash
# run_all.sh — master orchestrator for the final-report experiments.
#
# Runs experiments #1-#6 from the report's experimental setup:
#   1. Multi-organism comparison
#   2. Realistic-negatives (shuffled DNA vs uniform random)
#   3. k-value sweep
#   4. Cache behavior
#   5. Oracle-only baseline
#   6. Initial Bloom FPR sweep
#
# Idempotent: each sub-experiment skips work whose output already exists.
# Run from repo root:  ./experiments/run_all.sh

set -e

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$REPO_ROOT"

# Sanity: make sure the C++ binary is built
if [[ ! -x ./genomic_kmer ]]; then
    if [[ -x ./build/genomic_kmer ]]; then
        ln -sf build/genomic_kmer genomic_kmer
    else
        echo "Error: ./genomic_kmer not found. Build first with: cmake -S . -B build && cmake --build build"
        exit 1
    fi
fi

mkdir -p experiments/results

run_step() {
    local n="$1" name="$2" script="$3"
    echo
    echo "========================================================"
    echo "  Experiment $n: $name"
    echo "========================================================"
    if [[ -x "$script" ]]; then
        bash "$script"
    else
        echo "  (skipping; script not found or not executable: $script)"
    fi
}

run_step 0 "Setup (datasets, dirs)"            experiments/00_setup.sh
run_step 1 "Multi-organism comparison"         experiments/01_multi_organism.sh
run_step 2 "Realistic-negatives evaluation"    experiments/02_negatives.sh
run_step 3 "k-value sweep"                     experiments/03_k_sweep.sh
run_step 4 "Cache behavior"                    experiments/04_cache.sh
run_step 5 "Oracle-only baseline"              experiments/05_oracle_only.sh
run_step 6 "Initial Bloom FPR sweep"           experiments/06_initial_fpr_sweep.sh

echo
echo "========================================================"
echo "  All experiments complete."
echo "  Results: experiments/results/"
echo "========================================================"
