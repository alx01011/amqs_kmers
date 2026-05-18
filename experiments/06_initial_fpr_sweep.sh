#!/bin/bash
# 06_initial_fpr_sweep.sh — vary the initial Bloom filter's target FPR for SLBF
# on chr22 and observe the resulting layer breakdown + total FPR.
#
# Empirically traces the sandwich-optimal split predicted by Mitzenmacher (2018).

set -e
cd "$(dirname "$0")/.."

OUT_BASE="experiments/results/06_initial_fpr_sweep"
mkdir -p "$OUT_BASE"

if [[ ! -f real_datasets/chr22.fa ]]; then
    echo "  ! chr22.fa missing; run experiments/00_setup.sh first"
    exit 1
fi

CHR22_KMERS="experiments/results/01_multi_organism/chr22/kmers_k21.bin"
if [[ ! -f "$CHR22_KMERS" ]]; then
    echo "  ! Need chr22 k-mers from experiment 01; run that first."
    exit 1
fi

for fpr in 0.01 0.05 0.1 0.25 0.5 1.0; do
    tag="fpr$(echo "$fpr" | tr '.' '_')"
    out_dir="$OUT_BASE/$tag"
    if [[ -d "$out_dir/slbf_model" && -f "$out_dir/slbf_model/results.json" ]]; then
        echo "  ✓ initial_fpr=$fpr already done"
        continue
    fi
    echo "[06] initial_fpr=$fpr"
    ./benchmark_all_filters.sh \
        --input "$CHR22_KMERS" \
        --output-dir "$out_dir" \
        --initial-fpr "$fpr"
done

echo
echo "[06] Initial-FPR sweep summary (chr22, 10K negative queries):"
echo
printf "%-12s %-12s %-12s %-12s %-12s %-12s\n" \
    "initial_fpr" "total_FPR" "init_reject" "nn_yes" "nn_no" "qps"
printf "%s\n" "------------ ------------ ------------ ------------ ------------ ------------"

for fpr in 0.01 0.05 0.1 0.25 0.5 1.0; do
    tag="fpr$(echo "$fpr" | tr '.' '_')"
    f="$OUT_BASE/$tag/slbf_model/results.json"
    [[ -f "$f" ]] || continue
    python3 -c "
import json
r = json.load(open('$f'))
neg = r.get('layer_stats_negative', {}) or {}
n = neg.get('total_queries', 1) or 1
init_pct = neg.get('initial_rejected', 0) / n * 100
nn_yes_pct = neg.get('nn_decided_yes', 0) / n * 100
nn_no_pct = neg.get('nn_decided_no', 0) / n * 100
print(f\"{$fpr:<12} {r['fpr_measured']:<12.4f} {init_pct:<12.2f} {nn_yes_pct:<12.2f} {nn_no_pct:<12.2f} {r['queries_per_second']:<12.2e}\")
"
done
