#!/bin/bash
# 05_oracle_only.sh — evaluate just the neural-network oracle, without the
# initial Bloom filter and without the backup. Reports FPR and FNR.
#
# Motivates the need for the sandwich: the oracle alone has nonzero FNR,
# which breaks the AMQ contract.

set -e
cd "$(dirname "$0")/.."

OUT_BASE="experiments/results/05_oracle_only"
mkdir -p "$OUT_BASE"

SLBF_MODEL="experiments/results/01_multi_organism/chr22/slbf_model"
CHR22_KMERS="experiments/results/01_multi_organism/chr22/kmers_k21.bin"

if [[ ! -d "$SLBF_MODEL" || ! -f "$CHR22_KMERS" ]]; then
    echo "  ! Need chr22 SLBF model and k-mers; run experiment 01 first."
    exit 1
fi

OUT="$OUT_BASE/oracle_only.json"

# Optional alternative negative distributions (built by experiment 02 / 01)
SHUFFLED_KMERS="experiments/results/02_negatives/chr22_shuffled_k21.bin"
CROSS_KMERS="experiments/results/01_multi_organism/yeast/kmers_k21.bin"

extra_args=()
[[ -f "$SHUFFLED_KMERS" ]] && extra_args+=(--shuffled-kmers "$SHUFFLED_KMERS")
[[ -f "$CROSS_KMERS"    ]] && extra_args+=(--cross-kmers    "$CROSS_KMERS")

if [[ -f "$OUT" ]] && python3 -c "import json,sys; r=json.load(open('$OUT')); sys.exit(0 if 'by_negative_distribution' in r else 1)" 2>/dev/null; then
    echo "  ✓ Already evaluated (includes alt negative distributions)"
else
    python3 experiments/evaluate_oracle_only.py \
        --slbf-model "$SLBF_MODEL" \
        --positive-kmers "$CHR22_KMERS" \
        --num-positive 10000 \
        --num-negative 10000 \
        "${extra_args[@]}" \
        --output "$OUT"
fi

echo "[05] Oracle-only summary:"
python3 -c "
import json
r = json.load(open('$OUT'))
print(f\"  Sensitivity (positive recall):     {r['sensitivity']:.4f}\")
print(f\"  FNR (false negatives on real keys): {r['fnr']:.4f}\")
print()
print(f\"  Oracle FPR by negative distribution:\")
for k, v in r.get('by_negative_distribution', {}).items():
    label = k.replace('_', ' ')
    print(f\"    {label:<22} FPR = {v['fpr']:.4f}   ({v['false_positives']:,}/{v['num_negative']:,})\")
"
