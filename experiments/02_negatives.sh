#!/bin/bash
# 02_negatives.sh — compare SLBF performance under different negative distributions.
#
# Trains SLBF on chr22 positives, then evaluates FPR / layer breakdown using:
#   (a) uniform-random 64-bit non-members (default — done in experiment 01)
#   (b) k-mers from a Fisher-Yates shuffle of chr22 (preserves base composition)
#   (c) k-mers from yeast (cross-organism, different GC profile)

set -e
cd "$(dirname "$0")/.."

OUT_BASE="experiments/results/02_negatives"
mkdir -p "$OUT_BASE"

CHR22_KMERS="experiments/results/01_multi_organism/chr22/kmers_k21.bin"
if [[ ! -f "$CHR22_KMERS" ]]; then
    echo "  ! Need chr22 k-mers from experiment 01; run that first."
    exit 1
fi

# (b) Build shuffled-chr22 negatives
SHUFFLED_FASTA="$OUT_BASE/chr22_shuffled.fa"
SHUFFLED_KMERS="$OUT_BASE/chr22_shuffled_k21.bin"
if [[ ! -f "$SHUFFLED_KMERS" ]]; then
    echo "[02] Building shuffled-chr22 negatives..."
    if [[ ! -f "$SHUFFLED_FASTA" ]]; then
        python3 experiments/shuffle_fasta.py --input real_datasets/chr22.fa --output "$SHUFFLED_FASTA"
    fi
    ./genomic_kmer build-kmers --input "$SHUFFLED_FASTA" --k 21 --output "$SHUFFLED_KMERS"
fi

# (c) Cross-organism negatives: yeast k-mers
YEAST_KMERS="experiments/results/01_multi_organism/yeast/kmers_k21.bin"
if [[ ! -f "$YEAST_KMERS" ]]; then
    echo "  ! Need yeast k-mers; run experiment 01 first."
fi

# Train SLBF on chr22 positives, evaluate on each negative distribution.
# We reuse the trained chr22 SLBF model from experiment 01 if present.
SLBF_MODEL="experiments/results/01_multi_organism/chr22/slbf_model"

if [[ ! -d "$SLBF_MODEL" ]]; then
    echo "  ! Need trained SLBF model from experiment 01."
    exit 1
fi

# Drive an evaluation script that loads the SLBF model and queries different negatives
python3 experiments/evaluate_with_negatives.py \
    --slbf-model "$SLBF_MODEL" \
    --positive-kmers "$CHR22_KMERS" \
    --random-output "$OUT_BASE/results_random.json" \
    --shuffled-kmers "$SHUFFLED_KMERS" \
    --shuffled-output "$OUT_BASE/results_shuffled.json" \
    --cross-kmers "$YEAST_KMERS" \
    --cross-output "$OUT_BASE/results_cross_yeast.json" \
    --num-queries 10000

echo "[02] Summary:"
for kind in random shuffled cross_yeast; do
    f="$OUT_BASE/results_$kind.json"
    if [[ -f "$f" ]]; then
        echo "  $kind:"
        python3 -c "import json; r=json.load(open('$f')); print(f\"    FPR: {r['fpr_measured']:.4f}    queries/s: {r['queries_per_second']:.2e}\"); print('   ', r.get('layer_stats', '(no stats)'))"
    fi
done
