#!/bin/bash
# run_iso_bloom.sh — build a Bloom filter sized to match the shuffled-trained
# SLBF's total memory footprint (~45.1 MB) and measure its FPR on the same
# three negative distributions used in experiments 02 and 05.
#
# Outputs measured FPRs to experiments/results/07_hard_negatives/iso_bloom/.

set -e
cd "$(dirname "$0")/.."

OUT="experiments/results/07_hard_negatives/iso_bloom"
mkdir -p "$OUT"

CHR22_KMERS="experiments/results/01_multi_organism/chr22/kmers_k21.bin"
SHUFFLED_KMERS="experiments/results/02_negatives/chr22_shuffled_k21.bin"
YEAST_KMERS="experiments/results/01_multi_organism/yeast/kmers_k21.bin"

for f in "$CHR22_KMERS" "$SHUFFLED_KMERS" "$YEAST_KMERS"; do
    if [[ ! -f "$f" ]]; then echo "Missing $f; run experiment 01 (and 02) first." >&2; exit 1; fi
done

# Target FPR chosen so optimal Bloom sizes to ~11.74 bits/key ≈ 45.1 MB on 30.74M keys.
# bits_per_key = -ln(eps) / (ln 2)^2  =>  eps = exp(-11.74 * (ln 2)^2) ≈ 0.00355.
TARGET_FPR=0.00355

echo "[iso-bloom] Building Bloom at --fpr $TARGET_FPR..."
./genomic_kmer build-filter \
    --input "$CHR22_KMERS" \
    --type bloom \
    --output "$OUT/iso_bloom.bin" \
    --fpr "$TARGET_FPR"

SIZE=$(stat -c%s "$OUT/iso_bloom.bin")
SIZE_MB=$(awk -v s="$SIZE" 'BEGIN { printf "%.2f", s/1024/1024 }')
echo "[iso-bloom] Filter size: $SIZE bytes ($SIZE_MB MB)"

# ---------------------------------------------------------------------------
# Generate query files using the same seeds as evaluate_with_negatives.py so
# the iso-Bloom is queried against the *exact* same negatives the SLBF saw.
# ---------------------------------------------------------------------------
echo "[iso-bloom] Generating query files..."

python3 - "$CHR22_KMERS" "$SHUFFLED_KMERS" "$YEAST_KMERS" "$OUT" <<'PYTHON_EOF'
import struct, random, sys

def read_kmers(path):
    kmers = []
    with open(path, "rb") as f:
        n = struct.unpack("<Q", f.read(8))[0]
        for _ in range(n):
            kmers.append(struct.unpack("<Q", f.read(8))[0])
    return kmers

def gen_random(pos_set, n, seed=99):
    random.seed(seed)
    out = []
    while len(out) < n:
        v = random.getrandbits(64)
        if v not in pos_set:
            out.append(v)
    return out

def sample_kmers(path, pos_set, n, seed=99):
    random.seed(seed)
    pool = read_kmers(path)
    random.shuffle(pool)
    out = []
    for k in pool:
        if k not in pos_set:
            out.append(k)
            if len(out) == n:
                break
    return out

chr22_path, shuf_path, yeast_path, out_dir = sys.argv[1:5]
print(f"Loading positives from {chr22_path}...", file=sys.stderr)
positives = read_kmers(chr22_path)
pos_set = set(positives)
print(f"  {len(positives):,} positives", file=sys.stderr)

print("Generating uniform-random negatives...", file=sys.stderr)
rand_negs = gen_random(pos_set, 10000)

print("Sampling shuffled-chr22 negatives...", file=sys.stderr)
shuf_negs = sample_kmers(shuf_path, pos_set, 10000)

print("Sampling yeast negatives...", file=sys.stderr)
yeast_negs = sample_kmers(yeast_path, pos_set, 10000)

for name, negs in [("random", rand_negs), ("shuffled", shuf_negs), ("yeast", yeast_negs)]:
    path = f"{out_dir}/queries_{name}.txt"
    with open(path, "w") as f:
        for v in negs:
            f.write(f"{v}\n")
    print(f"  wrote {len(negs):,} -> {path}", file=sys.stderr)
PYTHON_EOF

# ---------------------------------------------------------------------------
# Query the iso-Bloom against each negative distribution.
# ---------------------------------------------------------------------------
echo
echo "[iso-bloom] Measuring FPR on each distribution..."
RESULTS_FILE="$OUT/results.json"
echo "{" > "$RESULTS_FILE"
echo "  \"filter_size_bytes\": $SIZE," >> "$RESULTS_FILE"
echo "  \"filter_size_mb\": $SIZE_MB," >> "$RESULTS_FILE"
echo "  \"target_fpr\": $TARGET_FPR," >> "$RESULTS_FILE"

first=1
for kind in random shuffled yeast; do
    OUTPUT=$(./genomic_kmer query-filter \
        --filter "$OUT/iso_bloom.bin" \
        --type bloom \
        --queries "$OUT/queries_$kind.txt")
    # Parse "N/M queries returned positive"
    HITS=$(echo "$OUTPUT" | grep -oE '^[0-9]+')
    TOTAL=$(echo "$OUTPUT" | grep -oE '/[0-9]+' | tr -d '/')
    FPR=$(awk -v h="$HITS" -v t="$TOTAL" 'BEGIN { printf "%.6f", h/t }')
    printf "  %-10s %5d / %5d false positives  (FPR = %.4f%%)\n" "$kind" "$HITS" "$TOTAL" "$(awk -v h="$HITS" -v t="$TOTAL" 'BEGIN { printf "%.4f", 100*h/t }')"
    [[ $first -eq 0 ]] && echo "," >> "$RESULTS_FILE"
    printf "  \"%s\": { \"hits\": %s, \"total\": %s, \"fpr\": %s }" "$kind" "$HITS" "$TOTAL" "$FPR" >> "$RESULTS_FILE"
    first=0
done
echo "" >> "$RESULTS_FILE"
echo "}" >> "$RESULTS_FILE"
echo
echo "[iso-bloom] Results saved to $RESULTS_FILE"
