#!/bin/bash
# 04_cache.sh — measure cache behavior of each C++ filter on chr22 queries.
#
# Uses `perf stat` to count cache references and misses around the
# `genomic_kmer query-filter` invocation for each filter type.
# Reports L1 data cache, last-level cache, and instructions per query.

set -e
cd "$(dirname "$0")/.."

OUT_BASE="experiments/results/04_cache"
mkdir -p "$OUT_BASE"

if ! command -v perf &>/dev/null; then
    echo "  ! 'perf' not installed; skipping cache experiment."
    echo "    Install with: sudo apt install linux-tools-common linux-tools-generic"
    exit 0
fi

# Need built filters from experiment 01
CHR22_BASE="experiments/results/01_multi_organism/chr22"
KMERS_BIN="$CHR22_BASE/kmers_k21.bin"
if [[ ! -f "$KMERS_BIN" ]]; then
    echo "  ! chr22 k-mers missing; run experiment 01 first."
    exit 1
fi

# Build a query file: 1M random non-members as DNA k-mers (as decimal uint64 per line).
QUERIES="$OUT_BASE/queries.txt"
if [[ ! -f "$QUERIES" ]]; then
    echo "[04] Generating 1M query keys..."
    python3 - <<PYTHON_EOF > "$QUERIES"
import random
random.seed(7)
for _ in range(1_000_000):
    print(random.getrandbits(64))
PYTHON_EOF
fi

PERF_EVENTS="cache-references,cache-misses,L1-dcache-loads,L1-dcache-load-misses,LLC-loads,LLC-load-misses,instructions,cycles"

for filter_type in bloom xor xor16 cuckoo; do
    filter_bin="$CHR22_BASE/filter_${filter_type}.bin"
    if [[ ! -f "$filter_bin" ]]; then
        echo "  ! $filter_bin missing; skipping $filter_type"
        continue
    fi
    out="$OUT_BASE/${filter_type}_perf.txt"
    if [[ -f "$out" ]]; then
        echo "  ✓ $filter_type already profiled"
        continue
    fi
    echo "[04] perf stat on $filter_type..."
    perf stat -e "$PERF_EVENTS" --output "$out" \
        ./genomic_kmer query-filter \
            --filter "$filter_bin" --type "$filter_type" \
            --queries "$QUERIES" \
        2>&1 | tail -3
done

echo
echo "[04] Cache-behavior summary (per query, 1M queries):"
echo
for f in "$OUT_BASE"/*_perf.txt; do
    [[ -f "$f" ]] || continue
    name=$(basename "$f" _perf.txt)
    echo "── $name ──"
    grep -E "(cache-references|cache-misses|L1-dcache|LLC|instructions|cycles)" "$f" \
        | awk '{printf "  %-30s %s\n", $2, $1}' | head -10
    echo
done
