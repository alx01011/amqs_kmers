#!/bin/bash
set -e

usage() {
    echo "Usage: $0 --input <fasta_file_or_dir> [--k <k>] [--output-dir <dir>]"
    echo ""
    echo "Automates the full benchmarking pipeline:"
    echo "  1. Extracts k-mers from FASTA input"
    echo "  2. Builds all filter types (bloom, xor, xor16, cuckoo)"
    echo "  3. Runs benchmarks and aggregates results"
    echo ""
    echo "Options:"
    echo "  --input        FASTA file or directory (required)"
    echo "  --k            K-mer size (default: 21)"
    echo "  --output-dir   Output directory for results (default: ./benchmark_results)"
    exit 1
}

INPUT=""
K=21
OUTPUT_DIR="./benchmark_results"

while [[ $# -gt 0 ]]; do
    case $1 in
        --input) INPUT="$2"; shift 2 ;;
        --k) K="$2"; shift 2 ;;
        --output-dir) OUTPUT_DIR="$2"; shift 2 ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
done

if [[ -z "$INPUT" ]]; then
    echo "Error: --input is required"
    usage
fi

mkdir -p "$OUTPUT_DIR"

# Verify genomic_kmer executable exists
if [[ ! -f "./genomic_kmer" ]]; then
    echo "Error: ./genomic_kmer not found. Please build the project first."
    exit 1
fi

echo "=== Genomic K-mer Benchmarking Pipeline ==="
echo ""

# Step 1: Extract k-mers
echo "[1/4] Extracting k-mers (k=$K) from $INPUT..."
KMERS_FILE="$OUTPUT_DIR/kmers_k${K}.bin"
./genomic_kmer build-kmers --input "$INPUT" --k "$K" --output "$KMERS_FILE"
echo "      K-mers saved to: $KMERS_FILE"
echo ""

# Step 2-5: Build filters and benchmark
FILTERS=("bloom" "xor" "xor16" "cuckoo")
FILTER_FILES=()
BENCHMARK_RESULTS=()

for i in "${!FILTERS[@]}"; do
    FILTER_TYPE="${FILTERS[$i]}"
    STEP=$((i + 2))

    echo "[$STEP/5] Building $FILTER_TYPE filter..."
    FILTER_FILE="$OUTPUT_DIR/filter_${FILTER_TYPE}.bin"
    ./genomic_kmer build-filter --input "$KMERS_FILE" --type "$FILTER_TYPE" --output "$FILTER_FILE"
    FILTER_FILES+=("$FILTER_FILE")
    echo "       Filter saved to: $FILTER_FILE"
done

echo ""
echo "[5/5] Running benchmarks..."
BENCHMARK_JSON="$OUTPUT_DIR/benchmark_results.json"
./genomic_kmer benchmark --input "$KMERS_FILE" --output "$BENCHMARK_JSON"
echo "      Results saved to: $BENCHMARK_JSON"
echo ""

# Step 3: Parse and display summary
echo "=== Benchmark Summary ==="
echo ""

if command -v python3 &> /dev/null; then
    python3 << PYTHON_EOF
import json

with open("$BENCHMARK_JSON") as f:
    results = json.load(f)

print("Filter    │ Build (ms) │ Bits/Key │ Bytes   │ FPR Target  │ FPR Actual  │ Queries/sec")
print("──────────┼────────────┼──────────┼─────────┼─────────────┼─────────────┼─────────────")

for r in results:
    name = r['filter'].ljust(9)
    build = f"{r['build_time_ms']:10.2f}"
    bits = f"{r['bits_per_kmer']:8.2f}"
    b = r['bytes_total']
    if b >= 1000000:
        bytes_str = f"{b/1000000:.1f}M".rjust(7)
    elif b >= 1000:
        bytes_str = f"{b/1000:.0f}K".rjust(7)
    else:
        bytes_str = str(b).rjust(7)
    fpr_t = f"{r['fpr_target']:.2e}".rjust(11)
    fpr_a = f"{r['fpr_measured']:.2e}".rjust(11)
    qps = f"{r['queries_per_second']:.2e}".rjust(11)
    print(f"{name} │ {build} │ {bits} │ {bytes_str} │ {fpr_t} │ {fpr_a} │ {qps}")
PYTHON_EOF
else
    # Fallback: simple column output
    echo "Filter    Build(ms)  Bits/Key  FPR_Target FPR_Actual Queries/sec"
    echo "--------- ---------- --------- ---------- ---------- -----------"
    grep '"filter"' "$BENCHMARK_JSON" | sed 's/.*"filter": "\([^"]*\)".*/\1/' | while read FILTER; do
        BUILD=$(grep "\"filter\": \"$FILTER\"" -A 1 "$BENCHMARK_JSON" | grep build_time_ms | grep -oE '[0-9.]+' | head -1)
        BITS=$(grep "\"filter\": \"$FILTER\"" -A 3 "$BENCHMARK_JSON" | grep bits_per_kmer | grep -oE '[0-9.]+' | head -1)
        FPR_T=$(grep "\"filter\": \"$FILTER\"" -A 5 "$BENCHMARK_JSON" | grep fpr_target | grep -oE '[0-9.e-]+' | head -1)
        FPR_A=$(grep "\"filter\": \"$FILTER\"" -A 6 "$BENCHMARK_JSON" | grep fpr_measured | grep -oE '[0-9.e-]+' | head -1)
        QPS=$(grep "\"filter\": \"$FILTER\"" -A 7 "$BENCHMARK_JSON" | grep queries_per_second | grep -oE '[0-9.e+]+' | head -1)
        printf "%-9s %10.2f %9.2f %10s %10s %11s\n" "$FILTER" "$BUILD" "$BITS" "$FPR_T" "$FPR_A" "$QPS"
    done
fi

echo ""
echo "Full results saved to: $BENCHMARK_JSON"
echo "K-mers saved to: $KMERS_FILE"
echo "Filter files saved to: $OUTPUT_DIR/"
