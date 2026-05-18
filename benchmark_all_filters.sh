#!/bin/bash
set -e

usage() {
    echo "Usage: $0 --input <fasta_or_kmer_file> [--k <k>] [--output-dir <dir>] [--device <cpu|cuda>] [--initial-fpr <0.01>]"
    echo ""
    echo "Benchmark all filters: bloom, xor, xor16, cuckoo, and slbf"
    echo ""
    echo "Options:"
    echo "  --input        FASTA file, directory, or binary k-mer file (required)"
    echo "  --k            K-mer size (default: 21, ignored for binary files)"
    echo "  --output-dir   Output directory for results (default: ./benchmark_all_results)"
    echo "  --device       Device for SLBF training: 'cpu' or 'cuda' (default: auto)"
    echo "  --initial-fpr  Initial Bloom FPR for SLBF (default: 0.01)"
    echo "                 Higher values send more queries to NN (e.g. 0.5 = 50% reach NN)"
    exit 1
}

INPUT=""
K=21
OUTPUT_DIR="./benchmark_all_results"
DEVICE="auto"
INITIAL_FPR="0.01"

while [[ $# -gt 0 ]]; do
    case $1 in
        --input) INPUT="$2"; shift 2 ;;
        --k) K="$2"; shift 2 ;;
        --output-dir) OUTPUT_DIR="$2"; shift 2 ;;
        --device) DEVICE="$2"; shift 2 ;;
        --initial-fpr) INITIAL_FPR="$2"; shift 2 ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
done

if [[ -z "$INPUT" ]]; then
    echo "Error: --input is required"
    usage
fi

mkdir -p "$OUTPUT_DIR"

if [[ ! -f ./genomic_kmer ]]; then
    echo "Error: ./genomic_kmer not found. Please build the project first."
    exit 1
fi

echo "=== Comprehensive Filter Benchmarking Pipeline ==="
echo ""

# Step 1: Extract/Prepare k-mers
echo "[1/6] Preparing k-mers..."

# Check if input is already a binary k-mer file
if [[ "$INPUT" == *.bin ]]; then
    KMERS_FILE="$INPUT"
    echo "      Using existing binary k-mer file: $KMERS_FILE"
else
    KMERS_FILE="$OUTPUT_DIR/kmers_k${K}.bin"
    if [[ ! -f "$KMERS_FILE" ]]; then
        echo "      Extracting k-mers (k=$K) from $INPUT..."
        ./genomic_kmer build-kmers --input "$INPUT" --k "$K" --output "$KMERS_FILE"
        echo "      K-mers saved to: $KMERS_FILE"
    else
        echo "      Using cached k-mers: $KMERS_FILE"
    fi
fi

echo ""

# Step 2-5: Build and benchmark standard filters
FILTERS=("bloom" "xor" "xor16" "cuckoo")
FILTER_FILES=()

for i in "${!FILTERS[@]}"; do
    FILTER_TYPE="${FILTERS[$i]}"
    STEP=$((i + 2))

    echo "[$STEP/6] Building $FILTER_TYPE filter..."
    FILTER_FILE="$OUTPUT_DIR/filter_${FILTER_TYPE}.bin"

    if [[ ! -f "$FILTER_FILE" ]]; then
        ./genomic_kmer build-filter --input "$KMERS_FILE" --type "$FILTER_TYPE" --output "$FILTER_FILE"
        echo "       Filter saved to: $FILTER_FILE"
    else
        echo "       Using cached filter: $FILTER_FILE"
    fi

    FILTER_FILES+=("$FILTER_FILE")
done

echo ""

# Step 6: Run benchmarks
echo "[6/6] Running benchmarks..."
BENCHMARK_JSON="$OUTPUT_DIR/benchmark_results.json"

if [[ ! -f "$BENCHMARK_JSON" ]]; then
    ./genomic_kmer benchmark --input "$KMERS_FILE" --output "$BENCHMARK_JSON"
    echo "      Results saved to: $BENCHMARK_JSON"
else
    echo "      Using cached benchmark: $BENCHMARK_JSON"
fi

echo ""

# Step 7: Train SLBF (separate, as it's Python-based)
echo "[6.5/6] Training Sandwiched Learned Bloom Filter..."
SLBF_DIR="$OUTPUT_DIR/slbf_model"

if [[ ! -d "$SLBF_DIR" ]]; then
    if command -v python3 &> /dev/null; then
        python3 src/train_slbf.py --kmers "$KMERS_FILE" --output "$SLBF_DIR" \
            --threshold 0.5 --device "$DEVICE" --num-queries 10000 \
            --initial-fpr "$INITIAL_FPR" 2>&1 | sed 's/^/  /'
        echo "       SLBF model saved to: $SLBF_DIR"
    else
        echo "       Skipping SLBF: Python 3 not found"
    fi
else
    echo "       Using cached SLBF model: $SLBF_DIR"
fi

echo ""

# Step 8: Display summary
echo "=== Benchmark Summary ==="
echo ""

if command -v python3 &> /dev/null; then
    python3 - "$BENCHMARK_JSON" "$SLBF_DIR/results.json" << 'PYTHON_EOF'
import json
import sys
import os

# Load standard filter results
try:
    with open(sys.argv[1]) as f:
        results = json.load(f)
except Exception as e:
    print(f"Could not load benchmark results: {e}", file=sys.stderr)
    results = []

# Load SLBF results (optional)
slbf_results = None
try:
    if os.path.exists(sys.argv[2]):
        with open(sys.argv[2]) as f:
            slbf_results = json.load(f)
except Exception:
    pass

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

if slbf_results:
    print("──────────┼────────────┼──────────┼─────────┼─────────────┼─────────────┼─────────────")
    name = "slbf".ljust(9)
    build = f"{slbf_results['train_time_s']*1000:10.2f}"
    bits = "N/A".rjust(8)
    bytes_str = "N/A".rjust(7)
    fpr_t = f"{slbf_results['initial_fpr']:.2e}".rjust(11)
    fpr_a = f"{slbf_results['fpr_measured']:.2e}".rjust(11)
    qps = f"{slbf_results['queries_per_second']:.2e}".rjust(11)
    print(f"{name} │ {build} │ {bits} │ {bytes_str} │ {fpr_t} │ {fpr_a} │ {qps}")

    # SLBF layer breakdown (which filter layer handled each query)
    pos_stats = slbf_results.get("layer_stats_positive")
    neg_stats = slbf_results.get("layer_stats_negative")
    if pos_stats or neg_stats:
        print()
        print("SLBF layer breakdown:")
        print("                    │  positive queries  │  negative queries")
        print("                    │  count       pct   │  count       pct")
        print("────────────────────┼────────────────────┼──────────────────")

        def fmt(stats, key):
            if not stats or stats.get("total_queries", 0) == 0:
                return f"{'—':>7}  {'—':>7}"
            v = stats.get(key, 0)
            n = stats["total_queries"]
            return f"{v:>7,}  {v/n*100:6.2f}%"

        rows = [
            ("Initial rejected",  "initial_rejected"),
            ("NN said yes",       "nn_decided_yes"),
            ("NN said no",        "nn_decided_no"),
            ("  Backup accepted", "backup_accepted"),
            ("  Backup rejected", "backup_rejected"),
        ]
        for label, key in rows:
            print(f"{label:<19} │  {fmt(pos_stats, key)}   │  {fmt(neg_stats, key)}")

PYTHON_EOF
else
    # Fallback without Python
    echo "Results saved to:"
    echo "  - Standard filters: $BENCHMARK_JSON"
    if [[ -f "$SLBF_DIR/results.json" ]]; then
        echo "  - SLBF: $SLBF_DIR/results.json"
    fi
fi

echo ""
echo "Full results in: $OUTPUT_DIR/"
echo "K-mers file: $KMERS_FILE"
