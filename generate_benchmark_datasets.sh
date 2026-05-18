#!/bin/bash
set -e

usage() {
    echo "Usage: $0 [--output-dir <dir>]"
    echo ""
    echo "Generates synthetic FASTA datasets at multiple scales for benchmarking."
    echo ""
    echo "Options:"
    echo "  --output-dir    Output directory for datasets (default: ./benchmark_datasets)"
    exit 1
}

OUTPUT_DIR="./benchmark_datasets"

while [[ $# -gt 0 ]]; do
    case $1 in
        --output-dir) OUTPUT_DIR="$2"; shift 2 ;;
        *) echo "Unknown option: $1"; usage ;;
    esac
done

mkdir -p "$OUTPUT_DIR"

if [[ ! -f generate_synthetic_fasta.py ]]; then
    echo "Error: generate_synthetic_fasta.py not found. Run from repo root."
    exit 1
fi

echo "=== Generating Benchmark Datasets ==="
echo ""

# Define datasets: (name, num_sequences, seq_length)
datasets=(
    "tiny:1000:500"          # ~500KB, ~21k 21-mers
    "small:10000:1000"       # ~10MB, ~210k 21-mers
    "medium:100000:2000"     # ~200MB, ~2.1M 21-mers
    "large:1000000:1000"     # ~1GB, ~21M 21-mers
)

for dataset in "${datasets[@]}"; do
    IFS=':' read -r name seqs len <<< "$dataset"
    output="$OUTPUT_DIR/${name}.fa"

    echo "[$(date '+%H:%M:%S')] Generating $name dataset..."
    echo "  Sequences: $seqs, Length: ${len}bp"

    python3 generate_synthetic_fasta.py \
        --output "$output" \
        --sequences "$seqs" \
        --length "$len"

    # Show file size
    size=$(du -h "$output" | cut -f1)
    lines=$(wc -l < "$output")
    echo "  File size: $size ($lines lines)"
    echo ""
done

echo "=== Datasets Ready ==="
echo ""
echo "Generated datasets in: $OUTPUT_DIR"
echo ""
echo "Quick benchmark examples:"
echo "  ./benchmark.sh --input $OUTPUT_DIR/tiny.fa --output-dir results_tiny"
echo "  ./benchmark.sh --input $OUTPUT_DIR/small.fa --output-dir results_small"
echo "  ./benchmark.sh --input $OUTPUT_DIR/medium.fa --output-dir results_medium"
echo "  ./benchmark.sh --input $OUTPUT_DIR/large.fa --output-dir results_large"
