#!/bin/bash
# 00_setup.sh — download genomes and prepare directories.

set -e
cd "$(dirname "$0")/.."

mkdir -p real_datasets experiments/results

download_if_missing() {
    local url="$1" out="$2"
    if [[ -f "$out" ]]; then
        echo "  ✓ $out already present"
        return
    fi
    echo "  ↓ Downloading $out from $url"
    wget -q --show-progress -O "${out}.gz" "$url"
    gunzip "${out}.gz"
}

echo "[setup] Real datasets:"

# E. coli K-12
download_if_missing \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz" \
    "real_datasets/ecoli.fa"

# Yeast (S. cerevisiae R64)
download_if_missing \
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.fna.gz" \
    "real_datasets/yeast.fa"

# Human chr22 (UCSC)
download_if_missing \
    "https://hgdownload.cse.ucsc.edu/goldenpath/hg38/chromosomes/chr22.fa.gz" \
    "real_datasets/chr22.fa"

echo "[setup] Done."
