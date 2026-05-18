# Benchmark Datasets

This document describes how to obtain datasets for benchmarking the genomic k-mer filters.

## Synthetic Datasets

For quick testing and reproducible benchmarks, use the synthetic dataset generators:

### Generate Single Dataset
```bash
python3 generate_synthetic_fasta.py --output dataset.fa --sequences 100000 --length 2000
```

### Generate Multiple Scales
```bash
./generate_benchmark_datasets.sh --output-dir benchmark_datasets
```

This generates:
- **tiny** (1K sequences, 500bp each) — ~500KB
- **small** (10K sequences, 1000bp each) — ~10MB
- **medium** (100K sequences, 2000bp each) — ~200MB
- **large** (1M sequences, 1000bp each) — ~1GB

Then run benchmarks on each:
```bash
./benchmark.sh --input benchmark_datasets/tiny.fa --output-dir results_tiny
./benchmark.sh --input benchmark_datasets/small.fa --output-dir results_small
./benchmark.sh --input benchmark_datasets/medium.fa --output-dir results_medium
./benchmark.sh --input benchmark_datasets/large.fa --output-dir results_large
```

## Real Datasets

For validation against actual genomic data, here are some public sources:

### NCBI and UCSC Reference Genomes (smallest/fastest)
- **E. coli** (~4.6 MB): `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz`
- **Yeast** (~12 MB): `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/146/045/GCF_000146045.2_R64/GCF_000146045.2_R64_genomic.fna.gz`
- **Human chr22** (~50 MB, UCSC): `https://hgdownload.cse.ucsc.edu/goldenpath/hg38/chromosomes/chr22.fa.gz`

### Download Examples
```bash
# Create real_datasets directory
mkdir -p real_datasets

# Download E. coli
wget -O real_datasets/ecoli.fna.gz \
  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2_genomic.fna.gz
gunzip real_datasets/ecoli.fna.gz
./benchmark.sh --input real_datasets/ecoli.fna --output-dir results_ecoli

# Download Human chr22
wget -O real_datasets/chr22.fa.gz \
  https://hgdownload.cse.ucsc.edu/goldenpath/hg38/chromosomes/chr22.fa.gz
gunzip real_datasets/chr22.fa.gz
  ./benchmark.sh --input real_datasets/chr22.fa --output-dir results_chr22
```

### ENA (European Nucleotide Archive)
For larger datasets or specific samples:
- https://www.ebi.ac.uk/ena/

### NCBI SRA (Sequencing Read Archive)
For raw sequencing reads:
- https://www.ncbi.nlm.nih.gov/sra/

Example SRA download (requires `sra-tools`):
```bash
# Install sra-tools if needed: conda install sra-tools
fastq-dump --fasta SRR12345678
```

## Comparison Matrix

| Dataset | Size | Sequences | Avg Length | Est. 21-mers | Best For |
|---------|------|-----------|------------|--------------|----------|
| tiny | ~500KB | 1K | 500bp | ~21K | Quick testing |
| small | ~10MB | 10K | 1000bp | ~210K | Development |
| medium | ~200MB | 100K | 2000bp | ~2.1M | Validation |
| large | ~1GB | 1M | 1000bp | ~21M | Performance stress test |
| E. coli | ~4.6MB | 1 | 4.6Mbp | ~4.6M | Real genome |
| Human chr22 | ~50MB | 1 | 50Mbp | ~50M | Large real genome |

## Running Multi-Dataset Benchmarks

Compare filter performance across scales:
```bash
# Generate all synthetic datasets
./generate_benchmark_datasets.sh

# Run benchmarks on each
for dataset in benchmark_datasets/*.fa; do
    name=$(basename "$dataset" .fa)
    ./benchmark.sh --input "$dataset" --output-dir "results_$name"
done

# Collect results
echo "Dataset,Filter,Build(ms),Bits/Key,FPR_Target,FPR_Actual,QPS" > summary.csv
for results_dir in results_*/benchmark_results.json; do
    # Parse JSON and append to CSV
    # (Add custom parsing as needed)
done
```

## Tips

- **Reproducibility**: Synthetic datasets use fixed seeds by default (`--seed 42`)
- **Memory**: Large datasets require significant RAM during k-mer extraction
- **Time**: Medium/large benchmarks may take several minutes
- **Network**: Real datasets from NCBI require internet access; download once and reuse
