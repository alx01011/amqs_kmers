# genomic-kmer

Approximate Membership Query (AMQ) structures for genomic *k*-mers. a C++17 library and CLI tool for building, querying, and benchmarking Bloom, XOR-8, XOR-16, Cuckoo, and Sandwiched Learned Bloom Filter (SLBF) on genomic *k*-mer data.

---

## Overview

The project implements five probabilistic membership-test data structures on canonical genomic *k*-mers:

| Filter | Implementation | Theoretical FPR | Bits/key | Notes |
|--------|----------------|-----------------|----------|-------|
| Bloom  | C++            | configurable (default 1%) | ~9.6 at 1% FPR | Double hashing (Kirsch & Mitzenmacher) |
| XOR-8  | C++            | ~1/256 ≈ 0.39%  | ~9.84 | Graf & Lemire (2020), peeling construction |
| XOR-16 | C++            | ~1/65 536 ≈ 0.0015% | ~19.68 | Wider fingerprints, near-zero FPR |
| Cuckoo | C++            | ~1/256 ≈ 0.39%  | ~13–17 | Partial-key cuckoo hashing |
| SLBF   | Python (PyTorch) + C++ Bloom via pybind11 | depends on training | varies | Mitzenmacher (2018): initial Bloom + learned oracle + backup Bloom |

---

## Requirements

### Building the C++ side
- CMake ≥ 3.14
- C++17 compiler (GCC 9+, Clang 10+)

### Python side (only needed for SLBF and the experiment harness)
- Python 3.8+
- `numpy`
- `torch` 2.0+ (CUDA-enabled recommended; CUDA 12.4+ for RTX 50-series GPUs)
- `pybind11` (auto-detected by CMake; install with `pip install pybind11`)

---

## Build

```bash
git clone <repo>
cd genomic-kmer
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
# Convenience: symlink the CLI binary to the repo root
ln -sf build/genomic_kmer genomic_kmer
```

This produces:
- `build/genomic_kmer` — the CLI binary
- `build/run_tests` — unit tests
- `build/genomic_kmer_py.cpython-*.so` — Python bindings exposing the C++ `BloomFilter` (built only if `pybind11` is installed)

---

## Usage

### Extract *k*-mers from FASTA

```bash
./genomic_kmer build-kmers --input genome.fa  --k 21 --output kmers.bin
./genomic_kmer build-kmers --input fasta_dir/ --k 21 --output kmers.bin   # or a directory
```

### Build a classical filter

```bash
./genomic_kmer build-filter --input kmers.bin --type bloom  --output bloom.idx --fpr 0.01
./genomic_kmer build-filter --input kmers.bin --type xor    --output xor.idx
./genomic_kmer build-filter --input kmers.bin --type xor16  --output xor16.idx
./genomic_kmer build-filter --input kmers.bin --type cuckoo --output cuckoo.idx
```

### Query a filter

```bash
# queries.txt: one DNA string or one decimal uint64 per line
./genomic_kmer query-filter --filter bloom.idx --type bloom --queries queries.txt
```

### Train and use the SLBF

```bash
python3 src/train_slbf.py \
    --kmers kmers.bin \
    --output slbf_model/ \
    --initial-fpr 0.01 \
    --device cuda                # or 'cpu' / 'auto'

# Train against shuffled-DNA negatives instead of uniform-random uint64s.
# (Makes the oracle learn genome-specific structure rather than "is this DNA?".)
python3 src/train_slbf.py \
    --kmers kmers.bin \
    --output slbf_model/ \
    --negatives-file shuffled_kmers.bin
```

### Benchmark all filters

```bash
# C++ benchmark only (Bloom, XOR-8, XOR-16, Cuckoo)
./genomic_kmer benchmark --input genome.fa --k 21 --output results.json

# Full pipeline including SLBF (driver script)
./benchmark_all_filters.sh --input genome.fa --output-dir results/

# Just the four classical filters via the wrapper
./benchmark.sh --input genome.fa --output-dir results/
```

### Generate synthetic datasets

```bash
python3 generate_synthetic_fasta.py --output rand.fa --sequences 100000 --length 1000

# Or generate a full multi-scale set:
./generate_benchmark_datasets.sh
```

See [DATASETS.md](DATASETS.md) for download links to real reference genomes (E. coli, yeast, human chr22).

---

## Reproducing the Report Experiments

The `experiments/` directory contains six numbered, idempotent scripts that reproduce the results in [`report/report.tex`](report/report.tex). Run them in order, or use the master script:

```bash
./experiments/run_all.sh
```

| Script | Experiment |
|--------|------------|
| `00_setup.sh`              | Download E. coli, yeast, chr22 |
| `01_multi_organism.sh`     | Run every filter on each genome |
| `02_negatives.sh`          | SLBF FPR under uniform-random / shuffled-DNA / cross-organism negatives |
| `03_k_sweep.sh`            | k ∈ {15, 21, 31, 51} on chr22 |
| `04_cache.sh`              | `perf stat` cache-miss measurements |
| `05_oracle_only.sh`        | Bare NN-oracle accuracy with the Bloom layers bypassed |
| `06_initial_fpr_sweep.sh`  | Sandwich-theorem trace as `--initial-fpr` ∈ {0.01 … 1.0} |

Results land under `experiments/results/<NN_name>/`.

---

## Project Structure

```
include/                Headers for the C++ filters
  bloom_filter.hpp        Bloom filter
  cuckoo_filter.hpp       Cuckoo filter
  xor_filter.hpp          XOR-8 filter
  xor16_filter.hpp        XOR-16 filter
  filter_interface.hpp    Abstract filter base class
  kmer.hpp                K-mer encoding / canonicalization
  fasta_parser.hpp        FASTA parsing
  benchmark.hpp           Benchmark runner
  hash.hpp                splitmix64 hash utilities

src/                    Implementations
  *.cpp                   C++ sources for the four classical filters + CLI
  slbf.py                 Pure-Python SLBF (Bloom layers in Python)
  slbf_cpp.py             Hybrid SLBF — neural oracle in PyTorch, Bloom layers via pybind11
  train_slbf.py           SLBF training CLI

python/                 Python bindings
  bindings.cpp            pybind11 module exposing the C++ BloomFilter

tests/                  Unit tests (compiled to build/run_tests)
experiments/            End-to-end experiment runners (six numbered scripts)
presentation/           LaTeX project-presentation slides
report/                 LaTeX final report

benchmark.sh                    Wrapper: benchmark the four classical filters
benchmark_all_filters.sh        Wrapper: benchmark all five filters incl. SLBF
generate_synthetic_fasta.py     Random-DNA FASTA generator
generate_benchmark_datasets.sh  Generate multi-scale synthetic datasets
DATASETS.md                     Dataset locations and download instructions
```

---

## Running Tests

```bash
cmake --build build --target run_tests
ctest --test-dir build --output-on-failure
# or directly:
./build/run_tests
```

---

## Implementation Notes

### *k*-mer encoding
- 2-bit packing: A=00, C=01, G=10, T=11
- Canonical *k*-mer: `min(forward, reverse_complement)`
- Sliding-window incremental update; invalid bases (N, etc.) reset the window
- Limit: *k* ≤ 32 (one 64-bit word). At *k* > 32 the SLBF feature representation truncates — see `report/` for the implications.

### Bloom filter
- Size: `m = -n · ln(p) / (ln 2)²`; hash count: `k = (m/n) · ln 2`
- Double hashing: `h_i(x) = h1(x) + i · h2(x) (mod m)`

### XOR-8 / XOR-16
- Three segments, each of size ⌈1.23 *n* / 3⌉ + 32
- 8-bit (XOR-8) or 16-bit (XOR-16) fingerprints
- Peeling construction with seed retry on failure

### Cuckoo filter
- 4 slots per bucket, 8-bit fingerprints (configurable)
- Alternate bucket: `h2 = h1 XOR hash(fingerprint)`
- Random eviction on full bucket, capped at a maximum displacement count

### SLBF
- Architecture: **Initial Bloom → Neural-net oracle → Backup Bloom**
- Oracle: 64-bit *k*-mer packed → 64 binary features → MLP `(64 → 128 → 64 → 1)` with ReLU/Sigmoid, trained with BCE loss
- After training, every positive *k*-mer is scored through the oracle; the false-negatives are stored in the backup Bloom filter, so the full sandwich preserves the no-FN AMQ contract
- Both Bloom layers are the C++ implementation exposed to Python via pybind11; oracle inference runs on GPU via PyTorch
- The choice of training negatives matters a great deal — see the report's "Training-Distribution Ablation" section for empirical evidence
