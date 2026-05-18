#pragma once
#include <string>
#include <unordered_set>
#include <cstdint>

// Parse a FASTA file and extract all canonical k-mers
std::unordered_set<uint64_t> extract_kmers_from_fasta(const std::string& filename, int k);

// Recursively scan a directory and parse all FASTA files (.fa, .fasta, .fna)
std::unordered_set<uint64_t> extract_kmers_from_directory(const std::string& dir, int k);
