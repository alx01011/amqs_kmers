#pragma once
#include <cstdint>
#include <string>
#include <vector>
#include <unordered_set>

// Encode: A=00, C=01, G=10, T=11
uint64_t encode_kmer(const char* seq, int k);
uint64_t reverse_complement_kmer(uint64_t kmer, int k);
uint64_t canonical_kmer(uint64_t kmer, int k);

// Extract all canonical k-mers from a sequence
std::vector<uint64_t> extract_kmers(const std::string& seq, int k);

// Deduplicated set
std::unordered_set<uint64_t> extract_kmer_set(const std::string& seq, int k);
