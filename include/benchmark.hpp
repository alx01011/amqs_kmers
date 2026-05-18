#pragma once
#include "filter_interface.hpp"
#include <cstdint>
#include <vector>
#include <unordered_set>
#include <string>

struct BenchmarkResult {
    double build_time_ms = 0.0;
    double bits_per_kmer = 0.0;
    size_t bytes_total = 0;
    double fpr_measured = 0.0;
    double fpr_target = 0.01;
    double queries_per_second = 0.0;
    size_t false_positives = 0;
    size_t num_queries = 0;
    std::string filter_name;
};

class BenchmarkRunner {
public:
    BenchmarkResult run_benchmark(FilterInterface& filter,
                                  const std::vector<uint64_t>& keys,
                                  const std::vector<uint64_t>& non_members);

    std::vector<uint64_t> generate_non_members(
        const std::unordered_set<uint64_t>& keys_set, size_t n, uint64_t seed = 42);

    // Write results as JSON to a file
    static bool write_json(const std::vector<BenchmarkResult>& results,
                           const std::string& path);
};
