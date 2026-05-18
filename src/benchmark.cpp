#include "benchmark.hpp"
#include <chrono>
#include <fstream>
#include <random>
#include <sstream>

BenchmarkResult BenchmarkRunner::run_benchmark(FilterInterface& filter,
                                               const std::vector<uint64_t>& keys,
                                               const std::vector<uint64_t>& non_members) {
    BenchmarkResult result;
    result.num_queries = non_members.size();

    // Build
    auto t0 = std::chrono::high_resolution_clock::now();
    filter.build(keys);
    auto t1 = std::chrono::high_resolution_clock::now();
    result.build_time_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

    result.bytes_total = filter.size_in_bytes();
    result.bits_per_kmer = keys.empty() ? 0.0
        : (static_cast<double>(result.bytes_total) * 8.0) / static_cast<double>(keys.size());

    // Query non-members (measure FPR)
    size_t fp = 0;
    auto t2 = std::chrono::high_resolution_clock::now();
    for (uint64_t key : non_members) {
        if (filter.query(key)) ++fp;
    }
    auto t3 = std::chrono::high_resolution_clock::now();
    double query_sec = std::chrono::duration<double>(t3 - t2).count();

    result.false_positives = fp;
    result.fpr_measured = non_members.empty() ? 0.0
        : static_cast<double>(fp) / static_cast<double>(non_members.size());
    result.queries_per_second = non_members.empty() ? 0.0
        : static_cast<double>(non_members.size()) / query_sec;

    return result;
}

std::vector<uint64_t> BenchmarkRunner::generate_non_members(
    const std::unordered_set<uint64_t>& keys_set, size_t n, uint64_t seed) {
    std::mt19937_64 rng(seed);
    std::uniform_int_distribution<uint64_t> dist;
    std::vector<uint64_t> result;
    result.reserve(n);
    while (result.size() < n) {
        uint64_t val = dist(rng);
        if (keys_set.find(val) == keys_set.end()) {
            result.push_back(val);
        }
    }
    return result;
}

bool BenchmarkRunner::write_json(const std::vector<BenchmarkResult>& results,
                                 const std::string& path) {
    std::ofstream ofs(path);
    if (!ofs) return false;

    ofs << "[\n";
    for (size_t i = 0; i < results.size(); ++i) {
        const auto& r = results[i];
        ofs << "  {\n";
        ofs << "    \"filter\": \"" << r.filter_name << "\",\n";
        ofs << "    \"build_time_ms\": " << r.build_time_ms << ",\n";
        ofs << "    \"bits_per_kmer\": " << r.bits_per_kmer << ",\n";
        ofs << "    \"bytes_total\": " << r.bytes_total << ",\n";
        ofs << "    \"fpr_target\": " << r.fpr_target << ",\n";
        ofs << "    \"fpr_measured\": " << r.fpr_measured << ",\n";
        ofs << "    \"queries_per_second\": " << r.queries_per_second << ",\n";
        ofs << "    \"false_positives\": " << r.false_positives << ",\n";
        ofs << "    \"num_queries\": " << r.num_queries << "\n";
        ofs << "  }";
        if (i + 1 < results.size()) ofs << ",";
        ofs << "\n";
    }
    ofs << "]\n";
    return ofs.good();
}
