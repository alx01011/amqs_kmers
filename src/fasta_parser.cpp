#include "fasta_parser.hpp"
#include "kmer.hpp"
#include <fstream>
#include <string>
#include <filesystem>
#include <algorithm>

namespace fs = std::filesystem;

static bool is_fasta_extension(const std::string& ext) {
    std::string lower = ext;
    std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
    return lower == ".fa" || lower == ".fasta" || lower == ".fna";
}

std::unordered_set<uint64_t> extract_kmers_from_fasta(const std::string& filename, int k) {
    std::ifstream file(filename);
    std::unordered_set<uint64_t> result;
    if (!file.is_open()) return result;

    std::string line;
    std::string current_seq;

    auto process_seq = [&]() {
        if (current_seq.empty()) return;
        auto kmers = extract_kmers(current_seq, k);
        result.insert(kmers.begin(), kmers.end());
        current_seq.clear();
    };

    while (std::getline(file, line)) {
        if (line.empty()) continue;
        // Remove trailing carriage return for Windows-style line endings
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line[0] == '>') {
            process_seq();
        } else {
            current_seq += line;
        }
    }
    process_seq();
    return result;
}

std::unordered_set<uint64_t> extract_kmers_from_directory(const std::string& dir, int k) {
    std::unordered_set<uint64_t> result;
    if (!fs::exists(dir) || !fs::is_directory(dir)) return result;

    for (const auto& entry : fs::recursive_directory_iterator(dir)) {
        if (!entry.is_regular_file()) continue;
        std::string ext = entry.path().extension().string();
        if (!is_fasta_extension(ext)) continue;
        auto kmers = extract_kmers_from_fasta(entry.path().string(), k);
        result.insert(kmers.begin(), kmers.end());
    }
    return result;
}
