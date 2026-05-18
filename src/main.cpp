#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <unordered_set>
#include <cstdint>
#include <cstring>
#include <algorithm>

#include "kmer.hpp"
#include "fasta_parser.hpp"
#include "bloom_filter.hpp"
#include "xor_filter.hpp"
#include "xor16_filter.hpp"
#include "cuckoo_filter.hpp"
#include "benchmark.hpp"

static void print_usage() {
    std::cerr << "Usage:\n"
              << "  genomic_kmer build-kmers --input <fasta_or_dir> --k <k> --output <file>\n"
              << "  genomic_kmer build-filter --input <kmer_file> --type <bloom|xor|xor16|cuckoo> --output <file> [--fpr <0.01>]\n"
              << "  genomic_kmer query-filter --filter <filter_file> --type <bloom|xor|xor16|cuckoo> --queries <query_file>\n"
              << "  genomic_kmer benchmark --input <fasta_or_kmer_file> --k <k> --output <json_file>\n";
}

static std::string get_arg(const std::vector<std::string>& args, const std::string& flag) {
    for (size_t i = 0; i + 1 < args.size(); ++i) {
        if (args[i] == flag) return args[i + 1];
    }
    return "";
}

// Write k-mer binary file: [uint64 count] [uint64 kmer1] ...
static bool write_kmers_binary(const std::string& path,
                               const std::unordered_set<uint64_t>& kmers) {
    std::ofstream ofs(path, std::ios::binary);
    if (!ofs) return false;
    uint64_t count = static_cast<uint64_t>(kmers.size());
    ofs.write(reinterpret_cast<const char*>(&count), sizeof(count));
    for (uint64_t k : kmers) {
        ofs.write(reinterpret_cast<const char*>(&k), sizeof(k));
    }
    return ofs.good();
}

static std::vector<uint64_t> read_kmers_binary(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    std::vector<uint64_t> result;
    if (!ifs) return result;
    uint64_t count = 0;
    ifs.read(reinterpret_cast<char*>(&count), sizeof(count));
    result.resize(static_cast<size_t>(count));
    ifs.read(reinterpret_cast<char*>(result.data()),
             static_cast<std::streamsize>(count * sizeof(uint64_t)));
    return result;
}

int cmd_build_kmers(const std::vector<std::string>& args) {
    std::string input = get_arg(args, "--input");
    std::string k_str = get_arg(args, "--k");
    std::string output = get_arg(args, "--output");
    if (input.empty() || k_str.empty() || output.empty()) {
        std::cerr << "build-kmers: missing required arguments\n";
        return 1;
    }
    int k = std::stoi(k_str);

    std::unordered_set<uint64_t> kmers;
    // Try as directory first, then as file
    std::ifstream test(input);
    if (!test.is_open()) {
        kmers = extract_kmers_from_directory(input, k);
    } else {
        test.close();
        kmers = extract_kmers_from_fasta(input, k);
    }
    if (kmers.empty()) {
        std::cerr << "No k-mers extracted\n";
        return 1;
    }
    if (!write_kmers_binary(output, kmers)) {
        std::cerr << "Failed to write output\n";
        return 1;
    }
    std::cout << "Extracted " << kmers.size() << " canonical " << k << "-mers -> " << output << "\n";
    return 0;
}

int cmd_build_filter(const std::vector<std::string>& args) {
    std::string input = get_arg(args, "--input");
    std::string type  = get_arg(args, "--type");
    std::string output = get_arg(args, "--output");
    std::string fpr_str = get_arg(args, "--fpr");
    double fpr = fpr_str.empty() ? 0.01 : std::stod(fpr_str);

    if (input.empty() || type.empty() || output.empty()) {
        std::cerr << "build-filter: missing required arguments\n";
        return 1;
    }

    auto keys = read_kmers_binary(input);
    if (keys.empty()) {
        std::cerr << "No keys loaded from " << input << "\n";
        return 1;
    }

    bool ok = false;
    if (type == "bloom") {
        BloomFilter bf(keys.size(), fpr);
        ok = bf.build(keys) && bf.serialize(output);
    } else if (type == "xor") {
        XorFilter xf;
        ok = xf.build(keys) && xf.serialize(output);
    } else if (type == "xor16") {
        XorFilter16 xf;
        ok = xf.build(keys) && xf.serialize(output);
    } else if (type == "cuckoo") {
        CuckooFilter cf(static_cast<size_t>(keys.size() * 1.5));
        ok = cf.build(keys) && cf.serialize(output);
    } else {
        std::cerr << "Unknown filter type: " << type << "\n";
        return 1;
    }

    if (!ok) {
        std::cerr << "Filter build/serialize failed\n";
        return 1;
    }
    std::cout << "Built " << type << " filter for " << keys.size() << " keys -> " << output << "\n";
    return 0;
}

int cmd_query_filter(const std::vector<std::string>& args) {
    std::string filter_path = get_arg(args, "--filter");
    std::string type        = get_arg(args, "--type");
    std::string queries_path = get_arg(args, "--queries");

    if (filter_path.empty() || type.empty() || queries_path.empty()) {
        std::cerr << "query-filter: missing required arguments\n";
        return 1;
    }

    // Load queries one per line, either uint64 or DNA string (assume 21-mer default if DNA)
    std::ifstream qf(queries_path);
    if (!qf) {
        std::cerr << "Cannot open queries file: " << queries_path << "\n";
        return 1;
    }

    std::vector<uint64_t> queries;
    std::string line;
    while (std::getline(qf, line)) {
        if (line.empty()) continue;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        // Check if the entire line is a decimal integer
        bool is_num = !line.empty() &&
            std::all_of(line.begin(), line.end(),
                        [](char c){ return std::isdigit(static_cast<unsigned char>(c)); });
        if (is_num) {
            try { queries.push_back(std::stoull(line)); } catch (...) {}
        } else {
            // Treat as DNA string - use encode_kmer with k = line size
            int k = static_cast<int>(line.size());
            uint64_t val = encode_kmer(line.c_str(), k);
            if (val != UINT64_MAX) queries.push_back(val);
        }
    }

    size_t hits = 0;
    if (type == "bloom") {
        BloomFilter bf;
        if (!bf.deserialize(filter_path)) { std::cerr << "Failed to load filter\n"; return 1; }
        for (uint64_t q : queries) if (bf.query(q)) ++hits;
    } else if (type == "xor") {
        XorFilter xf;
        if (!xf.deserialize(filter_path)) { std::cerr << "Failed to load filter\n"; return 1; }
        for (uint64_t q : queries) if (xf.query(q)) ++hits;
    } else if (type == "xor16") {
        XorFilter16 xf;
        if (!xf.deserialize(filter_path)) { std::cerr << "Failed to load filter\n"; return 1; }
        for (uint64_t q : queries) if (xf.query(q)) ++hits;
    } else if (type == "cuckoo") {
        CuckooFilter cf;
        if (!cf.deserialize(filter_path)) { std::cerr << "Failed to load filter\n"; return 1; }
        for (uint64_t q : queries) if (cf.query(q)) ++hits;
    } else {
        std::cerr << "Unknown filter type: " << type << "\n";
        return 1;
    }

    std::cout << hits << "/" << queries.size() << " queries returned positive\n";
    return 0;
}

int cmd_benchmark(const std::vector<std::string>& args) {
    std::string input  = get_arg(args, "--input");
    std::string k_str  = get_arg(args, "--k");
    std::string output = get_arg(args, "--output");

    if (input.empty() || output.empty()) {
        std::cerr << "benchmark: missing required arguments\n";
        return 1;
    }

    std::vector<uint64_t> keys;
    // Try as binary kmer file first
    {
        std::ifstream ifs(input, std::ios::binary);
        if (ifs) {
            uint64_t count = 0;
            ifs.read(reinterpret_cast<char*>(&count), sizeof(count));
            if (count > 0 && count < 1000000000ULL) {
                keys.resize(static_cast<size_t>(count));
                ifs.read(reinterpret_cast<char*>(keys.data()),
                         static_cast<std::streamsize>(count * sizeof(uint64_t)));
                if (!ifs) keys.clear();
            }
        }
    }
    if (keys.empty()) {
        // Try as FASTA
        int k = k_str.empty() ? 21 : std::stoi(k_str);
        auto kset = extract_kmers_from_fasta(input, k);
        keys.assign(kset.begin(), kset.end());
    }
    if (keys.empty()) {
        std::cerr << "No k-mers loaded\n";
        return 1;
    }

    std::unordered_set<uint64_t> keys_set(keys.begin(), keys.end());
    BenchmarkRunner runner;
    auto non_members = runner.generate_non_members(keys_set, 10000);

    std::vector<BenchmarkResult> results;

    {
        BloomFilter bf(keys.size(), 0.01);
        auto r = runner.run_benchmark(bf, keys, non_members);
        r.filter_name = "bloom";
        r.fpr_target = 0.01;
        results.push_back(r);
    }
    {
        XorFilter xf;
        auto r = runner.run_benchmark(xf, keys, non_members);
        r.filter_name = "xor";
        r.fpr_target = 1.0 / 256.0;
        results.push_back(r);
    }
    {
        XorFilter16 xf;
        auto r = runner.run_benchmark(xf, keys, non_members);
        r.filter_name = "xor16";
        r.fpr_target = 1.0 / 65536.0;
        results.push_back(r);
    }
    {
        CuckooFilter cf(static_cast<size_t>(keys.size() * 1.5));
        auto r = runner.run_benchmark(cf, keys, non_members);
        r.filter_name = "cuckoo";
        r.fpr_target = 1.0 / 256.0;
        results.push_back(r);
    }

    if (!BenchmarkRunner::write_json(results, output)) {
        std::cerr << "Failed to write JSON output\n";
        return 1;
    }
    std::cout << "Benchmark complete -> " << output << "\n";
    for (const auto& r : results) {
        std::cout << r.filter_name << ": build=" << r.build_time_ms << "ms"
                  << " bits/kmer=" << r.bits_per_kmer
                  << " FPR=" << r.fpr_measured << "\n";
    }
    return 0;
}

int main(int argc, char* argv[]) {
    if (argc < 2) {
        print_usage();
        return 1;
    }

    std::string cmd = argv[1];
    std::vector<std::string> args(argv + 2, argv + argc);

    if (cmd == "build-kmers")  return cmd_build_kmers(args);
    if (cmd == "build-filter") return cmd_build_filter(args);
    if (cmd == "query-filter") return cmd_query_filter(args);
    if (cmd == "benchmark")    return cmd_benchmark(args);

    std::cerr << "Unknown subcommand: " << cmd << "\n";
    print_usage();
    return 1;
}
