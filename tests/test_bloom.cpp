#include "test_utils.hpp"
#include "bloom_filter.hpp"
#include <vector>
#include <unordered_set>
#include <random>
#include <cstdint>

void test_bloom_membership() {
    std::mt19937_64 rng(12345);
    std::vector<uint64_t> keys;
    for (int i = 0; i < 1000; ++i) keys.push_back(rng());

    BloomFilter bf(1000, 0.01);
    bool built = bf.build(keys);
    CHECK(built);

    // All inserted keys must be found (no false negatives)
    for (uint64_t k : keys) {
        CHECK(bf.query(k));
    }
}

void test_bloom_fpr() {
    std::mt19937_64 rng(99999);
    std::vector<uint64_t> keys;
    std::unordered_set<uint64_t> keys_set;
    for (int i = 0; i < 1000; ++i) {
        uint64_t v = rng();
        keys.push_back(v);
        keys_set.insert(v);
    }

    BloomFilter bf(1000, 0.01);
    bf.build(keys);

    // Generate non-members and test FPR
    size_t fp = 0;
    size_t queries = 10000;
    std::mt19937_64 rng2(777777);
    for (size_t i = 0; i < queries; ++i) {
        uint64_t v = rng2();
        if (keys_set.count(v)) continue;
        if (bf.query(v)) ++fp;
    }
    double fpr = static_cast<double>(fp) / static_cast<double>(queries);
    // Generous bound: FPR should be < 5%
    CHECK(fpr < 0.05);
}

void test_bloom_size() {
    BloomFilter bf(1000, 0.01);
    std::vector<uint64_t> keys = {1, 2, 3};
    bf.build(keys);
    CHECK(bf.size_in_bytes() > 0);
    CHECK(bf.num_bits() > 0);
    CHECK(bf.num_hash_funcs() > 0);
}

int run_bloom_tests() {
    test_bloom_membership();
    test_bloom_fpr();
    test_bloom_size();
    return 0;
}
