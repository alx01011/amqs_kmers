#include "test_utils.hpp"
#include "xor_filter.hpp"
#include <vector>
#include <unordered_set>
#include <random>
#include <cstdint>

void test_xor_membership() {
    std::mt19937_64 rng(54321);
    std::vector<uint64_t> keys;
    for (int i = 0; i < 1000; ++i) keys.push_back(rng());

    XorFilter xf;
    bool built = xf.build(keys);
    CHECK(built);

    // All inserted keys must be found (no false negatives)
    for (uint64_t k : keys) {
        CHECK(xf.query(k));
    }
}

void test_xor_fpr() {
    std::mt19937_64 rng(11111);
    std::vector<uint64_t> keys;
    std::unordered_set<uint64_t> keys_set;
    for (int i = 0; i < 1000; ++i) {
        uint64_t v = rng();
        keys.push_back(v);
        keys_set.insert(v);
    }

    XorFilter xf;
    xf.build(keys);

    size_t fp = 0;
    size_t queries = 10000;
    std::mt19937_64 rng2(22222);
    for (size_t i = 0; i < queries; ++i) {
        uint64_t v = rng2();
        if (keys_set.count(v)) continue;
        if (xf.query(v)) ++fp;
    }
    double fpr = static_cast<double>(fp) / static_cast<double>(queries);
    // XOR8 theoretical FPR ~1/256 ≈ 0.39%; allow up to 2%
    CHECK(fpr < 0.02);
}

void test_xor_size() {
    std::mt19937_64 rng(33333);
    std::vector<uint64_t> keys;
    for (int i = 0; i < 100; ++i) keys.push_back(rng());
    XorFilter xf;
    xf.build(keys);
    CHECK(xf.size_in_bytes() > 0);
}

int run_xor_tests() {
    test_xor_membership();
    test_xor_fpr();
    test_xor_size();
    return 0;
}
