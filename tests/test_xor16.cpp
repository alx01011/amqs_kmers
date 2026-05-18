#include "test_utils.hpp"
#include "xor16_filter.hpp"
#include <vector>
#include <unordered_set>
#include <random>
#include <cstdint>

void test_xor16_membership() {
    std::mt19937_64 rng(54321);
    std::vector<uint64_t> keys;
    for (int i = 0; i < 1000; ++i) keys.push_back(rng());

    XorFilter16 xf;
    bool built = xf.build(keys);
    CHECK(built);

    for (uint64_t k : keys) {
        CHECK(xf.query(k));
    }
}

void test_xor16_fpr() {
    std::mt19937_64 rng(11111);
    std::vector<uint64_t> keys;
    std::unordered_set<uint64_t> keys_set;
    for (int i = 0; i < 1000; ++i) {
        uint64_t v = rng();
        keys.push_back(v);
        keys_set.insert(v);
    }

    XorFilter16 xf;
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
    // XOR16 theoretical FPR ~1/65536 ≈ 0.0015%; allow up to 0.1%
    CHECK(fpr < 0.001);
}

void test_xor16_size() {
    std::mt19937_64 rng(33333);
    std::vector<uint64_t> keys;
    for (int i = 0; i < 100; ++i) keys.push_back(rng());
    XorFilter16 xf;
    xf.build(keys);
    // Each fingerprint is 2 bytes, so size should be roughly double XOR8
    CHECK(xf.size_in_bytes() > 0);
    CHECK(xf.size_in_bytes() % 2 == 0);
}

int run_xor16_tests() {
    test_xor16_membership();
    test_xor16_fpr();
    test_xor16_size();
    return 0;
}
