#include "test_utils.hpp"
#include "cuckoo_filter.hpp"
#include <vector>
#include <unordered_set>
#include <random>
#include <cstdint>

void test_cuckoo_membership() {
    std::mt19937_64 rng(98765);
    std::vector<uint64_t> keys;
    for (int i = 0; i < 500; ++i) keys.push_back(rng());

    // Use 2x capacity to avoid overfilling (load ~50%)
    CuckooFilter cf(keys.size() * 2);
    bool built = cf.build(keys);
    CHECK(built);

    for (uint64_t k : keys) {
        CHECK(cf.query(k));
    }
}

void test_cuckoo_fpr() {
    std::mt19937_64 rng(55555);
    std::vector<uint64_t> keys;
    std::unordered_set<uint64_t> keys_set;
    for (int i = 0; i < 500; ++i) {
        uint64_t v = rng();
        keys.push_back(v);
        keys_set.insert(v);
    }

    CuckooFilter cf(keys.size() * 2);
    cf.build(keys);

    size_t fp = 0;
    size_t queries = 10000;
    std::mt19937_64 rng2(66666);
    for (size_t i = 0; i < queries; ++i) {
        uint64_t v = rng2();
        if (keys_set.count(v)) continue;
        if (cf.query(v)) ++fp;
    }
    double fpr = static_cast<double>(fp) / static_cast<double>(queries);
    // Allow up to 5% FPR for 8-bit fingerprint cuckoo
    CHECK(fpr < 0.05);
}

void test_cuckoo_size() {
    CuckooFilter cf(100);
    CHECK(cf.size_in_bytes() > 0);
}

int run_cuckoo_tests() {
    test_cuckoo_membership();
    test_cuckoo_fpr();
    test_cuckoo_size();
    return 0;
}
