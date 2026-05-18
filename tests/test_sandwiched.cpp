#include "test_utils.hpp"
#include "sandwiched_bloom.hpp"

#include <cstdint>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>

void test_slbf_membership() {
    // Build with random keys; every inserted key must be returned (no FNs).
    std::mt19937_64 rng(11111);
    std::vector<uint64_t> keys;
    for (int i = 0; i < 1000; ++i) keys.push_back(rng());

    SandwichedLearnedBloom slbf(21);
    CHECK(slbf.build(keys));

    for (uint64_t key : keys) {
        CHECK(slbf.query(key));
    }
}

void test_slbf_fpr() {
    std::mt19937_64 rng(22222);
    std::vector<uint64_t> keys;
    std::unordered_set<uint64_t> key_set;
    for (int i = 0; i < 1000; ++i) {
        uint64_t v = rng();
        keys.push_back(v);
        key_set.insert(v);
    }

    SandwichedLearnedBloom slbf(21);
    CHECK(slbf.build(keys));

    size_t fp = 0;
    const size_t queries = 10000;
    std::mt19937_64 rng2(33333);
    for (size_t i = 0; i < queries; ++i) {
        uint64_t v = rng2();
        if (key_set.count(v)) continue;
        if (slbf.query(v)) ++fp;
    }
    // Generous bound. The three-stage structure should keep FPR well below 50%
    const double fpr = static_cast<double>(fp) / static_cast<double>(queries);
    CHECK(fpr < 0.5);
}

void test_slbf_size() {
    std::vector<uint64_t> keys = {1, 2, 3, 4, 5};
    SandwichedLearnedBloom slbf(21);
    CHECK(slbf.build(keys));
    CHECK(slbf.size_in_bytes() > 0);
}

void test_slbf_serialization_roundtrip() {
    std::mt19937_64 rng(44444);
    std::vector<uint64_t> keys;
    for (int i = 0; i < 500; ++i) keys.push_back(rng());

    SandwichedLearnedBloom slbf(21);
    CHECK(slbf.build(keys));

    const std::string path = "slbf_test.idx";
    CHECK(slbf.serialize(path));

    SandwichedLearnedBloom loaded;
    CHECK(loaded.deserialize(path));

    for (uint64_t key : keys) {
        CHECK(loaded.query(key));
    }
}

int run_sandwiched_tests() {
    test_slbf_membership();
    test_slbf_fpr();
    test_slbf_size();
    test_slbf_serialization_roundtrip();
    return 0;
}
