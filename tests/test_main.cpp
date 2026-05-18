#include <iostream>
#include "test_utils.hpp"

// Declarations of test runners
int run_kmer_tests();
int run_bloom_tests();
int run_xor_tests();
int run_xor16_tests();
int run_cuckoo_tests();

int main() {
    std::cout << "Running k-mer tests...\n";
    run_kmer_tests();

    std::cout << "Running Bloom filter tests...\n";
    run_bloom_tests();

    std::cout << "Running XOR filter tests...\n";
    run_xor_tests();

    std::cout << "Running XOR16 filter tests...\n";
    run_xor16_tests();

    std::cout << "Running Cuckoo filter tests...\n";
    run_cuckoo_tests();

    int failures = global_failures();
    if (failures == 0) {
        std::cout << "All tests passed!\n";
        return 0;
    } else {
        std::cout << failures << " test(s) failed.\n";
        return 1;
    }
}
