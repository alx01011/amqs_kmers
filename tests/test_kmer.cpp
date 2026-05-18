#include "test_utils.hpp"
#include "kmer.hpp"
#include <string>

void test_encode_basic() {
    // ACGT -> 0b00011011 = 27
    uint64_t val = encode_kmer("ACGT", 4);
    CHECK(val == 0b00011011ULL);
}

void test_encode_invalid() {
    uint64_t val = encode_kmer("ACNT", 4);
    CHECK(val == UINT64_MAX);
}

void test_reverse_complement() {
    // ACGT reverse complement equals ACGT (complement of ACGT is TGCA, reversed gives ACGT)
    uint64_t fwd = encode_kmer("ACGT", 4);
    uint64_t rc  = reverse_complement_kmer(fwd, 4);
    CHECK(rc == fwd);
}

void test_reverse_complement_2() {
    // AAAA -> TTTT
    uint64_t fwd = encode_kmer("AAAA", 4);
    uint64_t rc  = reverse_complement_kmer(fwd, 4);
    uint64_t expected = encode_kmer("TTTT", 4);
    CHECK(rc == expected);
}

void test_canonical() {
    // canonical of AAAA vs TTTT => AAAA (smaller)
    uint64_t fwd = encode_kmer("AAAA", 4);
    uint64_t can = canonical_kmer(fwd, 4);
    CHECK(can == fwd);
}

void test_extract_kmers() {
    std::string seq = "ACGTACGT";
    auto kmers = extract_kmers(seq, 4);
    // Should produce 5 k-mers from length-8 sequence with k=4
    CHECK(kmers.size() == 5);
}

void test_extract_kmers_with_n() {
    std::string seq = "ACGTNACGT";
    auto kmers = extract_kmers(seq, 4);
    // N breaks the window; each side gives 1 k-mer of length>=4
    // left: ACGT -> 1; right: ACGT -> 1
    CHECK(kmers.size() == 2);
}

void test_kmer_set() {
    std::string seq = "AAAAAAA";
    // k=4: all same canonical kmer (AAAA vs TTTT => AAAA)
    auto kset = extract_kmer_set(seq, 4);
    CHECK(kset.size() == 1);
}

int run_kmer_tests() {
    test_encode_basic();
    test_encode_invalid();
    test_reverse_complement();
    test_reverse_complement_2();
    test_canonical();
    test_extract_kmers();
    test_extract_kmers_with_n();
    test_kmer_set();
    return 0;
}
