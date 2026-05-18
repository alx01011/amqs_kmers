#include "kmer.hpp"
#include <stdexcept>
#include <cctype>

static int base_encode(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

uint64_t encode_kmer(const char* seq, int k) {
    uint64_t val = 0;
    for (int i = 0; i < k; ++i) {
        int b = base_encode(seq[i]);
        if (b < 0) return UINT64_MAX; // invalid
        val = (val << 2) | static_cast<uint64_t>(b);
    }
    return val;
}

uint64_t reverse_complement_kmer(uint64_t kmer, int k) {
    uint64_t rc = 0;
    for (int i = 0; i < k; ++i) {
        int base = kmer & 3;
        int complement = 3 - base;
        rc = (rc << 2) | static_cast<uint64_t>(complement);
        kmer >>= 2;
    }
    return rc;
}

uint64_t canonical_kmer(uint64_t kmer, int k) {
    uint64_t rc = reverse_complement_kmer(kmer, k);
    return kmer < rc ? kmer : rc;
}

std::vector<uint64_t> extract_kmers(const std::string& seq, int k) {
    std::vector<uint64_t> result;
    if (k <= 0 || static_cast<int>(seq.size()) < k) return result;

    uint64_t current = 0;
    uint64_t mask = (k < 32) ? ((1ULL << (2 * k)) - 1) : UINT64_MAX;
    int valid_count = 0;

    for (size_t i = 0; i < seq.size(); ++i) {
        int b = base_encode(seq[i]);
        if (b < 0) {
            valid_count = 0;
            current = 0;
            continue;
        }
        current = ((current << 2) | static_cast<uint64_t>(b)) & mask;
        ++valid_count;
        if (valid_count >= k) {
            result.push_back(canonical_kmer(current, k));
        }
    }
    return result;
}

std::unordered_set<uint64_t> extract_kmer_set(const std::string& seq, int k) {
    auto vec = extract_kmers(seq, k);
    return std::unordered_set<uint64_t>(vec.begin(), vec.end());
}
