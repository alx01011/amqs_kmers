#pragma once
#include <cstdint>

inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

inline uint64_t hash_kmer(uint64_t kmer) {
    return splitmix64(kmer);
}

// Double hashing: h_i(x) = h1(x) + i * h2(x) mod m
inline uint64_t double_hash(uint64_t h1, uint64_t h2, uint64_t i, uint64_t m) {
    return (h1 + i * h2) % m;
}

// Get two base hashes from a key
inline void get_base_hashes(uint64_t key, uint64_t& h1, uint64_t& h2) {
    h1 = splitmix64(key);
    h2 = splitmix64(key ^ 0xdeadbeefcafeULL);
}
