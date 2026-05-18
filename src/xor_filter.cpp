#include "xor_filter.hpp"
#include "hash.hpp"
#include <fstream>
#include <vector>
#include <queue>
#include <cmath>
#include <stdexcept>
#include <cstring>

// ---- Hash helpers ----

uint64_t XorFilter::getH0(uint64_t key) const {
    return splitmix64(key ^ seed0_) % segment_size_;
}

uint64_t XorFilter::getH1(uint64_t key) const {
    return splitmix64(key ^ seed1_) % segment_size_;
}

uint64_t XorFilter::getH2(uint64_t key) const {
    return splitmix64(key ^ seed2_) % segment_size_;
}

uint8_t XorFilter::fingerprint(uint64_t key) const {
    uint8_t fp = static_cast<uint8_t>(splitmix64(key ^ (seed0_ * seed1_)) & 0xFF);
    return fp == 0 ? 1 : fp;
}

// ---- Build ----

bool XorFilter::try_build(const std::vector<uint64_t>& keys,
                           uint64_t s0, uint64_t s1, uint64_t s2) {
    size_t n = keys.size();
    size_t total = 3 * segment_size_;

    struct Entry {
        uint64_t xor_mask;
        int count;
    };

    std::vector<Entry> H(total, {0, 0});

    // Phase 1: Populate count and XOR mask
    for (uint64_t key : keys) {
        uint64_t h0 = splitmix64(key ^ s0) % segment_size_;
        uint64_t h1 = splitmix64(key ^ s1) % segment_size_ + segment_size_;
        uint64_t h2 = splitmix64(key ^ s2) % segment_size_ + 2 * segment_size_;
        H[h0].xor_mask ^= key; H[h0].count++;
        H[h1].xor_mask ^= key; H[h1].count++;
        H[h2].xor_mask ^= key; H[h2].count++;
    }

    // Phase 2: Find singletons
    std::queue<size_t> alone;
    for (size_t i = 0; i < total; ++i) {
        if (H[i].count == 1) alone.push(i);
    }

    // Phase 3: Peel
    std::vector<std::pair<size_t, uint64_t>> stack;
    stack.reserve(n);

    while (!alone.empty()) {
        size_t pos = alone.front(); alone.pop();
        if (H[pos].count != 1) continue;

        uint64_t key = H[pos].xor_mask;
        stack.push_back({pos, key});

        // Determine which segment this pos belongs to and remove key from other two
        uint64_t h0 = splitmix64(key ^ s0) % segment_size_;
        uint64_t h1 = splitmix64(key ^ s1) % segment_size_ + segment_size_;
        uint64_t h2 = splitmix64(key ^ s2) % segment_size_ + 2 * segment_size_;

        auto remove_from = [&](size_t p) {
            H[p].xor_mask ^= key;
            H[p].count--;
            if (H[p].count == 1) alone.push(p);
        };

        if (pos == h0) {
            H[pos].count = 0;
            remove_from(h1);
            remove_from(h2);
        } else if (pos == h1) {
            H[pos].count = 0;
            remove_from(h0);
            remove_from(h2);
        } else {
            H[pos].count = 0;
            remove_from(h0);
            remove_from(h1);
        }
    }

    if (stack.size() != n) return false;

    // Phase 4: Assign fingerprints (reverse order)
    std::vector<uint8_t> B(total, 0);

    for (auto it = stack.rbegin(); it != stack.rend(); ++it) {
        size_t pos = it->first;
        uint64_t key = it->second;

        uint8_t fp = static_cast<uint8_t>(splitmix64(key ^ (s0 * s1)) & 0xFF);
        if (fp == 0) fp = 1;

        uint64_t h0 = splitmix64(key ^ s0) % segment_size_;
        uint64_t h1 = splitmix64(key ^ s1) % segment_size_ + segment_size_;
        uint64_t h2 = splitmix64(key ^ s2) % segment_size_ + 2 * segment_size_;

        // Assign B[pos] = fp XOR B[other1] XOR B[other2]
        if (pos == h0) {
            B[h0] = static_cast<uint8_t>(fp ^ B[h1] ^ B[h2]);
        } else if (pos == h1) {
            B[h1] = static_cast<uint8_t>(fp ^ B[h0] ^ B[h2]);
        } else {
            B[h2] = static_cast<uint8_t>(fp ^ B[h0] ^ B[h1]);
        }
    }

    // Store results
    seed0_ = s0; seed1_ = s1; seed2_ = s2;
    fingerprints_ = std::move(B);
    return true;
}

bool XorFilter::build(const std::vector<uint64_t>& keys) {
    if (keys.empty()) return false;
    size_t n = keys.size();
    // segment_size = ceil(1.23 * n / 3) + 32 buffer
    segment_size_ = static_cast<size_t>(std::ceil(1.23 * n / 3.0)) + 32;

    // Try with different seeds
    uint64_t seed_base = 0x517cc1b727220a95ULL;
    for (int attempt = 0; attempt < 100; ++attempt) {
        uint64_t s0 = splitmix64(seed_base + attempt * 3);
        uint64_t s1 = splitmix64(seed_base + attempt * 3 + 1);
        uint64_t s2 = splitmix64(seed_base + attempt * 3 + 2);
        if (try_build(keys, s0, s1, s2)) return true;
    }
    return false;
}

bool XorFilter::query(uint64_t key) const {
    if (fingerprints_.empty()) return false;
    uint8_t fp = static_cast<uint8_t>(splitmix64(key ^ (seed0_ * seed1_)) & 0xFF);
    if (fp == 0) fp = 1;
    uint64_t h0 = splitmix64(key ^ seed0_) % segment_size_;
    uint64_t h1 = splitmix64(key ^ seed1_) % segment_size_ + segment_size_;
    uint64_t h2 = splitmix64(key ^ seed2_) % segment_size_ + 2 * segment_size_;
    return (fingerprints_[h0] ^ fingerprints_[h1] ^ fingerprints_[h2]) == fp;
}

size_t XorFilter::size_in_bytes() const {
    return fingerprints_.size() * sizeof(uint8_t);
}

bool XorFilter::serialize(const std::string& path) const {
    std::ofstream ofs(path, std::ios::binary);
    if (!ofs) return false;
    ofs.write(reinterpret_cast<const char*>(&segment_size_), sizeof(segment_size_));
    ofs.write(reinterpret_cast<const char*>(&seed0_), sizeof(seed0_));
    ofs.write(reinterpret_cast<const char*>(&seed1_), sizeof(seed1_));
    ofs.write(reinterpret_cast<const char*>(&seed2_), sizeof(seed2_));
    size_t sz = fingerprints_.size();
    ofs.write(reinterpret_cast<const char*>(&sz), sizeof(sz));
    ofs.write(reinterpret_cast<const char*>(fingerprints_.data()), static_cast<std::streamsize>(sz));
    return ofs.good();
}

bool XorFilter::deserialize(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) return false;
    ifs.read(reinterpret_cast<char*>(&segment_size_), sizeof(segment_size_));
    ifs.read(reinterpret_cast<char*>(&seed0_), sizeof(seed0_));
    ifs.read(reinterpret_cast<char*>(&seed1_), sizeof(seed1_));
    ifs.read(reinterpret_cast<char*>(&seed2_), sizeof(seed2_));
    size_t sz = 0;
    ifs.read(reinterpret_cast<char*>(&sz), sizeof(sz));
    fingerprints_.resize(sz);
    ifs.read(reinterpret_cast<char*>(fingerprints_.data()), static_cast<std::streamsize>(sz));
    return ifs.good();
}
