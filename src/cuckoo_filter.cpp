#include "cuckoo_filter.hpp"
#include "hash.hpp"
#include <fstream>
#include <cstring>
#include <cstdlib>
#include <cmath>

static constexpr uint64_t FINGERPRINT_SEED   = 0xdeadbeefdeadbeefULL;
static constexpr uint64_t KICK_SLOT_MULTIPLIER = 2654435761ULL;

CuckooFilter::CuckooFilter(size_t capacity) {
    // num_buckets = next power of 2 >= capacity / SLOTS_PER_BUCKET
    num_buckets_ = 1;
    size_t needed = (capacity + SLOTS_PER_BUCKET - 1) / SLOTS_PER_BUCKET;
    while (num_buckets_ < needed) num_buckets_ <<= 1;
    if (num_buckets_ < 4) num_buckets_ = 4;
    buckets_.assign(num_buckets_, {0, 0});
}

uint8_t CuckooFilter::fingerprint(uint64_t key) const {
    // Use a different hash from index1 to avoid correlation between fp and bucket index
    uint8_t fp = static_cast<uint8_t>(splitmix64(key ^ FINGERPRINT_SEED) & 0xFF);
    return fp == 0 ? 1 : fp;
}

size_t CuckooFilter::index1(uint64_t key) const {
    return static_cast<size_t>(hash_kmer(key) % num_buckets_);
}

size_t CuckooFilter::index2(size_t i1, uint8_t fp) const {
    // Partial-key cuckoo hashing with power-of-2 buckets.
    // delta must be non-zero and stay in [0, num_buckets_) with & mask so XOR is symmetric:
    // index2(index2(i, fp), fp) == i
    size_t mask = num_buckets_ - 1;
    size_t delta = static_cast<size_t>(splitmix64(static_cast<uint64_t>(fp))) & mask;
    if (delta == 0) delta = 1;  // prevent i1 == i2 (degenerate case)
    return (i1 ^ delta) & mask;
}

bool CuckooFilter::insert(uint64_t key) {
    uint8_t fp = fingerprint(key);
    size_t i1 = index1(key);
    size_t i2 = index2(i1, fp);

    // Try i1
    for (size_t s = 0; s < SLOTS_PER_BUCKET; ++s) {
        if (buckets_[i1][s] == 0) {
            buckets_[i1][s] = fp;
            return true;
        }
    }
    // Try i2
    for (size_t s = 0; s < SLOTS_PER_BUCKET; ++s) {
        if (buckets_[i2][s] == 0) {
            buckets_[i2][s] = fp;
            return true;
        }
    }

    // Kick out from a random bucket (start with i1)
    size_t cur_idx = i1;
    for (size_t kick = 0; kick < MAX_KICKS; ++kick) {
        // Use hash of (kick, cur_idx) for slot selection to avoid deterministic cycles
        size_t slot = static_cast<size_t>(
            splitmix64(static_cast<uint64_t>(kick) * KICK_SLOT_MULTIPLIER ^ cur_idx)
        ) % SLOTS_PER_BUCKET;
        uint8_t evicted = buckets_[cur_idx][slot];
        buckets_[cur_idx][slot] = fp;
        fp = evicted;
        cur_idx = index2(cur_idx, fp);
        for (size_t s = 0; s < SLOTS_PER_BUCKET; ++s) {
            if (buckets_[cur_idx][s] == 0) {
                buckets_[cur_idx][s] = fp;
                return true;
            }
        }
    }
    return false; // filter is full
}

bool CuckooFilter::build(const std::vector<uint64_t>& keys) {
    size_t n = keys.empty() ? 1 : keys.size();

    // Compute initial num_buckets_ from capacity if not already set
    auto compute_buckets = [](size_t n_keys, double scale) -> size_t {
        size_t needed = static_cast<size_t>(
            std::ceil(static_cast<double>(n_keys) * scale / SLOTS_PER_BUCKET)) + 4;
        size_t nb = 4;
        while (nb < needed) nb <<= 1;
        return nb;
    };

    // Try building with progressively more capacity on failure
    for (int attempt = 0; attempt < 4; ++attempt) {
        double scale = 1.5 + attempt * 0.5; // 1.5x, 2.0x, 2.5x, 3.0x
        if (num_buckets_ == 0 || attempt > 0) {
            num_buckets_ = compute_buckets(n, scale);
        }
        buckets_.assign(num_buckets_, {0, 0});
        bool ok = true;
        for (uint64_t key : keys) {
            if (!insert(key)) { ok = false; break; }
        }
        if (ok) return true;
    }
    return false;
}

bool CuckooFilter::query(uint64_t key) const {
    uint8_t fp = fingerprint(key);
    size_t i1 = index1(key);
    size_t i2 = index2(i1, fp);
    for (size_t s = 0; s < SLOTS_PER_BUCKET; ++s) {
        if (buckets_[i1][s] == fp) return true;
        if (buckets_[i2][s] == fp) return true;
    }
    return false;
}

size_t CuckooFilter::size_in_bytes() const {
    return num_buckets_ * SLOTS_PER_BUCKET * sizeof(uint8_t);
}

bool CuckooFilter::serialize(const std::string& path) const {
    std::ofstream ofs(path, std::ios::binary);
    if (!ofs) return false;
    ofs.write(reinterpret_cast<const char*>(&num_buckets_), sizeof(num_buckets_));
    for (const auto& b : buckets_) {
        ofs.write(reinterpret_cast<const char*>(b.data()), SLOTS_PER_BUCKET);
    }
    return ofs.good();
}

bool CuckooFilter::deserialize(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) return false;
    ifs.read(reinterpret_cast<char*>(&num_buckets_), sizeof(num_buckets_));
    buckets_.resize(num_buckets_);
    for (auto& b : buckets_) {
        ifs.read(reinterpret_cast<char*>(b.data()), SLOTS_PER_BUCKET);
    }
    return ifs.good();
}
