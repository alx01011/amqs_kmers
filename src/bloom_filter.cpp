#include "bloom_filter.hpp"
#include "hash.hpp"
#include <fstream>
#include <stdexcept>
#include <cmath>
#include <algorithm>

static const double LN2 = 0.6931471805599453;

BloomFilter::BloomFilter(size_t n, double fpr) {
    if (n == 0) n = 1;
    // m = ceil(-n * ln(p) / (ln(2))^2)
    double m_f = std::ceil(-static_cast<double>(n) * std::log(fpr) / (LN2 * LN2));
    m_ = static_cast<size_t>(m_f);
    // k = ceil(m/n * ln(2))
    double k_f = std::ceil((static_cast<double>(m_) / n) * LN2);
    k_ = static_cast<size_t>(k_f);
    if (k_ < 1) k_ = 1;
    bits_.assign((m_ + 63) / 64, 0ULL);
}

void BloomFilter::set_bit(size_t pos) {
    bits_[pos / 64] |= (1ULL << (pos % 64));
}

bool BloomFilter::get_bit(size_t pos) const {
    return (bits_[pos / 64] >> (pos % 64)) & 1ULL;
}

bool BloomFilter::build(const std::vector<uint64_t>& keys) {
    if (m_ == 0) {
        // Auto-size with default FPR 0.01
        size_t n = keys.empty() ? 1 : keys.size();
        double fpr = 0.01;
        double m_f = std::ceil(-static_cast<double>(n) * std::log(fpr) / (LN2 * LN2));
        m_ = static_cast<size_t>(m_f);
        double k_f = std::ceil((static_cast<double>(m_) / n) * LN2);
        k_ = static_cast<size_t>(k_f);
        if (k_ < 1) k_ = 1;
        bits_.assign((m_ + 63) / 64, 0ULL);
    }
    for (uint64_t key : keys) {
        uint64_t h1, h2;
        get_base_hashes(key, h1, h2);
        // Ensure h2 is odd to avoid zero step
        if (h2 % m_ == 0) h2 = 1;
        for (size_t i = 0; i < k_; ++i) {
            size_t pos = static_cast<size_t>(double_hash(h1, h2, static_cast<uint64_t>(i), m_));
            set_bit(pos);
        }
    }
    return true;
}

bool BloomFilter::query(uint64_t key) const {
    uint64_t h1, h2;
    get_base_hashes(key, h1, h2);
    if (h2 % m_ == 0) h2 = 1;
    for (size_t i = 0; i < k_; ++i) {
        size_t pos = static_cast<size_t>(double_hash(h1, h2, static_cast<uint64_t>(i), m_));
        if (!get_bit(pos)) return false;
    }
    return true;
}

size_t BloomFilter::size_in_bytes() const {
    return bits_.size() * sizeof(uint64_t);
}

bool BloomFilter::serialize(const std::string& path) const {
    std::ofstream ofs(path, std::ios::binary);
    if (!ofs) return false;
    ofs.write(reinterpret_cast<const char*>(&m_), sizeof(m_));
    ofs.write(reinterpret_cast<const char*>(&k_), sizeof(k_));
    size_t words = bits_.size();
    ofs.write(reinterpret_cast<const char*>(&words), sizeof(words));
    ofs.write(reinterpret_cast<const char*>(bits_.data()), static_cast<std::streamsize>(words * sizeof(uint64_t)));
    return ofs.good();
}

bool BloomFilter::deserialize(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) return false;
    ifs.read(reinterpret_cast<char*>(&m_), sizeof(m_));
    ifs.read(reinterpret_cast<char*>(&k_), sizeof(k_));
    size_t words = 0;
    ifs.read(reinterpret_cast<char*>(&words), sizeof(words));
    bits_.resize(words);
    ifs.read(reinterpret_cast<char*>(bits_.data()), static_cast<std::streamsize>(words * sizeof(uint64_t)));
    return ifs.good();
}
