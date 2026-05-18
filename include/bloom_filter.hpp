#pragma once
#include "filter_interface.hpp"
#include <vector>
#include <cstdint>
#include <cmath>
#include <string>

class BloomFilter : public FilterInterface {
public:
    BloomFilter() = default;
    explicit BloomFilter(size_t n, double fpr = 0.01);

    bool build(const std::vector<uint64_t>& keys) override;
    bool query(uint64_t key) const override;
    size_t size_in_bytes() const override;
    bool serialize(const std::string& path) const override;
    bool deserialize(const std::string& path) override;

    size_t num_bits() const { return m_; }
    size_t num_hash_funcs() const { return k_; }

private:
    size_t m_ = 0;  // number of bits
    size_t k_ = 0;  // number of hash functions
    std::vector<uint64_t> bits_;

    void set_bit(size_t pos);
    bool get_bit(size_t pos) const;
};
