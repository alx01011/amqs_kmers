#pragma once
#include "filter_interface.hpp"
#include <vector>
#include <cstdint>
#include <string>

class XorFilter16 : public FilterInterface {
public:
    XorFilter16() = default;

    bool build(const std::vector<uint64_t>& keys) override;
    bool query(uint64_t key) const override;
    size_t size_in_bytes() const override;
    bool serialize(const std::string& path) const override;
    bool deserialize(const std::string& path) override;

private:
    size_t segment_size_ = 0;
    uint64_t seed0_ = 0;
    uint64_t seed1_ = 0;
    uint64_t seed2_ = 0;
    std::vector<uint16_t> fingerprints_;

    uint64_t getH0(uint64_t key) const;
    uint64_t getH1(uint64_t key) const;
    uint64_t getH2(uint64_t key) const;

    uint16_t fingerprint(uint64_t key) const;

    bool try_build(const std::vector<uint64_t>& keys,
                   uint64_t s0, uint64_t s1, uint64_t s2);
};
