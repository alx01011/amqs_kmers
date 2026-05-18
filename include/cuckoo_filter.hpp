#pragma once
#include "filter_interface.hpp"
#include <vector>
#include <array>
#include <cstdint>
#include <string>

class CuckooFilter : public FilterInterface {
public:
    static constexpr size_t SLOTS_PER_BUCKET = 2;
    static constexpr size_t MAX_KICKS = 500;

    CuckooFilter() = default;
    explicit CuckooFilter(size_t capacity);

    bool build(const std::vector<uint64_t>& keys) override;
    bool query(uint64_t key) const override;
    size_t size_in_bytes() const override;
    bool serialize(const std::string& path) const override;
    bool deserialize(const std::string& path) override;

    bool insert(uint64_t key);

private:
    size_t num_buckets_ = 0;
    std::vector<std::array<uint8_t, SLOTS_PER_BUCKET>> buckets_;

    uint8_t fingerprint(uint64_t key) const;
    size_t index1(uint64_t key) const;
    size_t index2(size_t i1, uint8_t fp) const;
};
