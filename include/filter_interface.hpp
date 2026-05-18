#pragma once
#include <cstdint>
#include <vector>
#include <string>

class FilterInterface {
public:
    virtual ~FilterInterface() = default;
    virtual bool build(const std::vector<uint64_t>& keys) = 0;
    virtual bool query(uint64_t key) const = 0;
    virtual size_t size_in_bytes() const = 0;
    virtual bool serialize(const std::string& path) const = 0;
    virtual bool deserialize(const std::string& path) = 0;
};
