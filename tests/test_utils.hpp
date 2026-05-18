#pragma once
#include <iostream>

inline int& global_failures() {
    static int n = 0;
    return n;
}

#define CHECK(expr) do { \
    if (!(expr)) { \
        std::cerr << "FAIL: " << #expr << " at " << __FILE__ << ":" << __LINE__ << "\n"; \
        ++global_failures(); \
    } \
} while(0)
