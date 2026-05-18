#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/numpy.h>
#include <vector>
#include <cstdint>
#include <string>

#include "bloom_filter.hpp"

namespace py = pybind11;

// Vectorized query: takes a numpy uint64 array, returns numpy bool array.
// Loops in C++ to avoid pybind11 call overhead per key.
static py::array_t<bool> bloom_query_batch(const BloomFilter& bf,
                                            py::array_t<uint64_t> keys) {
    py::buffer_info buf = keys.request();
    if (buf.ndim != 1) {
        throw std::runtime_error("keys must be a 1-D array");
    }
    auto n = static_cast<size_t>(buf.shape[0]);
    auto* data = static_cast<const uint64_t*>(buf.ptr);

    auto result = py::array_t<bool>(n);
    auto* out = static_cast<bool*>(result.request().ptr);

    for (size_t i = 0; i < n; ++i) {
        out[i] = bf.query(data[i]);
    }
    return result;
}

PYBIND11_MODULE(genomic_kmer_py, m) {
    m.doc() = "Python bindings for genomic_kmer C++ filters";

    py::class_<BloomFilter>(m, "BloomFilter")
        .def(py::init<>(), "Default constructor (deserialize after)")
        .def(py::init<size_t, double>(),
             py::arg("n_keys"), py::arg("fpr") = 0.01,
             "Construct sized for n_keys at given target FPR")
        .def("build", &BloomFilter::build,
             py::arg("keys"),
             "Build filter from list of uint64 keys")
        .def("query", &BloomFilter::query,
             py::arg("key"),
             "Query single key (returns bool)")
        .def("query_batch", &bloom_query_batch,
             py::arg("keys"),
             "Query a numpy array of uint64 keys, returns numpy bool array")
        .def("size_in_bytes", &BloomFilter::size_in_bytes)
        .def("num_bits", &BloomFilter::num_bits)
        .def("num_hash_funcs", &BloomFilter::num_hash_funcs)
        .def("serialize", &BloomFilter::serialize, py::arg("path"))
        .def("deserialize", &BloomFilter::deserialize, py::arg("path"));
}
