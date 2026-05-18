cmake_minimum_required(VERSION 3.14)
project(genomic_kmer CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Sources
set(LIB_SOURCES
    src/kmer.cpp
    src/fasta_parser.cpp
    src/bloom_filter.cpp
    src/xor_filter.cpp
    src/xor16_filter.cpp
    src/cuckoo_filter.cpp
    src/benchmark.cpp
)

add_library(genomic_kmer_lib ${LIB_SOURCES})
target_include_directories(genomic_kmer_lib PUBLIC include)
set_target_properties(genomic_kmer_lib PROPERTIES POSITION_INDEPENDENT_CODE ON)

add_executable(genomic_kmer src/main.cpp)
target_link_libraries(genomic_kmer genomic_kmer_lib)

# Python bindings (optional, requires pybind11)
find_package(pybind11 CONFIG QUIET)
if(NOT pybind11_FOUND)
    # Try via Python's pybind11
    execute_process(
        COMMAND ${CMAKE_COMMAND} -E env python3 -m pybind11 --cmakedir
        OUTPUT_VARIABLE PYBIND11_CMAKE_DIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
        ERROR_QUIET
    )
    if(PYBIND11_CMAKE_DIR)
        list(APPEND CMAKE_PREFIX_PATH ${PYBIND11_CMAKE_DIR})
        find_package(pybind11 CONFIG QUIET)
    endif()
endif()

if(pybind11_FOUND)
    pybind11_add_module(genomic_kmer_py python/bindings.cpp)
    target_link_libraries(genomic_kmer_py PRIVATE genomic_kmer_lib)
    message(STATUS "pybind11 found - building Python bindings")
else()
    message(STATUS "pybind11 NOT found - skipping Python bindings (pip install pybind11)")
endif()

# Tests
enable_testing()
set(TEST_SOURCES
    tests/test_main.cpp
    tests/test_kmer.cpp
    tests/test_bloom.cpp
    tests/test_xor.cpp
    tests/test_xor16.cpp
    tests/test_cuckoo.cpp
)
add_executable(run_tests ${TEST_SOURCES})
target_link_libraries(run_tests genomic_kmer_lib)
target_include_directories(run_tests PRIVATE tests)
add_test(NAME unit_tests COMMAND run_tests)
