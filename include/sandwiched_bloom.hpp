#pragma once

#include "filter_interface.hpp"
#include "bloom_filter.hpp"
#include <array>
#include <cstddef>
#include <cstdint>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>

// Sandwiched Learned Bloom Filter (Mitzenmacher 2018).
//
// Three-stage structure:
//   pre_filter (loose Bloom) -> logistic regression model  -> backup (tight Bloom)
//
// Query:
//   1. If pre_filter says NO  -> return false
//   2. If model score ≥ threshold ->return true
//   3. Return backup.query(key)
//
// The model learns per-base and di-nucleotide frequency features from the
// 2-bit encoded k-mer, distinguishing members from random non-members.
// Because pre_filter uses a high FPR, it is very small.  The model absorbs
// most FPs from pre_filter, and backup only needs to cover the ~1% of true
// keys the model would reject.

class SandwichedLearnedBloom : public FilterInterface {
public:
    SandwichedLearnedBloom() = default;
    explicit SandwichedLearnedBloom(int k,
                                    double pre_fpr      = 0.3,
                                    double backup_fpr   = 0.01,
                                    double recall_target = 0.99,
                                    double lambda       = 1e-3,
                                    double lr           = 0.05,
                                    int    epochs       = 50);

    bool   build(const std::vector<uint64_t>& keys) override;
    bool   query(uint64_t key) const override;
    size_t size_in_bytes() const override;
    bool   serialize(const std::string& path) const override;
    bool   deserialize(const std::string& path) override;

    double threshold() const { return threshold_; }
    int    k()         const { return k_; }

private:
    static constexpr uint32_t MAGIC       = 0x534C4232; // "SLB2"
    static constexpr int      NUM_FEATURES = 84; // 4 base + 16 dinuc + 64 trinuc freqs

    int    k_             = 21;
    double pre_fpr_       = 0.3;
    double backup_fpr_    = 0.01;
    double recall_target_ = 0.99;
    double lambda_        = 1e-3;
    double lr_            = 0.05;
    int    epochs_        = 50;
    double threshold_     = 0.0;
    double bias_          = 0.0;

    std::array<double, NUM_FEATURES> weights_ = {};

    BloomFilter pre_filter_;
    BloomFilter backup_;

    // Returns an 84-element feature vector from a 2-bit encoded k-mer:
    std::array<double, NUM_FEATURES> extract_features(uint64_t key) const;

    double model_score(uint64_t key) const;

    // Logistic regression: SGD + cosine LR decay + L2 reg.
    // Capped at 50k pos / 250k neg; half the negatives are 1-base mutations
    // of positives (hard negatives) to force learning of exact genomic patterns.
    void train(const std::vector<uint64_t>& positives,
               const std::vector<uint64_t>& negatives);

    // Random canonical k-mers not present in key_set
    std::vector<uint64_t> generate_negatives(
        const std::unordered_set<uint64_t>& key_set, size_t count) const;

    // Mutate one random base in key and return the canonical form
    uint64_t mutate_one(uint64_t key, std::mt19937_64& rng) const;

    static std::string pre_sidecar_path(const std::string& path);
    static std::string backup_sidecar_path(const std::string& path);
};
