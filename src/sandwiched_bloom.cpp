#include "sandwiched_bloom.hpp"
#include "kmer.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <random>

std::string SandwichedLearnedBloom::pre_sidecar_path(const std::string& path) {
    return path + ".pre.bloom";
}
std::string SandwichedLearnedBloom::backup_sidecar_path(const std::string& path) {
    return path + ".backup.bloom";
}

SandwichedLearnedBloom::SandwichedLearnedBloom(int k, double pre_fpr,
                                               double backup_fpr,
                                               double recall_target,
                                               double lambda, double lr,
                                               int epochs)
    : k_(k), pre_fpr_(pre_fpr), backup_fpr_(backup_fpr),
      recall_target_(recall_target), lambda_(lambda), lr_(lr), epochs_(epochs)
{
    if (k_ <= 0 || k_ > 32)   k_             = 21;
    if (backup_fpr_ <= 0.0 || backup_fpr_ >= 1.0) backup_fpr_ = 0.01;
    // pre_fpr must give the model a realistic budget: cap at 10× backup_fpr so
    // the model only needs to reject ~90% of pre-filter passers to hit target.
    const double max_pre = std::min(0.3, backup_fpr_ * 10.0);
    if (pre_fpr_ <= 0.0 || pre_fpr_ >= 1.0 || pre_fpr_ > max_pre)
        pre_fpr_ = max_pre;
    if (recall_target_ <= 0.0 || recall_target_ >= 1.0) recall_target_ = 0.99;
    if (lambda_ < 0.0) lambda_ = 1e-3;
    if (lr_     <= 0.0) lr_    = 0.05;
    if (epochs_ <= 0)   epochs_ = 50;
    weights_.fill(0.0);
}

std::array<double, SandwichedLearnedBloom::NUM_FEATURES>
SandwichedLearnedBloom::extract_features(uint64_t key) const {
    // Decode all bases upfront for clean indexing
    uint8_t b[32];
    for (int i = 0; i < k_; ++i)
        b[i] = static_cast<uint8_t>((key >> (2 * (k_ - 1 - i))) & 0x3u);

    int base_cnt[4]    = {};
    int dinuc_cnt[16]  = {};
    int trinuc_cnt[64] = {};
    for (int i = 0; i < k_; ++i) {
        ++base_cnt[b[i]];
        if (i >= 1) ++dinuc_cnt [b[i-1] * 4  + b[i]];
        if (i >= 2) ++trinuc_cnt[b[i-2] * 16 + b[i-1] * 4 + b[i]];
    }

    const double inv_k  = 1.0 / static_cast<double>(k_);
    const double inv_km = (k_ > 1) ? 1.0 / static_cast<double>(k_ - 1) : 0.0;
    const double inv_k2 = (k_ > 2) ? 1.0 / static_cast<double>(k_ - 2) : 0.0;

    std::array<double, NUM_FEATURES> feats = {};
    for (int i = 0; i < 4;  ++i) feats[i]      = base_cnt[i]    * inv_k;
    for (int i = 0; i < 16; ++i) feats[4  + i] = dinuc_cnt[i]   * inv_km;
    for (int i = 0; i < 64; ++i) feats[20 + i] = trinuc_cnt[i]  * inv_k2;
    return feats;
}

double SandwichedLearnedBloom::model_score(uint64_t key) const {
    const auto feats = extract_features(key);
    double logit = bias_;
    for (int j = 0; j < NUM_FEATURES; ++j) logit += weights_[j] * feats[j];
    return 1.0 / (1.0 + std::exp(-logit));
}

uint64_t SandwichedLearnedBloom::mutate_one(uint64_t key,
                                            std::mt19937_64& rng) const {
    const int pos   = static_cast<int>(rng() % static_cast<uint64_t>(k_));
    const int shift = 2 * (k_ - 1 - pos);
    const uint8_t cur  = static_cast<uint8_t>((key >> shift) & 0x3u);
    // Pick a different base uniformly (cur+1, cur+2, or cur+3 mod 4)
    const uint8_t next = static_cast<uint8_t>((cur + 1 + rng() % 3) % 4);
    const uint64_t cleared = key & ~(uint64_t(0x3) << shift);
    return canonical_kmer(cleared | (uint64_t(next) << shift), k_);
}

std::vector<uint64_t> SandwichedLearnedBloom::generate_negatives(
    const std::unordered_set<uint64_t>& key_set, size_t count) const
{
    const uint64_t mask = (k_ < 32) ? ((1ULL << (2 * k_)) - 1) : UINT64_MAX;

    std::mt19937_64 rng(0xC0FFEE42);
    std::vector<uint64_t> result;
    result.reserve(count);

    // Source keys for hard-negative mutation
    //capped to avoid OOM on huge sets
    std::vector<uint64_t> src(key_set.begin(), key_set.end());
    if (src.size() > 100'000) src.resize(100'000);

    const size_t hard_count   = count / 2;          //  1-base mutations
    const size_t random_count = count - hard_count;  // fully random

    // for hard negatives mutate a random positive by one base
    size_t attempts = 0;
    while (result.size() < hard_count && attempts < hard_count * 10) {
        ++attempts;
        const uint64_t base = src[rng() % src.size()];
        const uint64_t val  = mutate_one(base, rng);
        if (!key_set.count(val)) result.push_back(val);
    }

    // for random negatives uniform over the k-mer space
    attempts = 0;
    const size_t target = result.size() + random_count;
    while (result.size() < target && attempts < random_count * 20) {
        ++attempts;
        const uint64_t val = canonical_kmer(rng() & mask, k_);
        if (!key_set.count(val)) result.push_back(val);
    }
    return result;
}

// logistic regression training
void SandwichedLearnedBloom::train(const std::vector<uint64_t>& positives,
                                   const std::vector<uint64_t>& negatives)
{
    weights_.fill(0.0);
    bias_ = 0.0;

    // Cap training set size to keep build time bounded on large genomes
    const size_t max_pos = std::min(positives.size(), size_t(50'000));
    const size_t max_neg = std::min(negatives.size(), size_t(250'000));

    std::vector<std::pair<uint64_t, double>> data;
    data.reserve(max_pos + max_neg);
    for (size_t i = 0; i < max_pos; ++i) data.push_back({positives[i], 1.0});
    for (size_t i = 0; i < max_neg; ++i) data.push_back({negatives[i], 0.0});

    std::mt19937_64 rng(42);

    // Small random initialisation avoids the all-zero symmetry breaking problem
    {
        std::normal_distribution<double> init(0.0, 0.01);
        for (auto& w : weights_) w = init(rng);
    }

    for (int epoch = 0; epoch < epochs_; ++epoch) {
        // Cosine learning rate decay: starts at lr_, ends at lr_/10
        const double lr_t = (lr_ / 10.0)
            + 0.5 * (lr_ - lr_ / 10.0)
            * (1.0 + std::cos(M_PI * epoch / static_cast<double>(epochs_)));

        std::shuffle(data.begin(), data.end(), rng);
        for (const auto& [key, label] : data) {
            const auto feats = extract_features(key);
            double logit = bias_;
            for (int j = 0; j < NUM_FEATURES; ++j) logit += weights_[j] * feats[j];
            const double pred = 1.0 / (1.0 + std::exp(-logit));
            const double err  = pred - label;
            for (int j = 0; j < NUM_FEATURES; ++j)
                weights_[j] -= lr_t * (err * feats[j] + lambda_ * weights_[j]);
            bias_ -= lr_t * err;
        }
    }
}

// ── build ─────────────────────────────────────────────────────────────────────

bool SandwichedLearnedBloom::build(const std::vector<uint64_t>& keys) {
    if (keys.empty()) return false;

    // Pre-filter (loose, catches easy non-members cheaply)
    pre_filter_ = BloomFilter(keys.size(), pre_fpr_);
    if (!pre_filter_.build(keys)) return false;

    // Train logistic regression on keys vs. random non-members
    const std::unordered_set<uint64_t> key_set(keys.begin(), keys.end());
    const size_t neg_count = std::min(keys.size() * 5, size_t(250'000));
    const auto negatives = generate_negatives(key_set, neg_count);
    train(keys, negatives);

    // Set threshold so the model recalls at least recall_target_ of true keys
    std::vector<double> scores;
    scores.reserve(keys.size());
    for (uint64_t key : keys) scores.push_back(model_score(key));

    std::vector<double> sorted_scores = scores;
    std::sort(sorted_scores.begin(), sorted_scores.end());
    const size_t q_idx = static_cast<size_t>(
        (1.0 - recall_target_) * static_cast<double>(sorted_scores.size()));
    threshold_ = sorted_scores[std::min(q_idx, sorted_scores.size() - 1)];

    // Build backup Bloom for keys the model would miss (score < threshold)
    std::vector<uint64_t> missed;
    for (size_t i = 0; i < keys.size(); ++i)
        if (scores[i] < threshold_) missed.push_back(keys[i]);

    backup_ = BloomFilter(missed.empty() ? 1 : missed.size(), backup_fpr_);
    if (!missed.empty() && !backup_.build(missed)) return false;

    return true;
}


bool SandwichedLearnedBloom::query(uint64_t key) const {
    if (!pre_filter_.query(key))      return false;
    if (model_score(key) >= threshold_) return true;
    return backup_.query(key);
}

size_t SandwichedLearnedBloom::size_in_bytes() const {
    return NUM_FEATURES * sizeof(double)   // weights
         + sizeof(double)                  // bias
         + pre_filter_.size_in_bytes()
         + backup_.size_in_bytes();
}

bool SandwichedLearnedBloom::serialize(const std::string& path) const {
    std::ofstream ofs(path, std::ios::binary);
    if (!ofs) return false;

    const uint32_t magic   = MAGIC;
    const uint32_t version = 1;
    ofs.write(reinterpret_cast<const char*>(&magic),         sizeof(magic));
    ofs.write(reinterpret_cast<const char*>(&version),       sizeof(version));
    ofs.write(reinterpret_cast<const char*>(&k_),            sizeof(k_));
    ofs.write(reinterpret_cast<const char*>(&pre_fpr_),      sizeof(pre_fpr_));
    ofs.write(reinterpret_cast<const char*>(&backup_fpr_),   sizeof(backup_fpr_));
    ofs.write(reinterpret_cast<const char*>(&recall_target_),sizeof(recall_target_));
    ofs.write(reinterpret_cast<const char*>(&lambda_),       sizeof(lambda_));
    ofs.write(reinterpret_cast<const char*>(&lr_),           sizeof(lr_));
    ofs.write(reinterpret_cast<const char*>(&epochs_),       sizeof(epochs_));
    ofs.write(reinterpret_cast<const char*>(&threshold_),    sizeof(threshold_));
    ofs.write(reinterpret_cast<const char*>(&bias_),         sizeof(bias_));
    ofs.write(reinterpret_cast<const char*>(weights_.data()),
              static_cast<std::streamsize>(NUM_FEATURES * sizeof(double)));
    if (!ofs.good()) return false;

    return pre_filter_.serialize(pre_sidecar_path(path))
        && backup_.serialize(backup_sidecar_path(path));
}

bool SandwichedLearnedBloom::deserialize(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) return false;

    uint32_t magic = 0, version = 0;
    ifs.read(reinterpret_cast<char*>(&magic),   sizeof(magic));
    ifs.read(reinterpret_cast<char*>(&version), sizeof(version));
    if (magic != MAGIC || version != 1) return false;

    ifs.read(reinterpret_cast<char*>(&k_),             sizeof(k_));
    ifs.read(reinterpret_cast<char*>(&pre_fpr_),       sizeof(pre_fpr_));
    ifs.read(reinterpret_cast<char*>(&backup_fpr_),    sizeof(backup_fpr_));
    ifs.read(reinterpret_cast<char*>(&recall_target_), sizeof(recall_target_));
    ifs.read(reinterpret_cast<char*>(&lambda_),        sizeof(lambda_));
    ifs.read(reinterpret_cast<char*>(&lr_),            sizeof(lr_));
    ifs.read(reinterpret_cast<char*>(&epochs_),        sizeof(epochs_));
    ifs.read(reinterpret_cast<char*>(&threshold_),     sizeof(threshold_));
    ifs.read(reinterpret_cast<char*>(&bias_),          sizeof(bias_));
    ifs.read(reinterpret_cast<char*>(weights_.data()),
             static_cast<std::streamsize>(NUM_FEATURES * sizeof(double)));
    if (!ifs.good()) return false;

    return pre_filter_.deserialize(pre_sidecar_path(path))
        && backup_.deserialize(backup_sidecar_path(path));
}
