#!/usr/bin/env python3
"""
Sandwiched Learned Bloom Filter using C++ Bloom filters via pybind11.
Bloom filters in native C++ (fast), neural net in PyTorch (GPU).
"""

import os
import pickle
import sys
import numpy as np
import torch
import torch.nn as nn
from typing import List

# Add build directory to path for the pybind11 module.
# This file lives in src/, so the build dir is one level up.
_REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_BUILD_DIR = os.path.join(_REPO_ROOT, "build")
if _BUILD_DIR not in sys.path:
    sys.path.insert(0, _BUILD_DIR)

import genomic_kmer_py  # C++ pybind11 module


class LearnedOracle(nn.Module):
    """Neural network to predict membership probability."""

    def __init__(self, input_size=64, hidden_size=128):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(input_size, hidden_size),
            nn.ReLU(),
            nn.Linear(hidden_size, 64),
            nn.ReLU(),
            nn.Linear(64, 1),
            nn.Sigmoid(),
        )

    def forward(self, x):
        return self.net(x)


class SLBF:
    """Sandwiched Learned Bloom Filter with C++ Bloom backends."""

    def __init__(self, initial_fpr=0.01, backup_fpr=0.01, device="cpu"):
        self.initial_fpr = initial_fpr
        self.backup_fpr = backup_fpr
        self.device = device
        self.oracle = None
        self.initial_filter = None  # genomic_kmer_py.BloomFilter
        self.backup_filter = None   # genomic_kmer_py.BloomFilter
        self.oracle_threshold = 0.5
        # When initial_fpr >= 1.0 the initial Bloom would degenerate (0 hash
        # functions). Treat as a pass-through (no initial filter).
        self._initial_is_passthrough = initial_fpr >= 1.0
        self._backup_is_empty = False
        self.reset_stats()

    def reset_stats(self):
        """Reset per-layer query counters."""
        self.stats = {
            "total_queries": 0,
            "initial_rejected": 0,    # Stopped at initial Bloom (definitely not in set)
            "nn_decided_yes": 0,      # NN scored above threshold (oracle said in-set)
            "nn_decided_no": 0,       # NN scored below threshold (fell through to backup)
            "backup_accepted": 0,     # Backup Bloom said in-set (catches NN's mistakes)
            "backup_rejected": 0,     # Backup Bloom said not in-set (final reject)
        }

    def get_stats_summary(self) -> str:
        """Pretty-printed summary of layer stats."""
        s = self.stats
        n = s["total_queries"]
        if n == 0:
            return "No queries recorded."

        def pct(x):
            return f"{x / n * 100:5.2f}%"

        lines = [
            f"  Total queries:       {n:>10,}",
            f"  ─ Initial rejected:  {s['initial_rejected']:>10,}  ({pct(s['initial_rejected'])})",
            f"  ─ NN said yes:       {s['nn_decided_yes']:>10,}  ({pct(s['nn_decided_yes'])})",
            f"  ─ NN said no:        {s['nn_decided_no']:>10,}  ({pct(s['nn_decided_no'])})",
            f"     ├─ Backup accept: {s['backup_accepted']:>10,}  ({pct(s['backup_accepted'])})",
            f"     └─ Backup reject: {s['backup_rejected']:>10,}  ({pct(s['backup_rejected'])})",
        ]
        return "\n".join(lines)

    def _keys_to_features_batch(self, keys: List[int]) -> np.ndarray:
        keys_arr = np.array(keys, dtype=np.uint64)
        n = len(keys_arr)
        features = np.zeros((n, 64), dtype=np.float32)
        for i in range(64):
            features[:, i] = ((keys_arr >> np.uint64(i)) & np.uint64(1)).astype(np.float32)
        return features

    def train(
        self,
        positive_keys: List[int],
        negative_keys: List[int],
        epochs: int = 10,
        batch_size: int = 4096,
        threshold: float = 0.5,
        max_train_samples: int = 1_000_000,
    ):
        self.oracle_threshold = threshold
        n_pos = len(positive_keys)
        n_neg = len(negative_keys)

        # Subsample for training to fit GPU
        train_pos_keys = positive_keys
        train_neg_keys = negative_keys
        if n_pos > max_train_samples:
            print(f"  Subsampling {max_train_samples}/{n_pos} positive keys")
            indices = np.random.RandomState(42).choice(n_pos, max_train_samples, replace=False)
            train_pos_keys = [positive_keys[i] for i in indices]
        if n_neg > max_train_samples:
            print(f"  Subsampling {max_train_samples}/{n_neg} negative keys")
            indices = np.random.RandomState(43).choice(n_neg, max_train_samples, replace=False)
            train_neg_keys = [negative_keys[i] for i in indices]

        print("  Preparing features...")
        X_pos_train = self._keys_to_features_batch(train_pos_keys)
        X_neg_train = self._keys_to_features_batch(train_neg_keys)

        X_train = np.concatenate([X_pos_train, X_neg_train], axis=0)
        y_train = np.concatenate([
            np.ones((len(train_pos_keys), 1), dtype=np.float32),
            np.zeros((len(train_neg_keys), 1), dtype=np.float32),
        ], axis=0)

        print(f"  Moving training data to {self.device}...")
        X_train_t = torch.from_numpy(X_train).to(self.device)
        y_train_t = torch.from_numpy(y_train).to(self.device)
        del X_train, y_train, X_pos_train, X_neg_train

        # Train NN
        self.oracle = LearnedOracle(input_size=64, hidden_size=128).to(self.device)
        optimizer = torch.optim.Adam(self.oracle.parameters(), lr=0.001)
        criterion = nn.BCELoss()
        n_samples = len(X_train_t)
        print(f"  Training on {n_samples} samples (batch_size={batch_size})...")

        for epoch in range(epochs):
            perm = torch.randperm(n_samples, device=self.device)
            X_shuffled = X_train_t[perm]
            y_shuffled = y_train_t[perm]
            epoch_loss = 0.0
            n_batches = 0
            for i in range(0, n_samples, batch_size):
                bx = X_shuffled[i:i + batch_size]
                by = y_shuffled[i:i + batch_size]
                optimizer.zero_grad()
                pred = self.oracle(bx)
                loss = criterion(pred, by)
                loss.backward()
                optimizer.step()
                epoch_loss += loss.item()
                n_batches += 1
            if (epoch + 1) % max(1, epochs // 5) == 0:
                avg = epoch_loss / max(1, n_batches)
                print(f"  Epoch {epoch + 1}/{epochs}, Loss: {avg:.6f}")

        del X_train_t, y_train_t
        if self.device == "cuda":
            torch.cuda.empty_cache()

        # Find false negatives across ALL positives (streamed)
        print(f"  Identifying oracle false negatives across {n_pos} positive keys...")
        self.oracle.eval()
        chunk_size = 100_000
        false_negative_keys = []

        with torch.no_grad():
            for chunk_start in range(0, n_pos, chunk_size):
                chunk_end = min(chunk_start + chunk_size, n_pos)
                chunk_keys = positive_keys[chunk_start:chunk_end]
                chunk_features = self._keys_to_features_batch(chunk_keys)
                chunk_t = torch.from_numpy(chunk_features).to(self.device)

                preds = []
                for i in range(0, len(chunk_t), batch_size):
                    bp = self.oracle(chunk_t[i:i + batch_size])
                    preds.append(bp.cpu().numpy().flatten())
                preds = np.concatenate(preds)

                for i, p in enumerate(preds):
                    if p < self.oracle_threshold:
                        false_negative_keys.append(chunk_keys[i])

                del chunk_t
                if self.device == "cuda":
                    torch.cuda.empty_cache()

        print(f"  Oracle false negatives: {len(false_negative_keys)}")

        # Build C++ Bloom filters
        if self._initial_is_passthrough:
            print(f"  Skipping initial Bloom filter (initial_fpr={self.initial_fpr} >= 1.0; pass-through)")
            self.initial_filter = None
        else:
            print(f"  Building C++ initial Bloom filter ({n_pos} keys)...")
            self.initial_filter = genomic_kmer_py.BloomFilter(n_pos, self.initial_fpr)
            self.initial_filter.build(positive_keys)

        print(f"  Building C++ backup Bloom filter ({len(false_negative_keys)} keys)...")
        # Use min size 1 for empty backup. it's just a no-op filter
        backup_n = max(1, len(false_negative_keys))
        self.backup_filter = genomic_kmer_py.BloomFilter(backup_n, self.backup_fpr)
        if false_negative_keys:
            self.backup_filter.build(false_negative_keys)
        else:
            self.backup_filter.build([0])

        self._backup_is_empty = len(false_negative_keys) == 0

    def query(self, key: int) -> bool:
        if self.oracle is None:
            raise RuntimeError("SLBF not trained")

        self.stats["total_queries"] += 1

        # C++ initial Bloom (skipped in pass-through mode)
        if not self._initial_is_passthrough:
            if not self.initial_filter.query(key):
                self.stats["initial_rejected"] += 1
                return False

        # PyTorch NN
        features = self._keys_to_features_batch([key])
        X = torch.from_numpy(features).to(self.device)
        with torch.no_grad():
            pred = self.oracle(X).item()

        if pred >= self.oracle_threshold:
            self.stats["nn_decided_yes"] += 1
            return True

        self.stats["nn_decided_no"] += 1

        # C++ backup Bloom (if any false negatives exist)
        if self._backup_is_empty:
            self.stats["backup_rejected"] += 1
            return False
        result = self.backup_filter.query(key)
        if result:
            self.stats["backup_accepted"] += 1
        else:
            self.stats["backup_rejected"] += 1
        return result

    def query_batch(self, keys: List[int], batch_size: int = 4096) -> np.ndarray:
        if self.oracle is None:
            raise RuntimeError("SLBF not trained")

        n = len(keys)
        keys_np = np.asarray(keys, dtype=np.uint64)
        results = np.zeros(n, dtype=bool)

        self.stats["total_queries"] += n

        # C++ initial Bloom (vectorized; skipped in pass-through mode)
        if self._initial_is_passthrough:
            candidate_indices = np.arange(n)
        else:
            passed_initial = self.initial_filter.query_batch(keys_np)
            n_passed = int(passed_initial.sum())
            self.stats["initial_rejected"] += n - n_passed
            candidate_indices = np.where(passed_initial)[0]
            if len(candidate_indices) == 0:
                return results

        # PyTorch NN on candidates only
        candidate_keys = [keys[i] for i in candidate_indices]
        X = self._keys_to_features_batch(candidate_keys)
        X_t = torch.from_numpy(X).to(self.device)

        self.oracle.eval()
        with torch.no_grad():
            preds = []
            for i in range(0, len(X_t), batch_size):
                bp = self.oracle(X_t[i:i + batch_size])
                preds.append(bp.cpu().numpy().flatten())
            all_preds = np.concatenate(preds)

        above = all_preds >= self.oracle_threshold
        n_above = int(above.sum())
        n_below = len(above) - n_above
        self.stats["nn_decided_yes"] += n_above
        self.stats["nn_decided_no"] += n_below

        # For above-threshold,True; for below-threshold check backup
        for idx, candidate_idx in enumerate(candidate_indices):
            if above[idx]:
                results[candidate_idx] = True

        # Below-threshold candidates
        if n_below > 0:
            below_indices = candidate_indices[~above]
            if self._backup_is_empty:
                self.stats["backup_rejected"] += n_below
            else:
                below_keys = keys_np[below_indices]
                backup_results = self.backup_filter.query_batch(below_keys)
                n_backup_accept = int(backup_results.sum())
                self.stats["backup_accepted"] += n_backup_accept
                self.stats["backup_rejected"] += n_below - n_backup_accept
                for i, bi in enumerate(below_indices):
                    results[bi] = backup_results[i]

        return results

    def size_in_bytes(self) -> int:
        oracle_bytes = sum(p.numel() * 4 for p in self.oracle.parameters()) if self.oracle else 0
        initial_bytes = self.initial_filter.size_in_bytes() if (self.initial_filter and not self._initial_is_passthrough) else 0
        backup_bytes = self.backup_filter.size_in_bytes() if (self.backup_filter and not self._backup_is_empty) else 0
        return oracle_bytes + initial_bytes + backup_bytes

    def save(self, path: str):
        os.makedirs(path, exist_ok=True)
        torch.save(self.oracle.state_dict(), os.path.join(path, "oracle.pt"))
        if not self._initial_is_passthrough:
            self.initial_filter.serialize(os.path.join(path, "initial.bloom"))
        if not self._backup_is_empty:
            self.backup_filter.serialize(os.path.join(path, "backup.bloom"))

        metadata = {
            "oracle_threshold": self.oracle_threshold,
            "initial_fpr": self.initial_fpr,
            "backup_fpr": self.backup_fpr,
            "backup_is_empty": self._backup_is_empty,
            "initial_is_passthrough": self._initial_is_passthrough,
        }
        with open(os.path.join(path, "metadata.pkl"), "wb") as f:
            pickle.dump(metadata, f)

    def load(self, path: str):
        with open(os.path.join(path, "metadata.pkl"), "rb") as f:
            metadata = pickle.load(f)
        self.oracle_threshold = metadata["oracle_threshold"]
        self.initial_fpr = metadata["initial_fpr"]
        self.backup_fpr = metadata["backup_fpr"]
        self._backup_is_empty = metadata["backup_is_empty"]
        # Backward-compatible: older saves don't have this flag.
        self._initial_is_passthrough = metadata.get("initial_is_passthrough", False)

        self.oracle = LearnedOracle().to(self.device)
        self.oracle.load_state_dict(torch.load(os.path.join(path, "oracle.pt")))
        self.oracle.eval()

        if not self._initial_is_passthrough:
            self.initial_filter = genomic_kmer_py.BloomFilter()
            self.initial_filter.deserialize(os.path.join(path, "initial.bloom"))

        if not self._backup_is_empty:
            self.backup_filter = genomic_kmer_py.BloomFilter()
            self.backup_filter.deserialize(os.path.join(path, "backup.bloom"))
