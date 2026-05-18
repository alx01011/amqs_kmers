#!/usr/bin/env python3
"""
Sandwiched Learned Bloom Filter (SLBF) implementation.
"""

import torch
import torch.nn as nn
import numpy as np
import pickle
import os
from typing import Tuple, List, Set
from pathlib import Path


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
    """Sandwiched Learned Bloom Filter."""

    def __init__(self, initial_fpr=0.01, backup_fpr=0.01, device="cpu"):
        """
        Initialize SLBF.

        Args:
            initial_fpr: False positive rate for initial Bloom filter
            backup_fpr: False positive rate for backup Bloom filter
            device: 'cpu' or 'cuda'
        """
        self.initial_fpr = initial_fpr
        self.backup_fpr = backup_fpr
        self.device = device
        self.oracle = None
        self.initial_filter = {}
        self.backup_filter = {}
        self.oracle_threshold = 0.5
        self.false_negatives_from_oracle = set()

    def _key_to_features(self, key: int, feature_dim: int = 64) -> np.ndarray:
        """Convert a uint64 key to feature vector."""
        features = []
        temp = key
        for i in range(feature_dim):
            features.append(float((temp >> i) & 1))
        return np.array(features, dtype=np.float32)

    def _bloom_filter_hash(self, key: int, num_hashes: int) -> List[int]:
        """Generate full-range hash positions for Bloom filter."""
        hashes = []
        for i in range(num_hashes):
            # Use (key, salt) tuple for independent hash functions
            h = hash((key, i)) & 0xFFFFFFFFFFFFFFFF
            hashes.append(h)
        return hashes

    def _keys_to_features_batch(self, keys: List[int]) -> np.ndarray:
        """Vectorized conversion of keys to feature matrix."""
        keys_arr = np.array(keys, dtype=np.uint64)
        n = len(keys_arr)
        features = np.zeros((n, 64), dtype=np.float32)
        for i in range(64):
            features[:, i] = ((keys_arr >> i) & 1).astype(np.float32)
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
        """
        Train the SLBF on positive and negative keys.

        Args:
            positive_keys: Keys that should be in the set
            negative_keys: Keys that should not be in the set
            epochs: Training epochs
            batch_size: Batch size (larger = better GPU utilization)
            threshold: Decision threshold for learned oracle
            max_train_samples: Cap on training samples per class (prevents OOM)
        """
        self.oracle_threshold = threshold
        n_pos = len(positive_keys)
        n_neg = len(negative_keys)

        # Subsample training data for very large datasets to avoid OOM
        train_pos_keys = positive_keys
        train_neg_keys = negative_keys
        if n_pos > max_train_samples:
            print(f"  Subsampling {max_train_samples}/{n_pos} positive keys for training")
            indices = np.random.RandomState(42).choice(n_pos, max_train_samples, replace=False)
            train_pos_keys = [positive_keys[i] for i in indices]
        if n_neg > max_train_samples:
            print(f"  Subsampling {max_train_samples}/{n_neg} negative keys for training")
            indices = np.random.RandomState(43).choice(n_neg, max_train_samples, replace=False)
            train_neg_keys = [negative_keys[i] for i in indices]

        # Vectorized feature extraction
        print("  Preparing features...")
        X_pos_train = self._keys_to_features_batch(train_pos_keys)
        X_neg_train = self._keys_to_features_batch(train_neg_keys)

        X_train = np.concatenate([X_pos_train, X_neg_train], axis=0)
        y_train = np.concatenate([
            np.ones((len(train_pos_keys), 1), dtype=np.float32),
            np.zeros((len(train_neg_keys), 1), dtype=np.float32),
        ], axis=0)

        # Move training subset to device once
        print(f"  Moving training data to {self.device}...")
        X_train_t = torch.from_numpy(X_train).to(self.device)
        y_train_t = torch.from_numpy(y_train).to(self.device)

        # Free CPU copies
        del X_train, y_train, X_pos_train, X_neg_train

        # Initialize and train oracle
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
                batch_X = X_shuffled[i : i + batch_size]
                batch_y = y_shuffled[i : i + batch_size]

                optimizer.zero_grad()
                pred = self.oracle(batch_X)
                loss = criterion(pred, batch_y)
                loss.backward()
                optimizer.step()

                epoch_loss += loss.item()
                n_batches += 1

            if (epoch + 1) % max(1, epochs // 5) == 0:
                avg_loss = epoch_loss / max(1, n_batches)
                print(f"  Epoch {epoch + 1}/{epochs}, Loss: {avg_loss:.6f}")

        # Free training data from GPU
        del X_train_t, y_train_t
        if self.device == "cuda":
            torch.cuda.empty_cache()

        # Evaluate oracle on ALL positive keys (streamed in chunks to avoid OOM)
        print(f"  Identifying oracle false negatives across all {n_pos} positive keys...")
        self.oracle.eval()
        chunk_size = 100_000  # Process 100K keys at a time

        with torch.no_grad():
            for chunk_start in range(0, n_pos, chunk_size):
                chunk_end = min(chunk_start + chunk_size, n_pos)
                chunk_keys = positive_keys[chunk_start:chunk_end]
                chunk_features = self._keys_to_features_batch(chunk_keys)
                chunk_t = torch.from_numpy(chunk_features).to(self.device)

                # Process within chunk in batches
                chunk_preds = []
                for i in range(0, len(chunk_t), batch_size):
                    batch_pred = self.oracle(chunk_t[i : i + batch_size])
                    chunk_preds.append(batch_pred.cpu().numpy().flatten())
                chunk_preds = np.concatenate(chunk_preds)

                for i, pred in enumerate(chunk_preds):
                    if pred < self.oracle_threshold:
                        self.false_negatives_from_oracle.add(chunk_keys[i])

                del chunk_t
                if self.device == "cuda":
                    torch.cuda.empty_cache()

        print(f"  Oracle false negatives: {len(self.false_negatives_from_oracle)}")

        # Build Bloom filters
        self._build_initial_bloom_filter(positive_keys)
        self._build_backup_bloom_filter(self.false_negatives_from_oracle)

    def _build_initial_bloom_filter(self, keys: List[int]):
        """Build initial Bloom filter from keys."""
        num_hashes = max(1, int(-np.log2(self.initial_fpr)))
        filter_size = max(100, int(len(keys) * 10 / np.log(2)))

        self.initial_filter = {
            "size": filter_size,
            "hashes": num_hashes,
            "bits": set(),
        }

        for key in keys:
            hash_positions = self._bloom_filter_hash(key, num_hashes)
            for pos in hash_positions:
                self.initial_filter["bits"].add(pos % filter_size)

    def _build_backup_bloom_filter(self, keys: List[int]):
        """Build backup Bloom filter from keys."""
        if not keys:
            self.backup_filter = {"size": 10, "hashes": 1, "bits": set()}
            return

        num_hashes = max(1, int(-np.log2(self.backup_fpr)))
        filter_size = max(100, int(len(keys) * 10 / np.log(2)))

        self.backup_filter = {
            "size": filter_size,
            "hashes": num_hashes,
            "bits": set(),
        }

        for key in keys:
            hash_positions = self._bloom_filter_hash(key, num_hashes)
            for pos in hash_positions:
                self.backup_filter["bits"].add(pos % filter_size)

    def query(self, key: int) -> bool:
        """
        Query membership using SLBF.

        Returns True if key is likely in the set.
        """
        if self.oracle is None:
            raise RuntimeError("SLBF not trained yet")

        # Check initial Bloom filter
        hash_positions = self._bloom_filter_hash(key, self.initial_filter["hashes"])
        for pos in hash_positions:
            if (pos % self.initial_filter["size"]) not in self.initial_filter["bits"]:
                return False  # Definitely not in set

        # Query learned oracle
        features = self._key_to_features(key)
        X = torch.from_numpy(features.reshape(1, -1)).to(self.device)
        with torch.no_grad():
            pred = self.oracle(X).item()

        if pred >= self.oracle_threshold:
            return True  # Oracle says yes

        # Check backup Bloom filter
        hash_positions = self._bloom_filter_hash(key, self.backup_filter["hashes"])
        for pos in hash_positions:
            if (pos % self.backup_filter["size"]) not in self.backup_filter["bits"]:
                return False

        return True

    def query_batch(self, keys: List[int], batch_size: int = 4096) -> np.ndarray:
        """
        Query multiple keys at once - significantly faster on GPU.

        Returns boolean array indicating membership for each key.
        """
        if self.oracle is None:
            raise RuntimeError("SLBF not trained yet")

        n = len(keys)
        results = np.zeros(n, dtype=bool)

        # Initial Bloom filter check (on CPU since it's set lookup)
        passed_initial = np.zeros(n, dtype=bool)
        initial_size = self.initial_filter["size"]
        initial_bits = self.initial_filter["bits"]
        initial_hashes = self.initial_filter["hashes"]

        for i, key in enumerate(keys):
            hash_positions = self._bloom_filter_hash(key, initial_hashes)
            passed = True
            for pos in hash_positions:
                if (pos % initial_size) not in initial_bits:
                    passed = False
                    break
            passed_initial[i] = passed

        # Query learned oracle for keys that passed initial filter
        candidate_indices = np.where(passed_initial)[0]
        if len(candidate_indices) == 0:
            return results

        candidate_keys = [keys[i] for i in candidate_indices]
        X = self._keys_to_features_batch(candidate_keys)
        X_t = torch.from_numpy(X).to(self.device)

        self.oracle.eval()
        with torch.no_grad():
            preds = []
            for i in range(0, len(X_t), batch_size):
                batch_pred = self.oracle(X_t[i : i + batch_size])
                preds.append(batch_pred.cpu().numpy().flatten())
            all_preds = np.concatenate(preds)

        # For keys above threshold, return True
        # For keys below threshold, check backup filter
        backup_size = self.backup_filter["size"]
        backup_bits = self.backup_filter["bits"]
        backup_hashes = self.backup_filter["hashes"]

        for idx, candidate_idx in enumerate(candidate_indices):
            if all_preds[idx] >= self.oracle_threshold:
                results[candidate_idx] = True
            else:
                # Check backup filter
                key = keys[candidate_idx]
                hash_positions = self._bloom_filter_hash(key, backup_hashes)
                passed = True
                for pos in hash_positions:
                    if (pos % backup_size) not in backup_bits:
                        passed = False
                        break
                results[candidate_idx] = passed

        return results

    def save(self, path: str):
        """Save SLBF to disk."""
        os.makedirs(path, exist_ok=True)

        # Save oracle model
        if self.oracle:
            torch.save(self.oracle.state_dict(), os.path.join(path, "oracle.pt"))

        # Save filters and metadata
        metadata = {
            "initial_filter": self.initial_filter,
            "backup_filter": self.backup_filter,
            "oracle_threshold": self.oracle_threshold,
            "initial_fpr": self.initial_fpr,
            "backup_fpr": self.backup_fpr,
        }
        with open(os.path.join(path, "metadata.pkl"), "wb") as f:
            pickle.dump(metadata, f)

    def load(self, path: str):
        """Load SLBF from disk."""
        # Load metadata
        with open(os.path.join(path, "metadata.pkl"), "rb") as f:
            metadata = pickle.load(f)

        self.initial_filter = metadata["initial_filter"]
        self.backup_filter = metadata["backup_filter"]
        self.oracle_threshold = metadata["oracle_threshold"]
        self.initial_fpr = metadata["initial_fpr"]
        self.backup_fpr = metadata["backup_fpr"]

        # Load oracle model
        self.oracle = LearnedOracle().to(self.device)
        self.oracle.load_state_dict(torch.load(os.path.join(path, "oracle.pt")))
        self.oracle.eval()
