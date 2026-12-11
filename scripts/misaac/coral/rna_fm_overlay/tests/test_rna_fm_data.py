"""Tests for grouped long-RNA chunk batches."""

import sys
import types
import unittest
import hashlib
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[1]
PACKAGE = types.ModuleType("coral")
PACKAGE.__path__ = [str(ROOT / "src" / "coral")]
sys.modules.setdefault("coral", PACKAGE)
SPEC = spec_from_file_location("coral.rna_fm_data", ROOT / "src" / "coral" / "rna_fm_data.py")
assert SPEC is not None and SPEC.loader is not None
MODULE = module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)
RNAFMChunkCollator = MODULE.RNAFMChunkCollator


class FakeRNAEncoder:
    def tokenize(self, sequences):
        self.sequences = list(sequences)
        token_count = max(map(len, sequences)) + 2
        ids = torch.ones((len(sequences), token_count), dtype=torch.long)
        return {"input_ids": ids, "attention_mask": torch.ones_like(ids)}


class FakeProteinTokenizer:
    def __call__(self, sequences, *, padding, truncation, return_tensors):
        self.sequences = list(sequences)
        self.options = (padding, truncation, return_tensors)
        ids = torch.ones((len(sequences), 3), dtype=torch.long)
        return {"input_ids": ids, "attention_mask": torch.ones_like(ids)}


class RNAFMChunkCollatorTests(unittest.TestCase):
    def setUp(self) -> None:
        self.rna_encoder = FakeRNAEncoder()
        self.protein_tokenizer = FakeProteinTokenizer()
        self.collator = RNAFMChunkCollator(
            self.rna_encoder, self.protein_tokenizer, window_length=1001, stride=500,
        )

    def test_retains_one_label_per_parent_pair(self) -> None:
        batch = self.collator([
            {"RNA_id": "short", "Protein_id": "P1", "RNA_seqs": "A" * 4, "Prot_seqs": "MK", "labels": 0},
            {"RNA_id": "long", "Protein_id": "P2", "RNA_seqs": "C" * 2300, "Prot_seqs": "QW", "labels": 1},
        ])
        self.assertEqual(self.rna_encoder.sequences, ["A" * 4, "C" * 1001, "C" * 1001, "C" * 1001, "C" * 1001])
        self.assertEqual(self.protein_tokenizer.sequences, ["MK", "QW", "QW", "QW", "QW"])
        self.assertEqual(batch["chunk_to_pair"].tolist(), [0, 1, 1, 1, 1])
        self.assertEqual(batch["pair_labels"].tolist(), [0, 1])
        self.assertEqual(batch["chunk_starts"].tolist(), [0, 0, 500, 1000, 1299])
        self.assertEqual(batch["pair_ids"], ["short|P1", "long|P2"])

    def test_rejects_non_binary_labels(self) -> None:
        with self.assertRaisesRegex(ValueError, "non-binary"):
            self.collator([
                {"RNA_id": "r", "Protein_id": "p", "RNA_seqs": "A", "Prot_seqs": "M", "labels": 2},
            ])

    def test_uses_protein_state_cache_without_tokenizing_proteins(self) -> None:
        sequence = "MK"
        cache = {"embeddings": {"P": {
            "last_hidden_state": torch.ones(3, 640),
            "sequence_sha256": hashlib.sha256(sequence.encode()).hexdigest(),
        }}}
        collator = RNAFMChunkCollator(
            self.rna_encoder, protein_state_cache=cache, window_length=1001, stride=500,
        )
        batch = collator([
            {"RNA_id": "r", "Protein_id": "P", "RNA_seqs": "A", "Prot_seqs": sequence, "labels": 1},
        ])
        self.assertNotIn("input_ids", batch["protein_batch"])
        self.assertEqual(batch["protein_hidden_states"].shape, (1, 3, 640))


if __name__ == "__main__":
    unittest.main()
