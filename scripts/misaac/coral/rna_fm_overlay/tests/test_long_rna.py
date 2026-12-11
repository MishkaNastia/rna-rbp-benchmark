"""Tests for long-RNA tiling and pair-level multiple-instance pooling."""

import sys
import unittest
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[1]
SPEC = spec_from_file_location("coral_long_rna", ROOT / "src" / "coral" / "long_rna.py")
assert SPEC is not None and SPEC.loader is not None
MODULE = module_from_spec(SPEC)
sys.modules[SPEC.name] = MODULE
SPEC.loader.exec_module(MODULE)

normalized_logsumexp_pool = MODULE.normalized_logsumexp_pool
tile_rna_sequence = MODULE.tile_rna_sequence


class LongRNATests(unittest.TestCase):
    def test_short_sequence_is_unchanged(self) -> None:
        chunk = tile_rna_sequence("ACGU", window_length=1001)[0]
        self.assertEqual((chunk.start, chunk.end, chunk.sequence), (0, 4, "ACGU"))

    def test_tiling_covers_long_sequence_and_aligns_final_window(self) -> None:
        sequence = "A" * 2300
        chunks = tile_rna_sequence(sequence, window_length=1001, stride=500)
        self.assertEqual([(chunk.start, chunk.end) for chunk in chunks], [
            (0, 1001), (500, 1501), (1000, 2001), (1299, 2300),
        ])
        self.assertEqual("".join("1" if any(chunk.start <= pos < chunk.end for chunk in chunks) else "0"
                                 for pos in range(len(sequence))), "1" * len(sequence))

    def test_tiling_rejects_invalid_arguments(self) -> None:
        with self.assertRaisesRegex(ValueError, "nonempty"):
            tile_rna_sequence("")
        with self.assertRaisesRegex(ValueError, "positive"):
            tile_rna_sequence("A", window_length=0)
        with self.assertRaisesRegex(ValueError, "stride"):
            tile_rna_sequence("A", stride=1002)

    def test_pooling_returns_one_logit_per_pair_and_keeps_gradients(self) -> None:
        logits = torch.tensor([0.0, 0.0, 2.0], requires_grad=True)
        pooled = normalized_logsumexp_pool(
            logits, torch.tensor([0, 0, 1], dtype=torch.long), pair_count=2,
        )
        torch.testing.assert_close(pooled, torch.tensor([0.0, 2.0]))
        pooled.sum().backward()
        torch.testing.assert_close(logits.grad, torch.tensor([0.5, 0.5, 1.0]))

    def test_pooling_rejects_missing_parent_pair(self) -> None:
        with self.assertRaisesRegex(ValueError, "no chunks"):
            normalized_logsumexp_pool(
                torch.tensor([1.0]), torch.tensor([1], dtype=torch.long), pair_count=2,
            )


if __name__ == "__main__":
    unittest.main()
