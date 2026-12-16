import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from analyze_attention_profile_classification import metric_values


class AttentionProfileClassificationTests(unittest.TestCase):
    def test_metrics_use_fixed_probability_threshold(self) -> None:
        labels = np.array([0, 0, 1, 1])
        probabilities = np.array([0.1, 0.6, 0.4, 0.9])

        metrics = metric_values(labels, probabilities, threshold=0.5)

        self.assertEqual(metrics["accuracy"], 0.5)
        self.assertEqual(metrics["balanced_accuracy"], 0.5)
        self.assertEqual(metrics["f1_macro"], 0.5)
        self.assertEqual(metrics["auroc"], 0.75)
        self.assertAlmostEqual(metrics["auprc"], 5 / 6)


if __name__ == "__main__":
    unittest.main()
