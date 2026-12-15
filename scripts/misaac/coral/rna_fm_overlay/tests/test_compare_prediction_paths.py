import sys
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from compare_prediction_paths import classification_metrics


class PredictionPathTests(unittest.TestCase):
    def test_reports_perfect_binary_metrics(self) -> None:
        frame = pd.DataFrame({
            "true_label": [0, 0, 1, 1],
            "prediction": [0, 0, 1, 1],
            "interaction_probability": [0.1, 0.2, 0.8, 0.9],
        })
        self.assertEqual(classification_metrics(frame), {
            "accuracy": 1.0, "balanced_accuracy": 1.0, "f1_macro": 1.0,
            "auroc": 1.0, "auprc": 1.0,
        })


if __name__ == "__main__":
    unittest.main()
