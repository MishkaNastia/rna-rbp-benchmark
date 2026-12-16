import sys
import unittest
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from compare_eclip_length_metrics import length_from_path, per_rbp_slopes


class EclipLengthMetricTests(unittest.TestCase):
    def test_parses_length_and_estimates_change_per_doubling(self) -> None:
        table = pd.DataFrame({
            "rbp": ["A", "A", "B", "B"],
            "length": [101, 202, 101, 202],
            "accuracy": [0.50, 0.60, 0.40, 0.45],
        })

        self.assertEqual(length_from_path(Path("eclip_l1001_test_classification_metrics")), 1001)
        self.assertAlmostEqual(per_rbp_slopes(table, "accuracy")[0], 0.10)
        self.assertAlmostEqual(per_rbp_slopes(table, "accuracy")[1], 0.05)


if __name__ == "__main__":
    unittest.main()
