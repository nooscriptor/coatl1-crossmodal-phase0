import subprocess
import sys
import unittest
from pathlib import Path

from compare_protst import correctness, paired_interval


class ProtSTTest(unittest.TestCase):
    def test_smoke_is_exposed(self):
        help_text = subprocess.check_output(
            [sys.executable, str(Path(__file__).with_name("run_protst.py")), "--help"], text=True
        )
        self.assertIn("--smoke", help_text)

    def test_match_ids_and_average_shuffled_predictions_per_group(self):
        labels = {"a": 0, "b": 1}
        self.assertEqual(correctness({"a": 0, "b": 1}, labels).tolist(), [1.0, 1.0])
        self.assertEqual(correctness({"a": [0, 1], "b": [0, 0]}, labels).tolist(), [0.5, 0.0])
        with self.assertRaises(ValueError):
            correctness({"a": 0, "extra": 1}, labels)

    def test_paired_interval_is_zero_for_identical_methods(self):
        self.assertEqual(paired_interval([0.0, 0.0, 0.0], [0, 1, 1]), [0.0, 0.0])
