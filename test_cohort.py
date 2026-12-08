import json
from collections import Counter
from hashlib import sha256
from pathlib import Path
import unittest


class ReleaseCohortTest(unittest.TestCase):
    def test_release_preserves_historical_groups_and_comparison_subset(self):
        path = Path(__file__).with_name("cohort.jsonl")
        rows = [json.loads(line) for line in path.read_text().splitlines()]
        self.assertEqual(len({row["id"] for row in rows}), 2189)
        self.assertEqual(len({row["group"] for row in rows}), len(rows))
        self.assertEqual(Counter(row["split"] for row in rows),
                         {"source": 765, "development": 548, "test": 876})
        self.assertEqual(sum(row["source_role"] == "calibration" for row in rows), 320)
        self.assertEqual(Counter(row["label"] for row in rows
                                  if row["split"] == "test" and row["protst_eligible"]),
                         {0: 114, 1: 645})
        for row in rows:
            self.assertEqual(sha256(row["cds"].encode()).hexdigest(), row["cds_sha256"])
            self.assertNotIn("*", row["protein"])
            self.assertEqual(len(row["cds"]), 3 * (len(row["protein"]) + 1))
            self.assertEqual(row["protst_eligible"], len(row["protein"]) <= 1022)


if __name__ == "__main__":
    unittest.main()
