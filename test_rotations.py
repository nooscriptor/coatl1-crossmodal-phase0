import unittest

import numpy as np
from compare_rotations import rotation_scores, validate_ids


class MatchedRotationTest(unittest.TestCase):
    def test_correct_pairing_recovers_a_known_orthogonal_map(self):
        rng = np.random.default_rng(42)
        anchors = rng.normal(size=(80, 4))
        rotation = np.diag([-1, 1, -1, 1])
        references = np.array([[1., 0, 0, 0], [-1., 0, 0, 0]])
        query = references @ rotation
        predictions = rotation_scores(anchors, anchors @ rotation, references, query, rank=4)
        np.testing.assert_array_equal(predictions["rotated"], [0, 1])
        np.testing.assert_array_equal(predictions["projected"], [1, 0])
        self.assertEqual(predictions["shuffled"].shape, (2, 20))

    def test_ids_must_be_identically_ordered_and_disjoint(self):
        validate_ids(["a", "b"], ["a", "b"], ["c"])
        with self.assertRaises(ValueError):
            validate_ids(["a", "b"], ["b", "a"], ["c"])
        with self.assertRaises(ValueError):
            validate_ids(["a", "b"], ["a", "b"], ["b"])
