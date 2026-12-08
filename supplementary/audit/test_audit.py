import unittest
import numpy as np
from run_audit import composition, evaluate_margins, project_basis


class AuditTests(unittest.TestCase):
    def test_composition_distinguishes_frame_from_overlapping_counts(self):
        values = composition("ATGAAATAG")
        self.assertEqual(len(values), 387)
        np.testing.assert_allclose([values[:64].sum(), values[64:320].sum(), values[320:384].sum()], 1)
        np.testing.assert_allclose(values[384:386], [2 / 9, 2 / 3])

    def test_auc_distinguishes_offset_from_reversed_ranking(self):
        labels = np.array([0, 0, 1, 1])
        values = evaluate_margins(np.array([[-1., -2., -3., -4.], [-4., -3., -2., -1.]]), labels)
        np.testing.assert_allclose(values["per_margin_auc"], [1., 0.])
        np.testing.assert_allclose(values["per_margin_accuracy"], [.5, .5])

    def test_pca_centers_the_calibration_views(self):
        values = np.arange(10.).reshape(5, 2)
        basis = project_basis(values - values.mean(0), 1)
        np.testing.assert_allclose(abs(basis[:, 0]), np.sqrt(.5))
