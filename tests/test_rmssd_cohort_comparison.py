from unittest import TestCase

import numpy as np

from analysis.compare_rmssd_detector_cohort import adjacent_series, distribution
from analysis.validate_publication_beats import window_metrics


class RmssdCohortComparisonTests(TestCase):
    def test_vectorized_window_gate_and_gap_safe_series_match_scalar_checks(self):
        values = np.tile([775., 825., 800., 850.], 250)
        boundaries = np.r_[0., np.cumsum(values / 1000)]
        times = (boundaries[:-1] + boundaries[1:]) / 2
        keep = np.ones(len(values), bool)
        keep[[100, 150, 200]] = False
        keep[400:420] = False
        times, values = times[keep], values[keep]
        grid = np.arange(0, boundaries[-1], 1.)
        actual = adjacent_series(grid, times, values, 40.)
        expected = np.array([window_metrics(center, times, values, 40.)["rmssd_adjacent_ms"] for center in grid])
        self.assertTrue(np.any(np.isfinite(actual)))
        self.assertTrue(np.any(~np.isfinite(actual)))
        np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-10, equal_nan=True)

    def test_missing_sparse_and_below_floor_values_remain_unavailable(self):
        grid = np.arange(600.)
        self.assertTrue(np.isnan(adjacent_series(grid, np.array([]), np.array([]), 40.)).all())
        values = np.full(800, 800.)
        boundaries = np.r_[0., np.cumsum(values / 1000)]
        times = (boundaries[:-1] + boundaries[1:]) / 2
        series = adjacent_series(grid, times, values, 40.)
        self.assertTrue(np.isnan(series).all())
        summary = distribution(series)
        self.assertEqual(summary["n_windows"], 0)
        self.assertIsNone(summary["median_ms"])
