from unittest import TestCase

import numpy as np

from analysis.validate_publication_beats import (
    replay_cleaning, synthetic_checks, window_metrics,
)
from pat_toolbox.core.pr_cleaning import detect_pat_peaks, extract_clean_pr_from_pat


class PublicationBeatValidationTests(TestCase):
    def test_secondary_humps_are_removed_without_suppressing_true_fast_variability(self):
        results = synthetic_checks()
        secondary, variable = results
        self.assertEqual(secondary["legacy"]["precision"], .5)
        self.assertEqual(secondary["candidate_fraction_0_5"]["precision"], 1.)
        self.assertLess(secondary["plain_detected_rmssd_candidate_ms"], 1e-6)
        self.assertGreater(variable["candidate_fraction_0_5"]["recall"], .99)
        self.assertAlmostEqual(variable["plain_detected_rmssd_legacy_ms"],
                               variable["plain_detected_rmssd_candidate_ms"])
        self.assertGreater(variable["plain_detected_rmssd_candidate_ms"], 200.)

    def test_validation_cleaning_replay_preserves_original_algorithm(self):
        fs = 40.
        t = np.arange(0, 600, 1 / fs)
        phase = 1.1 * t + .09 * np.sin(2 * np.pi * .1 * t)
        signal = np.sin(2 * np.pi * phase) + .2 * np.sin(4 * np.pi * phase)
        _, peaks = detect_pat_peaks(signal, fs)
        seconds, midpoints, _ = extract_clean_pr_from_pat(signal, fs)
        replay_ms, replay_t = replay_cleaning(peaks, fs)
        np.testing.assert_array_equal(replay_ms, seconds * 1000)
        np.testing.assert_array_equal(replay_t, midpoints)

    def test_omitted_intervals_break_physical_adjacency(self):
        values = np.tile([800., 825., 775., 800.], 120)
        edges = np.r_[0., np.cumsum(values / 1000)]
        midpoints = (edges[:-1] + edges[1:]) / 2
        keep = np.ones(len(values), bool)
        keep[[100, 150, 200]] = False
        result = window_metrics(150., midpoints[keep], values[keep], 40.)
        self.assertTrue(result["time_domain_gate_passed"])
        self.assertLess(result["n_adjacent_differences"], result["n_legacy_differences"])
        self.assertGreater(result["native_interval_coverage"], .95)
