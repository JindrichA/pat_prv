from dataclasses import asdict
import unittest

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pat_toolbox import config
from pat_toolbox.core.pr_cleaning import extract_clean_pr_from_pat
from pat_toolbox.metrics.prv_frequency_domain import _lf_hf_from_pr
from pat_toolbox.metrics.prv_time_domain import _rmssd, _sdnn
from pat_toolbox.plotting.methods_data import prepare_methods_example, prepare_overnight_display
from pat_toolbox.plotting.publication_methods import build_methods_figure
from pat_toolbox.plotting.publication_compact import build_compact_methods_figure, rmssd_geometry
from pat_toolbox.publication_methods_export import _json_value


class PublicationMethodsTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fs = 40.
        t = np.arange(0., 720., 1 / cls.fs)
        phase = 1.1 * t + .08 * np.sin(2 * np.pi * .08 * t) + .03 * np.sin(2 * np.pi * .25 * t)
        cls.signal = np.sin(2 * np.pi * phase)
        cls.aux = pd.DataFrame({"time_sec": np.arange(720.), "stage_code": np.ones(720)})
        pr_sec, cls.pr_mid, _ = extract_clean_pr_from_pat(cls.signal, cls.fs)
        cls.pr_ms = pr_sec * 1000
        cls.example = prepare_methods_example(cls.signal, cls.fs, cls.pr_mid, cls.pr_ms, cls.aux)

    def tearDown(self):
        plt.close("all")

    def test_examples_use_exact_shared_metric_and_spectral_samples(self):
        ex = self.example
        self.assertAlmostEqual(ex.rmssd_ms, _rmssd(ex.time_pr_ms))
        self.assertAlmostEqual(ex.sdnn_ms, _sdnn(ex.time_pr_ms))
        lf, hf, _ = _lf_hf_from_pr(ex.spectral_pr_ms, ex.spectral_pr_t_sec, config.PRV_TACHO_RESAMPLE_HZ)
        self.assertAlmostEqual(lf, ex.lf_ms2)
        self.assertAlmostEqual(hf, ex.hf_ms2)
        for low, high, expected in [(.04, .15, lf), (.15, .40, hf)]:
            band = (ex.frequency_hz >= low) & (ex.frequency_hz < high)
            self.assertAlmostEqual(np.trapz(ex.density_ms2_per_hz[band], ex.frequency_hz[band]), expected)
        self.assertTrue(np.all(ex.time_pr_t_sec >= ex.center_sec - ex.time_window_sec / 2))
        self.assertTrue(np.all(ex.time_pr_t_sec < ex.center_sec + ex.time_window_sec / 2))

    def test_waveform_is_native_data_and_counts_are_nonoverlapping(self):
        ex = self.example
        indices = np.rint(ex.waveform_t_sec * self.fs).astype(int)
        np.testing.assert_array_equal(ex.waveform_raw, self.signal[indices])
        self.assertAlmostEqual(np.median(np.diff(ex.waveform_t_sec)), 1 / self.fs)
        c = ex.counts
        self.assertEqual(c["detected_intervals"], sum(c[k] for k in [
            "removed_by_interval_cleaning", "removed_by_sleep_policy",
            "removed_by_event_quality_desaturation", "retained_for_analysis",
        ]))
        self.assertEqual(c["clean_intervals"], self.pr_mid.size)

    def test_selection_does_not_fabricate_a_nrem_example(self):
        for stage in [0., 3., np.nan]:
            aux = self.aux.copy()
            aux["stage_code"] = stage
            with self.assertRaises(ValueError):
                prepare_methods_example(self.signal, self.fs, self.pr_mid, self.pr_ms, aux)
        with self.assertRaises(ValueError):
            prepare_methods_example(self.signal, self.fs, self.pr_mid, self.pr_ms, None)

    def test_figure_contains_four_native_metric_rows_and_no_ratio(self):
        t = np.arange(720.)
        tv = {"sdnn_ms": np.full(t.size, 40.), "spectral_t_sec": t[::120],
              "lf_fixed": np.full(t[::120].size, 100.), "hf_fixed": np.full(t[::120].size, 50.)}
        summary = {}
        for prefix in ["rmssd", "sdnn", "lf_fixed", "hf_fixed"]:
            summary.update({prefix + "_p25": 10., prefix + "_median": 20.,
                            prefix + "_p75": 30., prefix + "_iqr": 20.})
        fig = build_methods_figure(
            self.example, case_label="Synthetic test", sfreq=self.fs, aux_df=self.aux,
            t_prv=t, rmssd=np.full(t.size, 25.), prv_tv=tv, nrem=summary,
        )
        labels = [ax.get_ylabel() for ax in fig.axes]
        self.assertTrue(any(label.startswith("RMSSD") for label in labels))
        self.assertTrue(any(label.startswith("SDNN") for label in labels))
        self.assertTrue(any(label.startswith("LF\n") for label in labels))
        self.assertTrue(any(label.startswith("HF\n") for label in labels))
        all_text = " ".join(text.get_text() for text in fig.texts)
        self.assertNotIn("LF/HF", all_text)
        for ax in fig.axes:
            self.assertNotIn("Δ 0", [text.get_text() for text in ax.texts])
            for line in ax.lines:
                if " NREM p25" in line.get_label():
                    np.testing.assert_array_equal(line.get_ydata(), [10., 10.])

    def test_json_has_explicit_missing_values_and_preserves_settings_types(self):
        value = _json_value({"enabled": True, "values": np.array([1., np.nan, np.inf]), "example": asdict(self.example)})
        self.assertIs(value["enabled"], True)
        self.assertEqual(value["values"], [1., None, None])

    def test_compact_figure_has_final_print_dimensions_readable_fonts_and_native_data(self):
        t = np.arange(720.)
        summary = {}
        for prefix in ["rmssd", "sdnn", "lf_fixed", "hf_fixed"]:
            summary.update({prefix + "_p25": 10., prefix + "_median": 20.,
                            prefix + "_p75": 30., prefix + "_iqr": 20.})
        bundle = {
            "source_edf": "75318_synthetic.edf", "nrem_summary": summary,
            "overnight": {"t_sec": t, "rmssd_ms": np.full(t.size, 25.),
                          "sdnn_ms": np.full(t.size, 40.), "spectral_t_sec": t[::120],
                          "lf_ms2": np.full(t[::120].size, 100.),
                          "hf_ms2": np.full(t[::120].size, 50.),
                          "stage_t_sec": t, "stage_code": np.ones(t.size)},
        }
        fig = build_compact_methods_figure(self.example, bundle)
        np.testing.assert_allclose(fig.get_size_inches() * 25.4, [180., 210.])
        self.assertEqual(len(fig.axes), 14)
        fig.canvas.draw()
        interval_ax = next(ax for ax in fig.axes if ax.get_xlabel() == "Interval number")
        squares_ax = next(ax for ax in fig.axes if ax is not interval_ax and ax.get_shared_x_axes().joined(ax, interval_ax))
        _, differences, _ = rmssd_geometry(self.example)
        drawn_centers = [patch.get_x() + patch.get_width() / 2 for patch in squares_ax.patches]
        expected_centers = np.flatnonzero(np.abs(differences) > 1e-6) + 1.5
        np.testing.assert_allclose(drawn_centers, expected_centers)
        for center in expected_centers:
            self.assertAlmostEqual(squares_ax.transData.transform((center, 0))[0],
                                   interval_ax.transData.transform((center, 0))[0])
        for patch in squares_ax.patches:
            bounds = patch.get_window_extent()
            self.assertAlmostEqual(bounds.width, bounds.height)
        for text in fig.findobj(match=matplotlib.text.Text):
            if text.get_visible() and text.get_text():
                self.assertGreaterEqual(text.get_fontsize(), 7.)
        f = self.example.frequency_hz
        selected = (f >= .04) & (f < .40)
        spectrum = next(ax for ax in fig.axes if ax.get_xlabel() == "Frequency [Hz]")
        np.testing.assert_array_equal(spectrum.lines[0].get_xdata(), f[selected])
        np.testing.assert_array_equal(spectrum.lines[0].get_ydata(), self.example.density_ms2_per_hz[selected])
        for metric in ["RMSSD", "SDNN", "LF", "HF"]:
            ax = next(ax for ax in fig.axes if ax.get_ylabel().startswith(metric + "\n"))
            reference = next(line for line in ax.lines if f"{metric} NREM p25" in line.get_label())
            np.testing.assert_array_equal(reference.get_ydata(), [10., 10.])

    def test_rmssd_square_areas_and_mean_square_side_use_actual_successive_differences(self):
        values, differences, rms = rmssd_geometry(self.example)
        self.assertEqual(values.size, 6)
        np.testing.assert_array_equal(differences, np.diff(values))
        self.assertAlmostEqual(rms ** 2, np.mean(differences ** 2))
        self.assertTrue(np.all(np.isin(values, self.example.time_pr_ms)))

    def test_whole_night_display_is_independent_of_stage_event_exclusions_and_audits_deep_sleep(self):
        aux = self.aux.copy()
        aux.loc[aux.time_sec >= 360, "stage_code"] = 2
        aux["evt_obstructive_3"] = 0
        aux.loc[aux.time_sec == 120, "evt_obstructive_3"] = 1
        display, audit = prepare_overnight_display(self.pr_mid, self.pr_ms, 720., aux)
        changed = aux.copy()
        changed["stage_code"] = 0
        changed["evt_obstructive_3"] = 1
        other, _ = prepare_overnight_display(self.pr_mid, self.pr_ms, 720., changed)
        for key in ["rmssd_ms", "sdnn_ms", "lf_ms2", "hf_ms2"]:
            np.testing.assert_array_equal(display[key], other[key])
            self.assertTrue(np.any(np.isfinite(display[key])))
        self.assertEqual(audit["include_stage_codes"], [1, 2])
        self.assertGreater(audit["stages"]["Deep"]["retained_intervals"], 0)
        self.assertGreater(audit["stages"]["Deep"]["valid_rmssd_window_centers"], 0)

    def test_integrated_figure_preserves_both_cases_and_matches_vertical_scales(self):
        t = np.arange(720.)
        cases = []
        for label, scale in [("67220", 1.), ("75318", 4.)]:
            summary = {}
            for prefix in ["rmssd", "sdnn", "lf_fixed", "hf_fixed"]:
                summary.update({prefix + "_p25": 10. * scale, prefix + "_median": 20. * scale,
                                prefix + "_p75": 30. * scale, prefix + "_iqr": 20. * scale})
            cases.append({
                "source_edf": label + "_synthetic.edf", "nrem_summary": summary,
                "overnight": {"t_sec": t, "rmssd_ms": np.full(t.size, 25. * scale),
                              "sdnn_ms": np.full(t.size, 40. * scale),
                              "spectral_t_sec": t[::120],
                              "lf_ms2": np.full(t[::120].size, 100. * scale),
                              "hf_ms2": np.full(t[::120].size, 50. * scale),
                              "stage_t_sec": t, "stage_code": np.ones(t.size)},
            })
        fig = build_methods_figure(
            self.example, case_label="Synthetic comparison test", sfreq=self.fs, aux_df=self.aux,
            t_prv=t, rmssd=cases[0]["overnight"]["rmssd_ms"],
            prv_tv={}, nrem=cases[0]["nrem_summary"], comparison=tuple(cases),
        )
        self.assertEqual(len(fig.axes), 17)
        titles = [text.get_text() for text in fig.texts]
        self.assertIn("Case 67220", titles)
        self.assertIn("Case 75318", titles)
        for metric in ["RMSSD", "SDNN", "LF", "HF"]:
            axes = [ax for ax in fig.axes if ax.get_ylabel().startswith(metric + "\n")]
            self.assertEqual(len(axes), 2)
            np.testing.assert_allclose(axes[0].get_ylim(), axes[1].get_ylim())
            medians = []
            for ax in axes:
                medians.extend(float(line.get_ydata()[0]) for line in ax.lines
                               if f"{metric} NREM median" in line.get_label())
            self.assertEqual(medians, [20., 80.])


if __name__ == "__main__":
    unittest.main()
