import csv
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pat_toolbox.metrics.hr_summary import append_hr_prv_summary
from pat_toolbox.metrics.prv_pipeline import (
    _apply_fixed_window_frequency_summary,
    _build_summary_from_clean_pr_and_times,
)
from pat_toolbox.plotting.nrem_reference import add_nrem_references
from pat_toolbox.plotting.prv_plot_builders import _build_stagegram_and_prv_tv_figure
from pat_toolbox.plotting.report_helpers import _build_feature_overview_figures
from pat_toolbox.plotting.segments import _add_segment_references


class NremPrvTests(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def summary(self):
        result = _build_summary_from_clean_pr_and_times(
            np.arange(4.0), np.array([700., 800., 900., 1000.]),
            [10., 20., 30., 40.], np.array([20., 40., 60., 80.]),
            fs_resample=4., max_gap_sec=8., min_freq_span_sec=120.,
        )
        return _apply_fixed_window_frequency_summary(
            result,
            {"valid_mask": np.array([True, True, True, True, False]),
             "lf_ms2": np.array([100., 200., 300., 400., 99999.]),
             "hf_ms2": np.array([50., 100., 150., 200., 99999.]),
             "lf_hf": np.array([1., 2., 3., 4., 99999.])},
            fixed_win_sec=120., fixed_hop_sec=120.,
        )

    def test_known_quartiles_and_invalid_window_rejection(self):
        summary = self.summary()
        for metric, expected in [
            ("rmssd", (17.5, 32.5, 15.)),
            ("sdnn", (35., 65., 30.)),
            ("ipi_ms", (775., 925., 150.)),
            ("lf_fixed", (175., 325., 150.)),
            ("hf_fixed", (87.5, 162.5, 75.)),
            ("lf_hf_fixed", (1.75, 3.25, 1.5)),
        ]:
            for suffix, value in zip(["p25", "p75", "iqr"], expected):
                self.assertAlmostEqual(summary[f"{metric}_{suffix}"], value)

    def test_csv_exports_all_distributions_and_empty_subsets(self):
        summary = self.summary()
        with tempfile.TemporaryDirectory() as tmp:
            with mock.patch("pat_toolbox.metrics.hr_summary.paths.get_output_folder", return_value=Path(tmp)), mock.patch(
                "pat_toolbox.metrics.hr_summary.config.FEATURES", {"prv": True, "sleep_combo_summary": True}
            ):
                path = append_hr_prv_summary(
                    Path("synthetic.edf"), prv_summary=summary,
                    prv_midpoint_halves={"first_half": summary, "second_half": summary},
                    sleep_combo_summaries={"nrem": {"prv_summary": summary}, "rem": {"prv_summary": {}}},
                )
            with path.open(newline="") as handle:
                row = next(csv.DictReader(handle))
        for scope in ["selected", "combo_nrem", "nrem_first_half", "nrem_second_half"]:
            for source, dest, units in [
                ("rmssd", "rmssd", ""), ("sdnn", "sdnn", ""),
                ("ipi_ms", "ipi", "_ms"), ("lf_fixed", "lf_fixed", "_ms2"),
                ("hf_fixed", "hf_fixed", "_ms2"), ("lf_hf_fixed", "lf_hf_fixed", ""),
            ]:
                for suffix in ["p25", "p75", "p90", "iqr", "p75_over_median", "p90_over_median"]:
                    unit = units if suffix in {"p25", "p75", "p90", "iqr"} else ""
                    field = f"{dest}_{suffix}{unit}"
                    self.assertAlmostEqual(float(row[f"{scope}_{field}"]), summary[f"{source}_{suffix}"], places=5)
                    self.assertEqual(row[f"combo_rem_{field}"], "")
        self.assertEqual(row["selected_lf"], row["selected_lf_fixed_mean_ms2"])
        self.assertEqual(row["selected_hf"], row["selected_hf_fixed_mean_ms2"])
        self.assertEqual(row["selected_lf_hf"], row["selected_lf_hf_fixed_mean"])

    def test_empty_spectral_distribution_and_zero_median_ratios(self):
        for valid in [np.array([], dtype=bool), np.array([False])]:
            summary = _apply_fixed_window_frequency_summary(
                {}, {"valid_mask": valid}, fixed_win_sec=120., fixed_hop_sec=120.,
            )
            for metric in ["lf_fixed", "hf_fixed", "lf_hf_fixed"]:
                for suffix in ["p25", "p75", "iqr", "p75_over_median"]:
                    self.assertTrue(np.isnan(summary[f"{metric}_{suffix}"]))
        summary = _apply_fixed_window_frequency_summary(
            {}, {"valid_mask": np.array([True]), "lf_ms2": np.array([0.]),
                 "hf_ms2": np.array([0.]), "lf_hf": np.array([0.])},
            fixed_win_sec=120., fixed_hop_sec=120.,
        )
        self.assertEqual(summary["lf_fixed_iqr"], 0.)
        self.assertTrue(np.isnan(summary["lf_fixed_p75_over_median"]))

    def assert_references(self, figures, summary):
        seen = set()
        for fig in figures:
            for ax in fig.axes:
                for line in ax.lines:
                    label = line.get_label()
                    if " NREM " not in label:
                        continue
                    metric, rest = label.split(" NREM ")
                    suffix = rest.split(" = ")[0]
                    prefix = {"RMSSD": "rmssd", "SDNN": "sdnn", "LF": "lf_fixed", "HF": "hf_fixed", "LF/HF": "lf_hf_fixed"}[metric]
                    self.assertTrue(np.all(np.asarray(line.get_ydata()) == summary[f"{prefix}_{suffix}"]))
                    if suffix in {"p25", "p75"}:
                        self.assertEqual(line.get_linestyle(), "--")
                    if suffix == "median":
                        self.assertEqual(line.get_linestyle(), ":")
                    seen.add((metric, suffix))
        for metric in ["RMSSD", "SDNN", "LF", "HF", "LF/HF"]:
            for suffix in ["p25", "median", "p75"]:
                self.assertIn((metric, suffix), seen)

    def test_report_builders_use_nrem_summary_not_displayed_values(self):
        summary = self.summary()
        t = np.arange(0., 7200., 30.)
        # Deliberately far from the reference distribution; two overview panels.
        y = np.linspace(1., 5., t.size)
        tv = {"sdnn_ms": y, "spectral_t_sec": t, "lf_fixed": y, "hf_fixed": y, "lf_hf_fixed": y}
        combos = {"nrem": {"prv_summary": summary}, "rem": {"prv_summary": {"rmssd_p25": 99999.}}}
        with mock.patch("pat_toolbox.config.OVERVIEW_PANEL_HOURS", 1.), mock.patch(
            "pat_toolbox.config.FEATURES", {"prv": True}
        ):
            figures = _build_feature_overview_figures(
                edf_base="synthetic", duration_sec=7200., exclusion_zones=[], event_spec=[],
                aux_df=None, t_hr_calc=None, hr_calc=None, hr_calc_raw=None,
                t_prv=t, prv_rmssd=y, prv_rmssd_raw=None, prv_tv=tv,
                prv_mask_info=None, sleep_combo_summaries=combos,
            )
            self.assert_references(figures, summary)
            self.assertTrue(all(len(fig.axes) == 2 for fig in figures))
            for fig in figures:
                for ax in fig.axes:
                    self.assertTrue(any(" NREM p25" in line.get_label() for line in ax.lines))
            fig = _build_stagegram_and_prv_tv_figure("synthetic", None, t, y, tv, [], combos, event_spec=[])
            self.assert_references([fig], summary)

    def test_segment_references_visible_outside_local_range(self):
        fig, ax = plt.subplots()
        ax.plot([0, 1], [1, 2], label="PRV")
        ax.set_ylim(0, 3)
        ax.legend()
        _add_segment_references(ax, self.summary(), "RMSSD")
        low, high = ax.get_ylim()
        self.assertLess(low, 17.5)
        self.assertGreater(high, 32.5)
        self.assertIn("PRV", [text.get_text() for text in ax.get_legend().get_texts()])

    def test_missing_zero_and_disabled_references(self):
        fig, ax = plt.subplots()
        for summary in [None, {}, {"rmssd_p25": np.nan, "rmssd_p75": None}]:
            add_nrem_references(ax, summary, "RMSSD", color="green")
        add_nrem_references(ax, {"lf_fixed_p25": 0., "lf_fixed_median": -1.}, "LF", color="orange")
        self.assertEqual(len(ax.lines), 0)
        add_nrem_references(ax, {"rmssd_p25": 0.}, "RMSSD", color="green")
        self.assertEqual(len(ax.lines), 1)
        with mock.patch("pat_toolbox.config.PRV_PLOT_NREM_REFERENCES", False):
            add_nrem_references(ax, self.summary(), "RMSSD", color="green")
        self.assertEqual(len(ax.lines), 1)


if __name__ == "__main__":
    unittest.main()
