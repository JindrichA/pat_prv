"""Audit native support and reference-population overlap for a publication peak.

This is a diagnostic of the legacy publication pipeline. It does not change
metric settings, replace published arrays, or fill missing estimates.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pat_toolbox import config, io_aux_csv, io_edf, masking, sleep_mask
from pat_toolbox.core.pr_cleaning import detect_pat_peaks, extract_clean_pr_from_pat
from pat_toolbox.metrics.prv_time_domain import _calculate_rmssd_series, _rmssd, _time_domain_metrics_from_window
from pat_toolbox.plotting.prv_plot_utils import _bin_series_mean_ci


def sha256(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def clean_json(value):
    if isinstance(value, dict):
        return {key: clean_json(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [clean_json(item) for item in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    return value


def robust_differences(values: np.ndarray, keep=None):
    """Diagnostic replay of the legacy difference gates, checked against _rmssd."""
    diffs = np.diff(values)
    mask = np.abs(diffs) <= float(config.PRV_RMSSD_DIFF_HARD_CAP_MS)
    if keep is not None:
        mask &= keep
    indices = np.flatnonzero(mask)
    selected = diffs[indices]
    if len(selected):
        median = np.median(selected)
        mad = np.median(np.abs(selected - median))
        if mad > 0:
            indices = indices[np.abs(selected - median) <= config.PRV_RMSSD_DIFF_MAD_SIGMAS * 1.4826 * mad]
    selected = diffs[indices]
    result = float(np.sqrt(np.mean(selected ** 2))) if len(selected) >= config.PRV_RMSSD_MIN_DIFFS else np.nan
    if result < config.PRV_RMSSD_FLOOR_MS:
        result = np.nan
    return result, indices


def window_support(center, times, values, detected_times, fs):
    start, end = center - config.PRV_WINDOW_SEC / 2, center + config.PRV_WINDOW_SEC / 2
    mask = (times >= start) & (times < end)
    t, y = times[mask], values[mask]
    count_detected = int(np.count_nonzero((detected_times >= start) & (detected_times < end)))
    if not len(t):
        return {"n_intervals": 0, "n_detected_intervals": count_detected, "metric_valid": False,
                "span_fraction": 0., "native_interval_coverage": 0.}
    spans = np.diff(t)
    left, right = t - y / 2000, t + y / 2000
    coverage = float(np.maximum(0., np.minimum(right, end) - np.maximum(left, start)).sum() / config.PRV_WINDOW_SEC)
    adjacent = np.isclose(right[:-1], left[1:], rtol=0, atol=.25 / fs)
    rmssd, sdnn = _time_domain_metrics_from_window(t, y, window_sec=config.PRV_WINDOW_SEC,
        min_intervals=config.PRV_MIN_INTERVALS_PER_WINDOW, max_gap_sec=config.PRV_MAX_PR_GAP_SEC,
        min_span_sec=config.PRV_RMSSD_MIN_SPAN_SEC, min_cov=config.PRV_MIN_WINDOW_COVERAGE)
    replay, used = robust_differences(y)
    np.testing.assert_allclose(replay, _rmssd(y), rtol=1e-10, atol=1e-8, equal_nan=True)
    adjacency_rmssd, _ = robust_differences(y, adjacent)
    d = np.diff(y)
    squared = float(np.sum(d[used] ** 2))
    capped = d[np.abs(d) <= config.PRV_RMSSD_DIFF_HARD_CAP_MS]
    difference_median = float(np.median(capped)) if len(capped) else np.nan
    difference_mad = float(np.median(np.abs(capped - difference_median))) if len(capped) else np.nan
    return {"n_intervals": len(y), "n_detected_intervals": count_detected,
            "clean_fraction_of_detected": len(y) / count_detected if count_detected else None,
            "metric_valid": bool(np.isfinite(rmssd)), "rmssd_ms": rmssd, "sdnn_ms": sdnn,
            "span_fraction": float((t[-1] - t[0]) / config.PRV_WINDOW_SEC),
            "native_interval_coverage": coverage, "max_midpoint_gap_sec": float(np.max(spans)) if len(spans) else None,
            "n_robust_differences": len(used), "n_nonadjacent_retained_differences": int(np.count_nonzero(~adjacent[used])),
            "nonadjacent_squared_difference_fraction": float(np.sum(d[used][~adjacent[used]] ** 2) / squared) if squared else 0.,
            "adjacent_only_diagnostic_rmssd_ms": adjacency_rmssd,
            "difference_median_ms": difference_median, "difference_mad_ms": difference_mad,
            "robust_gate_halfwidth_ms": float(config.PRV_RMSSD_DIFF_MAD_SIGMAS * 1.4826 * difference_mad),
            "fraction_intervals_at_most_450ms": float(np.mean(y <= 450. + 1e-8)),
            "interval_p05_ms": float(np.percentile(y, 5)), "interval_p50_ms": float(np.percentile(y, 50)),
            "interval_p95_ms": float(np.percentile(y, 95))}


def audit(bundle_path: Path, output: Path, threshold: float):
    bundle = json.loads(bundle_path.read_text())
    for key, value in bundle["settings"].items():
        if key.endswith("_OUTPUT_SUBFOLDER") or key.startswith("PRV_PLOT_"):
            continue
        if key.startswith(("PRV_", "HR_PR_", "HR_MIN_PR_", "HR_MAX_PR_", "HR_PEAK_", "PAT_BANDPASS_", "SLEEP_")):
            current = getattr(config, key)
            assert (set(value) == current if isinstance(current, set) else list(current) == value if isinstance(current, tuple) else current == value), key
    edf = config.EDF_FOLDER / bundle["source_edf"]
    assert sha256(edf) == bundle["source_edf_sha256"]
    assert sha256(edf.with_suffix(config.AUX_CSV_EXTENSION)) == bundle["source_aux_sha256"]
    night, display = bundle["overnight"], bundle["overnight_display"]
    times = np.asarray(display["t_sec"], float)
    shown = np.asarray(display["rmssd_ms"], float)
    original_clean = np.asarray(night["rmssd_ms"], float)
    width = float(bundle["settings"]["PUBLICATION_METHODS_BIN_SEC"])
    bin_t, bin_y, _ = _bin_series_mean_ci(times, shown, bin_sec=width, min_count=1)
    peak = int(np.nanargmax(bin_y))
    elevated = bin_y >= threshold
    if not elevated[peak]:
        elevated[peak] = True
    first, last = peak, peak
    while first > 0 and elevated[first - 1]:
        first -= 1
    while last + 1 < len(bin_y) and elevated[last + 1]:
        last += 1
    region_start = float(bin_t[first] * 3600 - width / 2)
    region_end = float(bin_t[last] * 3600 + width / 2)
    print(f"Auditing peak-centered bins {region_start / 3600:.3f}–{region_end / 3600:.3f} h", flush=True)
    signal, fs = io_edf.read_edf_channel(edf, config.VIEW_PAT_CHANNEL_NAME)
    aux = io_aux_csv.read_aux_csv_for_edf(edf)
    pr_sec, pr_t, duration = extract_clean_pr_from_pat(signal, fs)
    pr_ms = pr_sec * 1000
    filtered, peaks = detect_pat_peaks(signal, fs)
    peak_times = peaks / fs
    detected_t = (peak_times[:-1] + peak_times[1:]) / 2
    detected_ms = np.diff(peak_times) * 1000
    policy = masking.policy_from_config(include_stages={1, 2}, force_sleep=True)
    nrem_masks = masking.build_pr_mask_bundle(pr_t, aux, policy=policy)
    reference_t, reference_ms = pr_t[nrem_masks.combined_keep], pr_ms[nrem_masks.combined_keep]
    kwargs = {"max_gap_sec": config.PRV_MAX_PR_GAP_SEC, "min_span_sec": config.PRV_RMSSD_MIN_SPAN_SEC}
    reference, reference_values = _calculate_rmssd_series(times, reference_t, reference_ms, config.PRV_WINDOW_SEC, **kwargs)
    recomputed, _ = _calculate_rmssd_series(times, pr_t, pr_ms, config.PRV_WINDOW_SEC, **kwargs)
    np.testing.assert_allclose(recomputed, shown, rtol=1e-10, atol=1e-8, equal_nan=True)
    expected = np.array([bundle["nrem_summary"]["rmssd_" + key] for key in ["p25", "median", "p75"]])
    np.testing.assert_allclose(np.percentile(reference_values, [25, 50, 75]), expected, rtol=1e-10)
    stages = np.full(len(times), -1, dtype=int)
    for code in [0, 1, 2, 3]:
        selected = sleep_mask.build_sleep_include_mask_for_times(times, aux, include_set={code}, ignore_config=True)
        stages[np.asarray(selected, bool)] = code
    region = (times >= region_start) & (times < region_end)
    bins = []
    for i, (center, average) in enumerate(zip(bin_t * 3600, bin_y)):
        start, end = center - width / 2, center + width / 2
        at = (times >= start) & (times < end)
        row = {"start_h": start / 3600, "end_h": end / 3600, "display_rmssd_mean_ms": average,
               "display_valid_centers": int(np.count_nonzero(at & np.isfinite(shown))),
               "original_event_clean_valid_centers": int(np.count_nonzero(at & np.isfinite(original_clean))),
               "nrem_reference_valid_centers": int(np.count_nonzero(at & np.isfinite(reference))),
               "nrem_reference_mean_ms": float(np.nanmean(reference[at])) if np.any(np.isfinite(reference[at])) else None,
               "deep_center_fraction": float(np.mean(stages[at] == 2)) if np.any(at) else None,
               "part_of_peak_region": first <= i <= last}
        for label, t, y in [("display", pr_t, pr_ms), ("nrem_reference", reference_t, reference_ms)]:
            row.update({label + "_" + key: value for key, value in window_support(center, t, y, detected_t, fs).items()})
        bins.append(row)
    support = []
    for center in times[region]:
        for label, t, y in [("display", pr_t, pr_ms), ("nrem_reference", reference_t, reference_ms)]:
            if label == "display" and not np.isfinite(shown[int(round(center * config.PRV_TARGET_FS_HZ))]):
                continue
            values = window_support(center, t, y, detected_t, fs)
            support.append({"center_sec": center, "stream": label, **values})
    support_frame = pd.DataFrame(support)
    support_summary = {}
    for label, group in support_frame.groupby("stream"):
        valid = group[group.metric_valid]
        support_summary[label] = {"valid_rolling_centers": len(valid), "minimum_intervals": int(valid.n_intervals.min()) if len(valid) else None,
                                 **{key: {"min": float(valid[key].min()), "median": float(valid[key].median()), "max": float(valid[key].max())}
                                    for key in ["n_intervals", "native_interval_coverage", "span_fraction", "max_midpoint_gap_sec",
                                                "n_robust_differences", "n_nonadjacent_retained_differences", "nonadjacent_squared_difference_fraction"]}}
    anchor = np.arange(config.PRV_WINDOW_SEC / 2, duration - config.PRV_WINDOW_SEC / 2 + 1e-8, config.PRV_WINDOW_SEC)
    disjoint = []
    for center in anchor[(anchor >= region_start) & (anchor < region_end)]:
        for label, t, y in [("display", pr_t, pr_ms), ("nrem_reference", reference_t, reference_ms)]:
            disjoint.append({"stream": label, "center_sec": float(center), **window_support(center, t, y, detected_t, fs)})
    stage_distributions = {}
    for code, label in [(1, "Light"), (2, "Deep")]:
        values = reference[np.isfinite(reference) & (stages == code)]
        stage_distributions[label] = {"n_valid_centers": len(values),
                                      "p25_median_p75_ms": np.percentile(values, [25, 50, 75]).tolist(),
                                      "fraction_at_or_above_150ms": float(np.mean(values >= 150))}
    report = {"source_edf": edf.name, "bundle_sha256": sha256(bundle_path), "source_hashes_verified": True,
              "display_exactly_recomputed": True, "nrem_quartiles_exactly_recomputed": expected.tolist(),
              "peak_selection": {"threshold_ms": threshold, "start_h": region_start / 3600, "end_h": region_end / 3600,
                                 "duration_min": (region_end - region_start) / 60, "peak_display_bin_mean_ms": float(bin_y[peak])},
              "whole_night_reference_valid_centers": len(reference_values),
              "peak_display_valid_centers": int(np.count_nonzero(region & np.isfinite(shown))),
              "peak_original_event_clean_valid_centers": int(np.count_nonzero(region & np.isfinite(original_clean))),
              "peak_reference_valid_centers": int(np.count_nonzero(region & np.isfinite(reference))),
              "peak_fraction_of_reference_population": float(np.count_nonzero(region & np.isfinite(reference)) / len(reference_values)),
              "reference_fraction_at_or_above_150_ms": float(np.mean(np.array(reference_values) >= 150)),
              "peak_stage_seconds": {str(code): int(np.count_nonzero(region & (stages == code))) for code in [-1, 0, 1, 2, 3]},
              "native_window_support": support_summary,
              "reference_distributions_by_center_stage": stage_distributions,
              "disjoint_five_minute_windows": disjoint,
              "interpretation": "Rolling 1-Hz centers overlap and are not independent. Native interval coverage is distinct from the legacy midpoint-span gate. Adjacency-only values are diagnostics, not replacements for the published estimator."}
    output.mkdir(parents=True, exist_ok=True)
    (output / "peak_support_audit.json").write_text(json.dumps(clean_json(report), indent=2, allow_nan=False))
    pd.DataFrame(bins).to_csv(output / "five_minute_bins_and_support.csv", index=False)
    support_frame.to_csv(output / "peak_rolling_window_support.csv", index=False)
    pd.DataFrame(disjoint).to_csv(output / "peak_disjoint_windows.csv", index=False)
    # Transparent diagnostic illustration, separate from publication artwork.
    fig, axes = plt.subplots(4, 1, figsize=(12, 10), gridspec_kw={"height_ratios": [1, 2, 2, 1.5]})
    for ax in axes:
        ax.grid(alpha=.15)
    axes[0].step(times / 3600, stages, where="post", color="#34495e", lw=.8)
    axes[0].set_yticks([0, 1, 2, 3], ["Wake", "Light", "Deep", "REM"])
    for ax in axes[:2]:
        ax.axvspan(region_start / 3600, region_end / 3600, color="#d8a24a", alpha=.15)
        ax.set_xlim(0, duration / 3600)
    axes[1].plot(times / 3600, shown, color="#2475ae", lw=.6, label="All-stage pre-event-exclusion rolling estimates")
    axes[1].plot(times / 3600, reference, color="#b43b3b", lw=.6, label="Event-clean NREM reference estimates")
    axes[1].axhspan(expected[0], expected[2], color="#2475ae", alpha=.15, label="Reference p25–p75")
    axes[1].set_ylabel("RMSSD [ms]")
    axes[1].legend(fontsize=8, loc="upper right")
    at = (times >= region_start - 300) & (times <= region_end + 300)
    axes[2].plot(times[at] / 3600, shown[at], color="#2475ae", lw=.8, label="Display rolling estimates")
    axes[2].plot(times[at] / 3600, reference[at], color="#b43b3b", lw=.8, label="Reference rolling estimates")
    axes[2].scatter(bin_t[first:last + 1], bin_y[first:last + 1], color="#111", s=22, label="Actual 5-min display means", zorder=5)
    axes[2].set_ylabel("Peak detail: RMSSD [ms]")
    axes[2].legend(fontsize=8)
    bins_frame = pd.DataFrame(bins)
    selected = bins_frame.part_of_peak_region
    x = (bins_frame.loc[selected, "start_h"] + bins_frame.loc[selected, "end_h"]) / 2
    for label, key, color in [("Display", "display_valid_centers", "#2475ae"), ("NREM reference", "nrem_reference_valid_centers", "#b43b3b")]:
        axes[3].plot(x, bins_frame.loc[selected, key], "o-", label=label, color=color)
    axes[3].set_ylabel("Valid centers / 5-min bin\n(overlapping windows)")
    axes[3].legend(fontsize=8)
    for ax in axes:
        ax.set_xlabel("Hours from recording start")
    fig.suptitle(f"Native support audit · {edf.stem}")
    fig.tight_layout(rect=[0, 0, 1, .96])
    fig.savefig(output / "peak_support_audit.png", dpi=180)
    plt.close(fig)
    # Native waveform/detector review at predetermined centers, with no
    # alternative peaks inserted and no effect-size-based excerpt selection.
    fig, axes = plt.subplots(3, 2, figsize=(14, 8))
    centers = [(float(bundle["example"]["center_sec"]), "Original normal example"), (float(bin_t[peak] * 3600), "Peak bin center")]
    snippet_rows = []
    for column, (center, label) in enumerate(centers):
        lo, hi = center - 10, center + 10
        indices = np.arange(max(0, int(round(lo * fs))), min(len(signal), int(round(hi * fs))))
        x = indices / fs - lo
        local_peaks = (peak_times >= lo) & (peak_times < hi)
        axes[0, column].plot(x, signal[indices], color="#555", lw=.8)
        axes[0, column].set_title(f"{label} · {center / 3600:.3f} h")
        axes[0, column].set_ylabel("Raw VIEW_PAT [a.u.]")
        axes[1, column].plot(x, filtered[indices], color="#333", lw=.8)
        axes[1, column].scatter(peak_times[local_peaks] - lo, filtered[peaks[local_peaks]], color="#d96b16", s=20, zorder=3)
        axes[1, column].set_ylabel("Filtered PAT + detector peaks")
        seen = (detected_t >= lo) & (detected_t < hi)
        retained = (pr_t >= lo) & (pr_t < hi)
        axes[2, column].plot(detected_t[seen] - lo, detected_ms[seen], ".-", color="#aaa", ms=4, lw=.7, label="Detected intervals")
        axes[2, column].scatter(pr_t[retained] - lo, pr_ms[retained], color="#2475ae", s=16, label="Retained intervals", zorder=3)
        axes[2, column].set_ylabel("Pulse interval [ms]")
        axes[2, column].legend(fontsize=8)
        for ax in axes[:, column]:
            ax.set_xlim(0, 20)
            ax.set_xlabel("Excerpt time [s]")
            ax.grid(alpha=.15)
        snippet_rows.append({"label": label, "center_sec": center, "detected_peaks_in_20sec": int(np.sum(local_peaks)),
                             "detected_intervals_in_20sec": int(np.sum(seen)), "retained_intervals_in_20sec": int(np.sum(retained))})
    fig.suptitle(f"Native waveform and pulse-detector audit · {edf.stem} · actual source samples")
    fig.tight_layout(rect=[0, 0, 1, .96])
    fig.savefig(output / "peak_native_waveform_review.png", dpi=180)
    plt.close(fig)
    pd.DataFrame(snippet_rows).to_csv(output / "native_excerpt_counts.csv", index=False)
    fig, ax = plt.subplots(figsize=(10, 4))
    edges = np.arange(0, 241, 10)
    for mask, label, color in [(np.isfinite(reference), "Exact pooled NREM reference population", "#2475ae"),
                               (np.isfinite(reference) & (stages == 2), "Deep-centered reference estimates", "#8544a8")]:
        values = reference[mask]
        ax.hist(values, bins=edges, weights=np.full(len(values), 100 / len(values)), histtype="step", lw=1.7, label=label, color=color)
    ax.axvspan(expected[0], expected[2], color="#2475ae", alpha=.15, label="Pooled reference p25–p75")
    ax.set(xlabel="RMSSD [ms]", ylabel="Percentage of accepted centers in each bin", title="A high-valued minority episode can lie entirely above pooled p75")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(output / "peak_reference_distribution.png", dpi=180)
    plt.close(fig)
    print(json.dumps(clean_json(report), indent=2, allow_nan=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--peak-threshold-ms", type=float, default=150.)
    arguments = parser.parse_args()
    audit(arguments.bundle, arguments.output_dir, arguments.peak_threshold_ms)
