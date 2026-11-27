"""Internal beat-detector validation for the legacy publication example.

Diagnostic curation is not a validated replacement detector. Real-data beat
accuracy needs an independent reference; only synthetic tests have beat truth.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import platform
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyedflib
import scipy
from scipy.signal import peak_prominences

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pat_toolbox import config, io_aux_csv, io_edf
from pat_toolbox.core.pr_cleaning import detect_pat_peaks, extract_clean_pr_from_pat
from pat_toolbox.core.windows import passes_time_domain_window_gate
from pat_toolbox.metrics.prv_time_domain import _rmssd, _time_domain_metrics_from_window
from analysis.audit_publication_peak_support import clean_json, robust_differences, sha256


def local_prominence_ratios(filtered: np.ndarray, peaks: np.ndarray, fs: float) -> tuple[np.ndarray, np.ndarray]:
    """Waveform-based candidate evidence, without a new rate/refractory cutoff."""
    prominence = peak_prominences(filtered, peaks, wlen=int(round(10 * fs)) | 1)[0]
    times = peaks / fs
    reference = np.empty(len(peaks))
    left = np.searchsorted(times, times - 5, side="left")
    right = np.searchsorted(times, times + 5, side="right")
    for i in range(len(times)):
        local = prominence[left[i]:right[i]]
        upper = np.sort(local)[len(local) // 2:]
        reference[i] = np.median(upper) if len(upper) else np.nan
    return prominence, np.divide(prominence, reference, out=np.zeros_like(prominence), where=reference > 0)


def replay_cleaning(peaks: np.ndarray, fs: float) -> tuple[np.ndarray, np.ndarray]:
    """Validation-only replay; must match the canonical cleaner for baseline peaks.

    This isolates candidate selection without monkeypatching the production
    detector or modifying configuration. Any legacy-cleaner drift fails parity.
    """
    peak_t = peaks / fs
    intervals, mids = np.diff(peak_t), (peak_t[:-1] + peak_t[1:]) / 2
    valid = (intervals >= config.HR_MIN_PR_SEC) & (intervals <= config.HR_MAX_PR_SEC)
    intervals, mids = intervals[valid], mids[valid]
    if not len(intervals):
        return intervals, mids
    kernel = max(1, int(config.HR_PR_MEDFILT_KERNEL))
    kernel += int(kernel % 2 == 0)
    padded = np.pad(intervals, kernel // 2, mode="edge")
    med = np.array([np.median(padded[i:i + kernel]) for i in range(len(intervals))])
    with np.errstate(divide="ignore", invalid="ignore"):
        deviation = np.abs(intervals - med) / med
    deviation[~np.isfinite(deviation)] = 0
    good = (deviation <= config.HR_PR_OUTLIER_REL_THR) & (intervals <= config.HR_PR_GAP_FACTOR * med)
    if len(intervals) >= 2:
        jump = np.abs(np.diff(intervals)) / np.maximum(.30, (intervals[:-1] + intervals[1:]) / 2)
        good[1:] &= jump <= config.HR_PR_JUMP_REL_THR
        short = intervals < (1 - config.HR_PR_ALT_SHORT_REL) * med
        long = intervals > (1 + config.HR_PR_ALT_LONG_REL) * med
        alternating = (short[:-1] & long[1:]) | (long[:-1] & short[1:])
        bad = np.zeros(len(intervals), bool)
        bad[:-1] |= alternating
        bad[1:] |= alternating
        good &= ~bad
    if config.HR_PR_MIN_GOOD_RUN > 1:
        indices = np.flatnonzero(good)
        groups = np.split(indices, np.flatnonzero(np.diff(indices) > 1) + 1)
        keep = np.zeros(len(intervals), bool)
        for group in groups:
            if len(group) >= config.HR_PR_MIN_GOOD_RUN:
                keep[group] = True
        good = keep
    return intervals[good] * 1000, mids[good]


def window_metrics(center: float, times: np.ndarray, values: np.ndarray, fs: float) -> dict:
    lo, hi = center - 150, center + 150
    mask = (times >= lo) & (times < hi)
    t, y = times[mask], values[mask]
    rmssd, sdnn = _time_domain_metrics_from_window(t, y, window_sec=300,
        min_intervals=config.PRV_MIN_INTERVALS_PER_WINDOW, max_gap_sec=config.PRV_MAX_PR_GAP_SEC,
        min_span_sec=config.PRV_RMSSD_MIN_SPAN_SEC, min_cov=config.PRV_MIN_WINDOW_COVERAGE)
    if not len(y):
        return {"rmssd_legacy_ms": np.nan, "rmssd_adjacent_ms": np.nan, "n_clean_intervals": 0}
    left, right = t - y / 2000, t + y / 2000
    adjacent = np.isclose(right[:-1], left[1:], rtol=0, atol=.25 / fs)
    original, used = robust_differences(y)
    np.testing.assert_allclose(original, _rmssd(y), rtol=1e-10, atol=1e-8, equal_nan=True)
    corrected, adjacent_used = robust_differences(y, adjacent)
    gate_passed = passes_time_domain_window_gate(t, window_sec=300, min_intervals=config.PRV_MIN_INTERVALS_PER_WINDOW,
            max_gap_sec=config.PRV_MAX_PR_GAP_SEC, min_span_sec=config.PRV_RMSSD_MIN_SPAN_SEC,
            min_cov=config.PRV_MIN_WINDOW_COVERAGE)
    if not gate_passed:
        corrected = np.nan
    return {"rmssd_legacy_ms": rmssd, "rmssd_adjacent_ms": corrected, "sdnn_ms": sdnn,
            "time_domain_gate_passed": bool(gate_passed),
            "max_midpoint_gap_sec": float(np.max(np.diff(t))) if len(t) > 1 else None,
            "midpoint_span_fraction": float((t[-1] - t[0]) / 300) if len(t) > 1 else 0.,
            "n_clean_intervals": len(y), "n_legacy_differences": len(used), "n_adjacent_differences": len(adjacent_used),
            "median_interval_ms": float(np.median(y)), "median_interval_rate_bpm": float(np.median(60000 / y)),
            "retained_time_weighted_rate_bpm": float(60000 / np.mean(y)),
            "native_interval_coverage": float(np.maximum(0, np.minimum(right, hi) - np.maximum(left, lo)).sum() / 300),
            "fraction_short_intervals_le450ms": float(np.mean(y <= 450 + 1e-8))}


def match_synthetic_truth(detected: np.ndarray, truth: np.ndarray, tolerance: float = .075) -> dict:
    matched, used = 0, set()
    for beat in truth:
        options = [i for i in np.flatnonzero(np.abs(detected - beat) <= tolerance) if i not in used]
        if options:
            index = min(options, key=lambda i: abs(detected[i] - beat))
            used.add(index)
            matched += 1
    return {"true_beats": len(truth), "detected_peaks": len(detected), "matched": matched,
            "precision": matched / len(detected) if len(detected) else 0., "recall": matched / len(truth) if len(truth) else 0.}


def synthetic_checks() -> list[dict]:
    fs, duration = 40., 180.
    t = np.arange(0, duration, 1 / fs)
    results = []
    for name, intervals, secondary in [
        ("regular_with_secondary_humps", [.9], .32),
        ("true_high_variability_fast_pulses", [.45, .75], 0.),
    ]:
        truth, clock, i = [], 2., 0
        while clock < duration - 2:
            truth.append(clock)
            clock += intervals[i % len(intervals)]
            i += 1
        truth = np.array(truth)
        signal = np.zeros_like(t)
        for beat in truth:
            signal += np.exp(-.5 * ((t - beat) / .045) ** 2)
            if secondary:
                signal += secondary * np.exp(-.5 * ((t - beat - .35) / .04) ** 2)
        filtered, peaks = detect_pat_peaks(signal, fs)
        _, ratios = local_prominence_ratios(filtered, peaks, fs)
        use = (truth >= 10) & (truth < duration - 10)
        default_t = peaks[(peaks / fs >= 10) & (peaks / fs < duration - 10)] / fs
        curated = peaks[ratios >= .5] / fs
        curated = curated[(curated >= 10) & (curated < duration - 10)]
        baseline = match_synthetic_truth(default_t, truth[use])
        candidate = match_synthetic_truth(curated, truth[use])
        assert candidate["recall"] > .98 and candidate["precision"] > .98, (name, candidate)
        if secondary:
            assert baseline["precision"] < .8, baseline
        else:
            assert np.any(np.diff(curated) < .6), "Cleanup must preserve genuine fast pulses"
            np.testing.assert_array_equal(curated, default_t)
        results.append({"case": name, "legacy": baseline, "candidate_fraction_0_5": candidate,
                        "plain_detected_rmssd_legacy_ms": float(np.sqrt(np.mean(np.diff(np.diff(default_t) * 1000) ** 2))),
                        "plain_detected_rmssd_candidate_ms": float(np.sqrt(np.mean(np.diff(np.diff(curated) * 1000) ** 2))),
                        "beat_accuracy_scope": "synthetic known truth only"})
    return results


def validation(bundles: list[Path], output: Path, plan_path: Path) -> None:
    plan = json.loads(plan_path.read_text())
    tests = synthetic_checks()
    output.mkdir(parents=True, exist_ok=True)
    rows, candidates, sources, illustrations, inventories = [], [], [], {}, []
    for bundle_path in bundles:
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
        with pyedflib.EdfReader(str(edf)) as reader:
            channels = [{"label": reader.getLabel(i), "fs_hz": float(reader.getSampleFrequency(i)),
                         "unit": reader.getPhysicalDimension(i)} for i in range(reader.signals_in_file)]
        inventories.append({"source": edf.name, "channels": channels, "has_ecg_channel": any("ECG" in row["label"].upper() or "EKG" in row["label"].upper() for row in channels)})
        signal, fs = io_edf.read_edf_channel(edf, config.VIEW_PAT_CHANNEL_NAME)
        filtered, peaks = detect_pat_peaks(signal, fs)
        canonical_sec, canonical_t, _ = extract_clean_pr_from_pat(signal, fs)
        baseline_ms, baseline_t = replay_cleaning(peaks, fs)
        np.testing.assert_array_equal(baseline_t, canonical_t)
        np.testing.assert_array_equal(baseline_ms, canonical_sec * 1000)
        prominence, ratios = local_prominence_ratios(filtered, peaks, fs)
        variants = {fraction: replay_cleaning(peaks[ratios >= fraction], fs) for fraction in [.35, .5, .65]}
        rate_raw, rate_fs = io_edf.read_edf_channel(edf, config.HR_CHANNEL_NAME)
        rate = rate_raw * config.HR_EDF_SCALE_FACTOR
        rate_t = np.arange(len(rate)) / rate_fs
        rate_valid = np.isfinite(rate) & (rate >= config.HR_MIN_BPM) & (rate <= config.HR_MAX_BPM)
        aux = io_aux_csv.read_aux_csv_for_edf(edf)
        flags = np.zeros(len(rate_t), bool)
        if aux is not None and "exclude_hr_flag" in aux:
            aux_t = aux[config.AUX_CSV_TIME_SEC_COLUMN].to_numpy(float)
            indices = np.searchsorted(aux_t, rate_t, side="right") - 1
            valid = (indices >= 0) & (indices < len(aux))
            flags[valid] = aux["exclude_hr_flag"].fillna(0).to_numpy(float)[indices[valid]] == 1
            rate_valid &= ~flags
        case = edf.stem.split("_")[0]
        windows = [(float(bundle["example"]["center_sec"]), "original_example_control")]
        if case == "75318":
            windows += [(11550., "pre_peak_control"), (13950., "post_peak_control")]
            windows += [(float(center), "high_episode") for center in range(12150, 13351, 300)]
        for center, label in windows:
            at = (rate_t >= center - 150) & (rate_t < center + 150)
            reference = rate[at & rate_valid]
            common = {"case": case, "center_sec": center, "region": label,
                      "device_hr_valid_samples": len(reference), "device_hr_excluded_samples": int(np.sum(at & flags)),
                      "device_hr_median_bpm": float(np.median(reference)) if len(reference) else None,
                      "device_hr_p05_bpm": float(np.percentile(reference, 5)) if len(reference) else None,
                      "device_hr_p95_bpm": float(np.percentile(reference, 95)) if len(reference) else None}
            for name, fraction, values, times in [("legacy", None, baseline_ms, baseline_t),
                                                  *[("local_prominence", fraction, ms, mid) for fraction, (ms, mid) in variants.items()]]:
                peak_train = peaks if fraction is None else peaks[ratios >= fraction]
                n_peaks = int(np.count_nonzero((peak_train / fs >= center - 150) & (peak_train / fs < center + 150)))
                rows.append({**common, "detector": name, "prominence_fraction": fraction,
                             "detected_peaks_in_300sec": n_peaks, "count_rate_bpm": n_peaks / 5,
                             **window_metrics(center, times, values, fs)})
            local = (peaks / fs >= center - 150) & (peaks / fs < center + 150)
            for i in np.flatnonzero(local):
                candidates.append({"case": case, "region": label, "window_center_sec": center,
                                   "sample_index": int(peaks[i]), "peak_time_sec": float(peaks[i] / fs),
                                   "prominence": float(prominence[i]), "local_prominence_ratio": float(ratios[i]),
                                   "candidate_kept_0_35": bool(ratios[i] >= .35), "candidate_kept_0_5": bool(ratios[i] >= .5),
                                   "candidate_kept_0_65": bool(ratios[i] >= .65),
                                   "classification_scope": "algorithmic review proposal, not adjudicated beat truth"})
        if case == "75318":
            illustrations = {"raw": signal, "filtered": filtered, "peaks": peaks, "ratios": ratios, "fs": fs,
                             "baseline": (baseline_ms, baseline_t), "candidate": variants[.5], "rate": rate,
                             "rate_t": rate_t, "rate_valid": rate_valid,
                             "control_center": float(bundle["example"]["center_sec"])}
        sources.append({"case": case, "edf_sha256": sha256(edf), "aux_sha256": sha256(edf.with_suffix(config.AUX_CSV_EXTENSION)),
                        "bundle_sha256": sha256(bundle_path), "baseline_cleaner_replay_exact": True})
    frame = pd.DataFrame(rows)
    frame.to_csv(output / "window_comparisons.csv", index=False)
    pd.DataFrame(candidates).to_csv(output / "candidate_peak_review.csv", index=False)
    peak = frame[frame.region == "high_episode"]
    summaries = []
    for (detector, fraction), group in peak.groupby(["detector", "prominence_fraction"], dropna=False):
        summaries.append({"detector": detector, "prominence_fraction": fraction, "n_windows": len(group),
                          "rmssd_legacy_median_ms": float(group.rmssd_legacy_ms.median()),
                          "rmssd_adjacent_median_ms": float(group.rmssd_adjacent_ms.median()),
                          "rmssd_adjacent_min_max_ms": [float(group.rmssd_adjacent_ms.min()), float(group.rmssd_adjacent_ms.max())],
                          "median_count_rate_bpm": float(group.count_rate_bpm.median()),
                          "median_device_rate_bpm": float(group.device_hr_median_bpm.median()),
                          "median_native_coverage": float(group.native_interval_coverage.median()),
                          "median_clean_intervals": float(group.n_clean_intervals.median())})
    root = Path(__file__).resolve().parents[1]
    implementations = [Path(__file__), Path(config.__file__), root / "pat_toolbox/core/pr_cleaning.py",
                       root / "pat_toolbox/core/windows.py", root / "pat_toolbox/filters.py",
                       root / "pat_toolbox/metrics/prv_time_domain.py", root / "pat_toolbox/io_edf.py",
                       root / "pat_toolbox/io/aux_reader.py", root / "pat_toolbox/io/aux_normalize.py",
                       root / "analysis/audit_publication_peak_support.py"]
    report = {"scope": plan["scope"], "no_independent_ecg_reference": not any(item["has_ecg_channel"] for item in inventories),
              "sources": sources, "channel_inventory": inventories, "synthetic_validation": tests,
              "high_episode_summaries": summaries, "protocol": plan,
              "protocol_sha256": sha256(plan_path),
              "environment": {"python": platform.python_version(), "numpy": np.__version__, "scipy": scipy.__version__,
                              "pandas": pd.__version__, "pyedflib": pyedflib.__version__},
              "source_implementation_sha256": {str(path.relative_to(root)): sha256(path) for path in implementations}}
    (output / "validation_results.json").write_text(json.dumps(clean_json(report), indent=2, allow_nan=False))
    (output / "validation_engine.py").write_bytes(Path(__file__).read_bytes())
    (output / "support_audit_engine.py").write_bytes((root / "analysis/audit_publication_peak_support.py").read_bytes())
    plot_results(frame, illustrations, output)
    print(json.dumps(clean_json({"synthetic_validation": tests, "no_ecg": report["no_independent_ecg_reference"],
                                 "high_episode_summaries": summaries,
                                 "controls": frame[(frame.region != "high_episode") & (frame.prominence_fraction.isna() | frame.prominence_fraction.eq(.5))].to_dict("records")}), indent=2, allow_nan=False))


def plot_results(frame: pd.DataFrame, data: dict, output: Path) -> None:
    if not data:
        return
    fs, peaks = data["fs"], data["peaks"]
    fig, axes = plt.subplots(3, 2, figsize=(14, 10))
    for col, (center, title) in enumerate([(data["control_center"], "Original control"), (12450., "High-episode center")]):
        lo, hi = center - 10, center + 10
        indices = np.arange(int(round(lo * fs)), int(round(hi * fs)))
        at = (peaks / fs >= lo) & (peaks / fs < hi)
        rejected = at & (data["ratios"] < .5)
        retained = at & (data["ratios"] >= .5)
        axes[0, col].plot(indices / fs - lo, data["filtered"][indices], color="#444", lw=.8)
        axes[0, col].scatter(peaks[retained] / fs - lo, data["filtered"][peaks[retained]], color="#148162", s=20, label="Dominant-prominence candidate")
        axes[0, col].scatter(peaks[rejected] / fs - lo, data["filtered"][peaks[rejected]], color="#d85c24", marker="x", s=35, label="Low-prominence candidate")
        axes[0, col].set_title(f"{title} · {center / 3600:.3f} h")
        axes[0, col].set_ylabel("Filtered PAT [a.u.]")
        axes[0, col].set_xlabel("Excerpt time [s]")
        axes[0, col].legend(fontsize=8)
        for key, label, color in [("baseline", "Legacy retained intervals", "#d85c24"), ("candidate", "Curated-candidate intervals", "#148162")]:
            values, times = data[key]
            selected = (times >= center - 150) & (times < center + 150)
            axes[1, col].scatter((times[selected] - center + 150) / 60, values[selected], s=6, alpha=.55, color=color, label=label)
            axes[2, col].scatter((times[selected] - center + 150) / 60, 60000 / values[selected], s=5, alpha=.35, color=color, label=label)
        selected = (data["rate_t"] >= center - 150) & (data["rate_t"] < center + 150) & data["rate_valid"]
        axes[2, col].plot((data["rate_t"][selected] - center + 150) / 60, data["rate"][selected], color="#6248a8", lw=1.3, label="Device-derived HR (same-system comparator)")
        axes[1, col].set_ylabel("Pulse intervals [ms]")
        axes[2, col].set_ylabel("Rate [bpm]")
        for ax in axes[1:, col]:
            ax.set_xlim(0, 5)
            ax.set_xlabel("Five-minute window time [min]")
            ax.legend(fontsize=7)
    for ax in axes.flat:
        ax.grid(alpha=.15)
    fig.suptitle("75318 detector validation · candidate labels are proposals, not independent beat truth")
    fig.tight_layout(rect=[0, .02, 1, .96])
    fig.savefig(output / "detector_and_rate_validation.png", dpi=180)
    plt.close(fig)
    fig, ax = plt.subplots(figsize=(12, 5))
    high = frame[frame.region == "high_episode"]
    legacy = high[high.detector == "legacy"].sort_values("center_sec")
    ax.plot(legacy.center_sec / 3600, legacy.rmssd_legacy_ms, "o-", label="Original detector / legacy differences", color="#d85c24")
    ax.plot(legacy.center_sec / 3600, legacy.rmssd_adjacent_ms, "o--", label="Original detector / adjacent-only differences", color="#c29a29")
    for fraction in [.35, .5, .65]:
        rows = high[high.prominence_fraction == fraction].sort_values("center_sec")
        ax.plot(rows.center_sec / 3600, rows.rmssd_adjacent_ms, "o-", label=f"Curated candidates {fraction:g} / adjacent-only")
    ax.set(xlabel="Hours from recording start", ylabel="RMSSD [ms]", title="All fixed detector sensitivities and cross-gap effects · no interpolation")
    ax.legend(fontsize=8)
    ax.grid(alpha=.15)
    fig.tight_layout()
    fig.savefig(output / "rmssd_detector_adjacency_sensitivity.png", dpi=180)
    plt.close(fig)
    fig, axes = plt.subplots(5, 1, figsize=(13, 10))
    for ax, center in zip(axes, range(12150, 13351, 300)):
        lo, hi = center - 10, center + 10
        indices = np.arange(int(round(lo * fs)), int(round(hi * fs)))
        at = (peaks / fs >= lo) & (peaks / fs < hi)
        retained = at & (data["ratios"] >= .5)
        removed = at & (data["ratios"] < .5)
        ax.plot(indices / fs - lo, data["filtered"][indices], color="#444", lw=.8)
        ax.scatter(peaks[retained] / fs - lo, data["filtered"][peaks[retained]], color="#148162", s=15)
        ax.scatter(peaks[removed] / fs - lo, data["filtered"][peaks[removed]], color="#d85c24", marker="x", s=25)
        ax.set_title(f"Fixed window center {center / 3600:.3f} h", fontsize=10)
        ax.set_ylabel("Filtered PAT")
        ax.set_xlim(0, 20)
        ax.grid(alpha=.15)
    axes[-1].set_xlabel("Twenty-second excerpt time [s]")
    fig.suptitle("All five fixed high-episode excerpts · green: dominant candidates · orange: low-prominence candidates")
    fig.tight_layout(rect=[0, 0, 1, .97])
    fig.savefig(output / "high_episode_review_grid.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundles", nargs="+", type=Path)
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--plan", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        print(json.dumps(synthetic_checks(), indent=2))
    else:
        if not args.bundles or args.output_dir is None or args.plan is None:
            parser.error("Provide bundles, output-dir and plan, or --self-test")
        validation(args.bundles, args.output_dir, args.plan)
