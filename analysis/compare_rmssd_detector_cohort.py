"""Whole-cohort experimental old/new NREM RMSSD comparison, with checkpoints."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
from html import escape
import json
import os
from pathlib import Path
import platform
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
import pyedflib
import scipy

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pat_toolbox import config, io_aux_csv, io_edf, masking
from pat_toolbox.core.pr_cleaning import detect_pat_peaks, extract_clean_pr_from_pat
from pat_toolbox.core.windows import passes_time_domain_window_gate
from pat_toolbox.metrics.prv_time_domain import _calculate_rmssd_series
from analysis.audit_publication_peak_support import clean_json, robust_differences, sha256
from analysis.validate_publication_beats import local_prominence_ratios, replay_cleaning


REFERENCE_COLUMNS = ["edf_file", "combo_nrem_rmssd_median_ms", "combo_nrem_rmssd_mean_ms",
                     "combo_nrem_rmssd_valid_min", "combo_nrem_rmssd_valid_pct"]


def adjacent_series(grid, times, values, fs):
    result = np.full(len(grid), np.nan)
    if len(times) < 2:
        return result
    left = np.searchsorted(times, grid - config.PRV_WINDOW_SEC / 2, side="left")
    right = np.searchsorted(times, grid + config.PRV_WINDOW_SEC / 2, side="left")
    count = right - left
    eligible = count >= max(2, config.PRV_MIN_INTERVALS_PER_WINDOW)
    positions = np.flatnonzero(eligible)
    span = np.zeros(len(grid))
    span[positions] = times[right[positions] - 1] - times[left[positions]]
    eligible &= span >= max(config.PRV_RMSSD_MIN_SPAN_SEC, config.PRV_MIN_WINDOW_COVERAGE * config.PRV_WINDOW_SEC)
    bad_gap_prefix = np.r_[0, np.cumsum(np.diff(times) > config.PRV_MAX_PR_GAP_SEC)]
    positions = np.flatnonzero(eligible)
    eligible[positions] &= (bad_gap_prefix[right[positions] - 1] - bad_gap_prefix[left[positions]]) == 0
    # Independently check the vectorized window gate against the shared gate.
    for i in np.linspace(0, len(grid) - 1, min(100, len(grid)), dtype=int):
        canonical = passes_time_domain_window_gate(times[left[i]:right[i]], window_sec=config.PRV_WINDOW_SEC,
            min_intervals=config.PRV_MIN_INTERVALS_PER_WINDOW, max_gap_sec=config.PRV_MAX_PR_GAP_SEC,
            min_span_sec=config.PRV_RMSSD_MIN_SPAN_SEC, min_cov=config.PRV_MIN_WINDOW_COVERAGE)
        assert bool(eligible[i]) == canonical
    starts, ends = times - values / 2000, times + values / 2000
    adjacent = np.isclose(ends[:-1], starts[1:], rtol=0, atol=.25 / fs)
    for i in np.flatnonzero(eligible):
        lo, hi = left[i], right[i]
        window = values[lo:hi]
        if config.PRV_RMSSD_VETO_BIGDIFF:
            if np.mean(np.abs(np.diff(window)) > config.PRV_RMSSD_BIGDIFF_THR_MS) > config.PRV_RMSSD_BIGDIFF_MAX_FRAC:
                continue
        result[i], _ = robust_differences(window, adjacent[lo:hi - 1])
    return result


def distribution(values):
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    result = {"n_windows": len(values), "valid_min": len(values) / (60 * config.PRV_TARGET_FS_HZ)}
    if not len(values):
        return {**result, **{key: None for key in ["median_ms", "mean_ms", "p25_ms", "p75_ms", "iqr_ms", "p95_ms", "fraction_ge150ms"]}}
    p25, median, p75, p95 = np.percentile(values, [25, 50, 75, 95])
    return {**result, "median_ms": float(median), "mean_ms": float(np.mean(values)), "p25_ms": float(p25),
            "p75_ms": float(p75), "iqr_ms": float(p75 - p25), "p95_ms": float(p95),
            "fraction_ge150ms": float(np.mean(values >= 150))}


def compare_case(edf_string, output_string, reference, signature):
    started = time.monotonic()
    edf, output = Path(edf_string), Path(output_string)
    checkpoint = output / "cases" / (edf.stem + ".json")
    edf_hash, aux_hash = sha256(edf), sha256(edf.with_suffix(config.AUX_CSV_EXTENSION))
    if checkpoint.exists():
        previous = json.loads(checkpoint.read_text())
        if previous.get("signature") == signature and previous.get("edf_sha256") == edf_hash and previous.get("aux_sha256") == aux_hash:
            return previous
    signal, fs = io_edf.read_edf_channel(edf, config.VIEW_PAT_CHANNEL_NAME)
    filtered, peaks = detect_pat_peaks(signal, fs)
    baseline_sec, baseline_t, duration = extract_clean_pr_from_pat(signal, fs)
    baseline_ms = baseline_sec * 1000
    replay_ms, replay_t = replay_cleaning(peaks, fs)
    np.testing.assert_array_equal(baseline_ms, replay_ms)
    np.testing.assert_array_equal(baseline_t, replay_t)
    _, ratios = local_prominence_ratios(filtered, peaks, fs)
    candidate_peaks = peaks[ratios >= .5]
    candidate_ms, candidate_t = replay_cleaning(candidate_peaks, fs)
    aux = io_aux_csv.read_aux_csv_for_edf(edf)
    if aux is None:
        raise ValueError("Missing normalized annotations")
    policy = masking.policy_from_config(include_stages={1, 2}, force_sleep=True)
    baseline_mask = masking.build_pr_mask_bundle(baseline_t, aux, policy=policy).combined_keep
    candidate_mask = masking.build_pr_mask_bundle(candidate_t, aux, policy=policy).combined_keep
    old_t, old_ms = baseline_t[baseline_mask], baseline_ms[baseline_mask]
    new_t, new_ms = candidate_t[candidate_mask], candidate_ms[candidate_mask]
    grid = np.arange(0, duration, 1 / config.PRV_TARGET_FS_HZ)
    old_display_series, original_values = _calculate_rmssd_series(grid, old_t, old_ms, config.PRV_WINDOW_SEC,
        max_gap_sec=config.PRV_MAX_PR_GAP_SEC, min_span_sec=config.PRV_RMSSD_MIN_SPAN_SEC)
    old = np.full(len(grid), np.nan)
    # The legacy summary uses unsmoothed window-list values, even if its display
    # series has optional smoothing when every grid cell is valid.
    valid_indices = np.flatnonzero(np.isfinite(old_display_series))
    assert len(valid_indices) == len(original_values)
    old[valid_indices] = original_values
    gap_only = adjacent_series(grid, old_t, old_ms, fs)
    new = adjacent_series(grid, new_t, new_ms, fs)
    old_summary, gap_summary, new_summary = map(distribution, [old, gap_only, new])
    published = reference["combo_nrem_rmssd_median_ms"]
    # Existing hr_summary._fmt6 exports six decimal places. Compare at the
    # published precision instead of treating its rounding as scientific drift.
    np.testing.assert_allclose(old_summary["median_ms"] if old_summary["median_ms"] is not None else np.nan,
                               published, rtol=0, atol=5.1e-7, equal_nan=True)
    # Coverage fields use _fmt1, so their original precision is 0.1 min/pp.
    np.testing.assert_allclose(old_summary["valid_min"], reference["combo_nrem_rmssd_valid_min"], rtol=0, atol=.050000001)
    np.testing.assert_allclose(100 * old_summary["n_windows"] / len(grid), reference["combo_nrem_rmssd_valid_pct"], rtol=0, atol=.050000001)
    if old_summary["n_windows"]:
        np.testing.assert_allclose(old_summary["mean_ms"], reference["combo_nrem_rmssd_mean_ms"], rtol=0, atol=5.1e-7)
    common = np.isfinite(old) & np.isfinite(new)
    old_common, new_common = distribution(old[common]), distribution(new[common])
    difference = new_summary["median_ms"] - old_summary["median_ms"] if old_summary["median_ms"] is not None and new_summary["median_ms"] is not None else None
    relative = 100 * difference / old_summary["median_ms"] if difference is not None and old_summary["median_ms"] > 0 else None
    paired_relative = 100 * (new_common["median_ms"] / old_common["median_ms"] - 1) if common.any() else None
    p95_relative = 100 * (new_summary["p95_ms"] / old_summary["p95_ms"] - 1) if difference is not None and old_summary["p95_ms"] > 0 else None
    if difference is not None:
        status = "Comparable"
    elif old_summary["n_windows"] and not new_summary["n_windows"]:
        status = "Candidate unavailable"
    elif new_summary["n_windows"] and not old_summary["n_windows"]:
        status = "New valid windows only"
    else:
        status = "No valid NREM estimates in either method"
    row = {"Case": edf.stem.split("_")[0], "Recording": edf.stem,
           "Old_RMSSD_ms": old_summary["median_ms"], "New_RMSSD_ms": new_summary["median_ms"],
           "Change_ms": difference, "Change_percent": relative, "Old_valid_min": old_summary["valid_min"],
           "New_valid_min": new_summary["valid_min"], "Status": status,
           "Gap_only_RMSSD_ms": gap_summary["median_ms"],
           "Same_window_old_RMSSD_ms": old_common["median_ms"], "Same_window_new_RMSSD_ms": new_common["median_ms"],
           "Same_window_change_percent": paired_relative, "Same_window_n": int(common.sum()),
           "Old_P95_ms": old_summary["p95_ms"], "New_P95_ms": new_summary["p95_ms"], "P95_change_percent": p95_relative,
           "Old_mean_ms": old_summary["mean_ms"], "New_mean_ms": new_summary["mean_ms"],
           "Old_IQR_ms": old_summary["iqr_ms"], "New_IQR_ms": new_summary["iqr_ms"],
           "Old_ge150ms_fraction": old_summary["fraction_ge150ms"], "New_ge150ms_fraction": new_summary["fraction_ge150ms"],
           "Old_valid_percent": 100 * old_summary["n_windows"] / len(grid), "New_valid_percent": 100 * new_summary["n_windows"] / len(grid),
           "Coverage_change_pp": 100 * (new_summary["n_windows"] - old_summary["n_windows"]) / len(grid),
           "Total_detector_candidates": len(peaks), "Candidate_removed_peaks": int(np.sum(ratios < .5)),
           "Candidate_removed_peak_percent": 100 * float(np.mean(ratios < .5)) if len(ratios) else None,
           "Baseline_reference_matched": True, "Elapsed_sec": time.monotonic() - started}
    np.savez_compressed(output / "windows" / (edf.stem + ".npz"), t_sec=grid, old_rmssd_ms=old,
                        gap_only_rmssd_ms=gap_only, new_rmssd_ms=new)
    result = clean_json({"signature": signature, "edf_sha256": edf_hash, "aux_sha256": aux_hash,
                         "row": row, "old": old_summary, "gap_only": gap_summary, "new": new_summary,
                         "old_common": old_common, "new_common": new_common})
    checkpoint.write_text(json.dumps(result, indent=2, allow_nan=False))
    return result


def write_reports(results, output, plan, manifest):
    details = pd.DataFrame([result["row"] for result in results]).sort_values("Recording").reset_index(drop=True)
    comparable = details[details.Change_percent.notna()]
    summary = {"recordings": len(details), "comparable_cases": len(comparable),
               "baseline_reference_matched": int(details.Baseline_reference_matched.sum()),
               "status_counts": details.Status.value_counts().to_dict(),
               "median_change_ms_across_cases": float(comparable.Change_ms.median()),
               "median_change_percent_across_cases": float(comparable.Change_percent.median()),
               "median_absolute_change_percent": float(comparable.Change_percent.abs().median()),
               "median_changed_by_at_least_ms": {str(value): int(comparable.Change_ms.abs().ge(value).sum()) for value in [.1, 1, 5]},
               "median_changed_by_at_least_percent": {str(value): int(comparable.Change_percent.abs().ge(value).sum()) for value in [1, 5, 10, 20]},
               "p95_changed_by_at_least_10percent": int(details.P95_change_percent.abs().ge(10).sum()),
               "coverage_dropped_at_least_5pp": int(details.Coverage_change_pp.le(-5).sum()),
               "coverage_gained_at_least_5pp": int(details.Coverage_change_pp.ge(5).sum())}
    simple_columns = ["Case", "Recording", "Old_RMSSD_ms", "New_RMSSD_ms", "Change_ms", "Change_percent", "Old_valid_min", "New_valid_min", "Status"]
    simple = details[simple_columns]
    simple.to_csv(output / "old_vs_new_RMSSD_all_cases.csv", index=False, float_format="%.6f")
    details.to_csv(output / "detailed_RMSSD_comparison.csv", index=False, float_format="%.9f")
    ranked = details.assign(_magnitude=details.Change_percent.abs()).sort_values("_magnitude", ascending=False, na_position="last").drop(columns="_magnitude")
    ranked[simple_columns].to_csv(output / "old_vs_new_RMSSD_largest_changes.csv", index=False, float_format="%.6f")
    (output / "cohort_summary.json").write_text(json.dumps(clean_json({**summary, "plan": plan, "provenance": manifest}), indent=2, allow_nan=False))
    display = simple.copy()
    for column in display.columns:
        if pd.api.types.is_numeric_dtype(display[column]):
            display[column] = display[column].map(lambda x: "Unavailable" if pd.isna(x) else f"{x:.2f}")
    html = """<!doctype html><html><head><meta charset="utf-8"><title>Old versus candidate NREM RMSSD</title>
<style>body{font-family:Arial,sans-serif;margin:28px;color:#20354b}table{border-collapse:collapse;font-size:12px;width:100%}th{background:#203e5c;color:white;position:sticky;top:0}td,th{padding:8px;border:1px solid #dce4eb;text-align:right}td:first-child,td:nth-child(2){text-align:left}tbody tr:nth-child(even){background:#f2f6fa}.note{max-width:1100px;line-height:1.5}</style></head><body>
<h1>Old versus experimental candidate NREM RMSSD</h1><p class="note">Values are whole-night medians in ms, using each method’s valid 300-s rolling estimates. New = 50% local-prominence candidate cleanup plus physically adjacent differences. Coverage may change; same-window comparisons and upper-tail values are in the detailed CSV. Unavailable is not zero. This is a diagnostic comparison, not validated clinical correction.</p>"""
    html += "<p>" + escape(json.dumps(summary)) + "</p>" + display.to_html(index=False, escape=True) + "</body></html>"
    (output / "old_vs_new_RMSSD_table.html").write_text(html)
    print(json.dumps(clean_json(summary), indent=2, allow_nan=False))
    print(ranked[simple_columns].head(12).to_string(index=False))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--settings-bundle", type=Path, required=True)
    parser.add_argument("--plan", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--cases", nargs="*")
    args = parser.parse_args()
    reference = pd.read_csv(args.reference, usecols=REFERENCE_COLUMNS)
    assert reference.edf_file.is_unique
    paths = io_edf.list_edf_files()
    assert set(path.name for path in paths) == set(reference.edf_file), "Raw EDF and published cohort membership differ"
    stored = json.loads(args.settings_bundle.read_text())["settings"]
    for key, value in stored.items():
        if key.endswith("_OUTPUT_SUBFOLDER") or key.startswith("PRV_PLOT_"):
            continue
        if key.startswith(("PRV_", "HR_PR_", "HR_MIN_PR_", "HR_MAX_PR_", "HR_PEAK_", "PAT_BANDPASS_", "SLEEP_")):
            current = getattr(config, key)
            assert (set(value) == current if isinstance(current, set) else list(current) == value if isinstance(current, tuple) else current == value), key
    if args.cases:
        paths = [path for path in paths if path.stem.split("_")[0].lstrip("0") in {case.lstrip("0") for case in args.cases}]
    plan = json.loads(args.plan.read_text())
    root = Path(__file__).resolve().parents[1]
    implementations = [Path(__file__), root / "analysis/validate_publication_beats.py", root / "analysis/audit_publication_peak_support.py",
                       root / "pat_toolbox/core/pr_cleaning.py", root / "pat_toolbox/core/windows.py", root / "pat_toolbox/metrics/prv_time_domain.py",
                       root / "pat_toolbox/filters.py", root / "pat_toolbox/masking.py", root / "pat_toolbox/sleep_mask.py", root / "pat_toolbox/metrics/hr_summary.py",
                       root / "pat_toolbox/io_edf.py", root / "pat_toolbox/io/aux_reader.py", root / "pat_toolbox/io/aux_normalize.py", Path(config.__file__)]
    manifest = {"reference_sha256": sha256(args.reference), "plan_sha256": sha256(args.plan),
                "settings_bundle_sha256": sha256(args.settings_bundle),
                "implementation_sha256": {str(path.relative_to(root)): sha256(path) for path in implementations},
                "python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                "scipy": scipy.__version__, "pyedflib": pyedflib.__version__,
                "recordings": [path.name for path in paths]}
    signature = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name in ["cases", "windows"]:
        (args.output_dir / name).mkdir(exist_ok=True)
    (args.output_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2))
    reference_by_name = reference.set_index("edf_file").to_dict("index")
    results, failures = [], []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(compare_case, str(path), str(args.output_dir), reference_by_name[path.name], signature): path for path in paths}
        for completed, future in enumerate(as_completed(futures), 1):
            path = futures[future]
            try:
                result = future.result()
                results.append(result)
                if completed % 5 == 0 or completed == len(paths):
                    print(f"{completed}/{len(paths)} · {path.stem} · {result['row']['Status']}", flush=True)
            except Exception as error:
                failures.append({"recording": path.name, "error": f"{type(error).__name__}: {error}"})
                print(f"ERROR {path.name}: {type(error).__name__}: {error}", flush=True)
    (args.output_dir / "failures.json").write_text(json.dumps(failures, indent=2))
    if failures:
        raise RuntimeError(f"{len(failures)} recordings failed; checkpoints retained, fix and resume before reporting a complete cohort")
    assert len(results) == len(paths)
    write_reports(results, args.output_dir, plan, manifest)


if __name__ == "__main__":
    main()
