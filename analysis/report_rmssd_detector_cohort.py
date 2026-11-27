"""Independently audit cohort window arrays and publish the comparison tables."""
from __future__ import annotations

import argparse
import hashlib
from html import escape
from html.parser import HTMLParser
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pat_toolbox import config
from analysis.audit_publication_peak_support import clean_json, sha256


def finite_median(values):
    values = values[np.isfinite(values)]
    return float(np.median(values)) if len(values) else np.nan


class TableRows(HTMLParser):
    def __init__(self):
        super().__init__()
        self.counts = []
        self.in_body = False

    def handle_starttag(self, tag, attrs):
        if tag == "table":
            self.counts.append(0)
        elif tag == "tbody":
            self.in_body = True
        elif tag == "tr" and self.in_body:
            self.counts[-1] += 1

    def handle_endtag(self, tag):
        if tag == "tbody":
            self.in_body = False


def report(root: Path, reference_path: Path):
    manifest = json.loads((root / "run_manifest.json").read_text())
    signature = hashlib.sha256(json.dumps(manifest, sort_keys=True).encode()).hexdigest()
    reference = pd.read_csv(reference_path).set_index("edf_file")
    assert sha256(reference_path) == manifest["reference_sha256"]
    project = Path(__file__).resolve().parents[1]
    for name, digest in manifest["implementation_sha256"].items():
        assert sha256(project / name) == digest, f"Measurement implementation changed: {name}"
    checkpoints = list((root / "cases").glob("*.json"))
    assert len(checkpoints) == len(manifest["recordings"]) == 217
    rows, identities = [], set()
    for path in checkpoints:
        record = json.loads(path.read_text())
        assert record["signature"] == signature
        row = record["row"]
        name = row["Recording"] + ".edf"
        assert name in manifest["recordings"] and name not in identities
        identities.add(name)
        edf = config.EDF_FOLDER / name
        assert sha256(edf) == record["edf_sha256"]
        assert sha256(edf.with_suffix(config.AUX_CSV_EXTENSION)) == record["aux_sha256"]
        with np.load(root / "windows" / (row["Recording"] + ".npz")) as window:
            grid = window["t_sec"]
            old, gap, new = window["old_rmssd_ms"], window["gap_only_rmssd_ms"], window["new_rmssd_ms"]
            assert len(grid) == len(old) == len(gap) == len(new)
            assert grid[0] == 0
            np.testing.assert_array_equal(np.diff(grid), 1.)
            for values, key in [(old, "Old_RMSSD_ms"), (new, "New_RMSSD_ms"), (gap, "Gap_only_RMSSD_ms")]:
                np.testing.assert_allclose(finite_median(values), row[key] if row[key] is not None else np.nan,
                                           rtol=0, atol=1e-10, equal_nan=True)
            np.testing.assert_allclose(finite_median(old), reference.loc[name, "combo_nrem_rmssd_median_ms"],
                                       rtol=0, atol=5.1e-7, equal_nan=True)
            common = np.isfinite(old) & np.isfinite(new)
            assert int(common.sum()) == row["Same_window_n"]
            for values, key in [(old, "Same_window_old_RMSSD_ms"), (new, "Same_window_new_RMSSD_ms")]:
                np.testing.assert_allclose(finite_median(values[common]), row[key] if row[key] is not None else np.nan,
                                           rtol=0, atol=1e-10, equal_nan=True)
            row["Same_window_old_mean_ms"] = float(np.mean(old[common])) if common.any() else None
            row["Same_window_new_mean_ms"] = float(np.mean(new[common])) if common.any() else None
            for values, label in [(old, "Old"), (new, "New")]:
                np.testing.assert_allclose(np.isfinite(values).sum() / 60, row[label + "_valid_min"])
                finite = values[np.isfinite(values)]
                mean = float(np.mean(finite)) if len(finite) else np.nan
                np.testing.assert_allclose(mean, row[label + "_mean_ms"] if row[label + "_mean_ms"] is not None else np.nan,
                                           rtol=0, atol=1e-10, equal_nan=True)
                if label == "Old" and len(finite):
                    np.testing.assert_allclose(mean, reference.loc[name, "combo_nrem_rmssd_mean_ms"], rtol=0, atol=5.1e-7)
                p95 = float(np.percentile(finite, 95)) if len(finite) else np.nan
                np.testing.assert_allclose(p95, row[label + "_P95_ms"] if row[label + "_P95_ms"] is not None else np.nan, equal_nan=True)
        if row["Change_ms"] is not None:
            np.testing.assert_allclose(row["Change_ms"], row["New_RMSSD_ms"] - row["Old_RMSSD_ms"])
            np.testing.assert_allclose(row["Change_percent"], row["Change_ms"] / row["Old_RMSSD_ms"] * 100)
        rows.append(row)
    assert identities == set(reference.index)
    data = pd.DataFrame(rows).sort_values("Recording").reset_index(drop=True)
    data["Mean_change_ms"] = data.New_mean_ms - data.Old_mean_ms
    data["Mean_change_percent"] = 100 * data.Mean_change_ms / data.Old_mean_ms
    data["Same_window_mean_change_percent"] = 100 * (data.Same_window_new_mean_ms / data.Same_window_old_mean_ms - 1)
    counts = json.loads((root / "cohort_summary.json").read_text())
    comparable = data[data.Change_percent.notna()]
    for threshold in [1, 5, 10, 20]:
        assert int(comparable.Change_percent.abs().ge(threshold).sum()) == counts["median_changed_by_at_least_percent"][str(threshold)]
    counts["same_window_median_changed_by_at_least_percent"] = {
        str(threshold): int(data.Same_window_change_percent.abs().ge(threshold).sum()) for threshold in [1, 5, 10, 20]}
    counts["same_window_comparable_cases"] = int(data.Same_window_change_percent.notna().sum())
    counts["mean_changed_by_at_least_percent"] = {
        str(threshold): int(data.Mean_change_percent.abs().ge(threshold).sum()) for threshold in [1, 5, 10, 20]}
    counts["same_window_mean_changed_by_at_least_percent"] = {
        str(threshold): int(data.Same_window_mean_change_percent.abs().ge(threshold).sum()) for threshold in [1, 5, 10, 20]}
    counts["median_absolute_mean_change_percent"] = float(data.Mean_change_percent.abs().median())
    columns = ["Case", "Recording", "Old_RMSSD_ms", "New_RMSSD_ms", "Change_ms", "Change_percent",
               "Same_window_change_percent", "Old_valid_min", "New_valid_min", "Status"]
    data[columns].to_csv(root / "old_vs_new_RMSSD_all_cases.csv", index=False, float_format="%.6f")
    mean_columns = ["Case", "Recording", "Old_mean_ms", "New_mean_ms", "Mean_change_ms", "Mean_change_percent",
                    "Same_window_mean_change_percent", "Old_valid_min", "New_valid_min", "Status"]
    data[mean_columns].rename(columns={"Old_mean_ms": "Old_RMSSD_mean_ms", "New_mean_ms": "New_RMSSD_mean_ms"}).to_csv(
        root / "old_vs_new_RMSSD_MEAN_all_cases.csv", index=False, float_format="%.6f")
    data.to_csv(root / "detailed_RMSSD_comparison.csv", index=False, float_format="%.9f")
    ranked = data.assign(_rank=data.Change_percent.abs()).sort_values("_rank", ascending=False, na_position="last").drop(columns="_rank")
    ranked[columns].to_csv(root / "old_vs_new_RMSSD_largest_changes.csv", index=False, float_format="%.6f")
    counts["independent_verification"] = {"source_hashes_rechecked": 217, "window_arrays_checked": 217,
                                          "published_baseline_precision_matched": 217,
                                          "paired_populations_checked": 217,
                                          "reporter_sha256": sha256(Path(__file__))}
    method = ("Whole-night NREM median RMSSD, in ms. Old = existing detector and difference rules; new = experimental 50% local-prominence curation plus physically adjacent differences. "
              "Old/new main columns use each method’s own valid rolling estimates. Same-window change compares the exact shared valid centers. "
              "Valid minutes count accepted one-second rolling centers / 60, not independent windows or unique clean-signal duration. Missing values are unavailable, not zero. "
              "These rules are an experimental comparison, not a deployed or clinically validated correction.")
    html = """<!doctype html><html><head><meta charset="utf-8"><title>Old versus candidate NREM RMSSD — all cases</title>
<style>body{font-family:Arial,sans-serif;margin:28px;color:#20354b}table{border-collapse:collapse;font-size:12px;width:100%}th{background:#203e5c;color:white;position:sticky;top:0}td,th{padding:8px;border:1px solid #dce4eb;text-align:right}td:first-child,td:nth-child(2),td:last-child{text-align:left}tbody tr:nth-child(even){background:#f2f6fa}.note{max-width:1150px;line-height:1.5}.cards{display:flex;flex-wrap:wrap;gap:20px;margin:20px 0}.cards div{background:#f2f6fa;border:1px solid #dce4eb;padding:14px}.cards strong{display:block;font-size:24px}</style></head><body>
<h1>Old versus experimental candidate NREM RMSSD</h1>"""
    html += '<p class="note">' + escape(method) + '</p><div class="cards">'
    for value, label in [("217", "Recordings processed and baseline checked"), (str(len(comparable)), "Comparable recordings"),
                          (str(counts["median_changed_by_at_least_percent"]["10"]), "≥10% own-population median change"),
                          (str(counts["same_window_median_changed_by_at_least_percent"]["10"]), "≥10% same-window median change"),
                          (f'{counts["median_absolute_change_percent"]:.2f}%', "Typical absolute median change")]:
        html += f'<div><strong>{value}</strong>{label}</div>'
    html += '</div><p class="note"><strong>Coverage matters:</strong> the 19239 median changes by −35.3% using each method’s eligible windows, but is unchanged on shared windows. The 77122 median increases by 17.5% while shared-window values decrease by 3.3%; valid centers decline from 207.5 to 96.1 minutes. The detailed CSV includes paired old/new values, upper tails and gap-only results.</p>'
    view = ranked[columns].copy()
    for column in view:
        if pd.api.types.is_numeric_dtype(view[column]):
            view[column] = view[column].map(lambda x: "Unavailable" if pd.isna(x) else f"{x:.2f}")
    html += view.to_html(index=False, escape=True)
    mean_view = data[mean_columns].copy()
    for column in mean_view:
        if pd.api.types.is_numeric_dtype(mean_view[column]):
            mean_view[column] = mean_view[column].map(lambda x: "Unavailable" if pd.isna(x) else f"{x:.2f}")
    html += '<details><summary>Mean RMSSD comparison — all cases</summary><p>Companion view of the mean of valid rolling RMSSD estimates, matching the legacy mean export definition.</p>'
    html += mean_view.to_html(index=False, escape=True) + '</details></body></html>'
    (root / "old_vs_new_RMSSD_table.html").write_text(html)
    selected = ranked[(ranked.Change_percent.abs() >= 5) | (ranked.Change_ms.abs() >= 5) | ranked.Case.eq("67220")]
    table_columns = ["Case", "Old_RMSSD_ms", "New_RMSSD_ms", "Change_percent", "Same_window_change_percent", "Old_valid_min", "New_valid_min"]
    table = '| Case | Old median [ms] | New median [ms] | Change [%] | Same-window change [%] | Old valid min | New valid min |\n|---|---:|---:|---:|---:|---:|---:|\n'
    for _, row in selected[table_columns].iterrows():
        table += '| ' + str(row.Case) + ' | ' + ' | '.join(f'{float(row[key]):.2f}' for key in table_columns[1:]) + ' |\n'
    text = f'''# All-case old versus candidate RMSSD comparison

## Scope and main result

All **217** recordings were processed. All old baselines match the original
published reference at its stored precision. **215** have comparable NREM
estimates; **76857** and **79608** have no valid NREM estimate under either method.

{method}

- Typical absolute nightly-median change: **{counts['median_absolute_change_percent']:.2f}%**.
- Own-population median changes ≥1%: **{counts['median_changed_by_at_least_percent']['1']} / 215**;
  ≥5%: **{counts['median_changed_by_at_least_percent']['5']}**; ≥10%: **{counts['median_changed_by_at_least_percent']['10']}**;
  ≥20%: **{counts['median_changed_by_at_least_percent']['20']}**.
- Median absolute changes ≥0.1 ms: **{counts['median_changed_by_at_least_ms']['0.1']}**;
  ≥1 ms: **{counts['median_changed_by_at_least_ms']['1']}**; ≥5 ms: **{counts['median_changed_by_at_least_ms']['5']}**.
- On identical valid centers, ≥10% median changes occur in **{counts['same_window_median_changed_by_at_least_percent']['10']}** case.
- For the nightly **mean** RMSSD, changes ≥5% occur in **{counts['mean_changed_by_at_least_percent']['5']}** cases
  and ≥10% in **{counts['mean_changed_by_at_least_percent']['10']}** cases; on identical windows, ≥10% mean changes
  occur in **{counts['same_window_mean_changed_by_at_least_percent']['10']}** case(s). Means are more sensitive to large peaks.
- Upper-tail p95 changes ≥10%: **{counts['p95_changed_by_at_least_10percent']}** cases.
- Coverage drops ≥5 percentage points of the full recording grid: **{counts['coverage_dropped_at_least_5pp']}** cases;
  gains ≥5 percentage points: **{counts['coverage_gained_at_least_5pp']}** case.

These thresholds are descriptive audit choices, not clinical importance cutoffs.
New means the experimental candidate, not established true physiological RMSSD.

## Largest changes and the selected publication control

{table}

The full old/new table is `old_vs_new_RMSSD_all_cases.csv` (all 217 rows), with a
formatted view in `old_vs_new_RMSSD_table.html`. `old_vs_new_RMSSD_largest_changes.csv`
contains every case sorted by absolute percentage change. Full paired estimates,
gap-only medians, means/IQRs/p95 and eligibility diagnostics are in
`detailed_RMSSD_comparison.csv`.
`old_vs_new_RMSSD_MEAN_all_cases.csv` provides the separate old/new nightly-mean
table for analyses using the legacy mean rather than median export column.

## Interpretation for the decision

Most nightly medians change little. The 75318 median drops from 35.53 to 30.31 ms,
and its p95 drops from 199.08 to 40.24 ms, consistent with the earlier peak audit.
The whole-night 67220 median changes from 31.38 to 31.11 ms; this is distinct from
its selected five-minute illustration, which stayed at 24.66 ms in the earlier validation.

Some large summary changes mainly reflect eligibility: 19239's shared-window
median is unchanged, while 77122 loses more than half its accepted-center minutes.
Case 81053 has only 1.6 old valid-center minutes versus 37.6 candidate minutes;
its own-population median increase is not evidence that the same data became
more variable. Inspect coverage and same-window comparisons before interpreting
the main old/new difference.

The candidate can discard true weak pulses and remains unvalidated against
independent ECG/beat labels. It has not been adopted or deployed. Raw recordings,
the existing pipeline, publication figures and original exported results are preserved.

## Reproducibility and audit

- `analysis_plan.json`: frozen scope/definitions and effect thresholds.
- `run_manifest.json`: all source filenames, reference/settings/implementation hashes and versions.
- `cases/*.json`: individual input hashes, matched baseline checks and full-precision summaries.
- `windows/*.npz`: complete old, gap-only and candidate arrays on the same 1-Hz grid.
- `failures.json`: empty after all 217 recordings completed.
- `final_summary.json`: all counts and independent-verification metadata.
- `measurement_engine.py`, `report_engine.py`: frozen executed sources.

The reporting pass independently checked all source hashes, reconstructed all
medians/p95/coverage and paired populations from saved window arrays, and
rechecked every baseline against the published table. No missing result was
converted to zero.
'''
    (root / "SUMMARY.md").write_text(text)
    # Verify the actual deliverables, including missing-value preservation and
    # every row of both formatted tables, without requiring a browser runtime.
    primary_csv = pd.read_csv(root / "old_vs_new_RMSSD_all_cases.csv", dtype={"Case": str, "Recording": str})
    mean_csv = pd.read_csv(root / "old_vs_new_RMSSD_MEAN_all_cases.csv", dtype={"Case": str, "Recording": str})
    assert len(primary_csv) == len(mean_csv) == 217
    assert primary_csv.Recording.is_unique and set(primary_csv.Recording) == set(data.Recording)
    assert int(primary_csv.Old_RMSSD_ms.isna().sum()) == int(data.Old_RMSSD_ms.isna().sum()) == 2
    assert int(primary_csv.New_RMSSD_ms.isna().sum()) == int(data.New_RMSSD_ms.isna().sum()) == 2
    parser = TableRows()
    parser.feed((root / "old_vs_new_RMSSD_table.html").read_text())
    assert parser.counts == [217, 217]
    assert "font-family:Arial" in html and "Unavailable" in html
    counts["independent_verification"].update({"primary_csv_rows": 217, "mean_csv_rows": 217,
                                               "formatted_html_rows": parser.counts, "missing_values_preserved": True})
    (root / "final_summary.json").write_text(json.dumps(clean_json(counts), indent=2, allow_nan=False))
    (root / "measurement_engine.py").write_bytes((project / "analysis/compare_rmssd_detector_cohort.py").read_bytes())
    (root / "report_engine.py").write_bytes(Path(__file__).read_bytes())
    print(json.dumps({"recordings_verified": 217, "same_window_threshold_counts": counts["same_window_median_changed_by_at_least_percent"],
                      "mean_threshold_counts": counts["mean_changed_by_at_least_percent"],
                      "same_window_mean_threshold_counts": counts["same_window_mean_changed_by_at_least_percent"],
                      "all_case_table": str(root / "old_vs_new_RMSSD_all_cases.csv")}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--reference", type=Path, required=True)
    args = parser.parse_args()
    report(args.output, args.reference)
