# Feature And Export Reference

This file summarizes the feature families and exported values used in the current repository version.

For a methods-style processing description with current configuration values, see `RESEARCH_METHODS_README.md`.

## PRV Distribution Exports

The grouped summary exports the same distribution fields under `selected_*`,
`nrem_first_half_*`, `nrem_second_half_*`, and every `combo_*` sleep subset:

| Metric family | Quartile/IQR field examples | Units |
| --- | --- | --- |
| RMSSD | `combo_nrem_rmssd_p25`, `_p75`, `_iqr` | ms |
| SDNN | `combo_nrem_sdnn_p25`, `_p75`, `_iqr` | ms |
| IPI | `combo_nrem_ipi_p25_ms`, `_p75_ms`, `_iqr_ms` | ms |
| LF | `combo_nrem_lf_fixed_p25_ms2`, `_p75_ms2`, `_iqr_ms2` | ms² |
| HF | `combo_nrem_hf_fixed_p25_ms2`, `_p75_ms2`, `_iqr_ms2` | ms² |
| LF/HF | `combo_nrem_lf_hf_fixed_p25`, `_p75`, `_iqr` | dimensionless |

All families also export p90, p75/median and p90/median. RMSSD, SDNN, LF, HF,
and LF/HF export percentages strictly above p75/p90. IPI additionally exports
mean, median, sample standard deviation, and valid-interval count. Ratios with a
zero median and missing statistics are empty cells. Legacy `selected_lf`,
`selected_hf`, `selected_lf_hf` and LF/HF-power median aliases are retained for
compatibility with Diego's earlier export; explicit fixed-window names are preferred.

PRV plot references use the `combo_nrem` median, p25 and p75 directly. The
distance between p25 and p75 is IQR. Full-night and segment figures share the
same references; they do not use segment-local or display-bin percentiles.

## Publication Methods Bundle

`make_publication_figures.py` exports `*__prv_methods.png`, `.pdf`, `.svg`, `.txt`
and `.json` for each selected recording. The JSON contains:

- `source_edf_sha256`, `source_aux_sha256`, `sample_rate_hz`, `settings`;
- `example`: waveform samples in original EDF amplitude units, times in seconds
  from recording start, peaks, local detected intervals in ms, interval-cleaning
  acceptance, actual time-domain/spectral-window intervals, Welch frequencies in
  Hz and densities in ms²/Hz, RMSSD/SDNN in ms and LF/HF power separately in ms²;
- `example.counts`: detected intervals, interval-cleaning rejections, sleep-policy
  rejections, subsequent combined event/quality/desaturation rejections, and
  retained intervals (mutually exclusive rejection stages);
- `overnight`: native analysis-grid metric arrays plus spectral-window centers and
  scored sleep stages; missing numeric values are JSON `null`;
- `nrem_summary`: the exact whole-night summary used for figure reference bands.
- `overnight_display`: separate all-stage (including wake), pre-event-exclusion
  RMSSD/SDNN and fixed LF/HF traces from interval-cleaned data, for the revised
  compact figure only; missing estimates remain JSON `null`;
- `nrem_reference_audit`: contributing light/deep interval counts, valid RMSSD
  window-center counts by stage, independently recomputed RMSSD p25/median/p75,
  and confirmation that these match the stored reference distribution.

`--revise-compact-from-bundle` checks source EDF/CSV hashes and scientific
settings before adding the display stream to a new revision bundle. The original
analysis arrays and reference values are preserved. The compact manifest records
the display policy and display-only dotted gap connectors.

The extra publication figure has no LF/HF-ratio panel. It does not change the
older pipeline's LF/HF-ratio exports or existing report panels.

## Terminology

- `PAT` = Peripheral Arterial Tone.
- `PR` = PAT-derived pulse-to-pulse interval (PRI) between adjacent detected PAT peaks.
- `PRV` = pulse rate variability derived from those PAT pulse intervals.

The repository uses `PR` for the PAT interval stream, not ECG `R-R` terminology.

## Active Feature Families

The main feature switches live in `pat_toolbox/config.py` under `FEATURES`.

- `hr`: PAT-derived heart-rate series and HR summary outputs.
- `prv`: RMSSD, SDNN, LF, HF, LF/HF, PRV plots, PRV CSV, and PRV summary fields.
- `sleep_combo_summary`: repeated summaries across predefined sleep subsets.
- `report_pdf`: the main multi-page report PDF.
- `peaks_debug_pdf`: optional PAT peak-debug PDF.

Separate from `FEATURES`, `EXPORT_PUBLICATION_PRV_PNG` can export a high-resolution PRV figure for a selected NREM segment.

PWA-drop detection and pulse-wave-amplitude drop summaries are outside the current branch scope.

## Core Signal Flow

1. Read `VIEW_PAT`.
2. Band-pass filter PAT.
3. Detect PAT peaks.
4. Convert peaks to PR intervals.
5. Clean PR intervals.
6. Apply sleep-stage and event/desaturation masks.
7. Compute HR and PRV outputs from the cleaned PR stream.

## Provenance Terms

- `physio-clean PR`: PR intervals obtained from PAT after beat detection and low-level PR cleaning.
- `sleep_keep`: samples retained by the selected sleep-stage policy.
- `combined_keep`: final clean analysis mask after sleep policy plus event/desaturation exclusion.
- `pre-final exclusion`: after sleep-stage selection, before final event/desaturation exclusion.
- `final-analysis`: after the final selected-policy combined mask.
- `selected_*`: fields computed under the current sleep policy from `config.py`.
- `combo_*`: fields recomputed separately for predefined sleep subsets.

## HR Outputs

The HR feature computes PAT-derived heart rate from cleaned PR intervals.

Common summary fields include:

- `selected_hr_mean_bpm`
- `selected_hr_median_bpm`
- `selected_hr_std_bpm`
- `selected_hr_valid_pct`
- `selected_hr_valid_min`

The HR CSV export contains:

- `time_sec`
- `hr_bpm`

## PRV Outputs

The PRV feature computes scalar and time-varying PRV metrics.

Common selected-policy fields include:

- `selected_rmssd_mean_ms`
- `selected_rmssd_median_ms`
- `selected_sdnn_mean_ms`
- `selected_sdnn_median_ms`
- `selected_lf`
- `selected_hf`
- `selected_lf_hf`
- `selected_lf_hf_fixed_median`
- `selected_lf_hf_fixed_n_windows_valid`

The PRV CSV export includes time-aligned RMSSD, SDNN, LF, HF, LF/HF, and mask/provenance columns when available.

## Sleep-Combo Outputs

When `sleep_combo_summary` is enabled, the pipeline recomputes HR/PRV summaries for fixed subsets such as:

- `pre_sleep_wake`
- `all_sleep`
- `wake_sleep`
- `nrem`
- `deep`
- `rem`

These values use prefixes such as `combo_nrem_*` and are recomputed for each subset rather than sliced from the selected-policy outputs.

## Common Output Files

Typical outputs for one recording are conditional on the active switches in `pat_toolbox/config.py`.

- HR CSV: `__HR_1Hz.csv`
- PRV CSV: `__PRV_Features_1Hz.csv`
- PRV mask CSV: `__PRV_Mask_1Hz.csv`
- Sleep timing CSV: `__Sleep_Timing.csv`
- Multi-page PDF report
- Publication-style PRV PNG: `__publication_prv_nrem_<segment>min.png`
- Grouped final summary CSV with one row per recording

## Current Scope

This version is intentionally focused on PAT-derived HR and PRV.
