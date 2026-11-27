# PAT Toolbox

PAT Toolbox is a config-driven Python pipeline for processing whole-night EDF recordings with PAT-derived physiology signals, synchronized auxiliary sleep/event CSVs, and report-style outputs.

It is designed for recordings that contain `VIEW_PAT` and synchronized auxiliary sleep/event CSVs. The pipeline computes PAT-derived heart rate (HR), pulse rate variability (PRV), and multi-page PDF reports.

Physiologically, the repository starts from the peripheral arterial tone waveform and treats it as a pulsatile vascular signal. Detected PAT pulse peaks are converted into pulse-to-pulse intervals, and those intervals are then used to derive HR, PRV, and tachogram-based spectral summaries. In other words, the main derived quantities are vascular pulse-based rather than ECG-based.

## Terminology

In this repository:

- `PAT` means Peripheral Arterial Tone.
- `PR` means a PAT-derived pulse-to-pulse interval (PRI) between adjacent detected PAT peaks.
- `PRV` means pulse rate variability derived from those PAT pulse intervals.

This repository does not treat the PAT-derived interval stream as ECG `R-R` intervals. The `PR` abbreviation here is repository shorthand for PAT pulse intervals (more precisely, a PAT-derived pulse interval or PRI), not the ECG PR interval.

## Signal Interpretation

For a first-time reader, it is helpful to think of the pipeline in three layers:

1. `PAT waveform`
   - the original pulsatile peripheral vascular signal recorded in the EDF
2. `PR interval stream`
   - the sequence of pulse-to-pulse intervals obtained from adjacent PAT peaks
3. `derived summaries`
   - HR, PRV, and spectral PRV measures

This means that the report pages and CSV outputs are not abstract signal-processing products only. They are intended to describe how vascular pulse timing varies across the night and across different sleep or event conditions.

## Start Here

If you are opening this repository for the first time, the shortest practical path is:

1. Edit the dataset and output paths in `pat_toolbox/config.py`.
2. Decide which outputs you want in the top-level `FEATURES` block.
3. Run `python3 main.py` from the repository root, or use the Python executable from your activated virtual environment.
4. Check the generated PDF report, PRV/HR CSV files, and summary CSV output.

The rest of this README explains what the pipeline computes, how the codebase is organized, and which config groups control the main steps.

## NREM Quartiles In PRV Figures

Running `python main.py` retains the existing report, CSV, and optional publication
PNG outputs. With the default `prv` and `sleep_combo_summary` features enabled,
PRV plots show **whole-night clean-NREM median (dotted)** and **p25/p75 (dashed)**
for RMSSD, SDNN, LF, HF, and LF/HF. The interval between the dashed lines is the
NREM interquartile range (IQR = p75 − p25). The hypnogram/PRV figure retains NREM
means as dash-dot lines.

References appear in the hypnogram/PRV page, each metric's overview, the RMSSD/SDNN
report segments, and the representative NREM publication PNG. Legend labels
include values and units. They are the exact `combo_nrem_*` summary statistics,
not percentiles of display bins or the visible segment. LF/HF power references
use valid fixed spectral windows. Each segment retains the same whole-night
reference. Missing statistics are omitted; no NREM data is replaced by zero.

Set `PRV_PLOT_NREM_REFERENCES = False` to hide these reference lines. NREM
references require `sleep_combo_summary`; disabling that feature omits the lines.
This does not change pulse detection, PR cleaning, exclusion policy, window sizes,
or the metric calculations.

Focused regression checks (with `requirements.txt` dependencies installed):

```bash
python -m unittest discover -s tests -v
```

## Publication Methods Figure — Cases 67220 And 75318

Run **`make_publication_figures.py` directly in the IDE** (same interpreter and
working directory as `main.py`), or:

```bash
python make_publication_figures.py
python make_publication_figures.py --cases 67220 75318
```

This reads the real EDF/CSV recordings from `EDF_FOLDER`, uses the current
scientific settings, and writes one three-part figure per recording:

1. Raw and filtered PAT, detected pulse peaks, matching pulse intervals, and
   sequential whole-recording artifact/eligibility counts.
2. Two explanatory branches: successive differences (RMSSD) and interval spread
   (SDNN), alongside the actual interval trace and Welch spectrum with LF/HF-band
   areas. LF and HF are separate metrics; no ratio or sympathovagal balance is shown.
3. The hypnogram and overnight RMSSD, SDNN, LF and HF, with whole-night NREM
   median, p25/p75 boundaries, shaded IQR, and numerical NREM summaries.

With the default two cases, the script also creates **one integrated manuscript
figure**, `PRV_methods__cases_67220_75318.png` (plus vector PDF/SVG). The methods
pathway appears once, using case 67220; both overnight examples appear side by side
below it. Corresponding metrics share vertical scales, while each case retains
its own recorded duration and NREM median/IQR. The combined figure has its own
caption and provenance manifest referencing the exact two input data bundles.

For the main manuscript, the script also exports a **compact single-case figure**
for `PUBLICATION_COMPACT_CASE_ID` (default `75318`):
`PRV_methods__case_75318__compact.png`, `.pdf`, and `.svg`, with a caption and
source-bundle manifest. It is laid out at **180 × 210 mm**, with labels at least
**7 pt at final size**, and a 600-DPI PNG. It uses three concise rows: pulse
detection/quality control, metric interpretation, and one overnight hypnogram
plus the four metric traces with NREM median/IQR. The spectral illustration
focuses on 0.04–0.40 Hz; the underlying spectrum is unchanged.

The revised compact figure shows successive-difference squares (area = Δ²), a
mean-area square whose side is the excerpt RMS, and the real two-minute interval
tachogram before its spectrum. The full-window robust RMSSD remains separately
labeled. LF/HF are band areas in ms², not density peaks in ms²/Hz. The QC box lists
the configured interval and event exclusions.

Its overnight curves use **all stages, including wake and respiratory-event
periods**, after interval cleaning but before analysis stage/event exclusions.
This is a separate display stream; NREM median/IQR still use the original
event-clean `combo_nrem` reference, including **light and deep sleep**. Dotted
connectors bridge any unavailable display bins only; they do not fill estimates.
The IQR is the central 50%, not a range covering all deep-sleep excursions.

Older saved bundles need one source-verified refresh to add this display stream
and independently audit NREM RMSSD quartiles. The original bundle is retained:

```bash
python make_publication_figures.py --revise-compact-from-bundle /path/to/case75318.json
```

An optional `--output-folder /path/to/output` sets the revision destination.

```bash
python make_publication_figures.py --compact-from-bundle /path/to/case75318.json
```

`main.py` exports the compact version too when it processes the configured compact
case. The refreshed JSON bundle can be used to redesign the artwork without rerunning
scientific calculations.

To recompose existing data bundles without recalculating the recordings:

```bash
python make_publication_figures.py --from-bundles /path/to/case67220.json /path/to/case75318.json
```

Outputs go to `PublicationMethods__<run suffix>/` under `BASE_OUTPUT_DIR`:
**400-DPI PNG, vector PDF, editable SVG, a caption TXT, and a data/provenance JSON**.
The JSON contains EDF/CSV SHA-256 hashes, scientific settings, exact example-window
samples and PSD, overnight arrays, sleep stages, and NREM statistics. The methods
example is the first chronological NREM window passing both calculation gates;
no synthetic beats, fabricated artifacts, or idealized oscillations are inserted.

`main.py` also exports this bundle when it encounters a case listed in
`PUBLICATION_METHODS_CASE_IDS` and `EXPORT_PUBLICATION_METHODS` is true. Its
existing `MAX_FILES` limit still applies. The dedicated script selects the named
cases directly, independently of `MAX_FILES`, and does not create the full batch
report. Existing report and publication-segment outputs remain available through
`main.py`. PRV and sleep-combination summary features must be enabled.

The primary figure retains measured units. LF and HF overnight axes are logarithmic;
no within-recording z-scoring is applied. Final journal sizing can use the vector
artwork without sacrificing waveform resolution or converting labels to pixels.

## What The Project Does

- Reads PAT-centered EDF recordings.
- Extracts and cleans PAT pulse intervals (`PR`) from adjacent PAT peaks.
- Computes PAT-derived HR on a regular time grid.
- Computes PRV metrics including RMSSD, SDNN, LF, HF, LF/HF, and time-varying PRV series.
- Applies shared sleep-stage, event, and desaturation masking across metrics and plots.
- Produces summary CSV outputs and multi-page PDF reports.

In practical terms, the toolbox answers questions such as:

- how stable or variable is pulse timing during different parts of sleep?
- how do respiratory events and quality exclusions change the usable physiology?
- how do time-domain and frequency-domain PRV summaries differ across the night?
- which short segments provide clean examples of PAT pulse detection and downstream PRV estimation?

## High-Level Pipeline

The main batch entry point is `main.py`.

For each EDF file, the current processing path is:

1. Load `VIEW_PAT`
2. Band-pass filter PAT
3. Load and normalize synchronized auxiliary CSV if available
4. Compute optional sleep-combination summaries
5. Compute PAT-derived HR
6. Compute PRV and PRV summary outputs
7. Build a multi-page report PDF
8. Optionally build a PAT peaks debug PDF
9. Append one summary CSV row for the recording

The public workflow entry remains `pat_toolbox/workflows.py`, but the implementation is now split into smaller load / metric / output step modules.

From a physiology point of view, the key transition is:

- PAT waveform -> PAT peaks -> PR intervals -> HR / PRV / spectral summaries

The auxiliary CSV then decides which parts of the night are considered biologically relevant for the selected analysis, for example by restricting the analysis to chosen sleep stages or excluding event-contaminated intervals.

## Pipeline Diagram

The diagram below shows the main data flow through the current pipeline and highlights which config groups influence each stage.

```mermaid
flowchart TD
    A[EDF input] --> B[Load VIEW_PAT\nconfig: VIEW_PAT_CHANNEL_NAME]
    B --> C[Filter PAT\nconfig: PAT_BANDPASS_*]
    C --> D[Detect peaks\nconfig: HR_PEAK_PROMINENCE_FACTOR]
    D --> E[Extract PAT pulse intervals\nPR stream]
    E --> F[Clean PR\nconfig: HR_PR_*]

    A --> H[Load aux CSV if available\nconfig: AUX_* and COL_NAMES]
    H --> I[Sleep stage mapping\nconfig: SLEEP_STAGE_POLICY]
    H --> J[Event and desaturation exclusion windows\nconfig: PRV_EXCLUSION_*]
    I --> K[Build shared mask bundle]
    J --> K

    F --> L[Compute HR\nconfig: HR_*]
    F --> M[Compute PRV\nRMSSD, SDNN, LF, HF, LF/HF\nconfig: PRV_*]
    K --> L
    K --> M
    L --> Q[Build summary tables]
    M --> Q

    L --> R[Build report figures]
    M --> R
    K --> R
    Q --> S[Write PDF report]
    R --> S

    M --> T[Write PRV CSV]
    Q --> U[Append summary CSV row]
```

In short: PAT drives the PR series, PR drives HR/PRV, aux data drives masking, and all of them come together in the final PDF and summary outputs.

## Repository Layout

```text
.
|- main.py
|- requirements.txt
|- AGENTS.md
|- analysis/
|  |- boxplots_AHI.py
|  |- boxplots_AHI_groups.py
|  `- check_edf_integrity.py
|- experiments/
|  `- merge_tables.py
`- pat_toolbox/
   |- __init__.py
   |- config.py
   |- context.py
   |- filters.py
   |- io_edf.py
   |- io_aux_csv.py
   |- masking.py
   |- paths.py
   |- sleep_mask.py
   |- workflows.py
   |- workflow_steps_load.py
   |- workflow_steps_metrics.py
   |- workflow_steps_output.py
   |- core/
   |  |- __init__.py
   |  |- pr_cleaning.py
   |  `- windows.py
   |- io/
   |  |- __init__.py
   |  |- aux_events.py
   |  |- aux_normalize.py
   |  `- aux_reader.py
   |- metrics/
   |  |- __init__.py
   |  |- hr.py
   |  |- hr_compute.py
   |  |- hr_debug.py
   |  |- hr_io.py
   |  |- hr_summary.py
   |  |- prv.py
   |  |- prv_frequency_domain.py
   |  |- prv_io.py
   |  |- prv_pipeline.py
   |  |- prv_time_domain.py
   |  `- spectral_utils.py
   `- plotting/
      |- __init__.py
      |- figures_prv.py
      |- figures_summary.py
      |- prv_plot_builders.py
      |- prv_plot_utils.py
      |- peaks_debug.py
      |- report.py
      |- report_helpers.py
      |- segment_plot_helpers.py
      |- segments.py
      |- specs.py
      |- summary_hypnogram.py
      |- summary_table_helpers.py
      `- utils.py
```

## Architecture Overview

### `main.py`

- Lists EDF files from `config.EDF_FOLDER`
- Prints startup information
- Runs the per-recording workflow
- Keeps batch execution resilient so one failed file does not stop the full batch run

### `pat_toolbox/workflows.py`

- Thin orchestration layer for one recording
- Creates a `RecordingContext`
- Calls the step modules in order

### `pat_toolbox/context.py`

- Defines `RecordingContext`, the per-recording state container
- Holds loaded signals, derived metrics, masks, summaries, and output paths

### `pat_toolbox/workflow_steps_load.py`

- PAT loading
- PAT filtering
- aux CSV loading and normalization handoff

### `pat_toolbox/workflow_steps_metrics.py`

- HR computation
- PRV computation
- fixed sleep-subset summaries

### `pat_toolbox/workflow_steps_output.py`

- Main report PDF generation
- Peaks debug PDF generation
- publication-style PRV PNG export
- Summary CSV append

## Core Modules

### Shared low-level logic

- `pat_toolbox/core/pr_cleaning.py`
  - PAT peak detection
  - PR extraction and PR cleaning
- `pat_toolbox/core/windows.py`
  - gap-aware interpolation helpers
  - contiguous run helpers
  - window acceptance helpers

### EDF and aux I/O

- `pat_toolbox/io_edf.py`
  - lists EDF files
  - reads EDF channels
- `pat_toolbox/io/aux_reader.py`
  - finds and reads per-recording aux CSV files
- `pat_toolbox/io/aux_normalize.py`
  - standardizes aux CSV structure and time fields
- `pat_toolbox/io/aux_events.py`
  - event masks, desaturation windows, time exclusion masks
- `pat_toolbox/io_aux_csv.py`
  - compatibility wrapper over the split aux modules

### Shared masking

- `pat_toolbox/masking.py`
  - central sleep/event/desaturation masking logic
  - builds reusable mask bundles for aligned time bases
- `pat_toolbox/sleep_mask.py`
  - sleep-stage mapping helpers and policy-related masking support

## Metrics Overview

### HR

Public facade:

- `pat_toolbox/metrics/hr.py`

Internal split:

- `pat_toolbox/metrics/hr_compute.py`
  - PAT peak to PR to HR computation
- `pat_toolbox/metrics/hr_io.py`
  - per-EDF HR wrapper and CSV save path
- `pat_toolbox/metrics/hr_debug.py`
  - debug PDF generation with peak overlays
- `pat_toolbox/metrics/hr_summary.py`
  - summary CSV append helpers

### PRV

Public facade:

- `pat_toolbox/metrics/prv.py`

Internal split:

- `pat_toolbox/metrics/prv_time_domain.py`
  - RMSSD / SDNN helpers and RMSSD series logic
- `pat_toolbox/metrics/prv_frequency_domain.py`
  - LF / HF / LF-HF spectral computations from PR
- `pat_toolbox/metrics/prv_pipeline.py`
  - top-level PRV orchestration and summaries
- `pat_toolbox/metrics/prv_io.py`
  - PRV CSV export

## Plotting And Reporting Overview

Public plotting entry points:

- `pat_toolbox/plotting/report.py`
- `pat_toolbox/plotting/peaks_debug.py`
- `pat_toolbox/plotting/publication_prv.py`

### Report assembly

- `pat_toolbox/plotting/report.py`
  - public report entry used by workflows
- `pat_toolbox/plotting/report_helpers.py`
  - report setup, figure selection, PDF writing

### PRV report figures

- `pat_toolbox/plotting/figures_prv.py`
  - compatibility facade
- `pat_toolbox/plotting/prv_plot_builders.py`
  - PRV overview and stagegram/TV figure builders
- `pat_toolbox/plotting/prv_plot_utils.py`
  - legends, event overlays, mask shading, binning helpers

### Publication figure export

- `pat_toolbox/plotting/publication_prv.py`
  - high-resolution single-recording publication PNG export for an automatically selected NREM segment

### Summary pages

- `pat_toolbox/plotting/figures_summary.py`
  - compatibility facade
- `pat_toolbox/plotting/summary_table_helpers.py`
  - summary-table pages and formatting helpers
- `pat_toolbox/plotting/summary_hypnogram.py`
  - stand-alone hypnogram page

### Segment pages

- `pat_toolbox/plotting/segments.py`
  - segment page assembly
- `pat_toolbox/plotting/segment_plot_helpers.py`
  - HR, PRV, and event overlay helpers

### Plotting utilities

- `pat_toolbox/plotting/specs.py`
  - event styling and active plot spec helpers
- `pat_toolbox/plotting/utils.py`
  - shared plotting utilities

## Inputs

### Required EDF content

The pipeline expects the main PAT channel configured as:

- `VIEW_PAT`

### Optional EDF channels

The current HR+PRV workflow is driven by `VIEW_PAT`. These channel names remain configurable for compatibility and selected debug/report contexts, but they are not required for the main HR+PRV calculations:

- `DERIVED_HR`
- `ACTIGRAPH`

Channel names are configurable in `pat_toolbox/config.py`.

### Auxiliary CSV content

When a synchronized aux CSV exists, it may provide:

- sleep stages
- SpO2 / desaturation flags
- exclusion flags
- event annotations such as central / obstructive / unclassified A/H labels

The code normalizes aux fields using `config.COL_NAMES` and related aux settings.

## Shared Masking Model

The repository uses a shared masking approach so that PRV and plots refer to the same basic exclusion logic.

Conceptually, masking combines:

- sleep-stage inclusion policy
- event exclusion columns
- optional desaturation-based windows

The main outputs are aligned boolean masks such as:

- sleep-only keep mask
- event keep mask
- combined keep mask

This improves consistency between the values reported in summary tables and the data shown in the PDF figures.

## Configuration Philosophy

The project is deliberately config-driven.

The main control surface is:

- `pat_toolbox/config.py`

The first place to edit is now the top-level `FEATURES` block in `pat_toolbox/config.py`.

Use it to decide what the run should actually include before touching detailed thresholds.

Example:

```python
FEATURES = {
    "hr": True,
    "prv": True,
    "sleep_combo_summary": False,
    "report_pdf": True,
    "peaks_debug_pdf": False,
}
```

What these top-level switches mean:

- `hr`
  - enables PAT-derived heart-rate calculation and HR-owned summary outputs
- `prv`
  - enables PRV calculation, PRV report figures, and PRV CSV export
- `sleep_combo_summary`
  - enables extra fixed sleep-subset comparison summaries
- `report_pdf`
  - enables the main multi-page report PDF
- `peaks_debug_pdf`
  - enables the separate PAT peaks debug PDF

Recommended workflow for users:

1. decide which features should be on in `FEATURES`
2. run the pipeline once
3. only then tune detailed knobs like `HR_*` or `PRV_*`

Common configuration areas include:

- paths and run labeling
- sleep-stage inclusion policy
- channel names and aux column mapping
- exclusion window logic
- PAT filtering
- HR thresholds and smoothing
- PR cleaning thresholds
- PRV windows and spectral settings
- report layout / debugging options

Most experiments should be done by editing config values rather than modifying metric code.

## Setup

Create and activate a virtual environment, then install dependencies:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Main Dependencies

The project relies mainly on:

- `numpy`
- `scipy`
- `pandas`
- `matplotlib`
- `mne`
- `pyEDFlib`
- `tqdm`

Additional analysis/plotting packages are pinned in `requirements.txt`.

## How To Run

### Full pipeline

```bash
python3 main.py
```

This is the standard batch workflow and uses the current values in `pat_toolbox/config.py`.

In most cases, the only required edits before the first run are:

- `EDF_FOLDER`
- `BASE_OUTPUT_DIR`
- `FEATURES`
- sleep-stage policy and exclusion settings if you want a different analysis subset

### Stand-alone scripts

```bash
python3 analysis/boxplots_AHI.py
python3 analysis/boxplots_AHI_groups.py
python3 analysis/check_edf_integrity.py
```

Run everything from the repository root.

## Outputs

Typical outputs include:

- per-run PDF reports
- HR CSV outputs
- PRV CSV outputs
- PRV mask CSV outputs
- sleep timing CSV outputs when aux CSV data are available
- optional PAT peak debug PDFs
- optional publication-style PRV PNG figures
- appended summary CSV rows

Output folder names include a run-specific suffix derived from:

- `RUN_ID`
- sleep-stage policy
- `RUN_TAG`

## Validation

There is currently no automated in-repo test suite.

For a safe syntax check, run:

```bash
python3 -m compileall main.py pat_toolbox analysis experiments
```

If local data paths are valid, the most important real smoke test is:

```bash
python3 main.py
```

## Troubleshooting

- No EDF files found
  - check `config.EDF_FOLDER`
- Output paths look wrong
  - check `BASE_OUTPUT_DIR`, `RUN_TAG`, and sleep-stage policy
- HR/PRV outputs are sparse or empty
  - inspect PAT quality, PR cleaning, masking policy, and exclusion windows
- aux overlays are missing
  - inspect aux CSV naming, time parsing, and `COL_NAMES`
- report content differs from expectation
  - verify sleep policy, active exclusion columns, and plotting toggles in `config.py`

## Development Notes

- The repository is plain Python, not a packaged project.
- Absolute paths in `pat_toolbox/config.py` are currently machine-specific for the local analysis workflow.
- Publication metadata, citation details, and data-access instructions are intentionally not finalized yet.
- The current codebase has already been refactored into smaller metric, plotting, and workflow modules while keeping stable public entry points.
- `AGENTS.md` contains agent-facing repository guidance and validation expectations.

## Current Entry Points To Know

- Batch run: `main.py`
- Single-recording workflow: `pat_toolbox/workflows.py`
- Main report generation: `pat_toolbox/plotting/report.py`
- HR facade: `pat_toolbox/metrics/hr.py`
- PRV facade: `pat_toolbox/metrics/prv.py`
- Main configuration: `pat_toolbox/config.py`
