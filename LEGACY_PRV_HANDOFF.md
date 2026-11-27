# Legacy PRV Publication Project — Handoff

## Purpose and repository boundaries

This repository is the deliberately narrower, legacy **PAT-derived PRV batch
pipeline** used to prepare publication outputs. Its primary entry point remains
`main.py`; it is not the current PAT Observatory / application codebase.

- Legacy checkout: `/Users/jindrich/Projects/pat_prv`
- GitHub: <https://github.com/JindrichA/pat_prv>
- Main development toolbox: `/Users/jindrich/Projects/pat_toolbox`
- Toolbox GitHub: <https://github.com/JindrichA/pat_toolbox>

After this publication-focused work, development returns to `pat_toolbox`.
Keep publication additions in this legacy checkout unless an explicit port to
the toolbox is requested. The toolbox has subsequently evolved its application,
administration, and scientific features; these projects should not be merged
wholesale.

## Committed and local implementation state

The legacy `main` branch and GitHub contain commit **`f818285`**,
`Add NREM IQR plot references and complete PRV exports`, based on `4a6b2cd`.

That committed update includes:

- Whole-night clean-NREM median and quartile reference lines in regular PDF
  report plots and the existing representative-segment publication PNG.
- Completed distribution exports across selected-policy, sleep-subset, and
  NREM-half summaries, including p25, p75, p90, IQR, percentile/median ratios,
  and the applicable percentages above percentile thresholds.
- Diego-compatible selected-policy spectral aliases.
- Focused synthetic tests in `tests/test_nrem_prv.py`.

The later methods/compact figures, beat-validation tools and whole-cohort
comparison are included in the publication/validation checkpoint committed at
the user's request. Use `git log` for the checkpoint SHA. Relevant files include:

- `make_publication_figures.py`
- `pat_toolbox/plotting/methods_data.py`
- `pat_toolbox/plotting/publication_methods.py`
- `pat_toolbox/plotting/publication_compact.py`
- `pat_toolbox/publication_methods_export.py`
- `tests/test_publication_methods.py`

Related local changes wire these into config, recording context, workflow output,
and documentation. Inspect Git status before continuing. Local edits to
`experiments/merge_tables.py`, the run tag / file limit in `config.py`, and the
untracked `Diego_feedback.docx` and `PAT_logo.png` were user work; preserve them.

## Regular PDF reports: requested IQR functionality

Running `python main.py` retains the existing batch reports and CSVs. In the
regular report images:

- **Dotted horizontal line:** whole-night clean-NREM median.
- **Dashed horizontal lines:** whole-night clean-NREM p25 and p75.
- **IQR:** p75 minus p25, represented by the interval between those lines.
- The hypnogram/PRV page also retains NREM means, with dash-dot lines.

These are fixed references for the recording, including on shorter segment
pages. They are not recalculated from each segment or display bin.
Reference values come from the same `combo_nrem` summaries exported to CSV.

Regular report plots use boundary lines, **not shaded IQR bands**. The newer
methods/publication figures additionally use shaded bands and numerical IQR
summaries. Do not confuse these two output styles.

The regular report includes RMSSD, SDNN, LF/HF power overviews, and existing
LF/HF-ratio plots; time-domain segment pages show RMSSD and SDNN references.
`PRV_PLOT_NREM_REFERENCES = True` enables the references, and NREM summaries
require `sleep_combo_summary` to be enabled.

## Runtime configuration and completed full run

Use the legacy interpreter and working directory in the IDE:

```text
Interpreter: /Users/jindrich/Projects/pat_prv/.venv/bin/python
Working directory: /Users/jindrich/Projects/pat_prv
Script: /Users/jindrich/Projects/pat_prv/main.py
```

Settings at handoff:

- EDF input: `/Users/jindrich/Projects/mayo_data/input/SmallDataset21Oct25/Data/Dataset_21Oct25/Data_Only/`
- Output root: `/Users/jindrich/Projects/mayo_data/output/`
- `MAX_FILES = None` (the user ran the complete dataset).
- `RUN_TAG = "PRV_DISC"`
- `SLEEP_STAGE_POLICY = "all_sleep"`
- `SEGMENT_MINUTES = 15`
- HR, PRV, sleep-combination summaries, and report PDF enabled.
- Existing representative-segment publication PNG enabled, 600 DPI.

The completed run **`20261120_182528__all_sleep__prv_disc`** contains 217 recording
reports and a 217-row grouped summary. Important paths under the output root:

```text
ViewPatPlotsOverlay__20261120_182528__all_sleep__prv_disc/
HR__20261120_182528__all_sleep__prv_disc/
PRV__20261120_182528__all_sleep__prv_disc/
PublicationMethods__20261120_182528__all_sleep__prv_disc/
```

The grouped summary is:

```text
HR__20261120_182528__all_sleep__prv_disc/
  HR_PRV_SLEEP_COMBO_summary__multi_sleep_summary__20261120_182528.csv
```

Case 75318's 48-page regular report was inspected: page 1 has hypnogram/PRV
references, pages 3–5 have RMSSD/SDNN/LF-HF overviews, and pages 17 onward have
15-minute time-domain segment plots with the NREM quartile boundaries.

## Numerical comparison with Diego's saved tables

The newer reference exports are stored directly under the output root:

- `Diego_PRV_NREM_P75_20261106.csv`
- `Diego_PRV_SELECTED_NREM_20261106.csv`

Older reference snapshots also exist in the toolbox checkout:

```text
/Users/jindrich/Projects/pat_toolbox/experiments/merged_tables_output/
  Diego_PRV_expanded_20261026.csv
  PRV_expanded_full_20261027.csv
```

Comparison matched all **217 recordings** by recording identity, retaining
date/time and normalizing patient-ID leading zeros. The new summary has **726
columns versus 570** in the November tables, with every existing November column
present and 156 additional distribution fields.

Across the shared fixed sleep-subset and NREM-half columns, **91,541 nonmissing
numeric values were exactly identical at stored CSV precision**, and missing
cells matched. This includes **86,371 PRV numeric values**. In particular:

- All 45 shared `combo_nrem_*` PRV fields match.
- All 66 shared PRV fields in each NREM-half family match.
- The other fixed sleep-subset results match as well.

### Important selected-policy / SDNN distinction

Do not claim the entire new table is numerically identical to the historical
selected-policy columns:

- The current `selected_*` analysis uses `all_sleep`.
- `Diego_PRV_SELECTED_NREM_20261106.csv` used `nrem_only`.
- `Diego_PRV_NREM_P75_20261106.csv` used sleep plus wake for its selected-policy
  analysis (`all_sleep_incluidng_wake`, the historical spelling).

There is also an existing difference between selected-policy and sleep-combo
SDNN summaries. The selected-policy pipeline additionally masks window-center
times; the combo summary uses a different window population. These fields are
not interchangeable even when both are described as NREM.

For case 75318, the historical NREM-only `selected_sdnn_median_ms` is
**81.984657 ms**, whereas historical and new `combo_nrem_sdnn_median_ms` are both
**73.511379 ms**. The corresponding IQRs are **110.760008 ms** and
**108.137023 ms**, respectively. Both sets of all ten SDNN distribution statistics
were reproduced from the raw data for cases 67220 and 75318; this is an existing
window-center eligibility distinction, not a change introduced by the plots.

The new figure references use `combo_nrem_*`. For a manuscript, establish whether
the analysis used those fields or the NREM-only `selected_*` export and keep that
definition consistent. Do not silently substitute one for the other.

## Real-recording methods / publication figures

Cases used:

- `67220_20250804_225429.edf` with its auxiliary CSV.
- `75318_20250605_225301.edf` with its auxiliary CSV.

The methods illustration follows:

1. Raw/filtered PAT and detected peaks → pulse intervals → quality control.
2. Time-domain interpretation (RMSSD successive differences, SDNN spread) and
   frequency-domain interpretation (actual Welch spectrum with LF/HF band areas).
3. Overnight hypnogram and RMSSD, SDNN, LF, HF with NREM median and IQR.

These figures exclude the LF/HF-ratio panel and do not describe spectral bands
as direct measures of sympathovagal balance. They retain measured units, with
logarithmic overnight LF and HF axes; no log-z-score combination was implemented.

All examples use actual samples and shared production metric helpers. Example
windows are selected chronologically among eligible NREM windows rather than by
effect size. No synthetic beats, oscillations, or artifacts are inserted.

### Generation commands

```bash
python make_publication_figures.py
python make_publication_figures.py --cases 67220 75318
python make_publication_figures.py --from-bundles /path/to/case67220.json /path/to/case75318.json
python make_publication_figures.py --compact-from-bundle /path/to/case75318.json
```

The dedicated script selects the named cases independently of `MAX_FILES`.
`main.py` exports methods bundles when it encounters configured cases in its
normal selection, and the compact figure when it encounters case 75318.

Outputs include PNG, vector PDF, editable SVG, caption TXT, and provenance JSON.
Data bundles retain EDF/CSV hashes, scientific settings, local waveform and
interval samples, full spectra, overnight arrays, sleep stages, and NREM summaries.
Recomposition can reuse those bundles without recalculating the recordings.

### Current compact main-paper candidate

The large two-case master artwork was judged too tall/dense for the main paper.
A compact version uses **case 75318 throughout**, in three concise rows, at
**180 × 210 mm**, with labels **at least 7 pt** at final size and a **600-DPI PNG**.
The PNG is **4251 × 4960 pixels**, and the PDF media box dimensions were verified.

The reviewed candidate is under the output root:

```text
PublicationMethods__20261120_160856__all_sleep__prv_disc/
  PRV_methods__case_75318__compact.pdf
  PRV_methods__case_75318__compact.png
  PRV_methods__case_75318__compact.svg
  PRV_methods__case_75318__compact.txt
  PRV_methods__case_75318__compact.json
```

That directory also retains the large individual-case figures and
`PRV_methods__cases_67220_75318.*` combined master artwork. The later full-run
methods directory contains the regenerated individual-case figures. Verify actual
file presence before referring to a compact figure in a different run directory.

## Validation completed

```bash
.venv/bin/python -m unittest discover -s tests -v
.venv/bin/python -m compileall -q main.py make_publication_figures.py pat_toolbox tests
git diff --check
```

- **13 tests passed**, including percentile exports, missing/zero handling,
  window/sample consistency, combined-case scales, and compact dimensions/fonts.
- Actual waveform samples were checked against the source EDFs.
- Example RMSSD/SDNN and LF/HF spectral areas were recomputed and checked against
  the shared helpers and corresponding overnight-grid values.
- Source hashes and NREM IQR arithmetic were checked for both publication cases.
- Real full-night `main.main()` checks passed for 67220 and 75318, preserving the
  original report / representative PNG and adding methods/compact outputs.
- The final 217-recording user run and its summary were checked as described above.

## Editorial revision — 24 November 2026

The user returned explicitly to the legacy PRV publication graphic. The compact
renderer now includes real successive-difference square areas and a mean-area
square, with its side labeled as the excerpt RMS (separate from the full-window
robust RMSSD). A real two-minute tachogram and illustrative LF-filtered overlay
precede the unchanged Welch spectrum. QC thresholds are listed explicitly.

The compact overnight traces now have a separate all-stage, pre-event-exclusion
display stream, keeping interval cleaning/window gates. Dotted connectors bridge
residual unavailable display bins only. Original analysis arrays and NREM
references are preserved. Both light and deep NREM are verified from source:
case 75318 has 3,593 retained deep intervals and 3,073 valid deep-centered RMSSD
windows. Recomputed pooled NREM RMSSD p25/median/p75 are
29.530858186949644 / 35.53405294801428 / 42.55083489962131 ms, exactly matching
the saved reference. The deep-centered median is 64.5323680279658 ms; the pooled
IQR is the central 50%, not an envelope of every deep-sleep excursion.

Revised source bundle and artwork are in
`/Users/jindrich/Projects/mayo_data/output/PublicationMethods__20261124_152237__all_sleep__prv_disc/`.
The original 20-November bundle/artwork remain available. Regenerate by:

```bash
python make_publication_figures.py --revise-compact-from-bundle /path/to/original_case75318.json
python make_publication_figures.py --compact-from-bundle /path/to/refreshed_case75318.json
```

The first command verifies source hashes and settings, recomputes the display and
NREM audit, and saves a new bundle. The second redraws from that saved data.

### Latest alignment, second case, and saved email

The blue RMSSD squares now share horizontal coordinates with the interval plot
and are centered beneath their corresponding interval pairs. The mean-area square
has a separate panel using the same physical scale. All 15 tests passed after
this correction. The same revised compact figure has also been generated for
case 67220 in the revision folder above, with source hashes and NREM quartiles
verified.

**Saved email to Diego and exact attachment/regeneration paths:**
[`analysis/PRV_PUBLICATION_NOTES.md`](analysis/PRV_PUBLICATION_NOTES.md).
The draft says both case images will be attached and more examples can be
generated if needed. It has not been sent from this session.

Continue main toolbox development from `/Users/jindrich/Projects/pat_toolbox`.
