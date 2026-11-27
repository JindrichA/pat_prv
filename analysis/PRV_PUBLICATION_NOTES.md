# PRV publication figure — saved correspondence and resumption notes

## Current state

**Whole-cohort experimental comparison completed:** all 217 recording baselines
match the published export at its stored precision; 215 have comparable NREM
estimates and two have none under either method. The typical absolute nightly
median change is 0.55%; 9 cases change >=5% and 4 >=10% using each method's own
valid windows. On identical valid centers only one case changes >=10% (75318).
Coverage shifts explain several large summary changes; eight cases lose >=5
percentage points of accepted-center coverage. Separate median/mean tables,
paired-window checks and full window arrays are saved at
`/Users/jindrich/Projects/mayo_data/output/RMSSD_cohort_candidate_comparison/`.
This remains an experimental comparison, not an adopted pipeline adjustment.

**Beat-validation follow-up completed:** in five fixed 75318 peak windows, original
RMSSD has median 198.86 ms, adjacent-only 165.65 ms, and waveform-prominence
candidate cleanup about 31 ms across all three tested fractions. Candidate count
rate 67.8 bpm agrees with the same-system device HR 67.9 bpm; the 67220 methods
window remains 24.6633 ms. This strongly supports secondary-peak over-counting,
but there is no independent ECG and candidate cleanup changes coverage in a
control window, so it is not yet a universally validated replacement detector.
All 18 tests pass. Full evidence:
`/Users/jindrich/Projects/mayo_data/output/PublicationMethods__75318_beat_validation/SUMMARY.md`.

**Later peak-support review:** the user prefers **67220** as the main example.
Case 75318's 25-minute high RMSSD region is densely supported, not display-gap
interpolation: each five-minute bin has 300 finite rolling centers and windows
have 355–406 retained intervals. Its high-valued minority represents only 8.35%
of the pooled NREM reference, explaining the low pooled IQR. However, waveform
review suggests secondary-peak over-detection, and the legacy estimator includes
differences across omitted intervals. Treat 75318 as needing beat-level quality
review before describing the peak as physiological PRV. Original figures and
reference values have not been changed. Detailed audit and diagnostic figures:
`/Users/jindrich/Projects/mayo_data/output/PublicationMethods__75318_peak_support_review/SUMMARY.md`.

The revised compact methods figure has been generated for **75318 and 67220**.
The email below is a draft for Diego; it has not been sent from this session.

- Repository: `/Users/jindrich/Projects/pat_prv`.
- Main handoff: `LEGACY_PRV_HANDOFF.md` in that repository.
- Renderer: `pat_toolbox/plotting/publication_compact.py`.
- Generation entry point: `make_publication_figures.py`.
- Artwork: 180 × 210 mm; 600-DPI PNG, vector PDF, editable SVG, caption TXT,
  and provenance JSON.
- Latest layout: blue squared-difference blocks share the interval graph's
  horizontal coordinates and are centered beneath their corresponding interval
  pairs. The orange mean-area square has a separate panel and the same physical
  scale, so it cannot shift the blue blocks.
- Validation: 15 tests passed after the alignment correction. Source EDF/CSV
  hashes and original NREM RMSSD quartiles were checked for both recordings.
- Publication and validation sources are included in this legacy repository's
  publication/validation checkpoint. Generated patient-level outputs remain
  outside Git. Detector integration in `pat_toolbox` is separate work.

## Attachments

Both figures are saved in:

```text
/Users/jindrich/Projects/mayo_data/output/PublicationMethods__20261124_152237__all_sleep__prv_disc/
```

Suggested email attachments:

```text
PRV_methods__case_75318__compact.png
PRV_methods__case_67220__compact.png
```

The same stems have `.pdf`, `.svg`, `.txt`, and `.json` versions. The folder also
contains the refreshed source-data bundles:

```text
75318_20250605_225301__prv_methods__publication_revision.json
67220_20250804_225429__prv_methods__publication_revision.json
```

To redraw either figure without recalculating the recording:

```bash
.venv/bin/python make_publication_figures.py --compact-from-bundle "/Users/jindrich/Projects/mayo_data/output/PublicationMethods__20261124_152237__all_sleep__prv_disc/75318_20250605_225301__prv_methods__publication_revision.json"
.venv/bin/python make_publication_figures.py --compact-from-bundle "/Users/jindrich/Projects/mayo_data/output/PublicationMethods__20261124_152237__all_sleep__prv_disc/67220_20250804_225429__prv_methods__publication_revision.json"
```

Run from `/Users/jindrich/Projects/pat_prv`. More cases can be generated from their
real EDF/CSV sources. Preserve chronological eligible-window selection and use
the same scientific settings rather than selecting examples by effect size.

## Email draft

**Suggested subject:** Revised PRV methods figures — cases 75318 and 67220

Hi Diego,

Thank you for the helpful suggestions. I’ve incorporated them into the revised figure and will attach both generated images, for cases **75318 and 67220**, so you can compare the examples.

**RMSSD:** Your geometric suggestion works well. Each successive interval difference forms the side of a square, whose area represents the squared difference. The orange square then has the mean of those areas, so its side length represents the root mean square. I’ve added the interval-difference arrow and aligned each blue square directly beneath its corresponding interval pair, with the mean square shown separately. The short excerpt’s illustrative value is distinguished from the RMSSD calculated over the full five-minute window.

**SDNN:** I’ve kept this explanation as it was.

**Frequency domain:** I’ve added the actual two-minute pulse-interval timeline above its spectrum, with the slower LF component overlaid to help show the faster fluctuations riding on it. LF and HF are not peak estimates; they are the areas under the power spectral density within their respective frequency bands. The spectrum has units of **ms²/Hz**, whereas integrating over frequency gives band power in **ms²**. This is now clarified in the caption.

**Whole-night traces and NREM references:** The traces now extend across the night, including wake, REM, and respiratory-event periods, while retaining interval cleaning. Any remaining unavailable sections are bridged with dotted connectors for display only. The median and IQR remain based on the event-clean NREM analysis. I also verified that **both light and deep sleep are included**, and the original RMSSD quartiles reproduce exactly. The relatively narrow IQR represents the central 50% of pooled NREM estimates, so some higher deep-sleep excursions can fall outside it without deep sleep being excluded.

**Quality control:** The box now specifies the physiological interval limits, deviations greater than 30% from the local median, adjacent jumps greater than 60%, short–long interval and short-run checks, and the apnea/hypopnea and associated desaturation exclusions.

I hope these revisions make the figure clearer. I can also generate the same figure for additional recordings if we need a different or more illustrative example.

Best,

Jindrich
