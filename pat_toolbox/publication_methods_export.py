"""Workflow adapter and reproducibility bundle for publication methods figures."""
from __future__ import annotations

from dataclasses import asdict
import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import config, paths
from .context import RecordingContext
from .plotting.methods_data import MethodsExample, prepare_methods_example, prepare_overnight_display
from .plotting.publication_compact import build_compact_methods_figure
from .plotting.nrem_reference import nrem_summary
from .plotting.publication_methods import build_methods_figure


def _json_value(value):
    if isinstance(value, bool):
        return value
    if isinstance(value, np.ndarray):
        return _json_value(value.tolist())
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, dict):
        return {key: _json_value(item) for key, item in value.items()}
    if isinstance(value, (tuple, list, set)):
        return [_json_value(item) for item in value]
    return value


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def export_publication_methods(ctx: RecordingContext) -> dict[str, Path]:
    if any(value is None for value in [ctx.view_pat, ctx.sfreq, ctx.pr_mid_clean, ctx.pr_ms_clean, ctx.t_prv, ctx.prv_rmssd_clean, ctx.prv_tv]):
        raise ValueError("Methods export requires loaded PAT, cleaned intervals, and PRV results.")
    summary = nrem_summary(ctx.sleep_combo_summaries)
    if not summary:
        raise ValueError("Methods export requires whole-night clean-NREM summaries.")
    example = prepare_methods_example(ctx.view_pat, ctx.sfreq, ctx.pr_mid_clean, ctx.pr_ms_clean, ctx.aux_df)
    case = ctx.edf_base.split("_", 1)[0].lstrip("0") or "0"
    fig = build_methods_figure(
        example, case_label=f"Case {case}", sfreq=ctx.sfreq, aux_df=ctx.aux_df,
        t_prv=ctx.t_prv, rmssd=ctx.prv_rmssd_clean, prv_tv=ctx.prv_tv, nrem=summary,
    )
    folder = paths.get_output_folder(config.PUBLICATION_METHODS_OUTPUT_SUBFOLDER)
    files = {ext: folder / f"{ctx.edf_base}__prv_methods.{ext}" for ext in ["png", "pdf", "svg", "json", "txt"]}
    try:
        with plt.rc_context({"pdf.fonttype": 42, "svg.fonttype": "none"}):
            for ext in ["png", "pdf", "svg"]:
                fig.savefig(files[ext], dpi=int(config.PUBLICATION_METHODS_DPI), facecolor="white")
    finally:
        plt.close(fig)
    settings = {
        key: value for key, value in vars(config).items()
        if key.startswith(("PRV_", "HR_PR_", "HR_MIN_PR_", "HR_MAX_PR_", "HR_PEAK_", "PAT_BANDPASS_", "SLEEP_", "PUBLICATION_METHODS_"))
        and isinstance(value, (str, int, float, bool, tuple, list, dict, set))
    }
    settings["ENABLE_SLEEP_STAGE_MASKING"] = config.ENABLE_SLEEP_STAGE_MASKING
    settings["FEATURES"] = dict(config.FEATURES)
    package = Path(__file__).resolve().parent
    implementation_files = [
        "config.py", "filters.py", "masking.py", "sleep_mask.py",
        "core/pr_cleaning.py", "core/windows.py", "metrics/prv_pipeline.py",
        "metrics/prv_time_domain.py", "metrics/prv_frequency_domain.py",
        "metrics/spectral_utils.py", "plotting/methods_data.py",
        "plotting/publication_methods.py", "plotting/nrem_reference.py",
        "plotting/prv_plot_utils.py", "publication_methods_export.py",
    ]
    aux_path = ctx.edf_path.with_suffix(config.AUX_CSV_EXTENSION)
    bundle = {
        "schema_version": 1,
        "source_edf": ctx.edf_path.name,
        "source_edf_sha256": _sha256(ctx.edf_path),
        "source_aux_csv": aux_path.name,
        "source_aux_sha256": _sha256(aux_path),
        "sample_rate_hz": ctx.sfreq,
        "settings": settings,
        "implementation_sha256": {name: _sha256(package / name) for name in implementation_files},
        "selection": "first chronologically eligible full NREM example on the recording-anchored fixed spectral grid",
        "example": asdict(example),
        "nrem_summary": dict(summary),
        "overnight": {
            "t_sec": ctx.t_prv, "rmssd_ms": ctx.prv_rmssd_clean,
            "sdnn_ms": ctx.prv_tv["sdnn_ms"],
            "spectral_t_sec": ctx.prv_tv["spectral_t_sec"],
            "lf_ms2": ctx.prv_tv["lf_fixed"], "hf_ms2": ctx.prv_tv["hf_fixed"],
            "stage_t_sec": ctx.aux_df[config.AUX_CSV_TIME_SEC_COLUMN].to_numpy(float),
            "stage_code": ctx.aux_df[getattr(config, "AUX_CSV_STAGE_CODE_COLUMN", "stage_code")].to_numpy(float),
        },
    }
    bundle["overnight_display"], bundle["nrem_reference_audit"] = prepare_overnight_display(
        ctx.pr_mid_clean, ctx.pr_ms_clean, ctx.pr_duration_sec, ctx.aux_df,
    )
    _validate_nrem_reference(bundle)
    files["json"].write_text(json.dumps(_json_value(bundle), indent=2, allow_nan=False), encoding="utf-8")
    caption = (
        f"From peripheral arterial tone (PAT) to overnight pulse rate variability (PRV), case {case}. "
        f"(A) A {config.PUBLICATION_METHODS_PAT_SEC:g}-s native-resolution PAT excerpt with peaks detected on the "
        "band-pass-filtered waveform, corresponding pulse intervals, and sequential whole-recording exclusion counts. "
        f"(B) Time-domain measures use an accepted {example.time_window_sec / 60:g}-min NREM window: RMSSD quantifies "
        "successive interval differences (with the pipeline's robust difference rejection), whereas SDNN is the sample "
        "standard deviation of cleaned pulse intervals. The RMSSD drawing is an excerpt, not the complete estimation window. "
        f"Frequency-domain measures use an accepted {example.spectral_window_sec / 60:g}-min fixed window centered at "
        f"the same recording time ({example.center_sec / 3600:.4f} h). The shaded spectral areas are LF [0.04, 0.15) Hz "
        "and HF [0.15, 0.40) Hz, calculated with the same resampling and Welch implementation used by the pipeline. "
        "These bands describe rates of interval fluctuation and are not labeled as direct sympathetic or parasympathetic measures. "
        f"(C) The hypnogram and {config.PUBLICATION_METHODS_BIN_SEC / 60:g}-min display-bin means show overnight dynamics "
        f"under the selected sleep policy ({config.SLEEP_STAGE_POLICY}); LF and HF axes are logarithmic. NREM references "
        "are percentiles of valid underlying estimates, not display-bin means: dotted lines denote the median, dashed lines "
        "and shading bound p25–p75, and IQR = p75 − p25. Gaps are unavailable bins, not zero values. The vertical marker "
        "locates the illustrative window center. The sidecar JSON retains source hashes, settings, window samples, the spectrum, "
        "overnight metric arrays, and the exact NREM summary. No synthetic waveform, intervals, or oscillations are inserted.\n"
    )
    files["txt"].write_text(caption, encoding="utf-8")
    return files


def _validate_nrem_reference(bundle: dict) -> None:
    audit = bundle["nrem_reference_audit"]
    if set(audit["rmssd_percentiles"]) != {"p25", "median", "p75"}:
        raise ValueError("No valid NREM RMSSD distribution is available for reference verification.")
    for key, value in audit["rmssd_percentiles"].items():
        if not np.isclose(value, bundle["nrem_summary"]["rmssd_" + key], rtol=1e-10, atol=1e-10):
            raise ValueError(f"Recomputed NREM RMSSD {key} does not match the saved analysis reference.")
    audit["matches_saved_rmssd_percentiles"] = True


def refresh_compact_bundle(bundle_path: Path, *, output_folder: Path | None = None) -> Path:
    """Retain the original analysis bundle; add verified full-night display data."""
    from .core.pr_cleaning import extract_clean_pr_from_pat
    from .workflow_steps_load import load_aux_csv, load_pat

    bundle = json.loads(bundle_path.read_text(encoding="utf-8"))
    for key, value in bundle["settings"].items():
        if key.endswith("_OUTPUT_SUBFOLDER") or key.startswith("PRV_PLOT_"):
            continue
        if key.startswith(("PRV_", "HR_PR_", "HR_MIN_PR_", "HR_MAX_PR_", "HR_PEAK_", "PAT_BANDPASS_", "SLEEP_")):
            current = getattr(config, key)
            matches = set(value) == current if isinstance(current, set) else _json_value(current) == value
            if not matches:
                raise ValueError(f"Saved analysis and current scientific settings differ for {key}.")
    source = config.EDF_FOLDER / bundle["source_edf"]
    if _sha256(source) != bundle["source_edf_sha256"]:
        raise ValueError("Source EDF hash does not match the saved analysis bundle.")
    if _sha256(source.with_suffix(config.AUX_CSV_EXTENSION)) != bundle["source_aux_sha256"]:
        raise ValueError("Auxiliary annotations hash does not match the saved analysis bundle.")
    ctx = RecordingContext(source)
    load_pat(ctx)
    load_aux_csv(ctx)
    pr_sec, pr_t, duration = extract_clean_pr_from_pat(ctx.view_pat, ctx.sfreq)
    bundle["overnight_display"], bundle["nrem_reference_audit"] = prepare_overnight_display(
        pr_t, pr_sec * 1000., duration, ctx.aux_df,
    )
    _validate_nrem_reference(bundle)
    bundle["revision_source_bundle"] = {"path": str(bundle_path.resolve()), "sha256": _sha256(bundle_path)}
    bundle["display_implementation_sha256"] = {
        name: _sha256(Path(__file__).parent / name)
        for name in ["plotting/methods_data.py", "metrics/prv_time_domain.py", "metrics/prv_pipeline.py",
                     "metrics/prv_frequency_domain.py", "metrics/spectral_utils.py", "masking.py", "core/pr_cleaning.py"]
    }
    folder = output_folder or paths.get_output_folder(config.PUBLICATION_METHODS_OUTPUT_SUBFOLDER)
    folder.mkdir(parents=True, exist_ok=True)
    output = folder / (bundle_path.stem + "__publication_revision.json")
    output.write_text(json.dumps(_json_value(bundle), indent=2, allow_nan=False), encoding="utf-8")
    return output


def export_combined_methods(
    bundle_paths: list[Path],
    *,
    output_folder: Path | None = None,
) -> dict[str, Path]:
    """Compose two saved real-data bundles into one shared-methods figure."""
    if len(bundle_paths) != 2:
        raise ValueError("The integrated methods figure requires exactly two recording bundles.")
    bundles = [json.loads(path.read_text(encoding="utf-8")) for path in bundle_paths]
    keys = [
        "PRV_TARGET_FS_HZ", "PRV_WINDOW_SEC", "PRV_LFHF_FIXED_WINDOW_SEC",
        "PRV_TACHO_RESAMPLE_HZ", "SLEEP_STAGE_POLICY", "ENABLE_SLEEP_STAGE_MASKING",
        "PUBLICATION_METHODS_BIN_SEC", "PAT_BANDPASS_LOWCUT_HZ", "PAT_BANDPASS_HIGHCUT_HZ",
    ]
    for key in keys:
        values = [bundle["settings"].get(key) for bundle in bundles]
        if values[0] != values[1] or values[0] != getattr(config, key):
            raise ValueError(f"Cannot combine bundles with mismatched or non-current {key} settings.")
    scientific_prefixes = ("PRV_", "HR_PR_", "HR_MIN_PR_", "HR_MAX_PR_", "HR_PEAK_", "PAT_BANDPASS_", "SLEEP_")
    for key, value in bundles[0]["settings"].items():
        if key.startswith(scientific_prefixes) and not key.startswith("PRV_PLOT_"):
            if value != bundles[1]["settings"].get(key):
                raise ValueError(f"Cannot compare recordings calculated with different {key} settings.")
    if bundles[0]["source_edf"] == bundles[1]["source_edf"]:
        raise ValueError("Select two different recordings for the case comparison.")
    first = bundles[0]
    example = MethodsExample(**{
        key: np.asarray(value) if isinstance(value, list) else value
        for key, value in first["example"].items()
    })
    night = first["overnight"]
    cases = [bundle["source_edf"].split("_", 1)[0].lstrip("0") for bundle in bundles]
    aux = pd.DataFrame({
        config.AUX_CSV_TIME_SEC_COLUMN: night["stage_t_sec"],
        getattr(config, "AUX_CSV_STAGE_CODE_COLUMN", "stage_code"): night["stage_code"],
    })
    fig = build_methods_figure(
        example, case_label=f"Methods: case {cases[0]}  |  Overnight examples: cases {' and '.join(cases)}",
        sfreq=first["sample_rate_hz"], aux_df=aux,
        t_prv=np.asarray(night["t_sec"], float), rmssd=np.asarray(night["rmssd_ms"], float),
        prv_tv={"sdnn_ms": np.asarray(night["sdnn_ms"], float),
                "spectral_t_sec": np.asarray(night["spectral_t_sec"], float),
                "lf_fixed": np.asarray(night["lf_ms2"], float),
                "hf_fixed": np.asarray(night["hf_ms2"], float)},
        nrem=first["nrem_summary"], comparison=(bundles[0], bundles[1]),
    )
    folder = output_folder or paths.get_output_folder(config.PUBLICATION_METHODS_OUTPUT_SUBFOLDER)
    folder.mkdir(parents=True, exist_ok=True)
    stem = "PRV_methods__cases_" + "_".join(cases)
    files = {ext: folder / f"{stem}.{ext}" for ext in ["png", "pdf", "svg", "json", "txt"]}
    try:
        with plt.rc_context({"pdf.fonttype": 42, "svg.fonttype": "none"}):
            for ext in ["png", "pdf", "svg"]:
                fig.savefig(files[ext], dpi=int(config.PUBLICATION_METHODS_DPI), facecolor="white")
    finally:
        plt.close(fig)
    manifest = {
        "schema_version": 1,
        "layout": "shared methods example and two side-by-side overnight recordings",
        "methods_source_case": cases[0],
        "source_bundles": [{"path": str(path.resolve()), "sha256": _sha256(path)} for path in bundle_paths],
        "renderer_sha256": _sha256(Path(__file__).parent / "plotting/publication_methods.py"),
        "shared_metric_y_scales": True,
        "case_specific_recording_duration": True,
    }
    files["json"].write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    caption = (
        f"From a pulse waveform to overnight pulse rate variability (PRV). Panels A and B use real data "
        f"from case {cases[0]}. (A) Native PAT, detected pulse peaks, corresponding pulse intervals, and "
        "sequential whole-recording interval-cleaning and analysis-eligibility exclusions. "
        f"(B) RMSSD visualizes successive interval differences; its numerical estimate uses the full accepted "
        f"{example.time_window_sec / 60:g}-min NREM window with the pipeline's robust difference rejection. "
        "SDNN measures the sample standard deviation of intervals in that window. The frequency-domain "
        f"branch shows the actual intervals in an accepted {example.spectral_window_sec / 60:g}-min fixed "
        "spectral window and its Welch power spectrum. LF [0.04, 0.15) Hz and HF [0.15, 0.40) Hz are the "
        "shaded spectral areas, representing slower and faster interval rhythms, respectively. "
        f"(C) Cases {cases[0]} (left) and {cases[1]} (right) show the same four PRV measures across their "
        "respective recorded nights. Each metric has a shared vertical scale between cases; LF and HF axes "
        "are logarithmic. Dotted lines denote each recording's whole-night clean-NREM median; dashed lines "
        "and shading bound p25–p75. IQR is p75 minus p25. Numerical median/IQR summaries are printed above "
        "each trace. Horizontal axes show hours from each recording's start and retain its actual duration. "
        f"Curves are {config.PUBLICATION_METHODS_BIN_SEC / 60:g}-min display-bin means; unavailable bins remain gaps. "
        "Panels A and B use the methods-source case identified above; panel C uses both real recordings. "
        "The combined manifest references the exact input data bundles by SHA-256.\n"
    )
    files["txt"].write_text(caption, encoding="utf-8")
    return files


def export_compact_methods(bundle_path: Path, *, output_folder: Path | None = None) -> dict[str, Path]:
    """Create final-size artwork from one existing, traceable recording bundle."""
    bundle = json.loads(bundle_path.read_text(encoding="utf-8"))
    settings = bundle["settings"]
    if "overnight_display" not in bundle:
        raise ValueError("Whole-night compact figure requires refreshed display data; use --revise-compact-from-bundle.")
    for key in ["PRV_TARGET_FS_HZ", "PUBLICATION_METHODS_BIN_SEC"]:
        if bundle["settings"].get(key) != getattr(config, key):
            raise ValueError(f"Saved data and current figure settings differ for {key}.")
    if not config.PRV_PLOT_NREM_REFERENCES:
        raise ValueError("The compact methods figure requires NREM reference lines to be enabled.")
    example = MethodsExample(**{
        key: np.asarray(value) if isinstance(value, list) else value
        for key, value in bundle["example"].items()
    })
    fig = build_compact_methods_figure(example, bundle)
    folder = output_folder or bundle_path.parent
    folder.mkdir(parents=True, exist_ok=True)
    case = bundle["source_edf"].split("_", 1)[0].lstrip("0")
    files = {ext: folder / f"PRV_methods__case_{case}__compact.{ext}" for ext in ["png", "pdf", "svg", "json", "txt"]}
    try:
        with plt.rc_context({"pdf.fonttype": 42, "svg.fonttype": "none"}):
            for ext in ["png", "pdf", "svg"]:
                fig.savefig(files[ext], dpi=int(config.PUBLICATION_COMPACT_DPI), facecolor="white")
    finally:
        plt.close(fig)
    manifest = {
        "schema_version": 1, "layout": "compact single-case methods figure",
        "case": case, "width_mm": 180, "height_mm": 210,
        "minimum_label_font_pt": 7, "png_dpi": int(config.PUBLICATION_COMPACT_DPI),
        "source_bundle": {"path": str(bundle_path.resolve()), "sha256": _sha256(bundle_path)},
        "renderer_sha256": _sha256(Path(__file__).parent / "plotting/publication_compact.py"),
        "pulse_excerpt_start_sec": example.center_sec - 3,
        "pulse_excerpt_duration_sec": 6,
        "display_bin_sec": config.PUBLICATION_METHODS_BIN_SEC,
        "overnight_display_policy": bundle["overnight_display"]["policy"],
        "gap_connectors": "dotted lines connect valid display bins; no missing estimate is filled or used in statistics",
        "nrem_reference_audit": bundle["nrem_reference_audit"],
    }
    files["json"].write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    caption = (
        f"Figure 1. From peripheral arterial tone (PAT) to overnight pulse rate variability (PRV). "
        f"All panels use real data from case {case}. (A) A six-second native-resolution PAT excerpt "
        "(raw waveform in pale gray, filtered waveform in dark gray) with detected peaks and the "
        "corresponding pulse intervals. Peak spacing determines the pulse interval. The quality-control "
        f"box lists the actual configured analysis checks: intervals {settings['HR_MIN_PR_SEC']:g}–{settings['HR_MAX_PR_SEC']:g} s, "
        f">{100 * settings['HR_PR_OUTLIER_REL_THR']:g}% deviation from a {settings['HR_PR_MEDFILT_KERNEL']}-interval local median, "
        f">{100 * settings['HR_PR_JUMP_REL_THR']:g}% adjacent relative jump (absolute difference divided by the pair mean, "
        "with a 0.30-s denominator floor), "
        f"intervals >{settings['HR_PR_GAP_FACTOR']:g} times the local median, adjacent short/long pairs "
        f"(<{100 * (1 - settings['HR_PR_ALT_SHORT_REL']):g}% / >{100 * (1 + settings['HR_PR_ALT_LONG_REL']):g}% of the median), "
        f"and runs shorter than {settings['HR_PR_MIN_GOOD_RUN']} good intervals. "
        f"Apnea/hypopnea last-second flags exclude −{settings['PRV_EXCLUSION_PRE_SEC']:g} to +{settings['PRV_EXCLUSION_POST_SEC']:g} s; "
        f"desaturation windows padded −{settings['PRV_EXCLUSION_DESAT_START_PAD_SEC']:g}/+{settings['PRV_EXCLUSION_DESAT_END_PAD_SEC']:g} s "
        "are additionally excluded only when gated by an active respiratory event. "
        "(B) RMSSD is illustrated geometrically: the side of each blue square is the absolute successive "
        "interval difference, so its area is the squared difference. The orange square has their mean area; "
        "its side is the square root of that area, i.e. the excerpt's RMS successive difference. Zero or numerically "
        "negligible differences (<10⁻⁶ ms) are marked by dots. All squares share the same physical scale; the excerpt RMS "
        "is distinguished from the full-window robust RMSSD. The production estimate uses the full "
        f"accepted {example.time_window_sec / 60:g}-min window and the pipeline's robust difference rejection. "
        f"Successive differences beyond {settings['PRV_RMSSD_DIFF_HARD_CAP_MS']:g} ms are removed, followed by "
        f"{settings['PRV_RMSSD_DIFF_MAD_SIGMAS']:g} robust-sigma rejection (sigma = 1.4826 × MAD, when MAD > 0). "
        "SDNN is the sample standard deviation of intervals in the same window; shading marks mean ± one "
        f"standard deviation. LF and HF are integrated spectral powers from an accepted {example.spectral_window_sec / 60:g}-min "
        "fixed window centered at the same recording time. The Welch power spectral density (PSD) panel "
        "focuses on 0.04–0.40 Hz: shaded areas denote LF [0.04, 0.15) Hz and HF [0.15, 0.40) Hz. "
        "The preceding two-minute interval tachogram is the same real window used for the spectrum; the orange "
        "overlay is its 0.04–0.15-Hz second-order Butterworth, forward/backward-filtered component, restored "
        "to the interval mean, for visualization only. Faster fluctuations ride the slower component; they are "
        "not synthetic sinusoids or direct autonomic measurements. PSD has units ms²/Hz; band integration "
        "over Hz gives ms², not a spectral peak height. No sympathovagal-balance ratio is shown. "
        f"(C) Full-night curves include wake, light, deep, REM, and respiratory-event periods, using interval-cleaned "
        f"data before stage/event exclusions. Curves are {config.PUBLICATION_METHODS_BIN_SEC / 60:g}-min display-bin means. "
        "Solid lines show valid estimates; dotted connectors bridge any unavailable display bins without "
        "filling their values or entering the reference calculations. "
        "LF and HF use logarithmic axes. Dotted lines mark whole-night clean-NREM medians; dashed "
        "lines and shading bound p25–p75. Both light and deep sleep contribute to the clean NREM input. "
        "References retain the original canonical combo_nrem window population, rather than selecting "
        "centers again by stage; this is independently recomputed and checked in the manifest. IQR = p75 − p25 "
        "contains the central 50% of estimates and need not encompass every deep-sleep excursion. The numerical summary uses each metric's "
        "native units, indicated next to the plots. The original data bundle retains source EDF/CSV "
        "hashes, calculation settings, exact window samples, and the full spectrum. "
        "Artwork dimensions: 180 × 210 mm, with labels of at least 7 pt at final size.\n"
    )
    files["txt"].write_text(caption, encoding="utf-8")
    return files
