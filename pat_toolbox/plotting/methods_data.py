"""Prepare traceable examples using the production PRV calculations."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np

from .. import config, masking, sleep_mask
from ..core.pr_cleaning import detect_pat_peaks
from ..metrics.prv_frequency_domain import _calculate_lfhf_fixed_windows
from ..metrics.prv_time_domain import _time_domain_metrics_from_window
from ..metrics.prv_time_domain import _calculate_rmssd_series
from ..metrics.prv_pipeline import _calculate_sdnn_series
from ..metrics.spectral_utils import tachogram_psd_from_pr


@dataclass
class MethodsExample:
    center_sec: float
    time_window_sec: float
    spectral_window_sec: float
    waveform_start_sec: float
    waveform_t_sec: np.ndarray
    waveform_raw: np.ndarray
    waveform_filtered: np.ndarray
    peak_t_sec: np.ndarray
    peak_y: np.ndarray
    interval_t_sec: np.ndarray
    interval_ms: np.ndarray
    interval_kept: np.ndarray
    time_pr_t_sec: np.ndarray
    time_pr_ms: np.ndarray
    spectral_pr_t_sec: np.ndarray
    spectral_pr_ms: np.ndarray
    frequency_hz: np.ndarray
    density_ms2_per_hz: np.ndarray
    rmssd_ms: float
    sdnn_ms: float
    lf_ms2: float
    hf_ms2: float
    counts: dict[str, int]


def prepare_overnight_display(
    pr_t_sec: np.ndarray, pr_ms: np.ndarray, duration_sec: float, aux_df: Any,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """All-stage, pre-event-exclusion display; independently audit NREM support.

    This does not change the analysis policy or its reference distribution.
    Physiological/interval cleaning and the production window gates still apply.
    """
    t = np.arange(0, duration_sec, 1 / float(config.PRV_TARGET_FS_HZ))
    kwargs = dict(max_gap_sec=float(config.PRV_MAX_PR_GAP_SEC),
                  min_span_sec=float(config.PRV_RMSSD_MIN_SPAN_SEC))
    rmssd, _ = _calculate_rmssd_series(t, pr_t_sec, pr_ms, float(config.PRV_WINDOW_SEC), **kwargs)
    sdnn = _calculate_sdnn_series(t, pr_t_sec, pr_ms, float(config.PRV_WINDOW_SEC), **kwargs)
    fixed = _calculate_lfhf_fixed_windows(
        pr_t_sec, pr_ms, duration_sec,
        window_sec=float(config.PRV_LFHF_FIXED_WINDOW_SEC),
        hop_sec=float(config.PRV_LFHF_FIXED_HOP_SEC),
        fs_resample=float(config.PRV_TACHO_RESAMPLE_HZ),
        max_gap_sec=float(config.PRV_MAX_PR_GAP_SEC),
        min_pr=int(config.PRV_LFHF_FIXED_MIN_PR),
    )
    policy = masking.policy_from_config(include_stages={1, 2}, force_sleep=True)
    nrem = masking.build_pr_mask_bundle(pr_t_sec, aux_df, policy=policy)
    reference_trace, reference_values = _calculate_rmssd_series(
        t, pr_t_sec[nrem.combined_keep], pr_ms[nrem.combined_keep],
        float(config.PRV_WINDOW_SEC), **kwargs,
    )
    audit: dict[str, Any] = {
        "include_stage_codes": [1, 2], "include_stage_labels": ["Light", "Deep"],
        "reference_population": "canonical combo_nrem: valid windows using NREM/event-clean intervals; window centers are not additionally stage-masked",
        "rmssd_valid_windows": len(reference_values),
        "rmssd_percentiles": dict(zip(
            ["p25", "median", "p75"], np.percentile(reference_values, [25, 50, 75]).tolist(),
        )) if reference_values else {},
        "stages": {},
    }
    for code, label in [(1, "Light"), (2, "Deep")]:
        at_pr = sleep_mask.build_sleep_include_mask_for_times(pr_t_sec, aux_df, include_set={code}, ignore_config=True)
        at_center = sleep_mask.build_sleep_include_mask_for_times(t, aux_df, include_set={code}, ignore_config=True)
        values = reference_trace[np.asarray(at_center, bool) & np.isfinite(reference_trace)]
        audit["stages"][label] = {
            "retained_intervals": int(np.count_nonzero(at_pr & nrem.combined_keep)),
            "valid_rmssd_window_centers": int(values.size),
            "rmssd_median_ms": float(np.median(values)) if values.size else None,
        }
    display = {
        "policy": "all stages, including wake; before apnea/desaturation exclusion; interval cleaning and window gates retained",
        "t_sec": t, "rmssd_ms": rmssd, "sdnn_ms": sdnn,
        "spectral_t_sec": fixed["t_win_center_sec"],
        "lf_ms2": fixed["lf_ms2"], "hf_ms2": fixed["hf_ms2"],
    }
    return display, audit


def prepare_methods_example(
    signal_raw: np.ndarray,
    sfreq: float,
    pr_mid_clean: np.ndarray,
    pr_ms_clean: np.ndarray,
    aux_df: Any,
) -> MethodsExample:
    """Select the first eligible full NREM window on the fixed spectral grid.

    Selection is chronological, not based on a large effect or a spectral peak.
    All numerical estimates use shared production helpers and acceptance rules.
    Raises ValueError if no real, eligible example exists; never synthesizes one.
    """
    if aux_df is None:
        raise ValueError("Methods figure requires scored sleep annotations.")
    if sfreq <= 0 or signal_raw.ndim != 1 or not signal_raw.size:
        raise ValueError("Methods figure requires a nonempty PAT signal and positive sampling rate.")
    if pr_mid_clean.shape != pr_ms_clean.shape or pr_mid_clean.ndim != 1:
        raise ValueError("Clean interval times and values must be matching 1D arrays.")
    filtered, peaks = detect_pat_peaks(signal_raw, sfreq)
    peak_t = peaks / sfreq
    interval_t = (peak_t[:-1] + peak_t[1:]) / 2
    intervals_ms = np.diff(peak_t) * 1000
    cleaning_keep = np.isin(interval_t, pr_mid_clean)
    bundle = masking.build_pr_mask_bundle(pr_mid_clean, aux_df)
    nrem_policy = masking.policy_from_config(include_stages={1, 2}, force_sleep=True)
    nrem = masking.build_mask_bundle(pr_mid_clean, aux_df, policy=nrem_policy)
    clean_t = pr_mid_clean[nrem.combined_keep]
    clean_ms = pr_ms_clean[nrem.combined_keep]
    time_win = float(config.PRV_WINDOW_SEC)
    spec_win = float(config.PRV_LFHF_FIXED_WINDOW_SEC)
    duration = signal_raw.size / sfreq
    fixed = _calculate_lfhf_fixed_windows(
        clean_t, clean_ms, duration, window_sec=spec_win,
        hop_sec=float(config.PRV_LFHF_FIXED_HOP_SEC),
        fs_resample=float(config.PRV_TACHO_RESAMPLE_HZ),
        max_gap_sec=float(config.PRV_MAX_PR_GAP_SEC),
        min_pr=int(config.PRV_LFHF_FIXED_MIN_PR),
    )
    for i in np.flatnonzero(fixed["valid_mask"]):
        center = float(fixed["t_win_center_sec"][i])
        half = max(time_win, spec_win) / 2
        if center < half or center + half > duration:
            continue
        stage_keep = sleep_mask.build_sleep_include_mask_for_times(
            np.arange(center - half, center + half + 1), aux_df,
            include_set={1, 2}, ignore_config=True,
        )
        if stage_keep is None or not np.all(stage_keep):
            continue
        td = (clean_t >= center - time_win / 2) & (clean_t < center + time_win / 2)
        rmssd, sdnn = _time_domain_metrics_from_window(
            clean_t[td], clean_ms[td], window_sec=time_win,
            min_intervals=int(config.PRV_MIN_INTERVALS_PER_WINDOW),
            max_gap_sec=float(config.PRV_MAX_PR_GAP_SEC),
            min_span_sec=float(config.PRV_RMSSD_MIN_SPAN_SEC),
            min_cov=float(config.PRV_MIN_WINDOW_COVERAGE),
        )
        if np.isfinite(rmssd) and np.isfinite(sdnn):
            break
    else:
        raise ValueError("No complete NREM example passes both time-domain and fixed spectral gates.")

    spec = (clean_t >= center - spec_win / 2) & (clean_t < center + spec_win / 2)
    frequency, density = tachogram_psd_from_pr(
        clean_ms[spec], clean_t[spec], fs_resample=float(config.PRV_TACHO_RESAMPLE_HZ),
    )
    zoom_sec = float(getattr(config, "PUBLICATION_METHODS_PAT_SEC", 12.0))
    if not np.isfinite(zoom_sec) or zoom_sec <= 0:
        raise ValueError("PUBLICATION_METHODS_PAT_SEC must be finite and positive.")
    start = center - zoom_sec / 2
    sample_indices = np.arange(
        max(0, int(np.ceil(start * sfreq))),
        min(signal_raw.size, int(np.ceil((start + zoom_sec) * sfreq))),
    )
    local_peaks = (peak_t >= start) & (peak_t <= start + zoom_sec)
    local_intervals = (interval_t >= start) & (interval_t <= start + zoom_sec)
    counts = {
        "detected_intervals": int(interval_t.size),
        "removed_by_interval_cleaning": int(interval_t.size - pr_mid_clean.size),
        "clean_intervals": int(pr_mid_clean.size),
        "removed_by_sleep_policy": int(np.count_nonzero(~bundle.sleep_keep)),
        "removed_by_event_quality_desaturation": int(np.count_nonzero(bundle.sleep_keep & ~bundle.combined_keep)),
        "retained_for_analysis": int(np.count_nonzero(bundle.combined_keep)),
    }
    return MethodsExample(
        center_sec=center,
        time_window_sec=time_win,
        spectral_window_sec=spec_win,
        waveform_start_sec=start,
        waveform_t_sec=sample_indices / sfreq,
        waveform_raw=signal_raw[sample_indices],
        waveform_filtered=filtered[sample_indices],
        peak_t_sec=peak_t[local_peaks],
        peak_y=filtered[peaks[local_peaks]],
        interval_t_sec=interval_t[local_intervals],
        interval_ms=intervals_ms[local_intervals],
        interval_kept=cleaning_keep[local_intervals],
        time_pr_t_sec=clean_t[td],
        time_pr_ms=clean_ms[td],
        spectral_pr_t_sec=clean_t[spec],
        spectral_pr_ms=clean_ms[spec],
        frequency_hz=frequency,
        density_ms2_per_hz=density * 1e6,
        rmssd_ms=float(rmssd),
        sdnn_ms=float(sdnn),
        lf_ms2=float(fixed["lf_ms2"][i]),
        hf_ms2=float(fixed["hf_ms2"][i]),
        counts=counts,
    )
