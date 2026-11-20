from __future__ import annotations

from typing import TYPE_CHECKING, List, Optional, Tuple

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import FuncFormatter

from .. import features
from .prv_plot_utils import _add_colored_event_key
from .nrem_reference import add_nrem_references, nrem_summary
from .segment_plot_helpers import (
    _overlay_events_on_axes,
    _plot_segment_hr,
    _plot_segment_prv,
)
from .specs import EventSpec

if TYPE_CHECKING:
    import pandas as pd


def _format_hour_tick(x: float, _pos: float) -> str:
    total_minutes = int(round(float(x) * 60.0))
    hours, minutes = divmod(total_minutes, 60)
    return f"{hours:d}:{minutes:02d}"


def _add_segment_references(ax, references, metric: str) -> None:
    # Keep the existing mask/event legend patches when adding reference handles.
    legend = ax.get_legend()
    handles = list(legend.legend_handles) if legend is not None else []
    labels = [text.get_text() for text in legend.get_texts()] if legend is not None else []
    add_nrem_references(ax, references, metric, color="tab:green")
    new_handles, new_labels = ax.get_legend_handles_labels()
    for handle, label in zip(new_handles, new_labels):
        if label not in labels:
            handles.append(handle)
            labels.append(label)
    ax.autoscale(enable=True, axis="y")
    if handles:
        ax.legend(handles, labels, loc="upper right", fontsize=6)


def _add_segment_pages_to_pdf(
    pdf: PdfPages,
    *,
    signal_raw: np.ndarray,
    signal_filt: np.ndarray,
    sfreq: float,
    segment_minutes: float,
    title_prefix: str,
    channel_name: str,
    t_hr_calc: Optional[np.ndarray],
    hr_calc: Optional[np.ndarray],
    t_hr_edf: Optional[np.ndarray],
    hr_edf: Optional[np.ndarray],
    t_prv: Optional[np.ndarray],
    prv_clean: Optional[np.ndarray],
    prv_raw: Optional[np.ndarray],
    prv_sdnn_clean: Optional[np.ndarray],
    prv_sdnn_raw: Optional[np.ndarray],
    aux_df: Optional["pd.DataFrame"],
    exclusion_zones: List[Tuple[float, float, str]],
    event_spec: List[EventSpec],
    t_hr_calc_raw: Optional[np.ndarray],
    hr_calc_raw: Optional[np.ndarray],
    t_hr_edf_raw: Optional[np.ndarray],
    hr_edf_raw: Optional[np.ndarray],
    sleep_combo_summaries: Optional[dict] = None,
) -> None:
    n_samples = len(signal_raw)
    samples_per_segment = int(segment_minutes * 60.0 * sfreq)
    segment_index = 0
    use_hr = features.segment_plot_requested("hr") and t_hr_calc is not None and hr_calc is not None
    use_prv = features.segment_plot_requested("prv") and t_prv is not None and prv_clean is not None and np.size(prv_clean) > 0
    use_prv_sdnn = use_prv and prv_sdnn_clean is not None and np.size(prv_sdnn_clean) == np.size(t_prv)
    references = nrem_summary(sleep_combo_summaries)

    for start in range(0, n_samples, samples_per_segment):
        end = min(start + samples_per_segment, n_samples)
        segment_index += 1
        t_seg_sec = np.arange(start, end) / sfreq
        seg_start_sec = float(t_seg_sec[0])
        seg_end_sec = float(t_seg_sec[-1])
        t_seg_h = t_seg_sec / 3600.0
        t_h_start = float(t_seg_h[0])
        t_h_end = float(t_seg_h[-1])

        n_rows = (1 if use_hr else 0) + (1 if use_prv else 0) + (1 if use_prv_sdnn else 0)
        if n_rows == 0:
            continue
        height_ratios: List[float] = []
        if use_hr:
            height_ratios.append(1.0)
        if use_prv:
            height_ratios.append(1.0)
        if use_prv_sdnn:
            height_ratios.append(1.0)
        fig, axes = plt.subplots(n_rows, 1, figsize=(11.69, 8.27), sharex=True, gridspec_kw={"height_ratios": height_ratios})
        if n_rows == 1:
            axes = [axes]
        fig._event_key_y = 0.975
        _add_colored_event_key(fig, list(event_spec))

        idx = 0
        ax_hr = axes[idx] if use_hr else None
        if use_hr:
            idx += 1
        ax_prv = axes[idx] if use_prv else None
        if use_prv:
            idx += 1
        ax_prv_sdnn = axes[idx] if use_prv_sdnn else None
        if use_prv_sdnn:
            idx += 1

        hr_ylim = None
        if ax_hr is not None:
            _plot_segment_hr(ax_hr, t_hr_edf=t_hr_edf, hr_edf=hr_edf, t_hr_calc=t_hr_calc, hr_calc=hr_calc, t_hr_edf_raw=t_hr_edf_raw, hr_edf_raw=hr_edf_raw, t_hr_calc_raw=t_hr_calc_raw, hr_calc_raw=hr_calc_raw, seg_start_sec=seg_start_sec, seg_end_sec=seg_end_sec, exclusion_zones=exclusion_zones, t_seg_h_start=t_h_start, t_seg_h_end=t_h_end, aux_df=aux_df, t_seg_sec=t_seg_sec)
            hr_ylim = ax_hr.get_ylim()

        prv_ylim = None
        if ax_prv is not None and t_prv is not None and prv_clean is not None:
            _plot_segment_prv(ax_prv, t_prv, prv_clean, prv_raw, seg_start_sec, seg_end_sec, exclusion_zones, t_h_start, t_h_end, aux_df=aux_df, ylabel="RMSSD [ms]", empty_text="PRV: no valid RMSSD windows in this segment", clean_label="PRV RMSSD (final-analysis)", raw_label="PRV RMSSD (pre-final exclusion)")
            _add_segment_references(ax_prv, references, "RMSSD")
            prv_ylim = ax_prv.get_ylim()

        prv_sdnn_ylim = None
        if ax_prv_sdnn is not None and t_prv is not None and prv_sdnn_clean is not None:
            _plot_segment_prv(ax_prv_sdnn, t_prv, prv_sdnn_clean, prv_sdnn_raw, seg_start_sec, seg_end_sec, exclusion_zones, t_h_start, t_h_end, aux_df=aux_df, ylabel="SDNN [ms]", empty_text="PRV: no valid SDNN windows in this segment", clean_label="PRV SDNN (final-analysis)", raw_label="PRV SDNN (pre-final exclusion)")
            _add_segment_references(ax_prv_sdnn, references, "SDNN")
            prv_sdnn_ylim = ax_prv_sdnn.get_ylim()

        _overlay_events_on_axes(aux_df, seg_start_sec, seg_end_sec, ax_hr=ax_hr, ax_prv=ax_prv if use_prv else None, ax_prv_sdnn=ax_prv_sdnn if use_prv_sdnn else None, hr_ylim=hr_ylim, prv_ylim=prv_ylim, prv_sdnn_ylim=prv_sdnn_ylim, event_spec=event_spec)

        if ax_prv_sdnn is not None:
            ax_prv_sdnn.set_xlabel("Time (hours from recording start)")
        elif ax_prv is not None:
            ax_prv.set_xlabel("Time (hours from recording start)")
        elif ax_hr is not None:
            ax_hr.set_xlabel("Time (hours from recording start)")

        for ax in axes:
            ax.xaxis.set_major_formatter(FuncFormatter(_format_hour_tick))

        fig.tight_layout(rect=(0.04, 0.05, 0.88, 0.84))
        fig.subplots_adjust(hspace=0.22)
        pdf.savefig(fig)
        plt.close(fig)


__all__ = ["_add_segment_pages_to_pdf"]
