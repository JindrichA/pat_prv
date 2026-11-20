"""Whole-night clean-NREM references shared by report and publication plots."""
from __future__ import annotations

from typing import Any, Mapping

import numpy as np

from .. import config


METRIC_FIELDS = {
    "RMSSD": ("rmssd", "ms"),
    "SDNN": ("sdnn", "ms"),
    "LF": ("lf_fixed", "ms²"),
    "HF": ("hf_fixed", "ms²"),
    "LF/HF": ("lf_hf_fixed", ""),
}


def nrem_summary(sleep_combo_summaries: Mapping | None) -> Mapping:
    """Return the exact NREM distribution also used by the grouped CSV."""
    if not isinstance(sleep_combo_summaries, Mapping):
        return {}
    item = sleep_combo_summaries.get("nrem")
    summary = item.get("prv_summary") if isinstance(item, Mapping) else None
    return summary if isinstance(summary, Mapping) else {}


def add_nrem_references(
    ax: Any,
    summary: Mapping | None,
    metric: str,
    *,
    color: str,
    include_mean: bool = False,
) -> None:
    """Draw fixed NREM quartiles, never percentiles of clipped/binned plot data.

    Median is dotted; p25 and p75 are dashed. Missing references are omitted.
    Positive power references only are drawn for the logarithmic LF/HF axes.
    """
    if not getattr(config, "PRV_PLOT_NREM_REFERENCES", True) or not summary:
        return
    prefix, unit = METRIC_FIELDS[metric]
    fields = [("median", ":"), ("p25", "--"), ("p75", "--")]
    if include_mean:
        fields.insert(0, ("mean", "-."))
    for suffix, style in fields:
        value = summary.get(f"{prefix}_{suffix}")
        if value is None:
            continue
        value = float(value)
        if not np.isfinite(value) or (metric in {"LF", "HF"} and value <= 0):
            continue
        ax.axhline(
            value, linestyle=style, linewidth=1.1, color=color, alpha=0.85,
            label=f"{metric} NREM {suffix} = {value:.3g}{(' ' + unit) if unit else ''}",
            zorder=3,
        )
