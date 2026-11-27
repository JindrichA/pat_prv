"""A real-recording, three-level visual explanation of PAT-derived PRV."""
from __future__ import annotations

from typing import Any, Mapping

import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
import numpy as np
import pandas as pd

from .. import config
from .methods_data import MethodsExample
from .nrem_reference import add_nrem_references
from .prv_plot_utils import _bin_series_mean_ci


INK = "#203444"
MUTED = "#617281"
COLORS = {"RMSSD": "#0072B2", "SDNN": "#009E73", "LF": "#D55E00", "HF": "#AA4499"}


def _style(ax, *, grid: bool = True) -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#C9D1D8")
    ax.tick_params(colors=MUTED, labelsize=8, length=3)
    ax.xaxis.label.set_color(MUTED)
    ax.yaxis.label.set_color(MUTED)
    if grid:
        ax.grid(axis="y", color="#DDE3E8", linewidth=0.5, zorder=0)


def _arrow(fig, start, end, *, color=MUTED):
    fig.add_artist(FancyArrowPatch(
        start, end, transform=fig.transFigure, arrowstyle="-|>",
        mutation_scale=12, linewidth=1.1, color=color,
    ))


def _section(fig, letter: str, title: str, subtitle: str, y: float):
    fig.text(.055, y, letter, color="white", fontsize=11, weight="bold",
             bbox={"boxstyle": "round,pad=.35", "facecolor": INK, "edgecolor": "none"})
    fig.text(.09, y, title, fontsize=12, weight="bold", color=INK)
    fig.text(.09, y - .018, subtitle, fontsize=9, color=MUTED)


def _hypnogram(ax, aux_df: Any, duration_sec: float) -> None:
    t = aux_df[config.AUX_CSV_TIME_SEC_COLUMN].to_numpy(float)
    stage = aux_df[getattr(config, "AUX_CSV_STAGE_CODE_COLUMN", "stage_code")].to_numpy(float)
    mapping = {0: 3, 3: 2, 1: 1, 2: 0}
    colors = {0: "#E69F00", 3: "#AA4499", 1: "#74A9CF", 2: "#24557A"}
    changes = np.r_[0, np.flatnonzero((stage[1:] != stage[:-1]) | ~np.isfinite(stage[1:])) + 1, t.size]
    for a, b in zip(changes[:-1], changes[1:]):
        if not np.isfinite(stage[a]) or int(stage[a]) not in mapping:
            continue
        s = int(stage[a])
        end = t[b] if b < t.size else duration_sec
        ax.hlines(mapping[s], t[a] / 3600, end / 3600, color=colors[s], lw=3)
        if b < t.size and np.isfinite(stage[b]) and int(stage[b]) in mapping:
            ax.vlines(t[b] / 3600, mapping[s], mapping[int(stage[b])], color="#B0BAC3", lw=.7)
    ax.set_yticks([3, 2, 1, 0], ["Wake", "REM", "Light", "Deep"])
    ax.set_ylim(-.5, 3.5)
    ax.set_ylabel("Sleep stage", fontsize=9)
    ax.tick_params(labelbottom=False)
    _style(ax, grid=False)


def build_methods_figure(
    example: MethodsExample,
    *,
    case_label: str,
    sfreq: float,
    aux_df: Any,
    t_prv: np.ndarray,
    rmssd: np.ndarray,
    prv_tv: Mapping[str, np.ndarray],
    nrem: Mapping[str, float],
    comparison: tuple[Mapping[str, Any], Mapping[str, Any]] | None = None,
) -> plt.Figure:
    """Render measured values in native units, with no LF/HF ratio panel."""
    with plt.rc_context({
        "font.family": "DejaVu Sans", "font.size": 9,
        "axes.labelsize": 9, "text.color": INK, "axes.titlecolor": INK,
        "pdf.fonttype": 42, "svg.fonttype": "none",
    }):
        fig = plt.figure(figsize=(13.4, 17), facecolor="white")
        fig.text(.055, .972, "From a pulse waveform to overnight variability", fontsize=22, weight="bold")
        fig.text(.055, .950, "A visual guide to pulse rate variability (PRV)  |  " + case_label,
                 fontsize=11, color=MUTED)

        _section(fig, "A", "Measure the time between pulses", "One real PAT excerpt, followed by the recording's quality-control pathway", .915)
        ax_pat = fig.add_axes([.075, .766, .265, .101])
        ax_pr = fig.add_axes([.420, .766, .245, .101])
        ax_box = fig.add_axes([.725, .754, .225, .132])
        origin = example.waveform_start_sec
        ax_pat.plot(example.waveform_t_sec - origin, example.waveform_raw, color="#B6C1CA", lw=.7, label="Raw PAT")
        ax_pat.plot(example.waveform_t_sec - origin, example.waveform_filtered, color=INK, lw=1, label="Filtered PAT")
        ax_pat.scatter(example.peak_t_sec - origin, example.peak_y, s=13, color="#D55E00", zorder=4)
        ax_pat.set_title("1  Detect each pulse peak", loc="left", fontsize=10, weight="bold", pad=10)
        ax_pat.set_xlabel("Seconds within the excerpt")
        ax_pat.set_ylabel("PAT [a.u.]")
        ax_pat.legend(loc="lower right", fontsize=7, frameon=False, ncol=2)
        if example.peak_t_sec.size >= 3:
            j = 1
            x0, x1 = example.peak_t_sec[j:j + 2] - origin
            low, high = ax_pat.get_ylim()
            level = high + .12 * (high - low)
            ax_pat.annotate("", (x0, level), (x1, level), arrowprops={"arrowstyle": "<->", "color": "#D55E00", "lw": 1})
            ax_pat.text((x0 + x1) / 2, level, f"{(x1 - x0) * 1000:.0f} ms", ha="center", va="bottom", fontsize=8, color="#D55E00")
            ax_pat.set_ylim(low, high + .42 * (high - low))
        ax_pr.plot(example.interval_t_sec - origin, example.interval_ms, color="#AEBCC8", lw=.8)
        for kept, color, label in [(True, "#0072B2", "Retained by interval cleaning"), (False, "#D55E00", "Rejected by interval cleaning")]:
            select = example.interval_kept == kept
            if np.any(select):
                ax_pr.scatter(example.interval_t_sec[select] - origin, example.interval_ms[select], color=color, s=18, zorder=3, label=label)
        ax_pr.set_title("2  Turn peak spacing into intervals", loc="left", fontsize=10, weight="bold", pad=10)
        ax_pr.set_ylabel("Pulse interval [ms]")
        ax_pr.set_xlabel("Seconds within the same excerpt")
        ax_pr.legend(loc="best", fontsize=6.5, frameon=False)
        for ax in [ax_pat, ax_pr]:
            ax.set_xlim(0, example.waveform_t_sec[-1] - origin)
            _style(ax)
        _arrow(fig, (.350, .818), (.380, .818))
        _arrow(fig, (.674, .818), (.710, .818))
        ax_box.set_axis_off()
        ax_box.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=.015", transform=ax_box.transAxes,
                                      facecolor="#F0F5F8", edgecolor="#DDE5EB", clip_on=False))
        ax_box.text(.06, .88, "3  Assess artifacts & eligibility", fontsize=10, weight="bold")
        counts = example.counts
        rows = [
            ("Detected intervals", counts["detected_intervals"]),
            ("− interval-cleaning rejection", counts["removed_by_interval_cleaning"]),
            ("− outside selected sleep stages", counts["removed_by_sleep_policy"]),
            ("− event / quality / desaturation", counts["removed_by_event_quality_desaturation"]),
            ("Retained for analysis", counts["retained_for_analysis"]),
        ]
        for y, (label, value) in zip([.70, .56, .42, .28, .09], rows):
            ax_box.text(.06, y, label, fontsize=7.4, color=INK if y == .09 else MUTED,
                        weight="bold" if y == .09 else "normal")
            ax_box.text(.95, y, f"{value:,}", ha="right", fontsize=8, weight="bold" if y == .09 else "normal")
        ax_box.text(.06, -.12, "Sequential, non-overlapping counts · whole recording", fontsize=6.8, color=MUTED)
        fig.text(.075, .728, f"Peaks detected on band-pass-filtered PAT ({config.PAT_BANDPASS_LOWCUT_HZ:g}–{config.PAT_BANDPASS_HIGHCUT_HZ:g} Hz); native sampling {sfreq:g} Hz.", fontsize=8, color=MUTED)

        _section(fig, "B", "Ask two complementary questions", "Accepted NREM intervals from this recording — no simulated beats or oscillations", .687)
        fig.text(.075, .638, "TIME DOMAIN", fontsize=10, weight="bold", color=COLORS["RMSSD"])
        fig.text(.555, .638, "FREQUENCY DOMAIN", fontsize=10, weight="bold", color=COLORS["LF"])
        fig.add_artist(plt.Line2D([.84, .84, .28], [.727, .708, .708],
                                 transform=fig.transFigure, color=MUTED, lw=1))
        _arrow(fig, (.28, .708), (.28, .699))
        _arrow(fig, (.75, .708), (.75, .699))

        ax_diff = fig.add_axes([.075, .540, .365, .069])
        center_idx = int(np.searchsorted(example.time_pr_t_sec, example.center_sec))
        a = max(0, center_idx - 7)
        excerpt = example.time_pr_ms[a:a + 15]
        ax_diff.plot(np.arange(excerpt.size) + 1, excerpt, ".-", color=COLORS["RMSSD"], lw=1, ms=5)
        # Ignore floating-point time-subtraction noise and differences rounding to 0 ms.
        nonzero = np.flatnonzero(np.abs(np.diff(excerpt)) >= .5)
        if nonzero.size:
            for j in nonzero[np.linspace(0, nonzero.size - 1, min(3, nonzero.size), dtype=int)]:
                ax_diff.annotate("", (j + 1.5, excerpt[j + 1]), (j + 1.5, excerpt[j]),
                                 arrowprops={"arrowstyle": "<->", "color": "#D55E00", "lw": 1.1})
                ax_diff.text(j + 1.65, (excerpt[j + 1] + excerpt[j]) / 2,
                             f"Δ {abs(excerpt[j + 1] - excerpt[j]):.0f}", fontsize=6.5,
                             color="#D55E00", va="center")
        ax_diff.set_title("RMSSD  |  How much do neighboring intervals change?", loc="left", fontsize=9, pad=9)
        ax_diff.set_ylabel("Interval [ms]")
        ax_diff.set_xlabel("Consecutive retained intervals (excerpt)", fontsize=8)
        ax_diff.set_xticks([1, 5, 10, 15])
        _style(ax_diff)
        fig.text(.075, .512, f"Root mean square of successive differences → {example.rmssd_ms:.1f} ms", fontsize=8.5, color=COLORS["RMSSD"])

        ax_spread = fig.add_axes([.075, .410, .365, .064])
        x = (example.time_pr_t_sec - (example.center_sec - example.time_window_sec / 2)) / 60
        mean = float(np.mean(example.time_pr_ms))
        ax_spread.axhspan(mean - example.sdnn_ms, mean + example.sdnn_ms, color=COLORS["SDNN"], alpha=.13)
        ax_spread.axhline(mean, color=COLORS["SDNN"], lw=.8, ls="--")
        ax_spread.plot(x, example.time_pr_ms, color=COLORS["SDNN"], lw=.65)
        stride = max(1, x.size // 25)
        ax_spread.vlines(x[::stride], mean, example.time_pr_ms[::stride], color=COLORS["SDNN"], lw=.6, alpha=.6)
        ax_spread.set_title("SDNN  |  How widely do intervals spread around their mean?", loc="left", fontsize=9, pad=9)
        ax_spread.set_ylabel("Interval [ms]")
        ax_spread.set_xlabel("Minutes within the accepted time-domain window", fontsize=8)
        ax_spread.set_xlim(0, example.time_window_sec / 60)
        _style(ax_spread)
        fig.text(.075, .383, f"Sample standard deviation → {example.sdnn_ms:.1f} ms  |  shading: mean ± 1 SD", fontsize=8.5, color=COLORS["SDNN"])

        ax_tach = fig.add_axes([.555, .540, .365, .069])
        tx = (example.spectral_pr_t_sec - (example.center_sec - example.spectral_window_sec / 2)) / 60
        ax_tach.plot(tx, example.spectral_pr_ms, color=INK, lw=.8)
        ax_tach.set_title("How much variation occurs at slower and faster rhythms?", loc="left", fontsize=9, pad=9)
        ax_tach.set_ylabel("Interval [ms]")
        ax_tach.set_xlabel("Minutes within the accepted spectral window", fontsize=8)
        ax_tach.set_xlim(0, example.spectral_window_sec / 60)
        _style(ax_tach)
        fig.text(.555, .510, f"↓  Resample at {config.PRV_TACHO_RESAMPLE_HZ:g} Hz, then estimate the spectrum (Welch)", fontsize=8, color=MUTED)

        ax_psd = fig.add_axes([.555, .410, .365, .064])
        f, power = example.frequency_hz, example.density_ms2_per_hz
        ax_psd.plot(f, power, color=INK, lw=.9)
        for metric, low, high in [("LF", .04, .15), ("HF", .15, .40)]:
            band = (f >= low) & (f < high)
            ax_psd.fill_between(f[band], power[band], color=COLORS[metric], alpha=.4)
            ax_psd.text((low + high) / 2, .92, metric + ("\nslower rhythms" if metric == "LF" else "\nfaster rhythms"), color=COLORS[metric], weight="bold",
                        ha="center", va="top", transform=ax_psd.get_xaxis_transform(), fontsize=9)
        ax_psd.set_xlim(0, .40)
        ax_psd.set_ylim(bottom=0)
        ax_psd.set_xlabel("Frequency [Hz]  ·  LF 0.04–0.15  |  HF 0.15–0.40", fontsize=8)
        ax_psd.set_ylabel("Power density\n[ms²/Hz]", fontsize=8)
        ax_psd.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        _style(ax_psd)
        fig.text(.555, .383, f"Area under each band → LF {example.lf_ms2:.1f} ms²  |  HF {example.hf_ms2:.1f} ms²", fontsize=8.5)
        fig.text(.075, .359, f"Time domain: {example.time_window_sec / 60:g}-min window; robust difference rejection for RMSSD.  Spectral power: {example.spectral_window_sec / 60:g}-min fixed window.  Both centered at {example.center_sec / 3600:.2f} h.", fontsize=7.5, color=MUTED)

        if comparison is not None:
            _section(fig, "C", "See the same measures in two overnight recordings",
                     "Shared vertical scales make the cases comparable; each shaded band is that case's whole-night NREM IQR", .329)
            _draw_case_comparison(fig, comparison)
            return fig

        _section(fig, "C", "Follow variability across the night", "Separate measured scales preserve interpretation; shaded bands summarize the whole-night NREM distribution", .329)
        duration_sec = float(t_prv[-1] + 1 / float(config.PRV_TARGET_FS_HZ))
        ax_stage = fig.add_axes([.075, .257, .66, .043])
        _hypnogram(ax_stage, aux_df, duration_sec)
        ax_stage.set_xlim(0, duration_sec / 3600)
        fig.text(.785, .288, "NREM SUMMARY", fontsize=9, weight="bold")
        fig.text(.785, .272, "Median · IQR (p75 − p25)", fontsize=8, color=MUTED)
        bin_sec = float(getattr(config, "PUBLICATION_METHODS_BIN_SEC", 300.0))
        specs = [
            ("RMSSD", "rmssd", t_prv, rmssd, .204, "ms"),
            ("SDNN", "sdnn", t_prv, prv_tv["sdnn_ms"], .153, "ms"),
            ("LF", "lf_fixed", prv_tv["spectral_t_sec"], prv_tv["lf_fixed"], .102, "ms²"),
            ("HF", "hf_fixed", prv_tv["spectral_t_sec"], prv_tv["hf_fixed"], .051, "ms²"),
        ]
        for metric, prefix, t, values, bottom, units in specs:
            ax = fig.add_axes([.075, bottom, .66, .041], sharex=ax_stage)
            tb, yb, _ = _bin_series_mean_ci(t, values, bin_sec=bin_sec, min_count=1)
            ax.plot(tb, np.ma.masked_invalid(yb), color=COLORS[metric], lw=1)
            add_nrem_references(ax, nrem, metric, color=COLORS[metric])
            p25, p75 = nrem.get(prefix + "_p25", np.nan), nrem.get(prefix + "_p75", np.nan)
            if np.isfinite(p25) and np.isfinite(p75):
                ax.axhspan(p25, p75, color=COLORS[metric], alpha=.10, zorder=0)
            if metric in {"LF", "HF"}:
                ax.set_yscale("log")
            ax.set_ylabel(f"{metric}\n[{units}]" + (" · log" if metric in {"LF", "HF"} else ""), fontsize=8.5)
            ax.set_xlim(0, duration_sec / 3600)
            ax.axvline(example.center_sec / 3600, color=MUTED, lw=.6, alpha=.6)
            _style(ax)
            if metric != "HF":
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel("Hours from recording start", fontsize=9)
            median = nrem.get(prefix + "_median", np.nan)
            iqr = nrem.get(prefix + "_iqr", np.nan)
            show = lambda value: f"{value:.1f}" if np.isfinite(value) else "unavailable"
            fig.text(.785, bottom + .026, f"{metric}   {show(median)} · {show(iqr)} {units}", fontsize=9, weight="bold", color=COLORS[metric])
            fig.text(.785, bottom + .011, f"p25–p75: {show(p25)}–{show(p75)} {units}", fontsize=8, color=MUTED)
        fig.text(.075, .016, f"{bin_sec / 60:g}-min display-bin means; gaps denote unavailable bins. Dotted: NREM median. Dashed + shading: NREM p25–p75. Vertical marker: example window center.", fontsize=7.5, color=MUTED)
        return fig


def _draw_case_comparison(fig, cases: tuple[Mapping[str, Any], Mapping[str, Any]]) -> None:
    """Both real nights in one panel group, with shared metric-wise y scales."""
    bin_sec = float(getattr(config, "PUBLICATION_METHODS_BIN_SEC", 300.0))
    shared_y = {}
    for column, case in enumerate(cases):
        left = .075 if column == 0 else .565
        width = .395
        night = case["overnight"]
        summary = case["nrem_summary"]
        label = case["source_edf"].split("_", 1)[0].lstrip("0")
        t = np.asarray(night["t_sec"], dtype=float)
        duration = float(t[-1] + 1 / float(config.PRV_TARGET_FS_HZ))
        fig.text(left, .292, f"Case {label}", fontsize=11, weight="bold", color=INK)
        fig.text(left + width, .292, f"{duration / 3600:.2f} h recorded", fontsize=8,
                 color=MUTED, ha="right")
        stage = fig.add_axes([left, .245, width, .034])
        aux = pd.DataFrame({
            config.AUX_CSV_TIME_SEC_COLUMN: night["stage_t_sec"],
            getattr(config, "AUX_CSV_STAGE_CODE_COLUMN", "stage_code"): night["stage_code"],
        })
        _hypnogram(stage, aux, duration)
        stage.set_xlim(0, duration / 3600)
        for metric, prefix, time_key, value_key, bottom, units in [
            ("RMSSD", "rmssd", "t_sec", "rmssd_ms", .195, "ms"),
            ("SDNN", "sdnn", "t_sec", "sdnn_ms", .145, "ms"),
            ("LF", "lf_fixed", "spectral_t_sec", "lf_ms2", .095, "ms²"),
            ("HF", "hf_fixed", "spectral_t_sec", "hf_ms2", .045, "ms²"),
        ]:
            ax = fig.add_axes([left, bottom, width, .035], sharex=stage,
                              sharey=shared_y.get(metric))
            shared_y.setdefault(metric, ax)
            tb, yb, _ = _bin_series_mean_ci(
                np.asarray(night[time_key], float), np.asarray(night[value_key], float),
                bin_sec=bin_sec, min_count=1,
            )
            ax.plot(tb, np.ma.masked_invalid(yb), color=COLORS[metric], lw=1)
            add_nrem_references(ax, summary, metric, color=COLORS[metric])
            p25, p75 = summary.get(prefix + "_p25"), summary.get(prefix + "_p75")
            if p25 is not None and p75 is not None:
                ax.axhspan(p25, p75, color=COLORS[metric], alpha=.10, zorder=0)
            if metric in {"LF", "HF"}:
                ax.set_yscale("log")
            ax.set_ylabel(f"{metric}\n[{units}]" + (" · log" if metric in {"LF", "HF"} else ""), fontsize=8)
            ax.set_xlim(0, duration / 3600)
            _style(ax)
            if metric != "HF":
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel("Hours from recording start", fontsize=8)
            median, iqr = summary.get(prefix + "_median"), summary.get(prefix + "_iqr")
            fmt = lambda value: f"{value:.1f}" if value is not None and np.isfinite(value) else "unavailable"
            fig.text(left, bottom + .038,
                     f"NREM median {fmt(median)} {units}   |   IQR {fmt(iqr)} {units}",
                     fontsize=8, color=COLORS[metric], weight="bold")
    fig.text(.075, .012,
             f"{bin_sec / 60:g}-min display-bin means; missing bins remain gaps. Dotted: NREM median. Dashed + shading: p25–p75. Each case retains its own recording duration.",
             fontsize=7.5, color=MUTED)
