"""Journal-sized, single-case methods figure: 180 x 210 mm at final size."""
from __future__ import annotations

from typing import Any, Mapping

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle
import numpy as np
import pandas as pd
from scipy.signal import butter, sosfiltfilt

from .. import config
from .methods_data import MethodsExample
from .nrem_reference import add_nrem_references
from .prv_plot_utils import _bin_series_mean_ci
from .publication_methods import COLORS, INK, MUTED, _arrow, _hypnogram, _style


def _compact_style(ax) -> None:
    _style(ax)
    ax.tick_params(labelsize=7, length=2, pad=2)
    ax.xaxis.label.set_fontsize(7)
    ax.yaxis.label.set_fontsize(7)
    ax.xaxis.get_offset_text().set_fontsize(7)
    ax.yaxis.get_offset_text().set_fontsize(7)


def rmssd_geometry(example: MethodsExample) -> tuple[np.ndarray, np.ndarray, float]:
    """Six chronological real intervals; square areas use a common linear scale."""
    i = max(0, int(np.searchsorted(example.time_pr_t_sec, example.center_sec)) - 3)
    values = example.time_pr_ms[i:i + 6]
    differences = np.diff(values)
    return values, differences, float(np.sqrt(np.mean(differences ** 2)))


def _difference_squares(ax, mean_ax, differences: np.ndarray, rms: float) -> None:
    """Align square centers with interval-pair midpoints; mean is independent."""
    maximum = max(float(np.max(np.abs(differences))), rms, 1.)
    scale = .65 / maximum
    fig_width, fig_height = ax.figure.get_size_inches()
    x_inches = ax.get_position().width * fig_width / np.diff(ax.get_xlim())[0]
    height_units = ax.get_position().height * fig_height / x_inches
    ax.set_ylim(-.15, height_units - .15)
    for j, value in enumerate(differences):
        side = abs(float(value)) * scale
        center = j + 1.5
        if abs(value) > 1e-6:
            ax.add_patch(Rectangle((center - side / 2, 0), side, side,
                                  facecolor=COLORS["RMSSD"], alpha=.35, edgecolor=COLORS["RMSSD"]))
        else:
            ax.plot(center, 0, ".", color=COLORS["RMSSD"], ms=2)
    mean_width = mean_ax.get_position().width * fig_width / x_inches
    mean_ax.set_xlim(0, mean_width)
    mean_ax.set_ylim(ax.get_ylim())
    side = rms * scale
    x = (mean_width - side) / 2
    mean_ax.add_patch(Rectangle((x, 0), side, side, facecolor=COLORS["LF"], alpha=.3, edgecolor=COLORS["LF"]))
    y = -.09
    mean_ax.plot([x, x + side], [y, y], color=COLORS["LF"], lw=.7)
    for edge in [x, x + side]:
        mean_ax.plot([edge, edge], [y - .03, y + .03], color=COLORS["LF"], lw=.7)
    ax.set_axis_off()
    mean_ax.set_axis_off()


def _plot_connected_display(ax, t_sec, values, color: str) -> None:
    """Keep missing estimates missing; dotted segments only connect display bins."""
    tb, yb, _ = _bin_series_mean_ci(np.asarray(t_sec, float), np.asarray(values, float),
                                  bin_sec=float(config.PUBLICATION_METHODS_BIN_SEC), min_count=1)
    good = np.isfinite(yb)
    ax.plot(tb[good], yb[good], color=color, lw=.7, ls=":", label="Display-only gap connectors")
    ax.plot(tb, np.ma.masked_invalid(yb), color=color, lw=.85, label="Valid full-night estimates")


def build_compact_methods_figure(
    example: MethodsExample,
    bundle: Mapping[str, Any],
) -> plt.Figure:
    """Use the same real example and native night data, with concise annotations."""
    case = bundle["source_edf"].split("_", 1)[0].lstrip("0")
    with plt.rc_context({
        "font.family": "DejaVu Sans", "font.size": 7,
        "axes.labelsize": 7, "axes.titlesize": 8,
        "text.color": INK, "axes.titlecolor": INK,
        "pdf.fonttype": 42, "svg.fonttype": "none",
    }):
        fig = plt.figure(figsize=(180 / 25.4, 210 / 25.4), facecolor="white")
        fig.text(.065, .972, "From arterial pulses to overnight variability", fontsize=12, weight="bold")
        fig.text(.065, .949, f"Real-recording methods illustration  |  Case {case}", fontsize=8, color=MUTED)

        fig.text(.065, .918, "A  Measure pulse intervals and assess quality", fontsize=9, weight="bold")
        ax_pat = fig.add_axes([.105, .790, .265, .091])
        ax_pr = fig.add_axes([.445, .790, .245, .091])
        ax_qc = fig.add_axes([.765, .763, .205, .134])
        start = example.center_sec - 3
        stop = start + 6
        sample = (example.waveform_t_sec >= start) & (example.waveform_t_sec < stop)
        peaks = (example.peak_t_sec >= start) & (example.peak_t_sec < stop)
        intervals = (example.interval_t_sec >= start) & (example.interval_t_sec < stop)
        ax_pat.plot(example.waveform_t_sec[sample] - start, example.waveform_raw[sample], color="#B6C1CA", lw=.6)
        ax_pat.plot(example.waveform_t_sec[sample] - start, example.waveform_filtered[sample], color=INK, lw=.8)
        ax_pat.scatter(example.peak_t_sec[peaks] - start, example.peak_y[peaks], color=COLORS["LF"], s=9, zorder=4)
        ax_pat.set_title("PAT + detected peaks", loc="left", pad=5, fontsize=7.5)
        ax_pat.set_ylabel("PAT [a.u.]")
        ax_pat.set_xlabel("Time [s]", labelpad=1)
        ax_pat.set_xlim(0, 6)
        ax_pat.set_xticks([0, 3, 6])
        local_t = example.peak_t_sec[peaks] - start
        if local_t.size >= 3:
            x0, x1 = local_t[1:3]
            low, high = ax_pat.get_ylim()
            y = high + .1 * (high - low)
            ax_pat.annotate("", (x0, y), (x1, y), arrowprops={"arrowstyle": "<->", "lw": .7, "color": COLORS["LF"]})
            ax_pat.text((x0 + x1) / 2, y, f"{(x1 - x0) * 1000:.0f} ms", ha="center", va="bottom", fontsize=7, color=COLORS["LF"])
            ax_pat.set_ylim(low, high + .55 * (high - low))
        ax_pr.plot(example.interval_t_sec[intervals] - start, example.interval_ms[intervals], ".-", color=COLORS["RMSSD"], lw=.8, ms=4)
        local_values = example.interval_ms[intervals]
        local_times = example.interval_t_sec[intervals] - start
        changed = np.flatnonzero(np.abs(np.diff(local_values)) >= .5)
        if changed.size:
            j = int(changed[0])
            x = (local_times[j] + local_times[j + 1]) / 2
            ax_pr.annotate("", (x, local_values[j]), (x, local_values[j + 1]),
                           arrowprops={"arrowstyle": "<->", "lw": .8, "color": COLORS["LF"]})
            ax_pr.text(x + .15, np.mean(local_values[j:j + 2]), "Δ", color=COLORS["LF"], fontsize=7)
        rejected = intervals & ~example.interval_kept
        if np.any(rejected):
            ax_pr.scatter(example.interval_t_sec[rejected] - start, example.interval_ms[rejected], color=COLORS["LF"], marker="x", s=15)
        ax_pr.set_title("Pulse intervals [ms]", loc="left", pad=5, fontsize=7.5)
        ax_pr.set_xlabel("Same excerpt [s]", labelpad=1)
        ax_pr.set_xlim(0, 6)
        ax_pr.set_xticks([0, 3, 6])
        for ax in [ax_pat, ax_pr]:
            _compact_style(ax)
        _arrow(fig, (.382, .839), (.415, .839))
        _arrow(fig, (.704, .839), (.747, .839))
        ax_qc.set_axis_off()
        ax_qc.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=.025", transform=ax_qc.transAxes,
                                      facecolor="#F0F5F8", edgecolor="#DDE5EB", clip_on=False))
        settings = bundle.get("settings", vars(config))
        ax_qc.text(.04, .90, "Analysis quality checks", fontsize=7.5, weight="bold")
        qc = (
            f"Intervals {settings['HR_MIN_PR_SEC']:g}–{settings['HR_MAX_PR_SEC']:g} s\n"
            f">{100 * settings['HR_PR_OUTLIER_REL_THR']:g}% from {settings['HR_PR_MEDFILT_KERNEL']}-beat median\n"
            f"Adjacent jumps >{100 * settings['HR_PR_JUMP_REL_THR']:g}%\n"
            "Gaps / short–long pairs\n"
            f"Runs ≥{settings['HR_PR_MIN_GOOD_RUN']} good intervals\n"
            f"Apnea/hypopnea: −{settings['PRV_EXCLUSION_PRE_SEC']:g}/+{settings['PRV_EXCLUSION_POST_SEC']:g} s\n"
            "Event-linked desaturations"
        )
        ax_qc.text(.04, .78, qc, fontsize=7, linespacing=1.25, va="top", color=MUTED)

        fig.text(.065, .724, "B  Understand what variability measures", fontsize=9, weight="bold")
        fig.text(.105, .691, "TIME DOMAIN", fontsize=7.5, weight="bold", color=COLORS["RMSSD"])
        fig.text(.71, .691, "FREQUENCY DOMAIN", fontsize=7.5, weight="bold", color=COLORS["LF"])
        fig.add_artist(Line2D([.105, .63], [.682, .682], transform=fig.transFigure,
                              color=COLORS["RMSSD"], lw=.6, alpha=.5))
        fig.add_artist(Line2D([.71, .97], [.682, .682], transform=fig.transFigure,
                              color=COLORS["LF"], lw=.6, alpha=.5))
        fig.text(.105, .665, "RMSSD", fontsize=8, weight="bold", color=COLORS["RMSSD"])
        fig.text(.105, .647, "1  Successive differences, Δ", fontsize=7)
        fig.text(.445, .665, "SDNN", fontsize=8, weight="bold", color=COLORS["SDNN"])
        fig.text(.445, .647, "Spread around the mean", fontsize=7)
        fig.text(.71, .665, "Interval rhythms → spectrum", fontsize=7.5, weight="bold")
        ax_diff = fig.add_axes([.105, .570, .245, .060])
        ax_sdnn = fig.add_axes([.445, .535, .185, .089])
        ax_rhythms = fig.add_axes([.71, .600, .26, .044])
        ax_psd = fig.add_axes([.71, .495, .26, .060])
        values, differences, excerpt_rms = rmssd_geometry(example)
        ax_diff.plot(np.arange(values.size) + 1, values, ".-", lw=.8, ms=4, color=COLORS["RMSSD"])
        nonzero = np.flatnonzero(np.abs(np.diff(values)) >= .5)
        if nonzero.size:
            j = int(nonzero[0])
            ax_diff.annotate("", (j + 1.5, values[j]), (j + 1.5, values[j + 1]),
                             arrowprops={"arrowstyle": "<->", "lw": .8, "color": COLORS["LF"]})
        ax_diff.set_xlabel("Interval number", labelpad=1)
        ax_diff.set_ylabel("Interval [ms]", labelpad=2)
        ax_diff.set_xticks([1, 3, 6])
        ax_diff.set_xlim(.75, 6.25)
        fig.text(.105, .528, "2  Square each Δ", fontsize=7)
        fig.text(.355, .528, "3  Mean", fontsize=7)
        ax_squares = fig.add_axes([.105, .488, .245, .036], sharex=ax_diff)
        ax_mean_square = fig.add_axes([.365, .488, .045, .036])
        _difference_squares(ax_squares, ax_mean_square, differences, excerpt_rms)
        fig.text(.105, .471, f"4  Side = √mean(Δ²) = {excerpt_rms:.1f} ms*", fontsize=7, color=COLORS["RMSSD"])
        fig.text(.105, .455, f"*Excerpt; full-window RMSSD {example.rmssd_ms:.1f} ms", fontsize=7, color=MUTED)
        x = (example.time_pr_t_sec - (example.center_sec - example.time_window_sec / 2)) / 60
        mean = float(np.mean(example.time_pr_ms))
        ax_sdnn.axhspan(mean - example.sdnn_ms, mean + example.sdnn_ms, color=COLORS["SDNN"], alpha=.13)
        ax_sdnn.axhline(mean, color=COLORS["SDNN"], ls="--", lw=.7)
        ax_sdnn.plot(x, example.time_pr_ms, color=COLORS["SDNN"], lw=.6)
        ax_sdnn.set_xlim(0, example.time_window_sec / 60)
        ax_sdnn.set_xlabel("Window time [min]", labelpad=1)
        ax_sdnn.set_ylabel("Interval [ms]", labelpad=2)
        ax_sdnn.set_xticks([0, example.time_window_sec / 60])
        # Same interpolated tachogram used for Welch; LF overlay is illustrative,
        # not the estimator of band power. No synthetic oscillations are added.
        fs = float(settings.get("PRV_TACHO_RESAMPLE_HZ", config.PRV_TACHO_RESAMPLE_HZ))
        grid = np.arange(example.spectral_pr_t_sec[0], example.spectral_pr_t_sec[-1], 1 / fs)
        tachogram = np.interp(grid, example.spectral_pr_t_sec, example.spectral_pr_ms)
        slow = sosfiltfilt(butter(2, [.04, .15], btype="bandpass", fs=fs, output="sos"), tachogram - np.mean(tachogram))
        relative = grid - (example.center_sec - example.spectral_window_sec / 2)
        ax_rhythms.plot(relative, tachogram, color=INK, lw=.6)
        ax_rhythms.plot(relative, np.mean(tachogram) + slow, color=COLORS["LF"], lw=.8)
        ax_rhythms.set_xlim(0, example.spectral_window_sec)
        ax_rhythms.set_xticks([0, example.spectral_window_sec / 2, example.spectral_window_sec])
        ax_rhythms.set_ylabel("Interval [ms]", labelpad=1)
        ax_rhythms.set_xlabel("Time [s] · orange: LF component", labelpad=1)
        f, power = example.frequency_hz, example.density_ms2_per_hz
        displayed = (f >= .04) & (f < .4)
        ax_psd.plot(f[displayed], power[displayed], color=INK, lw=.8)
        for metric, low, high in [("LF", .04, .15), ("HF", .15, .40)]:
            band = (f >= low) & (f < high)
            ax_psd.fill_between(f[band], power[band], color=COLORS[metric], alpha=.4)
            ax_psd.text((low + high) / 2, .88, metric, transform=ax_psd.get_xaxis_transform(), ha="center",
                        fontsize=7, color=COLORS[metric], weight="bold")
        ax_psd.set_xlim(.04, .40)
        ax_psd.set_ylim(bottom=0, top=float(np.max(power[displayed])) * 1.3)
        ax_psd.set_xticks([.04, .15, .40])
        ax_psd.set_xlabel("Frequency [Hz]", labelpad=1)
        ax_psd.set_ylabel("PSD [ms²/Hz]", labelpad=2)
        ax_psd.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        for ax in [ax_diff, ax_sdnn, ax_psd, ax_rhythms]:
            _compact_style(ax)
        fig.text(.445, .484, f"SDNN = {example.sdnn_ms:.1f} ms", fontsize=7, color=COLORS["SDNN"])
        fig.text(.445, .455, f"{example.time_window_sec / 60:g}-min time-domain windows", fontsize=7, color=MUTED)
        fig.text(.71, .455, f"Band areas: LF {example.lf_ms2:.0f} · HF {example.hf_ms2:.0f} ms²", fontsize=7)

        fig.text(.065, .435, "C  Follow variability through the night", fontsize=9, weight="bold")
        fig.legend(handles=[
            Line2D([], [], color=MUTED, ls=":", lw=1, label="NREM median"),
            Line2D([], [], color=MUTED, ls="--", lw=1, label="NREM p25 / p75"),
            Patch(facecolor="#D9E3EA", edgecolor="none", label="NREM IQR"),
        ], loc="center left", bbox_to_anchor=(.10, .409), ncol=3, fontsize=7,
                   frameon=False, handlelength=1.6, columnspacing=1.1, borderaxespad=0)
        night, summary = bundle["overnight"], bundle["nrem_summary"]
        display = bundle.get("overnight_display", night)
        t = np.asarray(night["t_sec"], float)
        duration = float(t[-1] + 1 / float(config.PRV_TARGET_FS_HZ))
        aux = pd.DataFrame({config.AUX_CSV_TIME_SEC_COLUMN: night["stage_t_sec"],
                            getattr(config, "AUX_CSV_STAGE_CODE_COLUMN", "stage_code"): night["stage_code"]})
        stage = fig.add_axes([.12, .352, .64, .047])
        _hypnogram(stage, aux, duration)
        _compact_style(stage)
        stage.set_ylabel("Sleep stage", fontsize=7, labelpad=2)
        stage.set_xlim(0, duration / 3600)
        for collection in stage.collections:
            collection.set_linewidth(1.6)
        fig.text(.85, .389, "NREM: light + deep", fontsize=7.5, weight="bold", ha="center")
        fig.text(.85, .373, "Median | IQR", fontsize=7, color=MUTED, ha="center")
        fig.text(.85, .357, "IQR = central 50%", fontsize=7, color=MUTED, ha="center")
        for metric, prefix, time_key, value_key, bottom, units in [
            ("RMSSD", "rmssd", "t_sec", "rmssd_ms", .282, "ms"),
            ("SDNN", "sdnn", "t_sec", "sdnn_ms", .211, "ms"),
            ("LF", "lf_fixed", "spectral_t_sec", "lf_ms2", .140, "ms²"),
            ("HF", "hf_fixed", "spectral_t_sec", "hf_ms2", .069, "ms²"),
        ]:
            ax = fig.add_axes([.12, bottom, .64, .055], sharex=stage)
            _plot_connected_display(ax, display[time_key], display[value_key], COLORS[metric])
            add_nrem_references(ax, summary, metric, color=COLORS[metric])
            for line in ax.lines:
                if " NREM " in line.get_label():
                    line.set_linewidth(.7)
            p25, p75 = summary.get(prefix + "_p25"), summary.get(prefix + "_p75")
            if p25 is not None and p75 is not None:
                ax.axhspan(p25, p75, color=COLORS[metric], alpha=.10, zorder=0)
            if metric in {"LF", "HF"}:
                ax.set_yscale("log")
            ax.set_ylabel(f"{metric}\n[{units}]" + (" · log" if metric in {"LF", "HF"} else ""), fontsize=7, labelpad=3)
            _compact_style(ax)
            ax.set_xlim(0, duration / 3600)
            if metric != "HF":
                ax.tick_params(labelbottom=False)
            else:
                ax.set_xlabel("Hours from recording start", labelpad=2)
            fmt = lambda value: f"{value:.1f}" if value is not None and np.isfinite(value) else "—"
            median, iqr = summary.get(prefix + "_median"), summary.get(prefix + "_iqr")
            fig.text(.85, bottom + .025, f"{fmt(median)} | {fmt(iqr)}", fontsize=7.5,
                     color=COLORS[metric], ha="center", va="center", weight="bold")
            fig.text(.85, bottom + .009, units, fontsize=7, color=MUTED, ha="center", va="center")
        fig.text(.12, .019, "Traces: all stages, before event exclusions. NREM references: event-clean; dotted bridges: display only.",
                 fontsize=7, color=MUTED)
        return fig
