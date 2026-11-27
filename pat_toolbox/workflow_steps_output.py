from __future__ import annotations

from . import config, features, paths, plotting
from .context import RecordingContext
from .io_aux_csv import save_sleep_timing_to_csv
from .metrics import hr as hr_metrics
from .metrics import prv as prv_metrics


def build_publication_methods_step(ctx: RecordingContext) -> None:
    ctx.publication_methods_paths = None
    if not getattr(config, "EXPORT_PUBLICATION_METHODS", False):
        return
    cases = {str(case).lstrip("0") for case in getattr(config, "PUBLICATION_METHODS_CASE_IDS", ())}
    if cases and ctx.edf_base.split("_", 1)[0].lstrip("0") not in cases:
        return
    if not features.is_enabled("prv"):
        return
    from .publication_methods_export import export_compact_methods, export_publication_methods

    try:
        ctx.publication_methods_paths = export_publication_methods(ctx)
        print(f"  Saved publication methods bundle to: {ctx.publication_methods_paths['pdf']}")
        if ctx.edf_base.split("_", 1)[0].lstrip("0") == str(config.PUBLICATION_COMPACT_CASE_ID).lstrip("0"):
            compact = export_compact_methods(ctx.publication_methods_paths["json"])
            ctx.publication_methods_paths.update({"compact_" + key: value for key, value in compact.items()})
            print(f"  Saved compact journal figure to: {compact['pdf']}")
    except Exception as exc:
        print(f"  WARNING: could not create methods figure for {ctx.edf_path.name}: {exc}")


def build_pdf_step(ctx: RecordingContext) -> None:
    if not features.is_enabled("report_pdf"):
        ctx.pdf_path = None
        return
    assert ctx.view_pat is not None and ctx.view_pat_filt is not None and ctx.sfreq is not None
    out_folder = paths.get_output_folder()
    suffix = "_multi_sleep_summary" if getattr(ctx, "sleep_combo_summaries", None) else (config.sleep_stage_suffix() if getattr(config, "ENABLE_SLEEP_STAGE_MASKING", False) else "")
    feature_parts = ["VIEW_PAT", *features.enabled_feature_parts(("hr", "prv"))]
    pdf_name = f"{ctx.edf_base}__{'_'.join(feature_parts)}_{config.SEGMENT_MINUTES}min_overlay{suffix}.pdf"
    ctx.pdf_path = out_folder / pdf_name
    plotting.plot_pat_and_hr_segments_to_pdf(
        signal_raw=ctx.view_pat,
        signal_filt=ctx.view_pat_filt,
        sfreq=ctx.sfreq,
        pdf_path=ctx.pdf_path,
        segment_minutes=config.SEGMENT_MINUTES,
        title_prefix=ctx.edf_base,
        channel_name=config.VIEW_PAT_CHANNEL_NAME,
        t_hr_calc=ctx.t_hr_calc,
        hr_calc=ctx.hr_calc,
        t_hr_edf=None,
        hr_edf=None,
        t_hr_calc_raw=ctx.t_hr_calc,
        hr_calc_raw=getattr(ctx, "hr_calc_raw", None),
        t_hr_edf_raw=None,
        hr_edf_raw=None,
        t_prv=ctx.t_prv,
        prv_rmssd=ctx.prv_rmssd_clean,
        prv_rmssd_raw=ctx.prv_rmssd_raw,
        prv_tv=ctx.prv_tv,
        pearson_r=None,
        spear_rho=None,
        rmse=None,
        prv_summary=ctx.prv_summary,
        aux_df=ctx.aux_df,
        sleep_combo_summaries=getattr(ctx, "sleep_combo_summaries", None),
        prv_mask_info=getattr(ctx, "prv_mask_info", None),
        prv_midpoint_halves=getattr(ctx, "prv_midpoint_halves", None),
    )
    print(f"  Saved feature report to: {ctx.pdf_path}")


def export_feature_csvs_step(ctx: RecordingContext) -> None:
    if features.is_enabled("hr") and ctx.t_hr_calc is not None and ctx.hr_calc is not None:
        try:
            ctx.hr_csv_path = hr_metrics.save_hr_series_to_csv(ctx.edf_path, ctx.t_hr_calc, ctx.hr_calc)
        except Exception as e:
            print(f"  WARNING: could not save HR CSV for {ctx.edf_path.name}: {e}")

    if features.is_enabled("prv") and ctx.t_prv is not None and ctx.prv_rmssd_clean is not None:
        try:
            ctx.prv_csv_path = prv_metrics.save_prv_bundle_to_csv(ctx.edf_path, ctx.t_prv, ctx.prv_rmssd_clean, rmssd_raw=ctx.prv_rmssd_raw, prv_tv=ctx.prv_tv)
        except Exception as e:
            print(f"  WARNING: could not save PRV CSV for {ctx.edf_path.name}: {e}")
        try:
            if ctx.prv_mask_info is not None:
                ctx.prv_mask_csv_path = prv_metrics.save_prv_mask_to_csv(ctx.edf_path, ctx.t_prv, ctx.prv_mask_info)
        except Exception as e:
            print(f"  WARNING: could not save PRV mask CSV for {ctx.edf_path.name}: {e}")

    if ctx.aux_df is not None:
        try:
            ctx.sleep_timing_csv_path = save_sleep_timing_to_csv(ctx.edf_path, ctx.aux_df)
        except Exception as e:
            print(f"  WARNING: could not save sleep timing CSV for {ctx.edf_path.name}: {e}")


def build_peaks_debug_pdf_step(ctx: RecordingContext) -> None:
    if not features.is_enabled("peaks_debug_pdf"):
        return
    try:
        pdf_path = hr_metrics.create_peaks_debug_pdf_for_edf(ctx.edf_path)
        try:
            ctx.peaks_pdf_path = pdf_path
        except Exception:
            pass
    except Exception as e:
        print(f"  WARNING: could not create peaks debug PDF for {ctx.edf_path.name}: {e}")


def build_publication_prv_png_step(ctx: RecordingContext) -> None:
    if not bool(getattr(config, "EXPORT_PUBLICATION_PRV_PNG", False)):
        ctx.publication_prv_png_path = None
        return
    if ctx.view_pat is None or ctx.view_pat_filt is None or ctx.sfreq is None:
        ctx.publication_prv_png_path = None
        return
    try:
        ctx.publication_prv_png_path = plotting.save_publication_prv_png(
            edf_base=ctx.edf_base,
            signal_raw=ctx.view_pat,
            signal_filt=ctx.view_pat_filt,
            sfreq=ctx.sfreq,
            t_hr=ctx.t_hr_calc,
            hr=ctx.hr_calc,
            t_prv=ctx.t_prv,
            prv_rmssd=ctx.prv_rmssd_clean,
            prv_tv=ctx.prv_tv,
            aux_df=ctx.aux_df,
            prv_mask_info=ctx.prv_mask_info,
            sleep_combo_summaries=ctx.sleep_combo_summaries,
        )
        if ctx.publication_prv_png_path is not None:
            print(f"  Saved publication PRV PNG to: {ctx.publication_prv_png_path}")
        else:
            segment_min = float(getattr(config, "PUBLICATION_PRV_SEGMENT_MIN_SEC", 600.0)) / 60.0
            print(f"  WARNING: no valid {segment_min:g} min NREM segment found for publication PNG in {ctx.edf_path.name}")
    except Exception as e:
        ctx.publication_prv_png_path = None
        print(f"  WARNING: could not create publication PRV PNG for {ctx.edf_path.name}: {e}")


def append_summary_step(ctx: RecordingContext) -> None:
    if not features.summary_requested():
        return
    hr_metrics.append_hr_prv_summary(
        ctx.edf_path,
        ctx.prv_summary,
        t_hr=ctx.t_hr_calc,
        hr_calc=ctx.hr_calc,
        t_prv=ctx.t_prv,
        prv_clean=ctx.prv_rmssd_clean,
        prv_raw=ctx.prv_rmssd_raw,
        prv_tv=ctx.prv_tv,
        prv_mask_info=ctx.prv_mask_info,
        prv_midpoint_halves=getattr(ctx, "prv_midpoint_halves", None),
        aux_df=ctx.aux_df,
        sleep_combo_summaries=getattr(ctx, "sleep_combo_summaries", None),
    )
