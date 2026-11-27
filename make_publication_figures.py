"""Run directly in the IDE to create the selected real-case methods figures."""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from pat_toolbox import config, io_edf
from pat_toolbox.context import RecordingContext
from pat_toolbox.publication_methods_export import export_combined_methods, export_compact_methods, export_publication_methods, refresh_compact_bundle
from pat_toolbox.workflow_steps_load import filter_pat, load_aux_csv, load_pat
from pat_toolbox.workflow_steps_metrics import compute_prv_step, compute_sleep_combo_summaries_step


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", nargs="+", default=list(config.PUBLICATION_METHODS_CASE_IDS))
    parser.add_argument("--from-bundles", nargs=2, type=Path, help="Compose two existing methods JSON bundles without recalculating recordings")
    parser.add_argument("--compact-from-bundle", type=Path, help="Create a 180 x 210 mm single-case figure from saved real data")
    parser.add_argument("--revise-compact-from-bundle", type=Path, help="Verify sources and add full-night display data to an existing bundle before rendering")
    parser.add_argument("--output-folder", type=Path, help="Destination for revised compact artwork and its source bundle")
    args = parser.parse_args()
    if args.revise_compact_from_bundle:
        bundle_path = refresh_compact_bundle(args.revise_compact_from_bundle, output_folder=args.output_folder)
        files = export_compact_methods(bundle_path)
        print("Revised compact journal figure:", files["png"])
        print("Reference verification:", files["json"])
        return
    if args.compact_from_bundle:
        files = export_compact_methods(args.compact_from_bundle, output_folder=args.output_folder)
        print("Compact journal figure:", files["pdf"])
        return
    if args.from_bundles:
        files = export_combined_methods(args.from_bundles, output_folder=args.from_bundles[0].parent)
        print("Integrated figure:", files["png"])
        return
    wanted = {str(case).lstrip("0") for case in args.cases}
    recordings = [path for path in io_edf.list_edf_files(config.EDF_FOLDER)
                  if path.stem.split("_", 1)[0].lstrip("0") in wanted]
    found = {path.stem.split("_", 1)[0].lstrip("0") for path in recordings}
    if wanted - found:
        raise SystemExit(f"Cases not found in EDF_FOLDER: {sorted(wanted - found)}")
    bundles = []
    for path in recordings:
        print(f"Creating real-data methods figure for {path.stem}")
        ctx = RecordingContext(path)
        load_pat(ctx)
        filter_pat(ctx)
        load_aux_csv(ctx)
        compute_sleep_combo_summaries_step(ctx)
        compute_prv_step(ctx)
        files = export_publication_methods(ctx)
        bundles.append(files["json"])
        for extension, output in files.items():
            print(f"  {extension}: {output}")
        if path.stem.split("_", 1)[0].lstrip("0") == str(config.PUBLICATION_COMPACT_CASE_ID).lstrip("0"):
            compact = export_compact_methods(files["json"])
            print("Compact journal figure:", compact["pdf"])
    if len(bundles) == 2:
        files = export_combined_methods(bundles)
        print("Integrated figure:", files["png"])


if __name__ == "__main__":
    main()
