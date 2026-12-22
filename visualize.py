#!/usr/bin/env python3
"""Render pictures of MWDROP / MobyWat results: predicted vs. reference waters."""
import argparse
import sys
from pathlib import Path

from mobywat_files import LISTS, InputError, load_result


def image_count(text):
    value = int(text)
    if not 1 <= value <= 30:
        raise argparse.ArgumentTypeError("must be between 1 and 30")
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path,
                        help="MWDROP output folder of one macromolecule, e.g. .../output/4U5M")
    parser.add_argument("--list", choices=(*LISTS, "all"), default="IDa",
                        help="MobyWat match list to draw (default: %(default)s)")
    parser.add_argument("--count", type=image_count, default=12,
                        help="pictures per list, spread over 360 degrees, 1-30 "
                             "(default: %(default)s, i.e. every 30 degrees)")
    parser.add_argument("--out", type=Path, help="output folder (default: <path>/renders)")
    parser.add_argument("--no-caption", dest="caption", action="store_false",
                        help="leave out the legend and result line at the bottom")
    args = parser.parse_args()
    out_dir = args.out or args.path / "renders"

    try:
        # Read everything first, so bad input fails before any rendering.
        results = [load_result(args.path, name)
                   for name in (LISTS if args.list == "all" else (args.list,))]
        from render import render  # PyMOL is slow to import
        for result in results:
            print(f"{result.name} {result.list_name}: {len(result.pairs)} matched pairs, "
                  f"SR {result.success_rate:.1f} %")
            print(f"  run:       {result.run_dir}\n  structure: {result.structure}", flush=True)
            for file, shown in render(result, out_dir, args.count, args.caption):
                print(f"  {file}  ({shown} pairs visible)", flush=True)
    except (InputError, OSError, ValueError) as error:
        sys.exit(f"ERROR: {error}")


if __name__ == "__main__":
    main()
