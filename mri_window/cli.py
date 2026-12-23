import argparse
import json
import sys

from . import dicom
from .core import OPERATORS, WindowError, check_selection, conditions, is_usable, predict


def _parser():
    parser = argparse.ArgumentParser(
        prog="mri-window", description="Predict the optimal window level (WL) and width (WW) of MR images."
    )
    commands = parser.add_subparsers(dest="command", required=True)

    p = commands.add_parser("list", help="show the available imaging conditions")
    p.add_argument("text", nargs="?", default="", help="only show names containing this text, e.g. head")

    p = commands.add_parser("predict", help="predict WL and WW for one DICOM series")
    p.add_argument("path", nargs="+", help="folder of a series (recommended), or DICOM files")
    p.add_argument("-c", "--condition", required=True, help="imaging condition, see 'mri-window list'")
    p.add_argument("-p", "--operator", type=int, choices=OPERATORS, help="MRI operator (default: show all three)")
    p.add_argument("-o", "--output", metavar="FOLDER", help="save DICOM copies with the new window here")
    p.add_argument("--json", action="store_true", help="print JSON")
    return parser


def _list(args):
    names = [name for name in conditions() if args.text.lower() in name]
    if not names:
        raise WindowError(f"No imaging condition contains '{args.text}'.")
    for name in names:
        unusable = [str(o) for o in OPERATORS if not is_usable(name, o)]
        print(name + (f"  (not available for operator {', '.join(unusable)})" if unusable else ""))


def _predict(args):
    if args.output and args.operator is None:
        raise WindowError("Choose whose window to save with --operator 1, 2 or 3.")
    operators = OPERATORS if args.operator is None else (args.operator,)

    # Check the selection before reading a possibly large series.
    usable, problems = [], []
    for operator in operators:
        try:
            check_selection(args.condition, operator)
            usable.append(operator)
        except WindowError as error:
            problems.append(error)
    if not usable:
        raise problems[0]
    for problem in problems:
        print(f"Skipped: {problem}", file=sys.stderr)

    series = dicom.read_series(args.path)
    volume = dicom.load_volume(series)
    windows = {operator: predict(volume, args.condition, operator) for operator in usable}

    if args.output:
        dicom.save_series(series, windows[args.operator], args.output)
        print(f"Saved {len(series)} image(s) to {args.output}", file=sys.stderr)

    if args.json:
        rows = [{"condition": args.condition, "operator": o, **w._asdict()} for o, w in windows.items()]
        print(json.dumps(rows, indent=2))
    else:
        print(f"{args.condition} ({len(series)} image(s))")
        print(f"{'operator':>8}  {'WL':>10}  {'WW':>10}")
        for operator, window in windows.items():
            print(f"{operator:>8}  {window.level:>10.5g}  {window.width:>10.5g}")


def main(argv=None):
    args = _parser().parse_args(argv)
    try:
        _list(args) if args.command == "list" else _predict(args)
    except (WindowError, OSError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
