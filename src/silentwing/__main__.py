"""Evaluate a sequence, summarize background observations or verify a report."""

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from .protocol import VERSION, evaluate, summarize, verify


def _unique(items):
    obj = dict(items)
    if len(obj) != len(items):
        raise ValueError("duplicate JSON key")
    return obj


def _brief(report):
    result = report["result"]
    lo, hi = result["finite"]
    finite = f"finite=[{lo:.6f}, {hi:.6f}]"
    if "decision" in result:
        return f"{result['decision']}  {finite}  target={report['request']['target']}"
    l, u = result["limit"]
    return f"worst_case_gap  {finite}  limit=[{l:.6f}, {u:.6f}]"


def main():
    parser = argparse.ArgumentParser(
        prog="silentwing",
        description="Bound full-sequence detection error or compare observation designs.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples
  silentwing evaluate examples/pass.json --brief --out pass.report.json
  silentwing verify pass.report.json
  silentwing evaluate examples/background.json --background examples/synthetic.csv
  silentwing summarize examples/partial.json --background examples/partial.csv
""",
    )
    parser.add_argument("--version", action="version", version=VERSION)
    parser.add_argument("action", choices=["evaluate", "verify", "summarize"])
    parser.add_argument("file", type=Path, help="request or report JSON")
    parser.add_argument(
        "--background",
        type=Path,
        help="headerless H0 CSV, partial rows start with the omitted slot IDs",
    )
    parser.add_argument("--out", type=Path, help="new report file, must not exist")
    parser.add_argument(
        "--brief",
        action="store_true",
        help="print a one-line evaluation, keeping the full JSON in --out if given",
    )
    args = parser.parse_args()
    if args.brief and args.action != "evaluate":
        parser.error("--brief requires evaluate")
    try:
        payload = json.loads(args.file.read_text(encoding="utf-8"), object_pairs_hook=_unique)
        y = None
        if args.background is not None:
            y = np.loadtxt(args.background, delimiter=",", comments=None, ndmin=2)
        if args.action == "verify":
            if args.out:
                parser.error("verify does not take --out")
            if not verify(payload, y):
                print("report mismatch", file=sys.stderr)
                return 1
            print("verified", payload["sha256"])
            return 0
        value = summarize(payload, y) if args.action == "summarize" else evaluate(payload, y)
        output = json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n"
        if args.out:
            with args.out.open("x", encoding="utf-8") as stream:
                stream.write(output)
        if args.brief:
            print(_brief(value))
        elif not args.out:
            sys.stdout.write(output)
        return 0
    except (ArithmeticError, OSError, ValueError, KeyError, TypeError) as exc:
        print(f"silentwing: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
