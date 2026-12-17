#!/usr/bin/env python3
"""Check the difference between two golden outputs against an intended-diffs TSV.

Usage:
    python tools/g0_intended_diffs_check.py --tsv docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv \
        --base <dir> --new <dir> [--cases g1,g2,...]

<dir> holds results_golden_gN directories. Source: reports 759, 769, 771 (ROADMAP item 12).

TSV columns: case, file, line, kind, before, after, source. Lines starting with '#' and
the header line are skipped. kind=line rows name one line (1-based) of summary.txt or
summary.json; the base line must equal `before` and the new line must equal `after`
exactly (leading spaces included). Any other row (kind=binary) allows that file to differ.

Checks per case:
  1. summary.txt / summary.json: same number of lines; the differing lines are exactly the
     lines listed in the TSV, with exact before/after strings.
  2. every other file: byte-identical, unless the TSV names the file (then it must differ).

One result line per difference goes to stdout. Exit code 1 if any difference is not in the
list or any listed difference did not appear; 0 otherwise.
"""

import argparse
import sys
from pathlib import Path

COLUMNS = ["case", "file", "line", "kind", "before", "after", "source"]
LINE_FILES = ("summary.txt", "summary.json")


def load_tsv(path):
    rows = []
    for raw in Path(path).read_text(encoding="utf-8").split("\n"):
        if not raw or raw.startswith("#") or raw.startswith("case\t"):
            continue
        cells = raw.split("\t")
        if len(cells) != len(COLUMNS):
            raise ValueError(f"expected {len(COLUMNS)} columns, got {len(cells)}: {raw!r}")
        rows.append(dict(zip(COLUMNS, cells)))
    return rows


def _files(root):
    return {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}


def _check_lines(case, name, base_bytes, new_bytes, rows, out):
    ok = True
    base_lines = base_bytes.decode("utf-8").split("\n")
    new_lines = new_bytes.decode("utf-8").split("\n")
    if len(base_lines) != len(new_lines):
        out.append(f"UNEXPECTED {case} {name}: line count {len(base_lines)} -> {len(new_lines)}")
        return False
    expected = {int(r["line"]): r for r in rows if r["kind"] == "line"}
    differing = [i + 1 for i, (a, b) in enumerate(zip(base_lines, new_lines)) if a != b]
    for n in differing:
        a, b = base_lines[n - 1], new_lines[n - 1]
        row = expected.get(n)
        if row is not None and row["before"] == a and row["after"] == b:
            out.append(f"OK {case} {name} line {n}: {a!r} -> {b!r}")
        else:
            out.append(f"UNEXPECTED {case} {name} line {n}: {a!r} -> {b!r}")
            ok = False
    for n, row in sorted(expected.items()):
        if n not in differing:
            out.append(f"MISSING {case} {name} line {n}: listed {row['before']!r} -> {row['after']!r} but no difference")
            ok = False
    return ok


def check_case(case, rows, base_dir, new_dir, out):
    ok = True
    base_root, new_root = base_dir / f"results_golden_{case}", new_dir / f"results_golden_{case}"
    case_rows = [r for r in rows if r["case"] == case]
    names = sorted(_files(base_root) | _files(new_root) | {r["file"] for r in case_rows})
    for name in names:
        file_rows = [r for r in case_rows if r["file"] == name]
        bp, np_ = base_root / name, new_root / name
        if not bp.is_file() or not np_.is_file():
            side = "base" if not bp.is_file() else "new"
            out.append(f"UNEXPECTED {case} {name}: missing in {side}")
            ok = False
            continue
        b, n = bp.read_bytes(), np_.read_bytes()
        if name in LINE_FILES:
            ok &= _check_lines(case, name, b, n, file_rows, out)
        elif b != n:
            if file_rows:
                out.append(f"OK {case} {name}: bytes differ (named in list)")
            else:
                out.append(f"UNEXPECTED {case} {name}: bytes differ")
                ok = False
        elif file_rows:
            out.append(f"MISSING {case} {name}: listed but bytes are identical")
            ok = False
    return ok


def run(tsv, base, new, cases=None, out=None):
    """Return (ok, result_lines)."""
    out = [] if out is None else out
    rows = load_tsv(tsv)
    explicit = cases is not None
    cases = cases if explicit else sorted({r["case"] for r in rows})
    base, new = Path(base), Path(new)
    ok = True
    for case in cases:
        present = [(d / f"results_golden_{case}").is_dir() for d in (base, new)]
        if not explicit and not any(present):
            out.append(f"SKIP {case}: results_golden_{case} not in base or new")
            continue
        ok &= check_case(case, rows, base, new, out)
    return ok, out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--tsv", required=True)
    ap.add_argument("--base", required=True)
    ap.add_argument("--new", required=True)
    ap.add_argument("--cases", default=None, help="comma-separated, e.g. g1,g2")
    a = ap.parse_args(argv)
    cases = [c for c in a.cases.split(",") if c] if a.cases else None
    ok, lines = run(a.tsv, a.base, a.new, cases)
    for line in lines:
        print(line)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
