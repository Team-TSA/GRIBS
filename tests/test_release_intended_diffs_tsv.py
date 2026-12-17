"""Check docs/G0/INTENDED_DIFFS_v0.8.0-alpha.tsv against the tracked golden outputs.

Source: reports 759 and 769 (ROADMAP item 12).

The list has 4 rows per case (summary.txt line 3, summary.json lines 4 and 9,
ballistics.png) for g1 .. g8. Only g1 .. g6 have tracked reference outputs;
g7 and g8 are not checked against a file.
"""

from pathlib import Path

import re

import pytest

ROOT = Path(__file__).resolve().parents[1]
TSV = ROOT / "docs" / "G0" / "INTENDED_DIFFS_v0.8.0-alpha.tsv"
BEFORE_VERSION = "0.7.0-alpha"
AFTER_VERSION = "0.8.0-alpha"
VERSION_RE = re.compile(r"\d+\.\d+\.\d+-alpha")


def _rows():
    rows = []
    for raw in TSV.read_text(encoding="utf-8").split("\n"):
        if not raw or raw.startswith("#") or raw.startswith("case\t"):
            continue
        cells = raw.split("\t")
        assert len(cells) == 7, raw
        rows.append(dict(zip(
            ["case", "file", "line", "kind", "before", "after", "source"], cells)))
    return rows


ROWS = _rows()
LINE_ROWS = [
    r for r in ROWS
    if r["kind"] == "line" and (ROOT / f"results_golden_{r['case']}" / r["file"]).is_file()
]


def test_row_count_and_shape():
    assert len(ROWS) == 32
    expected = [("summary.txt", "3"), ("summary.json", "4"),
                ("summary.json", "9"), ("ballistics.png", "")]
    for i in range(1, 9):
        got = [(r["file"], r["line"]) for r in ROWS if r["case"] == f"g{i}"]
        assert sorted(got) == sorted(expected), f"g{i}"


def test_tracked_line_rows_exist_for_g1_to_g6():
    assert {r["case"] for r in LINE_ROWS} == {f"g{i}" for i in range(1, 7)}
    assert len(LINE_ROWS) == 18


@pytest.mark.parametrize("row", LINE_ROWS, ids=lambda r: f"{r['case']}-{r['file']}-{r['line']}")
def test_before_matches_reference_line(row):
    path = ROOT / f"results_golden_{row['case']}" / row["file"]
    line = path.read_text(encoding="utf-8").splitlines()[int(row["line"]) - 1]
    assert VERSION_RE.search(line), line
    assert VERSION_RE.sub(BEFORE_VERSION, line, count=1) == row["before"]


@pytest.mark.parametrize("row", ROWS, ids=lambda r: f"{r['case']}-{r['file']}-{r['line']}")
def test_after_is_before_with_new_version(row):
    assert row["before"].replace(BEFORE_VERSION, AFTER_VERSION) == row["after"]
