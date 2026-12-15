"""Pin the version lines recorded in the tracked golden reference outputs.

Source: reports 759 and 762 (ROADMAP item 12).

Only results_golden_g1 .. results_golden_g6 are tracked (g7 and g8 reference
outputs are not tracked; report 762 section 1). The recorded version string,
read from the files before this test was written, is 0.5.0-alpha:

* summary.txt line 3:  ``GRIBS v0.5.0-alpha   (schema 0.5.0-alpha)``
* summary.json line 4:  program.version
* summary.json line 9:  environment.program_version

The schema_version lines (txt line 3 parentheses, json lines 5, 10, 29) are a
different field and are not checked. The 0.4.3-alpha string at g1
summary.json line 436 is not checked either.

The reference version differs from PROGRAM_VERSION, so a version bump does not
require rewriting the reference outputs.
"""

import json
import re
from pathlib import Path

import pytest

from gribs._version import PROGRAM_VERSION

ROOT = Path(__file__).resolve().parents[1]
CASES = [f"results_golden_g{i}" for i in range(1, 7)]
RECORDED_VERSION = "0.5.0-alpha"


def _lines(path):
    return path.read_text(encoding="utf-8").splitlines()


@pytest.mark.parametrize("case", CASES)
def test_summary_txt_line3_version(case):
    line = _lines(ROOT / case / "summary.txt")[2]
    m = re.match(r"^GRIBS v(\S+)\s+\(schema \S+\)$", line)
    assert m, line
    assert m.group(1) == RECORDED_VERSION


@pytest.mark.parametrize("case", CASES)
def test_summary_json_version_keys_and_lines(case):
    path = ROOT / case / "summary.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    assert data["program"]["version"] == RECORDED_VERSION
    assert data["environment"]["program_version"] == RECORDED_VERSION
    lines = _lines(path)
    assert lines[3].strip() == f'"version": "{RECORDED_VERSION}",'
    assert lines[8].strip() == f'"program_version": "{RECORDED_VERSION}",'


def test_reference_version_differs_from_program_version():
    assert RECORDED_VERSION != PROGRAM_VERSION
