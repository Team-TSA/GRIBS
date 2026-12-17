"""H-27 (report 661 Q1): the closed-form flow-separation judgement fires in the golden runs g6 and g8, not in g2.

The golden cases are run through the CLI exactly as tests/test_golden_regression.py does (CEA cache and output in
tmp_path), and the "regime" column of time_history.csv is counted.

Values of report 661 (run r835, out/q1_summary.json), obtained with the local CEA version:

  g6: 613 rows with regime "separated"; min of p_e,attached/(sep_ratio*p_a) = 0.2442
  g8: 755 rows with regime "separated"; min of p_e,attached/(sep_ratio*p_a) = 0.2144
  g2 (eps = 1): 0 rows with regime "separated"

These integers are NOT asserted.  The CI installs cea from requirements-dev.txt, and requirements.txt pins it only as
cea>=3.0, so the CEA version in CI can differ from that of report 661; tests/test_golden_regression.py likewise compares
golden quantities with an rtol tolerance and does not require the integer number of time_history rows.  Only the
qualitative facts are asserted: (a) g6 and g8 have at least one "separated" row, (b) g2 has none, (c) the regime set of
g6 and g8 is a subset of {choked, separated, subsonic} and contains "separated".

The module is skipped when the CEA package is not importable.
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("cea")

_GOLDEN_DIR = Path(__file__).resolve().parent.parent / "cases" / "golden"
_ROOT = Path(__file__).resolve().parent.parent
_BODIES = sorted(_ROOT.glob("GRIBS_v*.py"))
if len(_BODIES) != 1:
    raise RuntimeError(f"expected exactly one GRIBS_v*.py, found {[b.name for b in _BODIES]}")
_MAIN = _BODIES[0]

_ALLOWED = {"choked", "separated", "subsonic"}

_CASES = {
    "g2": "g2_single_phase_cea.json",
    "g6": "g6_cd_nozzle_blowdown.json",
    "g8": "g8_cd_nozzle_blowdown_graphite.json",
}


def _regimes(case_id, tmp_path):
    fname = _CASES[case_id]
    doc = json.loads((_GOLDEN_DIR / fname).read_text())
    out_dir = tmp_path / f"results_golden_{case_id}"
    doc["output"]["directory"] = str(out_dir)
    if "cea_python" in doc.get("thermochemistry", {}):
        doc["thermochemistry"]["cea_python"]["cache_directory"] = str(out_dir / "thermo_cache")
    run_config = tmp_path / fname
    run_config.write_text(json.dumps(doc))

    result = subprocess.run([sys.executable, str(_MAIN), "--config", str(run_config)],
                            capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stderr[-500:]
    with open(out_dir / "time_history.csv", newline="") as f:
        return [row["regime"] for row in csv.DictReader(f)]


@pytest.mark.parametrize("case_id", ["g6", "g8"])
def test_golden_separated_rows_present(case_id, tmp_path):
    regimes = _regimes(case_id, tmp_path)
    n_sep = sum(1 for r in regimes if r == "separated")
    rset = set(regimes)
    msg = f"{case_id}: separated rows={n_sep}, regime set={sorted(rset)}"
    assert n_sep >= 1, msg
    assert "separated" in rset, msg
    assert rset <= _ALLOWED, msg


def test_golden_g2_has_no_separated_rows(tmp_path):
    regimes = _regimes("g2", tmp_path)
    n_sep = sum(1 for r in regimes if r == "separated")
    assert regimes
    assert n_sep == 0, f"g2: separated rows={n_sep}, regime set={sorted(set(regimes))}"
