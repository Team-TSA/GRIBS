"""H-27 (report 661 Q1): the closed-form flow-separation judgement fires in the golden runs g6 and g8, not in g2.

The golden cases are run through the CLI exactly as tests/test_golden_regression.py does (CEA cache and output in
tmp_path), and the "regime" column of time_history.csv is counted.  The recorded row counts are the values of
report 661 (run r835, out/q1_summary.json):

  g6: 613 rows with regime "separated", regime set {choked, separated, subsonic}
  g8: 755 rows with regime "separated", regime set {choked, separated, subsonic}
  g2 (eps = 1): 0 rows with regime "separated"

The cea_python cases need the CEA package; the module is skipped when it is not importable (same cases as the
golden regression test run).
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("cea")

_GOLDEN_DIR = Path(__file__).resolve().parent.parent / "cases" / "golden"
_MAIN = Path(__file__).resolve().parent.parent / "GRIBS_v0.7.0-alpha.py"

# case id -> (config file, separated rows in report 661 or None, expected regime set)
_CASES = {
    "g2": ("g2_single_phase_cea.json", 0, None),
    "g6": ("g6_cd_nozzle_blowdown.json", 613, {"choked", "separated", "subsonic"}),
    "g8": ("g8_cd_nozzle_blowdown_graphite.json", 755, {"choked", "separated", "subsonic"}),
}


@pytest.mark.parametrize("case_id", sorted(_CASES))
def test_golden_separated_rows(case_id, tmp_path):
    fname, n_sep, regime_set = _CASES[case_id]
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
        regimes = [row["regime"] for row in csv.DictReader(f)]
    assert regimes
    n_found = sum(1 for r in regimes if r == "separated")
    if n_sep == 0:
        assert n_found == 0
    else:
        assert n_found == n_sep
        assert set(regimes) == regime_set
