"""H-13 (plan B) follow-up: W_EQUILIBRIUM_PRESSURE_DIAGNOSTIC_INCOMPLETE through the run pipeline on golden g2.

The JSON loader has no key for equilibrium_pressure_diagnostic, so gribs.api.run_simulation cannot turn the sampled
diagnostic on from a file.  This test runs the same calls as gribs.api._run (load, validate, initialize_thermochemistry,
run_model, sample, summarize) on the configuration of cases/golden/g2_single_phase_cea.json with the field set to
'sampled' on an in-memory copy (copy.copy).  The golden file is not written; the output directory is tmp_path.
The assertion is the correspondence: one warning when n_missing > 0 or fewer than 2 finite points, else none; no value of
n_missing is fixed (report 610 lists the g2 scan values for reference).  No monkeypatch, no assignment, no parametrize.
"""
import copy
import json
from pathlib import Path

import pytest

import gribs.config
import gribs.config.loader
import gribs.simulation.integrator
import gribs.simulation.postprocess
import gribs.thermo

pytest.importorskip("cea")

ROOT = Path(__file__).resolve().parents[1]
G2 = ROOT / "cases" / "golden" / "g2_single_phase_cea.json"
CODE = "W_EQUILIBRIUM_PRESSURE_DIAGNOSTIC_INCOMPLETE"


def _run(tmp_path, diagnostic):
    doc = json.loads(G2.read_text(encoding="utf-8"))
    doc["output"]["directory"] = str(tmp_path / "out")
    path = tmp_path / "g2.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    loaded = gribs.config.loader.load_json_configuration(path)
    cfg = copy.copy(loaded.config)  # dataclasses.replace would drop attributes set after __init__
    object.__setattr__(cfg, "equilibrium_pressure_diagnostic", diagnostic)
    gribs.config.validate(cfg)
    previous = gribs.thermo._thermo_state()
    try:
        backend = gribs.thermo.initialize_thermochemistry(cfg, loaded.output_dir / "thermo_cache")
        res = gribs.simulation.integrator.run_model(cfg)
        hist = gribs.simulation.postprocess.sample(res, cfg)
        summ = gribs.simulation.postprocess.summarize(res, hist, cfg, backend=backend)
    finally:
        gribs.thermo._set_thermo(previous)
    return res, hist, summ


def _count(summ):
    return [w.get("code") for w in summ.get("warnings", [])].count(CODE)


def test_sampled_warning_count_matches_scan_gaps(tmp_path):
    res, hist, summ = _run(tmp_path, "sampled")
    d = res["p_eq_diag"]
    n_finite = d["n_sampled"] - d["n_missing"]
    assert d["interp_skipped"] == (n_finite < 2)
    expected = 1 if (d["n_missing"] > 0 or n_finite < 2) else 0
    assert _count(summ) == expected
    if expected:
        w = next(w for w in summ["warnings"] if w.get("code") == CODE)
        assert w["context"] == {"n_sampled": d["n_sampled"], "n_missing": d["n_missing"],
                                "interp_skipped": d["interp_skipped"]}
    # the raw diagnostic bookkeeping does not leak into the summary or the history
    assert "p_eq_diag" not in summ
    assert "p_eq_diag" not in hist
    assert "p_eq_diag" not in json.dumps(summ, default=str)


def test_diagnostic_off_has_no_warning_and_no_bookkeeping(tmp_path):
    res, hist, summ = _run(tmp_path, "off")
    assert "p_eq_diag" not in res
    assert _count(summ) == 0
