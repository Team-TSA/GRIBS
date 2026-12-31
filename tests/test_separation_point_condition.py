"""W_SEPARATION_POINT_SUBSONIC: the separation criterion holds while sep_ratio*p_a >= p* (subsonic separation point).

Only the warning is added; the history, the run verdict and the exit code are unchanged.  The runs use golden g1
(reference_constant, no CEA, gamma = 1.2) with a diverging nozzle and the blowdown enabled, so that the chamber
pressure falls towards p_a.
"""
import copy
import json
import math
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import gribs.api
import gribs.nozzle
import gribs.thermo
from gribs.config.loader import load_json_configuration
from gribs.simulation.postprocess import (W_SEPARATION_POINT_SUBSONIC, append_separation_point_subsonic_warning,
                                          run_verdict_passed, run_verification_exit_code)

ROOT = Path(__file__).resolve().parents[1]
G1 = ROOT / "cases" / "golden" / "g1_reference_constant.json"
P_A = 101325.0
GAMMA = 1.2
R0 = 2.0e-3
AT = math.pi * R0 * R0


def _case(tmp_path, *, ratio=0.7, eps=4.0, enabled=True):
    doc = json.loads(G1.read_text(encoding="utf-8"))
    doc["nozzle"]["expansion_ratio"] = eps
    doc["nozzle"]["flow_separation"] = {"enabled": enabled, "pressure_ratio": ratio}
    doc["solver"]["blowdown"]["enabled"] = True
    doc["output"]["directory"] = str(tmp_path / "out")
    path = tmp_path / "case.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    return path


def _found(summary):
    return [w for w in summary["warnings"] if w.get("code") == W_SEPARATION_POINT_SUBSONIC]


def _cfg(ratio=0.7, enabled=True):
    return SimpleNamespace(use_separation=enabled, sep_ratio=ratio, p_a=P_A)


def _history(p0, *, regime="separated", pe=None, At=AT):
    return {"t": np.array([0.5]), "phase": np.array(["blowdown"], dtype=object), "p0": np.array([p0]),
            "At": np.array([At]), "gamma": np.array([GAMMA]), "regime": np.array([regime], dtype=object),
            "pe": np.array([0.7 * P_A if pe is None else pe])}


def _synthetic(h, c, Ae=4.0 * AT):
    summary = {"warnings": []}
    append_separation_point_subsonic_warning(summary, h, c, Ae)
    return _found(summary)


def test_run_with_subsonic_separation_point_warns_once(tmp_path):
    path = _case(tmp_path)
    loaded = load_json_configuration(path)
    previous = gribs.thermo._thermo_state()
    try:
        gribs.thermo.initialize_thermochemistry(loaded.config, tmp_path / "cache")
        nz = gribs.nozzle.nozzle_state(115000.0, AT, 4.0 * AT, loaded.config)
    finally:
        gribs.thermo._set_thermo(previous)
    assert nz["regime"] == "separated" and nz["Me"] < 1.0

    result = gribs.api.run_simulation(path)
    found = _found(result.summary)
    assert len(found) == 1
    assert found[0]["severity"] == "warning"
    ctx = found[0]["context"]
    assert ctx["rows"] >= ctx["rows_separated"] >= 1
    assert ctx["first_phase"] == "blowdown"
    assert ctx["sep_ratio"] == 0.7 and ctx["ambient_pressure_Pa"] == P_A
    assert ctx["sep_ratio"] * P_A >= ctx["first_critical_pressure_Pa"]
    assert ctx["first_critical_pressure_Pa"] == pytest.approx(
        ctx["first_p0_Pa"] * gribs.nozzle.critical_ratio(GAMMA), rel=1e-12)
    assert result.summary["warnings_present"] is True


def test_run_with_ratio_0_4_does_not_warn(tmp_path):
    assert not _found(gribs.api.run_simulation(_case(tmp_path, ratio=0.4)).summary)


@pytest.mark.parametrize("kwargs", [{"enabled": False}, {"eps": 1.0}])
def test_run_without_separation_or_expansion_does_not_warn(tmp_path, kwargs):
    assert not _found(gribs.api.run_simulation(_case(tmp_path, **kwargs)).summary)


def test_disabled_or_unit_area_ratio_row_is_not_counted():
    h = _history(115000.0, regime="choked", pe=60000.0)
    assert _synthetic(h, _cfg())
    assert not _synthetic(h, _cfg(enabled=False))
    assert not _synthetic(h, _cfg(), Ae=AT)


def test_switches_where_the_separation_pressure_equals_the_critical_pressure():
    boundary = 0.7 * P_A / gribs.nozzle.critical_ratio(GAMMA)
    assert _synthetic(_history(boundary * (1.0 - 1.0e-6)), _cfg())
    assert not _synthetic(_history(boundary * (1.0 + 1.0e-6)), _cfg())


def test_choked_row_is_counted_apart_from_separated_rows():
    found = _synthetic(_history(115000.0, regime="choked", pe=60000.0), _cfg())
    assert found[0]["context"]["rows"] == 1 and found[0]["context"]["rows_separated"] == 0
    # a choked row whose full-flow exit pressure is not below sep_ratio*p_a, and an unchoked row, are not counted
    assert not _synthetic(_history(115000.0, regime="choked", pe=80000.0), _cfg())
    assert not _synthetic(_history(115000.0, regime="subsonic", pe=60000.0), _cfg())


def test_warning_is_not_added_twice():
    summary = {"warnings": []}
    for _ in range(2):
        append_separation_point_subsonic_warning(summary, _history(115000.0), _cfg(), 4.0 * AT)
    assert len(_found(summary)) == 1


def test_warning_changes_neither_history_nor_exit_code(tmp_path):
    result = gribs.api.run_simulation(_case(tmp_path))
    assert _found(result.summary)
    history = result.history
    before = copy.deepcopy(history)
    cfg = load_json_configuration(_case(tmp_path)).config
    without = copy.deepcopy(result.summary)
    without["warnings"] = [w for w in without["warnings"] if w.get("code") != W_SEPARATION_POINT_SUBSONIC]
    appended = copy.deepcopy(without)
    append_separation_point_subsonic_warning(appended, history, cfg, 4.0 * math.pi * cfg.R_t0 ** 2)
    assert _found(appended)
    for key, value in before.items():
        assert np.array_equal(history[key], value, equal_nan=np.asarray(value).dtype.kind == "f"), key
    assert run_verdict_passed(appended) == run_verdict_passed(without) == result.run_passed
    assert run_verification_exit_code(appended) == run_verification_exit_code(without)
