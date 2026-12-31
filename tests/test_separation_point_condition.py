"""W_SEPARATION_POINT_SUBSONIC: the separation criterion holds while sep_ratio*p_a >= p* (subsonic separation point).

Only the warning is added; the history, the run verdict and the exit code are unchanged.  The runs use golden g1
(reference_constant, no CEA, gamma = 1.2) with a diverging nozzle and the blowdown enabled, so that the chamber
pressure falls towards p_a.
"""
import copy
import json
import math
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

import gribs.api
import gribs.nozzle
import gribs.simulation.energy_integrator as ei
import gribs.simulation.energy_postprocess as ep
import gribs.thermo
from test_energy_run_outputs import ENERGY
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


# --- energy mode: only the closed-form rows are counted --------------------------------------------------------------

def _energy_rows(p0, *, margin=None, ratio=0.7, enabled=True, regime="choked", pe=60000.0):
    """The rows that energy_postprocess._history_and_closure collects from a synthetic model (no provider, no CEA):
    two burning nodes and, after the shared node, one blowdown node, all with the same nozzle values."""
    rec = SimpleNamespace(condensed_mass_fraction={}, V_condensed_diagnostic_m3=0.0, V_gas_m3=1.0e-3)
    k = dict(rec=rec, V_free=1.0e-3, p=p0, T=3000.0, gamma_s=GAMMA, x=0.0, r=0.0, At=AT, mdot_burn=0.0, mdot_out=0.0,
             nz={"F": 0.0, "regime": regime, "pe": pe}, choke_margin_numeric=margin)
    model = SimpleNamespace(terms=lambda y, burning: k, B_e=lambda M: {"H": 0.0}, Ae=4.0 * AT)

    def sol(times):
        y = np.zeros((32, len(times)))
        y[ei.IM] = 1.0
        return SimpleNamespace(t=np.array(times), y=y)

    run = {"model": model, "sol_burn": sol([0.0, 0.25]), "sol_blow": sol([0.25, 0.5]), "M0": 1.0, "E0": 0.0}
    ep._history_and_closure(run)
    summary = {"warnings": []}
    append_separation_point_subsonic_warning(summary, run["closed_form_rows"], _cfg(ratio, enabled), model.Ae)
    return _found(summary)


def test_energy_closed_form_rows_are_counted():
    found = _energy_rows(115000.0)
    assert len(found) == 1 and found[0]["severity"] == "warning"
    ctx = found[0]["context"]
    assert ctx["rows"] == 3 and ctx["rows_separated"] == 0
    assert ctx["first_time_s"] == 0.0 and ctx["first_phase"] == "burn"
    # p* = p0 (2/(gamma+1))^(gamma/(gamma-1)) = 115000 (1/1.1)^6
    assert ctx["first_critical_pressure_Pa"] == pytest.approx(115000.0 / 1.1 ** 6, rel=1e-12)


def test_energy_rows_inside_the_condition_or_without_separation_do_not_warn():
    assert not _energy_rows(115000.0, ratio=0.4, pe=30000.0)
    assert not _energy_rows(115000.0, enabled=False)


def test_energy_numerical_path_rows_are_not_counted():
    assert _energy_rows(115000.0, margin=None)
    for margin in (0.0, 1.0, -1.0):
        assert not _energy_rows(115000.0, margin=margin)


def _energy_run(tmp_path, *, ratio=0.7, enabled=True):
    path = _case(tmp_path, ratio=ratio, enabled=enabled)
    doc = json.loads(path.read_text(encoding="utf-8"))
    doc["two_phase_model"]["mode"] = "homogeneous_equilibrium"
    doc["energy_model"] = ENERGY
    doc["solver"]["blowdown"].update(time_limit_s=1.0, maximum_step_s=0.005)
    path.write_text(json.dumps(doc), encoding="utf-8")
    outcome = ep.run_energy_case(load_json_configuration(path))
    assert outcome.error is None
    return outcome


def test_energy_run_warns_once_and_keeps_verdict_and_exit_code(tmp_path):
    outcome = _energy_run(tmp_path)
    found = [w for w in outcome.results["warnings"] if w["code"] == W_SEPARATION_POINT_SUBSONIC]
    assert len(found) == 1 and outcome.results["warnings"][-1] is found[0]
    ctx = found[0]["context"]
    t, p = outcome.history["time_s"], outcome.history["pressure_Pa"]
    i = int(np.flatnonzero(t == ctx["first_time_s"])[0])
    assert ctx["first_p0_Pa"] == p[i]
    assert ctx["first_critical_pressure_Pa"] == pytest.approx(p[i] / 1.1 ** 6, rel=1e-12)
    assert 1 <= ctx["rows"] <= t.size

    without = replace(outcome, results={**outcome.results, "warnings": outcome.results["warnings"][:-1]})
    names = {"summary_text_filename": "s.txt", "summary_json_filename": "s.json"}
    codes = [o.write_and_report(tmp_path / d, names, {}) for o, d in ((outcome, "a"), (without, "b"))]
    assert outcome.run_passed is True and codes == [0, 0]


@pytest.mark.parametrize("kwargs", [{"ratio": 0.4}, {"enabled": False}])
def test_energy_run_inside_the_condition_does_not_warn(tmp_path, kwargs):
    assert not _found(_energy_run(tmp_path, **kwargs).results)


# --- closed-form nozzle: separation point next to the throat ---------------------------------------------------------

P0_T, AT_T, R_GAS, T0 = 1.0e6, 1.0e-4, 330.0, 3000.0
NEAR_THROAT = [(1.10, 2.0, 0.7), (1.4, 16.0, 0.8), (GAMMA, 4.0, 0.7)]


def _flow(g, eps, ratio, p_a):
    c = SimpleNamespace(use_separation=True, sep_ratio=ratio, p_a=p_a, Cd=1.0, eta_thrust=1.0)
    Me_sub = gribs.nozzle.mach_from_area(eps, g, supersonic=False)
    p_thr = p_a * (1.0 + 0.5 * (g - 1.0) * Me_sub ** 2) ** (g / (g - 1.0))
    split = gribs.nozzle.NozzleTwoPhaseModel(gribs.nozzle.TWO_PHASE_SINGLE_LEGACY)
    return gribs.nozzle._nozzle_flow(P0_T, AT_T, eps * AT_T, c, split, 1.0, 0.0, R_GAS, T0, g, eps,
                                     math.sqrt(g / (R_GAS * T0)), p_thr)


@pytest.mark.parametrize("g, eps, ratio", NEAR_THROAT)
def test_separation_point_next_to_the_throat_stays_separated(g, eps, ratio):
    x = gribs.nozzle.critical_ratio(g)
    rounded = 0
    for j in range(-500, 501):
        p_a = P0_T * (x / ratio) * (1.0 + j * 1.0e-10)
        M_sep = math.sqrt(2.0 / (g - 1.0) * ((P0_T / (ratio * p_a)) ** ((g - 1.0) / g) - 1.0))
        rounded += gribs.nozzle.area_mach(M_sep, g) <= 1.0
        nz = _flow(g, eps, ratio, p_a)
        assert nz["regime"] == "separated", j
        # thrust of the flow that leaves the wall at the throat
        F_B = P0_T * AT_T * (x * (1.0 + g) - p_a / P0_T)
        assert abs(nz["F"] - F_B) / (P0_T * AT_T) <= 1.0e-6, j
    assert rounded >= 1  # the computed eps_sep <= 1 case is really passed through


def test_separation_point_away_from_the_throat():
    g, eps, ratio = GAMMA, 4.0, 0.4
    Me = gribs.nozzle.mach_from_area(eps, g, supersonic=True)
    pe = P0_T * (1.0 + 0.5 * (g - 1.0) * Me * Me) ** (-g / (g - 1.0))
    nz = _flow(g, eps, ratio, 1.5 * pe / ratio)
    assert nz["regime"] == "separated" and nz["A_eff"] > AT_T
