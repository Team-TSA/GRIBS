"""energy_model.numerical_path_separation (H-27, ROADMAP items 3 and 9) over a whole run: the option is read from the document's
energy_model, the run is integrated (run_model_energy) and post-processed.  SYNTHETIC provider with a declared transition (every
number is an ASSUMED INPUT, not data); no CEA, no monkeypatch, no assignment to module variables.

Case (assumed inputs): the plateau case of test_energy_plateau_integration, burning to burnout (within t_max = 0.05 s), eps = 4 (the exit is below T_m),
p_a = 4e5 Pa, sep_ratio = 0.9.  The initial fill is at 3000 K (above T_m) and p0_init = 3e6 Pa, so every node is choked and
takes the numerical flow from t = 0 (the closed form, which has its own separation rule, is not used).

The history of energy mode has no regime or pe column and its summary has no regimes_visited; regime and pe are therefore read
from the nozzle state that the run's model gives at each node of the history.  run_energy_case builds its provider from the
configuration and takes none from a caller, so the post-processing is called on the run (history, CSV text, alpha diagnostic).
"""
from dataclasses import asdict

import pytest

import gribs.config.loader
import gribs.simulation.energy_integrator as ei
import gribs.simulation.energy_postprocess as ep
from gribs.config import Config
from gribs.energy.numerical_path import SEPARATION_WARNING_CODE
import test_energy_plateau_integration as tpl

SEP, P_A = 0.9, 4.0e5


def run_from_document(option):
    """(c, run, history, nozzle states of the history nodes); option None omits the key."""
    energy = {**tpl.ENERGY, "initial_fill": {**tpl.ENERGY["initial_fill"], "temperature_K": 3000.0}}
    if option is not None:
        energy["numerical_path_separation"] = option
    c0 = gribs.config.loader.configuration_from_document(
        {**tpl.G1, "two_phase_model": {**tpl.G1["two_phase_model"], "mode": "homogeneous_equilibrium"},
         "energy_model": energy}).config
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    c = sub(**{**asdict(c0), "R_p": 0.0045, "t_max": 0.05, "blowdown": False, "p0_init": 3.0e6, "sep_ratio": SEP, "p_a": P_A,
               "eps_nozzle": 4.0, "use_separation": True, "unchoked_policy": "switch"})
    run = ei.run_model_energy(c, ei.EnergyRunInputs(provider=tpl.PlateauProvider(), element_fractions=tpl.FRACTIONS))
    history = ep._history_and_closure(run)
    states = [run["model"].terms(y, True)["nz"] for y in run["sol_burn"].y.T]
    return c, run, history, states


@pytest.fixture(scope="module")
def runs():
    return {"on": run_from_document(True), "omitted": run_from_document(None)}


def warning_codes(run):
    return [w["code"] for w in run["warnings"]]


@pytest.mark.integration
def test_a_b_the_regime_is_separated_only_with_the_option_and_pe_is_sep_ratio_p_a(runs):
    _, _, history, on = runs["on"]
    _, _, _, omitted = runs["omitted"]
    assert len(on) == history["time_s"].size > 1
    assert {nz["regime"] for nz in on} == {"separated"}
    assert {nz["regime"] for nz in omitted} == {"choked"}
    for nz in on:
        assert nz["pe"] == SEP * P_A and nz["Me"] is None
    assert all(nz["pe"] < SEP * P_A for nz in omitted)                  # the condition of separation holds at every node


@pytest.mark.integration
def test_c_the_warning_is_recorded_only_without_the_option(runs):
    assert SEPARATION_WARNING_CODE in warning_codes(runs["omitted"][1])
    assert SEPARATION_WARNING_CODE not in warning_codes(runs["on"][1])


@pytest.mark.integration
def test_d_the_chamber_history_does_not_depend_on_the_option_while_choked(runs):
    """Choked, the mass flow and the energy outflow do not depend on separation; only F, hence the impulse, does.

    Not compared bit for bit: the impulse is a component of the solver's state vector and enters its error norm, so the two
    runs do not take the same steps (106 and 109 burning nodes when this was written).  The dense outputs are compared at common
    times at rel 1e-7: the largest differences measured then were 1.0e-8 in p and 1.3e-9 in T (at the last time, the burnout);
    the solver's relative tolerance (1e-10, asserted below) bounds the local error of a step and not the accumulated one."""
    c, run_on, history_on, _ = runs["on"]
    _, run_off, history_off, off = runs["omitted"]
    assert c.rtol == 1.0e-10
    for _, _, _, states in runs.values():
        assert all(nz["regime"] in ("choked", "separated") for nz in states)          # "separated" is a choked flow
    assert all(nz["regime"] == "choked" for nz in off)
    t_end = min(run_on["sol_burn"].t[-1], run_off["sol_burn"].t[-1])
    for i in range(1, 11):
        t = t_end * i / 10
        a = run_on["model"].terms(run_on["sol_burn"].sol(t), True)
        b = run_off["model"].terms(run_off["sol_burn"].sol(t), True)
        assert a["p"] == pytest.approx(b["p"], rel=1e-7) and a["T"] == pytest.approx(b["T"], rel=1e-7)
    assert history_on["impulse_Ns"][-1] != pytest.approx(history_off["impulse_Ns"][-1], rel=1e-3)


@pytest.mark.integration
def test_e_the_post_processing_takes_a_separated_run(runs):
    """regime "separated" with Me None: the history table, the CSV text and the alpha diagnostic of energy mode."""
    c, run, history, states = runs["on"]
    assert tuple(history) == ep.HISTORY_COLUMNS
    assert list(history["thrust_N"]) == pytest.approx([nz["F"] for nz in states], rel=1e-9)
    lines = ep.history_csv_text(history).splitlines()
    assert len(lines) == 1 + len(states) and lines[0].split(",") == list(ep.HISTORY_COLUMNS)
    assert ep._alpha_diagnostic(history, c, run)["species_seen"]
