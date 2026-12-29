"""energy_model.numerical_path_separation (H-27, ROADMAP items 3 and 9): the optional use of isentrope_flow.separated_exit by the
numerical nozzle flow.  SYNTHETIC providers (every number is an ASSUMED INPUT, not data); no CEA, no monkeypatch, no assignment to
module variables.  Nothing here says that sep_ratio has any particular value.

Chamber of the single calls: T = 3500 K, p_0 = 5e6 Pa, eps = 1.7, A_t = 1e-3 m^2, sep_ratio = 0.4 (test_energy_h27_separation_switch).
"""
import dataclasses
import json
from dataclasses import asdict
from types import SimpleNamespace

import pytest

import gribs.config.loader
from gribs.config import Config
from gribs.energy.exceptions import StateRecoveryError
from gribs.energy.numerical_path import DEFAULT_SETTINGS, SEPARATION_WARNING_CODE, NumericalPath
from gribs.errors import ConfigurationError
from gribs.simulation import energy_integrator as ei
from gribs.simulation import energy_postprocess as ep
import test_energy_plateau_integration as tpl
import test_energy_solid_reference_pressure as tsr
from test_energy_isentrope import T_M, Gas
from test_energy_numerical_path import At0, call

KEY = "numerical_path_separation"
T, P0, EPS, SEP, P_A = 3500.0, 5.0e6, 1.7, 0.4, 2.0e6
MASS_KEYS = ("mdot", "mdot_total", "mdot_gas", "mdot_condensed", "mdot_total_reference", "gas_mass_fraction",
             "condensed_mass_fraction")


def load(energy_extra):
    doc = {**tpl.G1, "two_phase_model": {**tpl.G1["two_phase_model"], "mode": "homogeneous_equilibrium"},
           "energy_model": {**tpl.ENERGY, **energy_extra}}
    return gribs.config.loader.configuration_from_document(doc).config


def make(option, provider=None, settings=DEFAULT_SETTINGS, **over):
    """(c, path); option None omits the key."""
    c0 = load({} if option is None else {KEY: option})
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    c = sub(**{**asdict(c0), "R_p": 0.0045, "p_a": P_A, "sep_ratio": SEP, "use_separation": True, **over})
    return c, NumericalPath(c, SimpleNamespace(provider=provider if provider is not None else Gas(T_m=T_M)), settings)


def one(option, eps=EPS, **over):
    c, path = make(option, **over)
    nz, margin = call(path, c, T, P0, eps)
    return c, path, nz, margin


def codes(path):
    return [w["code"] for w in path.warnings()]


# ------------------------------------------------------------------------------------------------------ (f) the settings
@pytest.mark.fast
def test_f_the_key_is_optional_and_boolean():
    omitted = load({}).energy
    assert omitted.numerical_path_separation is None
    for value in (True, False):
        given = load({KEY: value}).energy
        assert given.numerical_path_separation is value
        assert dataclasses.replace(given, numerical_path_separation=None) == omitted
    for bad in ("true", "pressure_ratio", 1, 0.4, None):
        with pytest.raises(ConfigurationError, match=KEY):
            load({KEY: bad})
    with pytest.raises(ConfigurationError, match="numerical_path_separations"):
        load({"numerical_path_separations": True})


# ------------------------------------------------------------------------------------------- (a) omitted and false
@pytest.mark.fast
def test_a_omitted_and_false_give_the_same_attached_values_and_warning():
    """The numbers are the record of tests/test_energy_h27_separation_switch.py (made before this option existed)."""
    _, omitted, nz, margin = one(None)
    _, false, nz0, margin0 = one(False)
    assert nz == nz0 and margin == margin0 and omitted.warnings() == false.warnings()
    assert nz["regime"] == "choked" and nz["A_eff"] == EPS * At0
    assert nz["pe"] == pytest.approx(655319.2696185155, rel=1e-6) and nz["F"] == pytest.approx(3726.342989552278, rel=1e-6)
    (w,) = omitted.warnings()
    assert w["code"] == SEPARATION_WARNING_CODE and w["message"].startswith("flow separation is not computed by the numerical")
    assert w["context"]["evaluations"] == 1


# -------------------------------------------------------------------------- (b), (d) the separated values, no warning
@pytest.mark.fast
@pytest.mark.parametrize("eta, Cd", [(1.0, 1.0), (0.95, 0.98)])
def test_b_d_the_values_are_those_of_the_expressions_and_the_warning_is_not_recorded(eta, Cd):
    c, path, nz, margin = one(True, eta_thrust=eta, Cd=Cd)
    _, off, nz0, margin0 = one(None, eta_thrust=eta, Cd=Cd)
    exp = path._exp
    th, _ = path._path(exp, P0, At0, EPS * At0, c)
    p_sep = SEP * P_A
    st = exp.state_at(p_sep)                                  # the expressions, rebuilt here
    A_sep = th.G_star * At0 / st.G
    F = eta * nz0["mdot_total"] * st.u_m_per_s + (p_sep - P_A) * A_sep
    assert nz["regime"] == "separated" and nz["Me"] is None and nz["pe"] == p_sep
    assert nz["ve"] == pytest.approx(st.u_m_per_s, rel=1e-9) and nz["A_eff"] == pytest.approx(A_sep, rel=1e-9)
    assert nz["F"] == pytest.approx(F, rel=1e-9)
    assert At0 < nz["A_eff"] < EPS * At0 and nz["F"] != nz0["F"]
    assert set(nz) == set(nz0) and all(nz[k] == nz0[k] for k in MASS_KEYS) and margin == margin0
    assert path.last.p_e == off.last.p_e                      # the recorded exit pressure stays the attached one
    assert path.warnings() == [] and codes(off) == [SEPARATION_WARNING_CODE]


# ----------------------------------------------------------------------------------- (c) the condition does not hold
@pytest.mark.fast
@pytest.mark.parametrize("eps, over", [(EPS, dict(use_separation=False)), (1.0, {}), (EPS, dict(p_a=1.0e5))])
def test_c_without_the_condition_the_attached_values_stay(eps, over):
    _, on, nz, margin = one(True, eps, **over)
    _, off, nz0, margin0 = one(None, eps, **over)
    assert nz == nz0 and margin == margin0 and nz["regime"] != "separated" and on.warnings() == off.warnings() == []


@pytest.mark.fast
def test_c_without_a_separation_point_below_the_throat_the_attached_values_and_the_warning_stay():
    """sep_ratio p_a above the throat pressure of a choked nozzle: separated_exit returns None."""
    _, probe, _, _ = one(None, sep_ratio=0.95)
    over = dict(sep_ratio=0.95, p_a=1.02 * probe.last.p_t / 0.95)
    _, on, nz, _ = one(True, **over)
    _, off, nz0, _ = one(None, **over)
    assert on.last.exit_class == "choked_supersonic" and 0.95 * over["p_a"] > on.last.p_t
    assert nz == nz0 and on.warnings() == off.warnings() and codes(on) == [SEPARATION_WARNING_CODE]


class NoStateAt:
    """The synthetic Gas that does not converge at one pressure."""

    def __init__(self, p_bad):
        self.inner, self.p_bad = Gas(T_m=T_M), p_bad

    def tp(self, T, p, B_e):
        st = self.inner.tp(T, p, B_e)
        return dataclasses.replace(st, converged=False) if abs(p - self.p_bad) <= 1.0e-9 * self.p_bad else st


@pytest.mark.fast
def test_a_state_error_of_the_separation_point_is_raised():
    c, path = make(True, NoStateAt(SEP * P_A))
    with pytest.raises(StateRecoveryError, match="separation point"):
        call(path, c, T, P0, EPS)
    c0, path0 = make(None, NoStateAt(SEP * P_A))              # without the option p_sep is not evaluated
    assert call(path0, c0, T, P0, EPS)[0]["regime"] == "choked"


# ------------------------------------------------------------------------- (e) the continuation after a separated call
@pytest.mark.fast
def test_e_the_continuation_after_a_separated_evaluation_uses_the_attached_exit_pressure():
    """Second chamber state: p_0 0.5 % higher.  The hint of the first call is p_e / p_0 of the attached flow; p_sep = 8e5 Pa is
    ln(8e5 / 6.55e5) = 0.20 from p_e, outside bracket_width = 0.05, so a hint made of p_sep would end in the cold exit search.

    Width: the exit pressure is a brentq root in ln p with tolerance <= 1e-12 (ROOT_RTOL) on states of the same tolerance.  G* is a
    maximum: the search stops within ln_p_xtol = 1e-10 in ln p and G is stationary there, so its error is second order.  p_e, ve,
    A_eff, F and the recorded p_e are compared at rel 1e-9 (the value of decision 117 item 2 for G* and p_e, continuation against
    cold).  Here p_a <= p_t, so margin = (eps - 1) + ln(p_t / p_a) is above eps - 1 = 0.7 and carries the error of ln p_t; p_t is
    the polished root of the central difference of G (brentq xtol 1e-13), and margin is compared at rel 1e-6 (the p_t value of
    decision 117 item 2)."""
    out = []
    for cont in (True, False):
        c, path = make(True, settings=dataclasses.replace(DEFAULT_SETTINGS, continuation=cont))
        call(path, c, T, P0, EPS)
        assert path.last.nz["regime"] == "separated"
        assert path._hint["r_e"] == path.last.p_e / P0 and path.last.p_e < SEP * P_A
        nz, margin = call(path, c, T, 1.005 * P0, EPS)
        assert nz["regime"] == "separated" and path.stats["exit_warm"] == (1 if cont else 0)
        out.append((nz, margin, path.last.p_e))
    (warm, m_w, pe_w), (cold, m_c, pe_c) = out
    for k in ("F", "pe", "ve", "A_eff"):
        assert warm[k] == pytest.approx(cold[k], rel=1e-9)
    assert c.p_a <= path.last.p_t and m_w == pytest.approx(m_c, rel=1e-6) and pe_w == pytest.approx(pe_c, rel=1e-9)


# ------------------------------------------------------------------------------------------- from a document to a run
def short_run(option):
    """A burn of 0.05 s of the synthetic plateau case from a loaded document; eps_nozzle 4, sep_ratio 0.9 and p_a 4e5 Pa are
    assumed inputs."""
    c0 = load({} if option is None else {KEY: option})
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    c = sub(**{**asdict(c0), "R_p": 0.0045, "t_max": 0.05, "blowdown": False, "sep_ratio": 0.9, "p_a": 4.0e5, "eps_nozzle": 4.0,
               "use_separation": True, "unchoked_policy": "switch"})
    return ei.run_model_energy(c, ei.EnergyRunInputs(provider=tpl.PlateauProvider(), element_fractions=tpl.FRACTIONS))


@pytest.mark.fast
def test_the_option_of_a_loaded_document_reaches_the_numerical_path_of_a_run():
    on, off = short_run(True), short_run(None)
    assert on["model"].numeric.compute_separation and not off["model"].numeric.compute_separation
    assert SEPARATION_WARNING_CODE not in [w["code"] for w in on["warnings"]]
    assert SEPARATION_WARNING_CODE in [w["code"] for w in off["warnings"]]
    assert on["sol_burn"].y[ei.IIMP, -1] != off["sol_burn"].y[ei.IIMP, -1]


# ------------------------------------------------------------------------------- the count of the separated evaluations
COUNT = "separated_evaluations"
BASE_KEYS = {"numerical_path_evaluations", "closed_form_evaluations", "numerical_path_switches", "throat_kink_evaluations"}


@pytest.mark.fast
def test_the_count_is_in_the_provenance_only_with_the_option_true():
    _, on, _, _ = one(True)
    assert set(on.provenance()) == BASE_KEYS | {COUNT} and on.provenance()[COUNT] == 1
    for option in (None, False):
        _, path, _, _ = one(option)
        assert set(path.provenance()) == BASE_KEYS


@pytest.mark.fast
@pytest.mark.parametrize("eps, over", [(EPS, dict(use_separation=False)), (1.0, {}), (EPS, dict(p_a=1.0e5))])
def test_the_count_is_zero_without_the_condition(eps, over):
    _, path, _, _ = one(True, eps, **over)
    assert path.provenance()[COUNT] == 0


@pytest.mark.fast
def test_the_count_is_zero_without_a_separation_point():
    _, probe, _, _ = one(None, sep_ratio=0.95)
    _, path, _, _ = one(True, sep_ratio=0.95, p_a=1.02 * probe.last.p_t / 0.95)
    assert path.provenance()[COUNT] == 0 and codes(path) == [SEPARATION_WARNING_CODE]


@pytest.mark.fast
def test_a_repeated_call_is_counted_as_in_the_evaluations_of_the_warning():
    """The second call has the same key and area and is answered from the cache; both counts take it."""
    c_on, on = make(True)
    c_off, off = make(None)
    for c, path in ((c_on, on), (c_off, off)):
        call(path, c, T, P0, EPS)
        record = path.last
        call(path, c, T, P0, EPS)
        assert path.last is record
    (w,) = off.warnings()
    assert on.provenance()[COUNT] == w["context"]["evaluations"] == 2


@pytest.mark.fast
def test_the_count_of_a_run_is_in_its_provenance():
    on, off, false = short_run(True), short_run(None), short_run(False)
    assert on["provenance"][COUNT] >= 1
    assert on["provenance"][COUNT] == on["model"].numeric.n_separated
    assert COUNT not in off["provenance"] and COUNT not in false["provenance"]


# ------------------------------------------------------------------------- from a JSON file to the settings of the summary
@pytest.mark.integration
@pytest.mark.parametrize("extra", [{KEY: True}, {KEY: False}, {}])
def test_the_key_of_a_json_file_is_in_the_settings_of_the_summary(tmp_path, extra):
    """run_energy_case builds its own provider, so the synthetic one of this file cannot be given to it: the case is the
    reference_constant one of test_energy_solid_reference_pressure (no CEA), 2 ms.  Omitted: the key is absent."""
    doc = {**tpl.G1, "two_phase_model": {**tpl.G1["two_phase_model"], "mode": "homogeneous_equilibrium"},
           "solver": {**tpl.G1["solver"], "burning_time_limit_s": 0.002}, "energy_model": {**tsr.ENERGY, **extra}}
    path = tmp_path / "case.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    outcome = ep.run_energy_case(gribs.config.loader.load_json_configuration(path))
    assert outcome.error is None
    settings = outcome.energy_model["settings"]
    assert {k: v for k, v in settings.items() if k == KEY} == extra and all(settings[k] is v for k, v in extra.items())


# --------------------------------------------------------------------------------------- with unchoked_policy = "stop"
def stop_run(option, **over):
    """short_run with unchoked_policy "stop" and p0_init 3e6 Pa (an assumed input: with the p0_init of the document the initial
    state of these runs is not choked)."""
    c0 = load({} if option is None else {KEY: option})
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    c = sub(**{**asdict(c0), "R_p": 0.0045, "t_max": 0.05, "blowdown": False, "sep_ratio": 0.9, "p_a": 4.0e5, "eps_nozzle": 4.0,
               "use_separation": True, "unchoked_policy": "stop", "p0_init": 3.0e6, **over})
    return ei.run_model_energy(c, ei.EnergyRunInputs(provider=tpl.PlateauProvider(), element_fractions=tpl.FRACTIONS))


@pytest.mark.fast
@pytest.mark.parametrize("option", [True, None])
def test_stop_rejects_a_separated_initial_state_as_not_choked(option):
    """Record: the initial state (sep_ratio 0.9, p_a 4e5 Pa) has regime "separated", and "stop" accepts only "choked".  The
    same with the option omitted; with use_separation false the same run goes to burnout."""
    with pytest.raises(ValueError) as info:
        stop_run(option)
    assert type(info.value) is ValueError
    assert str(info.value) == "Initial state is not choked: policy 'stop' has nothing to integrate."
    run = stop_run(option, use_separation=False)
    assert run["init_regime"] == "choked" and run["stop_burn"] == "burnout"


@pytest.mark.integration
def test_stop_with_the_option_ends_the_blowdown_with_choking_loss():
    """Record: sep_ratio 0.4, p_a 2e5 Pa; the initial state is "choked", the burn ends at burnout and the blowdown at
    choking-loss, with separated evaluations on the way.  The last node is the root of the choke margin, so the side of the
    root, and with it the regime of that node ("separated" or "subsonic"), is decided by rounding: the regime is pinned to the
    sign of the margin there, and to "separated" 1e-4 s before."""
    run = stop_run(True, sep_ratio=0.4, p_a=2.0e5, blowdown=True, t_max=5.0, blowdown_tmax=1.0)
    assert run["init_regime"] == "choked"
    assert run["stop_burn"] == "burnout" and run["stop_blow"] == "choking-loss"
    assert run["provenance"][COUNT] >= 1
    model, sol = run["model"], run["sol_blow"]
    end = model.terms(sol.y[:, -1], False, sol.t[-1])
    assert abs(end["choke_margin_numeric"]) < 1.0e-6
    assert end["nz"]["regime"] == ("separated" if end["choke_margin_numeric"] > 0.0 else "subsonic")
    t = sol.t[-1] - 1.0e-4
    assert t > sol.t[0] and model.terms(sol.sol(t), False, t)["nz"]["regime"] == "separated"
