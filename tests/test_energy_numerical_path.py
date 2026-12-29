"""A-6 stage 2, U-H25-5 group H-I (stages H, I; reports 283, 284; decision 117; PRE_REGISTRATION_R551): the numerical nozzle flow in
an energy run (gribs.energy.numerical_path, gribs.energy.isentrope_flow.find_throat_near / exit_state_near) with SYNTHETIC providers
(every number is an ASSUMED INPUT, not data; no CEA).  No assignment and no monkeypatch.

Tolerances (decision 117 item 2): continuation against the cold search: p_t 1e-6, G* and p_e 1e-9 (relative); the closed form against
the numerical flow in the limit of a single-phase ideal gas without a plateau: mdot, F and p_e 1e-8 (T1); the entropy added to the
two plateau providers: I2 the observed order of the trapezoid for dh = v dp (at least 2 - 0.3, T2), I7 h_L - h_S = T_m (s_L - s_S) 1e-8.
The constants of the numerical settings are asserted as written in decision 117.  Any check that does not pass is not loosened.
"""
import copy
import dataclasses
import functools
import math
import re
from dataclasses import asdict
from types import SimpleNamespace

import pytest
from scipy.optimize import brentq

import gribs.config.loader
from gribs.config import Config
from gribs.energy import recovery
from gribs.energy.exceptions import ExitOutOfRangeError, StateRecoveryError
from gribs.energy.isentrope import default_d_relative
from gribs.energy import numerical_path
from gribs.energy.isentrope_flow import Expansion, exit_state_near, find_throat, find_throat_near, supersonic_limit
from gribs.energy.numerical_path import (DEFAULT_SETTINGS, FOLD_WARNING_CODE, KINK_WARNING_CODE, SEPARATION_WARNING_CODE,
                                         NumericalPath, NumericalPathSettings)
from gribs.energy.nozzle_from_state import nozzle_state_from_chamber
import test_energy_integrator as tei
import test_energy_plateau_integration as tpl
import test_energy_v0_convention as v0
from test_energy_isentrope import B_E, RU, T1_TOL, T_M, Gas, orders, rel

R_GAS = RU / 24.0
N_GRID, KINK, XTOL = 200, 1.0e-3, 1.0e-10
#: the ladder of the lower end of T_bracket with 300 K added: the synthetic chambers below 2300 K have s_0 below s(500 K, p_floor)
LADDER_300 = dataclasses.replace(DEFAULT_SETTINGS, T_ladder_K=(300.0,) + DEFAULT_SETTINGS.T_ladder_K)


def make_config(**over):
    c0 = gribs.config.loader.configuration_from_document(
        {**tpl.G1, "two_phase_model": {**tpl.G1["two_phase_model"], "mode": "homogeneous_equilibrium"}, "energy_model": tpl.ENERGY}).config
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    return sub(**{**asdict(c0), "rtol": 1.0e-8, "R_p": 0.0045, **over})


def numeric_path(provider, settings=DEFAULT_SETTINGS, **over):
    c = make_config(**over)
    return c, NumericalPath(c, SimpleNamespace(provider=provider), settings)


NOT_PLATEAU = SimpleNamespace(on_plateau=False, phi=None)
At0 = 1.0e-3


def call(path, c, T, p, eps, rec=NOT_PLATEAU, gamma=1.4, key=None):
    """One call of the dispatcher for an ideal-gas chamber (Yg = 1, R_eff = Ru / 24, gamma_s = gamma)."""
    return path.nozzle(rec=rec, p_stag=p, T_stag=T, R_eff=R_GAS, gamma_s=gamma, Yg=1.0, At=At0, Ae=eps * At0, c=c, B_e=B_E,
                       key=key if key is not None else (T, p, eps), t=0.0)


def closed(c, T, p, eps, gamma=1.4):
    return nozzle_state_from_chamber(p, T, R_GAS, gamma, 1.0, At0, eps * At0, c)


@functools.lru_cache(maxsize=None)
def case_b():
    return tpl.run_case()


# ------------------------------------------------------------------------------------------------------- the settings
@pytest.mark.fast
def test_n01_the_default_settings_are_those_of_decision_117():
    s = NumericalPathSettings()
    assert (s.n_grid, s.p_floor_ratio, s.ln_p_xtol, s.kink_dlnp) == (400, 1.0e-3, 1.0e-10, 1.0e-4)
    assert (s.plateau_dlnp, s.gate_band, s.bracket_width) == (0.025, 0.1, 0.05)
    assert s.T_ladder_K == (500.0, 800.0, 1000.0, 1200.0, 1500.0, 1800.0) and s.continuation is True
    assert DEFAULT_SETTINGS == s


@pytest.mark.fast
def test_n02_d_relative_is_the_one_of_the_plateau_bounds_of_the_recovery():
    """The temperatures at which recovery.plateau_bounds calls the provider are T_m -+ d_relative T_m with the d_relative of the run."""
    c, path = numeric_path(Gas(T_m=T_M))
    seen = []

    class Recorder:
        def tp(self, T, p, B_e):
            seen.append(T)
            return tpl.PlateauProvider().tp(T, p, B_e)

    tr = c.energy.condensed.transitions[0]
    recovery.plateau_bounds(1.0e-3, {"C": 0.3, "H": 0.7}, tr, Recorder(), c.energy.condensed, c.energy.recovery)
    d = path.d_relative
    assert d == default_d_relative(c.energy.recovery.root_tolerance)
    assert (tr.melting_temperature_K - d * tr.melting_temperature_K) in seen and (tr.melting_temperature_K + d * tr.melting_temperature_K) in seen


# ------------------------------------------------------------------------ I2 and I7 of the entropy of the plateau providers
PROVIDERS = [("plateau_integration", tpl.PlateauProvider, tpl.T_M, tpl.LATENT), ("v0_convention", v0.PlateauProvider, v0.T_M, v0.H_L_REF - v0.H_S_REF)]


def _h(st, T):
    return st.u_J_per_kg + st.n_gas_per_kg * RU * T


@pytest.mark.fast
@pytest.mark.parametrize("name,cls,T_m,L", PROVIDERS)
def test_n03_i7_the_enthalpy_jump_is_t_m_times_the_entropy_jump(name, cls, T_m, L):
    prov, delta = cls(), 1.0e-9 * T_m
    for p in (1.0e6, 3.0e6):
        lo, hi = prov.tp(T_m - delta, p, B_E), prov.tp(T_m + delta, p, B_E)
        assert rel(_h(hi, T_m + delta) - _h(lo, T_m - delta), T_m * (hi.entropy_J_per_kgK - lo.entropy_J_per_kgK)) <= T1_TOL
        assert rel(T_m * (hi.entropy_J_per_kgK - lo.entropy_J_per_kgK), 0.3 * L) <= 1.0e-6     # the jump per kg of products is Yc L (plus the 2 delta of sensible heat)


@pytest.mark.fast
@pytest.mark.parametrize("name,cls,T_m,L", PROVIDERS)
def test_n04_i2_dh_equals_v_dp_above_the_plateau_with_the_observed_order_of_the_trapezoid(name, cls, T_m, L):
    prov, p0 = cls(), 5.0e6
    st = prov.tp(3000.0, p0, B_E)
    exp = Expansion(prov, B_E, st.entropy_J_per_kgK, _h(st, 3000.0), p0, 1.0e3, (100.0, 5000.0), T_m=T_m, d_relative=1.0e-9)
    assert exp.has_plateau and 1.0e3 < exp.p_low < exp.p_high < p0
    errors = []
    for k in range(5):
        n = 4 * 2 ** k
        xs = [math.log(p0) + (math.log(exp.p_high) - math.log(p0)) * i / n for i in range(n + 1)]
        pts = [exp.state_at(math.exp(x)) for x in xs]
        assert all(q.status == "ok" for q in pts)
        f = [q.p_Pa * q.v_m3_per_kg for q in pts]
        dh = pts[-1].h_J_per_kg - pts[0].h_J_per_kg
        errors.append(abs((xs[1] - xs[0]) * (0.5 * f[0] + sum(f[1:-1]) + 0.5 * f[-1]) - dh) / abs(dh))
    orders(errors, 2.0)


# ------------------------------------------------------------------------------------------------------------ the gate
@pytest.mark.fast
def test_n05_without_a_declared_transition_the_closed_form_is_returned_unchanged_and_no_provider_call_is_made():
    run = tei.base_run()
    assert run["provenance"]["numerical_path_evaluations"] == 0 and run["provenance"]["numerical_path_switches"] == 0
    assert run["provenance"]["throat_kink_evaluations"] == 0 and run["provenance"]["closed_form_evaluations"] > 0
    assert run["warnings"] == []
    calls = []

    class Counting:
        def tp(self, T, p, B_e):
            calls.append((T, p))
            return Gas().tp(T, p, B_e)

    c = make_config()
    plain = dataclasses.replace(c.energy, condensed=dataclasses.replace(c.energy.condensed, transitions=(), latent_heat_check_tolerance_rel=None))
    c0 = type("C", (), {"energy": plain})()
    path = NumericalPath(c0, SimpleNamespace(provider=Counting()))
    nz, margin = call(path, c, 3000.0, 5.0e6, 2.0)
    assert nz == closed(c, 3000.0, 5.0e6, 2.0) and margin is None and calls == [] and not path.declared


@pytest.mark.fast
def test_n05b_an_exit_below_p_floor_is_not_found_and_the_message_names_p_floor():
    """The supersonic scan ends at p_floor = p_c * p_floor_ratio; the failure keeps the leading sentence of the not_found and names
    p_floor, the last grid point (p, T, area ratio) and the requested area ratio.  Synthetic ideal gas (ASSUMED INPUT)."""
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    p, eps = 5.0e6, 1.0e4
    p_floor = p * DEFAULT_SETTINGS.p_floor_ratio
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, 3500.0, p, eps)
    msg = str(caught.value)
    assert "not_found: the supersonic branch does not reach the area ratio on the grid" in msg
    assert f"p_floor = {p_floor!r} Pa" in msg and f"the requested area ratio is {eps!r}" in msg
    assert "last grid point: p = " in msg and " K, area ratio = " in msg
    assert msg.count("last grid point") == 1 and msg.count("the requested area ratio is") == 1      # no duplicate of the ExitState text


@pytest.mark.fast
def test_n05c_no_lower_end_of_t_bracket_names_p_floor_and_the_entropy_difference_at_the_lower_end():
    """A gamma = 1.2 chamber on the plateau (T = T_m = 2000 K, phi = 0.4) with p_floor_ratio = 1e-7 and the default ladder (lowest point
    500 K): cp ln(2000 / 500) + latent term = 8.3 R + 1.4 R < R ln(1e7) = 16.1 R, so the isentrope reaches p_floor below 500 K and
    s(500 K, p_floor) > s_0.  The message keeps the leading sentence and adds p_floor, p_floor_ratio and s - s_0 (synthetic ideal gas,
    ASSUMED INPUT)."""
    settings = dataclasses.replace(DEFAULT_SETTINGS, p_floor_ratio=1.0e-7)
    c, path = numeric_path(Gas(gamma=1.2, report_gamma_s=1.2, T_m=T_M), settings)
    p = 5.0e6
    p_floor = p * settings.p_floor_ratio
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, T_M, p, 4.0, rec=SimpleNamespace(on_plateau=True, phi=0.4), gamma=1.2)
    msg = str(caught.value)
    assert msg.startswith("no lower end of T_bracket in ")
    assert "satisfies s(T, p_floor) < s_0 with a converged equilibrium at both pressures (s_0 = " in msg
    assert f"p_floor = {p_floor!r} Pa" in msg and f"p_floor_ratio = {p_floor / p!r}" in msg
    low = path.provider.tp(settings.T_ladder_K[0], p_floor, B_E).entropy_J_per_kgK
    delta = path.d_relative * T_M
    s_0 = 0.6 * path.provider.tp(T_M - delta, p, B_E).entropy_J_per_kgK + 0.4 * path.provider.tp(T_M + delta, p, B_E).entropy_J_per_kgK
    assert low > s_0
    assert f"s - s_0 = {low - s_0:.10g} J/(kg K)" in msg
    assert "the isentrope reaches p_floor below T_ladder[0]" in msg
    assert "p_floor_ratio = 1e-07;" in msg and f"p_floor_ratio = {settings.p_floor_ratio!r};" in msg


@pytest.mark.fast
def test_n05d_the_message_shows_p_floor_ratio_as_set_not_as_p_floor_over_p_0():
    """For a (p_0, p_floor_ratio) pair where (p_0 * ratio) / p_0 is not the set value in floating point, the message shows the set
    value's repr.  Synthetic ideal gas (ASSUMED INPUT)."""
    pairs = [(k * 1.0e5, r) for k in range(10, 400) for r in (1.0e-3, 1.0e-4, 1.0e-5, 1.0e-6, 1.0e-7, 3.0e-6, 2.0e-5) if (k * 1.0e5 * r) / (k * 1.0e5) != r]
    assert pairs                                       # pairs whose computed quotient would show a different repr exist
    p, ratio = pairs[0]
    settings = dataclasses.replace(DEFAULT_SETTINGS, p_floor_ratio=ratio)
    c, path = numeric_path(Gas(gamma=1.2, report_gamma_s=1.2, T_m=T_M), settings)
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, T_M, p, 4.0, rec=SimpleNamespace(on_plateau=True, phi=0.4), gamma=1.2)
    msg = str(caught.value)
    assert msg.startswith("no lower end of T_bracket in ")
    assert f"p_floor_ratio = {ratio!r};" in msg and f"p_floor_ratio = {(p * ratio) / p!r};" not in msg


_LADDER_REST = DEFAULT_SETTINGS.T_ladder_K[1:]        # (800, 1000, ...)


def _frozen_exit(ratio, ladder, eps):
    """gamma = 1.2, T_c = 2909 K, p_c = 5 MPa, frozen ideal gas: returns (p_e / p_c, T_e from the enthalpy balance, analytic T_e)."""
    gam, T_c, p_c = 1.2, 2909.0, 5.0e6
    settings = dataclasses.replace(DEFAULT_SETTINGS, p_floor_ratio=ratio, T_ladder_K=ladder)
    c, path = numeric_path(Gas(gamma=gam, report_gamma_s=gam), settings, p_a=1.0e3, Cd=1.0, eta_thrust=1.0)
    r, _margin = call(path, c, T_c, p_c, eps, gamma=gam)
    assert r["regime"] == "choked" and path.last.numeric
    T_e = T_c - r["ve"] ** 2 / (2.0 * gam / (gam - 1.0) * R_GAS)
    return r["pe"] / p_c, T_e, T_c * (r["pe"] / p_c) ** ((gam - 1.0) / gam)


@pytest.mark.fast
def test_n05e_a_ladder_starting_above_the_isentrope_temperature_at_p_floor_raises_state_recovery_error():
    """T(p_floor) = T_c (p_floor / p_c)^((gamma - 1) / gamma) = 2909 * 10^(-5/6) = 427 K for gamma = 1.2, p_floor_ratio = 1e-5; a ladder
    starting at 500 K > 427 K has s(500 K, p_floor) > s_0.  The error is raised at the first call of the flow (synthetic ideal gas)."""
    settings = dataclasses.replace(DEFAULT_SETTINGS, p_floor_ratio=1.0e-5, T_ladder_K=(500.0,) + _LADDER_REST)
    c, path = numeric_path(Gas(gamma=1.2, report_gamma_s=1.2), settings, p_a=1.0e3)
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, 2909.0, 5.0e6, 100.0, gamma=1.2)
    msg = str(caught.value)
    assert "p_floor" in msg and "T_ladder" in msg


@pytest.mark.fast
def test_n05f_a_ladder_starting_below_the_isentrope_temperature_at_p_floor_passes_and_matches_the_analytic_exit():
    eps = 30.0                                          # the exit pressure is above p_floor (area ratio of p_floor is larger)
    pr, T_e, T_an = _frozen_exit(1.0e-5, (300.0, 400.0, 500.0) + _LADDER_REST, eps)
    assert pr > 1.0e-5 and rel(T_e, T_an) <= 1.0e-9


@pytest.mark.fast
@pytest.mark.parametrize("low", [(400.0, 500.0), (500.0,)])
def test_n05g_the_exit_does_not_depend_on_the_lower_end_of_the_ladder_when_all_ladders_pass(low):
    """p_floor_ratio = 1e-4: T(p_floor) = 0.2154 T_c = 627 K > 500 K, so every lower end 300, 400, 500 K passes with equal values."""
    eps = 30.0
    ref = _frozen_exit(1.0e-4, (300.0, 400.0, 500.0) + _LADDER_REST, eps)
    got = _frozen_exit(1.0e-4, low + _LADDER_REST, eps)
    assert rel(got[0], ref[0]) <= 1.0e-9 and rel(got[1], ref[1]) <= 1.0e-9


@pytest.mark.fast
def test_n06b_the_gate_boundary_at_t_stag_equal_to_t_m_is_closed_form_and_the_next_float_above_is_not():
    """_decide: `if not T_stag > Tm` -> "T_stag <= T_m" (closed form); the next float above T_m passes this gate and is judged by x
    (eps = 1.7 gives x < -band here, as in n06).  The decision is read from path.last.gate_reason; the flow of the upper state is not
    asserted (synthetic ideal gas)."""
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    p = 5.0e6
    nz, m = call(path, c, T_M, p, 1.7)
    assert path.last.gate_reason == "T_stag <= T_m" and not path.last.numeric and nz == closed(c, T_M, p, 1.7) and m is None
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)     # a fresh path: the decision is cached per (key, At)
    # the closed-form gate returns without raising; this raise (the synthetic chamber at T_m with default T_ladder_K[0] = 500 K, as in
    # n05c) shows that the gate was passed and the numerical flow ran
    with pytest.raises(StateRecoveryError, match=r"no lower end of T_bracket in \(500\.0, 800\.0, 1000\.0, 1200\.0, 1500\.0, 1800\.0\) K"):
        call(path, c, math.nextafter(T_M, math.inf), p, 1.7)


@pytest.mark.fast
def test_n06c_the_entropy_difference_at_the_lower_end_of_the_n06b_state_is_212_18_j_per_kg_k():
    """The state of n06b (synthetic ideal gas gamma = 1.4, T_m = 2000 K, latent entropy 500 J/(kg K); chamber one float above T_m,
    p = 5 MPa; p_floor = p * p_floor_ratio) gives s - s_0 = s(500 K, p_floor) - s_0 = 212.18 J/(kg K) in the StateRecoveryError message
    (MODEL_LIMITATIONS item 12 (a)).  Recorded value; rel 5e-5 is above the half unit of the last recorded digit (0.005 / 212.18 = 2.4e-5).
    """
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    p = 5.0e6
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, math.nextafter(T_M, math.inf), p, 1.7)
    msg = str(caught.value)
    m = re.search(r"s - s_0 = (\S+) J/\(kg K\)", msg)
    assert m is not None
    got = float(m.group(1))
    assert rel(got, 212.18) <= 5.0e-5
    assert got > 0.0                                    # s(500 K, p_floor) > s_0: the sign that makes the ladder fail


def _path_with_t_m(T_m, **over):
    """A path whose gate reads T_m from the declared transition (NumericalPath.__init__, numerical_path.py:136) and whose synthetic ideal-gas
    provider has the same T_m; the document is the one of make_config with melting_temperature_K = T_m (ASSUMED INPUT)."""
    energy = copy.deepcopy(tpl.ENERGY)
    energy["condensed"]["transitions"][0]["melting_temperature_K"] = T_m
    c0 = gribs.config.loader.configuration_from_document(
        {**tpl.G1, "two_phase_model": {**tpl.G1["two_phase_model"], "mode": "homogeneous_equilibrium"}, "energy_model": energy}).config
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    c = sub(**{**asdict(c0), "rtol": 1.0e-8, "R_p": 0.0045, **over})
    return c, NumericalPath(c, SimpleNamespace(provider=Gas(T_m=T_m)), DEFAULT_SETTINGS)


#: T_m, s(500 K, p_floor) - s_0 [J/(kg K)] at the chamber one float above T_m, and x = gamma_s/(gamma_s - 1) ln(T_e,closed / T_m) at
#: T_stag = 2500 K (p = 5 MPa, eps = 1.7, p_a = 1e5, gamma 1.4).  The 500 K point is below T_m for T_m = 2000, 1000, 600, 520 K
#: (no latent jump at 500 K) and above T_m for 480 K (the jump 1e6 / 480 enters s(500 K, p_floor): 2442.6 instead of the 422.5 trend).
T_M_POINTS = [
    pytest.param(2000.0, 212.1810915, -1.2900069, "the closed-form exit is below the band", True, id="2000K"),
    pytest.param(1000.0, 552.6447196, 1.1360082, "the closed-form exit is above the band", False, id="1000K"),
    pytest.param(600.0, 505.37083, 2.9238979, "the closed-form exit is above the band", False, id="600K"),
    pytest.param(520.0, 422.4750271, 3.4247509, "the closed-form exit is above the band", False, id="520K"),
    pytest.param(480.0, 2442.606351, 3.7049003, "the closed-form exit is above the band", False, id="480K"),
]


@pytest.mark.fast
@pytest.mark.parametrize("T_m,ds_500,x_2500,reason_2500,numeric_2500", T_M_POINTS)
def test_n06d_the_gate_and_the_ladder_end_at_500_k_for_t_m_of_2000_1000_600_520_480_k(T_m, ds_500, x_2500, reason_2500, numeric_2500):
    """Recorded values (synthetic ideal gas, ASSUMED INPUT; numerical_path.py: gate 193-194 and 200-203, ladder 254-283).
    (a) T_stag = 2500 K: only T_m = 2000 K has the closed-form exit below T_m (x = -1.29 < -band) and enters the numerical path
    (it passes the ladder: s_0 is large enough at 2500 K); T_m = 1000, 600, 520, 480 K have x > band = 0.1 and return the closed form.
    (b) T_stag one float above T_m: the gate passes (T_stag > T_m) and the numerical path is entered; at p = 5 MPa, p_floor_ratio = 1e-3
    the lowest ladder point 500 K has s(500 K, p_floor) > s_0 for every T_m here, so StateRecoveryError is raised at the first call
    with s - s_0 = ds_500 in the message tail "the isentrope reaches p_floor below T_ladder[0] = 500 K"; path.last stays None."""
    p = 5.0e6
    c, path = _path_with_t_m(T_m, p_a=1.0e5)
    assert path.T_m == T_m
    nz, m = call(path, c, 2500.0, p, 1.7)
    assert path.last.gate_reason == reason_2500 and path.last.numeric is numeric_2500
    assert rel(path.last.gate_x, x_2500) <= 1.0e-6
    assert (m is not None) is numeric_2500
    if not numeric_2500:
        assert nz == closed(c, 2500.0, p, 1.7)
    c, path = _path_with_t_m(T_m, p_a=1.0e5)
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, math.nextafter(T_m, math.inf), p, 1.7)
    msg = str(caught.value)
    tail = re.search(r"the isentrope reaches p_floor below T_ladder\[0\] = 500 K \(s\(T_ladder\[0\], p_floor\) - s_0 = (\S+) J/\(kg K\) > 0", msg)
    assert tail is not None and rel(float(tail.group(1)), ds_500) <= 5.0e-5
    assert f"p_floor = {p * DEFAULT_SETTINGS.p_floor_ratio!r} Pa" in msg
    assert path.last is None


@pytest.mark.fast
def test_n06_the_gate_follows_the_rule_in_each_region():
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    p = 5.0e6
    nz, m = call(path, c, 1500.0, p, 1.7)
    assert path.last.gate_reason == "T_stag <= T_m" and not path.last.numeric and nz == closed(c, 1500.0, p, 1.7) and m is None
    call(path, c, 3500.0, p, 1.5)
    assert path.last.gate_reason == "the closed-form exit is above the band" and not path.last.numeric and path.last.gate_x > 0.1
    call(path, c, 3500.0, p, 1.55)
    assert path.last.gate_reason == "the numerical path does not enter the plateau" and not path.last.numeric and 0.0 < path.last.gate_x <= 0.1
    nz, m = call(path, c, 3500.0, p, 1.65)
    assert path.last.gate_reason == "band" and path.last.numeric and -0.1 <= path.last.gate_x < 0.0 and m is not None
    nz, m = call(path, c, 3500.0, p, 1.8)
    assert path.last.numeric and path.last.gate_x < -0.1 and path.last.gate_reason.startswith("the closed-form exit is below")
    c, path = numeric_path(Gas(T_m=T_M), LADDER_300, p_a=1.0e5)
    rec = SimpleNamespace(on_plateau=True, phi=0.4)
    nz, m = call(path, c, T_M, p, 1.0, rec=rec)
    assert path.last.gate_reason == "on_plateau" and path.last.numeric and path.last.throat_class == "inside_plateau"
    # no flow: the closed form, no gate
    nz, m = call(path, c, 3500.0, 5.0e4, 1.7)
    assert nz["regime"] == "no-flow" and m is None


@pytest.mark.fast
def test_n07_counters_and_switches_count_the_calls():
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    for eps in (1.5, 1.7, 1.7, 1.5):                 # closed, numerical, numerical (cache hit counts), closed
        call(path, c, 3500.0, 5.0e6, eps)
    assert path.provenance() == {"numerical_path_evaluations": 2, "closed_form_evaluations": 2, "numerical_path_switches": 2,
                                 "throat_kink_evaluations": 0}


# ------------------------------------------------------------------ the numerical flow against the closed form (the limit)
@pytest.mark.fast
@pytest.mark.parametrize("eps", [1.0, 1.7, 3.0])
def test_n08_in_the_limit_of_a_single_phase_ideal_gas_the_numerical_flow_is_the_closed_form(eps):
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5, Cd=0.97, eta_thrust=0.95)
    T, p = 6000.0, 5.0e6                                            # the exit stays above T_m: no plateau on the path
    ref = closed(c, T, p, eps)
    r = path._numerical(NOT_PLATEAU, p, T, 1.0, At0, eps * At0, c, B_E, (T, p), None, "test")
    nz = r.nz
    assert ref["regime"] == "choked" and nz["regime"] == "choked"
    for key in ("mdot_total", "F", "pe", "ve"):
        assert rel(nz[key], ref[key]) <= T1_TOL, key
    assert r.margin > 0.0 and nz["Me"] is None and nz["A_eff"] == eps * At0


@pytest.mark.fast
def test_n09_the_unchoked_flow_has_the_ambient_exit_pressure_and_a_negative_margin_and_the_margin_changes_sign_at_the_threshold():
    T, p, eps = 3500.0, 5.0e6, 3.0
    c, path = numeric_path(Gas(T_m=T_M), p_a=4.9e6, Cd=1.0, eta_thrust=1.0)
    ref = closed(c, T, p, eps)
    r = path._numerical(NOT_PLATEAU, p, T, 1.0, At0, eps * At0, c, B_E, (T, p), None, "test")
    assert ref["regime"] == "subsonic" and r.nz["regime"] == "subsonic" and r.margin < 0.0 and r.nz["pe"] == c.p_a
    for key in ("mdot_total", "F", "ve"):
        assert rel(r.nz[key], ref[key]) <= 1.0e-6, key             # the closed form of the subsonic branch has the same gamma
    # the sign follows p_a: bracket the closed-form threshold (p_a / p_0 at the threshold)
    from gribs.energy.nozzle_from_state import _choke_threshold_pressure
    margins = []
    p_a_threshold = p / _choke_threshold_pressure(1.0, eps, 1.4)      # the chamber threshold for p_a = 1 is p_thr(1)
    for factor in (0.995, 1.005):
        c2, path2 = numeric_path(Gas(T_m=T_M), p_a=factor * p_a_threshold, Cd=1.0, eta_thrust=1.0)
        margins.append(path2._numerical(NOT_PLATEAU, p, T, 1.0, At0, eps * At0, c2, B_E, (T, p), None, "test").margin)
    assert margins[0] > 0.0 > margins[1]


# --------------------------------------------------------------- the continuation against the cold search (decision 117)
@pytest.mark.fast
def test_n10_the_continuation_agrees_with_the_cold_search_along_a_sequence_of_chambers():
    cold_settings = dataclasses.replace(DEFAULT_SETTINGS, continuation=False)
    c, warm = numeric_path(Gas(T_m=T_M), p_a=1.0e5, Cd=1.0, eta_thrust=1.0)
    _, cold = numeric_path(Gas(T_m=T_M), cold_settings, p_a=1.0e5, Cd=1.0, eta_thrust=1.0)
    eps = 1.7                                                       # a path of a hot chamber that enters the plateau
    for k in range(14):
        T, p = 3500.0 - 40.0 * k, 5.0e6 * (1.0 + 0.01 * k)
        call(warm, c, T, p, eps)
        call(cold, c, T, p, eps)
        w, k0 = warm.last, cold.last
        assert w.numeric and k0.numeric
        assert rel(w.p_t, k0.p_t) <= 1.0e-6 and rel(w.nz["mdot_total"], k0.nz["mdot_total"]) <= 1.0e-9 and rel(w.p_e, k0.p_e) <= 1.0e-9
        assert rel(w.nz["F"], k0.nz["F"]) <= 1.0e-9 and w.throat_class == k0.throat_class and w.exit_class == k0.exit_class
    assert warm.stats["throat_warm"] > 0 and warm.stats["exit_warm"] > 0 and cold.stats["throat_warm"] == 0 and cold.stats["exit_warm"] == 0


@pytest.mark.integration
def test_n11_the_continuation_agrees_with_the_cold_search_at_the_states_of_the_run_through_the_plateau():
    c, run = case_b()
    model, sol = run["model"], run["sol_burn"]
    cold_settings = dataclasses.replace(DEFAULT_SETTINGS, continuation=False)
    cold = NumericalPath(c, SimpleNamespace(provider=tpl.PlateauProvider()), cold_settings)
    warm = NumericalPath(c, SimpleNamespace(provider=tpl.PlateauProvider()))
    idx = [j for j in range(sol.t.size)]
    used = 0
    for j in idx[:: max(1, len(idx) // 30)]:
        y = sol.y[:, j]
        k = model.terms(y, True)
        args = dict(rec=k["rec"], p_stag=k["p"], T_stag=k["T"], R_eff=tpl.RU * k["rec"].n_gas_kmol / k["rec"].m_total_kg,
                    gamma_s=k["gamma_s"], Yg=k["rec"].Yg, At=k["At"], Ae=model.Ae, c=c, B_e=model.B_e(float(y[0])),
                    key=(float(y[0]), float(y[1]), k["V_free"]))
        warm.nozzle(**args)
        cold.nozzle(**args)
        w, k0 = warm.last, cold.last
        assert w.numeric == k0.numeric
        if w.numeric:
            used += 1
            assert rel(w.p_t, k0.p_t) <= 1.0e-6 and rel(w.nz["mdot_total"], k0.nz["mdot_total"]) <= 1.0e-9
            assert rel(w.p_e, k0.p_e) <= 1.0e-9 and w.throat_class == k0.throat_class
    assert used >= 5 and warm.stats["throat_warm"] > 0


# --------------------------------------------------------------------------------------------- exceptions and warnings
@pytest.mark.fast
def test_n12_an_area_ratio_beyond_the_fold_raises_the_exit_out_of_range_error_and_an_area_ratio_before_it_does_not():
    c, path = numeric_path(Gas(T_m=T_M), LADDER_300, p_a=1.0e3, Cd=1.0, eta_thrust=1.0)
    p, rec = 5.0e6, SimpleNamespace(on_plateau=True, phi=0.45)
    exp = path._expansion(rec, p, T_M, B_E, "k")
    th = find_throat(exp, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)
    lim = supersonic_limit(exp, th, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)
    ok = path._numerical(rec, p, T_M, 1.0, At0, (1.0 + 0.5 * (lim.eps_max - 1.0)) * At0, c, B_E, "k", None, "test")
    assert ok.exit_class == "choked_supersonic"
    with pytest.raises(ExitOutOfRangeError) as caught:
        path._numerical(rec, p, T_M, 1.0, At0, (1.0 + 1.5 * (lim.eps_max - 1.0)) * At0, c, B_E, "k", None, "test")
    assert ExitOutOfRangeError.code == "E_ENERGY_EXIT_OUT_OF_RANGE" and "E_ENERGY_EXIT_OUT_OF_RANGE" in str(caught.value)
    assert isinstance(caught.value, StateRecoveryError)


class _SeededPath(NumericalPath):
    """A NumericalPath whose history (the hint of the continuation) the test gives."""

    def seed(self, hint):
        self._hint = hint


def _fold_run():
    """The chamber of test_n12: two evaluations at an area ratio beyond the fold, the second with the hint of a root downstream of
    p_low (the history that the continuation follows); then the same chamber at an area ratio before the fold."""
    c = make_config(p_a=1.0e3, Cd=1.0, eta_thrust=1.0)
    path = _SeededPath(c, SimpleNamespace(provider=Gas(T_m=T_M)), LADDER_300)
    p, rec = 5.0e6, SimpleNamespace(on_plateau=True, phi=0.45)
    exp = path._expansion(rec, p, T_M, B_E, "k")
    th = find_throat(exp, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)
    lim = supersonic_limit(exp, th, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)
    eps = 1.0 + 1.5 * (lim.eps_max - 1.0)
    x_root = brentq(lambda x: th.G_star / exp._G(math.exp(x)) - eps, math.log(exp.p_floor), math.log(exp.p_low) - 0.1)
    out = []
    for k, (e, hint) in enumerate(((eps, math.exp(x_root)), (eps, math.exp(x_root)), (1.0 + 0.5 * (lim.eps_max - 1.0), None))):
        path.seed(None if hint is None else {"throat_class": th.classification, "r_t": th.p_t_Pa / p, "r_e": hint / p})
        nz, _ = path.nozzle(rec=rec, p_stag=p, T_stag=T_M, R_eff=R_GAS, gamma_s=1.4, Yg=1.0, At=At0, Ae=e * At0, c=c, B_e=B_E,
                            key=("fold", k), t=0.5 + k)
        out.append((nz, path.last))
    return path, out


@pytest.mark.fast
def test_n12b_an_exit_beyond_the_fold_is_counted_with_one_warning_and_an_exit_before_it_is_not():
    path, out = _fold_run()
    assert [r.exit_fold for _, r in out] == ["beyond_fold", "beyond_fold", "none"]
    assert path.stats["exit_warm"] == 2
    w = path.warnings()
    assert [x["code"] for x in w] == [FOLD_WARNING_CODE] and w[0]["severity"] == "warning"
    assert w[0]["context"] == {"evaluations": 2, "first_time_s": 0.5} and "E_ENERGY_EXIT_OUT_OF_RANGE" in w[0]["message"]
    prov = path.provenance()
    assert prov["exit_beyond_fold_evaluations"] == 2 and "exit_fold_undetermined_evaluations" not in prov


@pytest.mark.fast
def test_n12c_the_fold_diagnostic_does_not_change_the_values_of_the_continuation():
    """The values of a beyond-fold evaluation are those of exit_state_near alone (which does not call the diagnostic)."""
    path, out = _fold_run()
    nz, r = out[1]
    assert r.exit_fold == "beyond_fold"
    exp = path._expansion(SimpleNamespace(on_plateau=True, phi=0.45), 5.0e6, T_M, B_E, "again")
    th = find_throat_near(exp, p_hint=r.p_t, width=DEFAULT_SETTINGS.bracket_width, ln_p_xtol=DEFAULT_SETTINGS.ln_p_xtol,
                          kink_dlnp=DEFAULT_SETTINGS.kink_dlnp)
    eps = nz["A_eff"] / At0
    ex = exit_state_near(exp, th, eps=eps, p_a=1.0e3, eta=1.0, A_t=At0, p_exit_hint=r.p_e, width=DEFAULT_SETTINGS.bracket_width)
    assert rel(nz["pe"], ex.p_e_Pa) <= 1.0e-9 and rel(nz["mdot"], ex.mdot_kg_per_s) <= 1.0e-9 and rel(nz["F"], ex.F_N) <= 1.0e-9
    assert nz["regime"] == "choked"


@pytest.mark.fast
def test_n12d_an_undetermined_fold_test_is_counted_apart_and_gives_no_warning():
    _, path = numeric_path(Gas(T_m=T_M))
    path._count(True, numerical_path._Record(True, exit_fold="undetermined"), 0.0)
    assert path.warnings() == [] and path.fold["count"] == 0
    prov = path.provenance()
    assert prov["exit_fold_undetermined_evaluations"] == 1 and "exit_beyond_fold_evaluations" not in prov


@pytest.mark.fast
def test_n13_a_provider_without_entropy_stops_where_the_flow_needs_it_and_not_elsewhere():
    c, path = numeric_path(Gas(T_m=T_M, with_entropy=False), p_a=1.0e5)
    nz, m = call(path, c, 1500.0, 5.0e6, 1.7)                                            # T_stag <= T_m: the closed form, no entropy needed
    assert m is None and not path.last.numeric
    nz, m = call(path, c, 3500.0, 5.0e6, 1.5)                                            # above the band: the closed form
    assert m is None and not path.last.numeric
    with pytest.raises(StateRecoveryError, match="entropy"):
        call(path, c, 3500.0, 5.0e6, 1.7)                                                # below the band: numerical, no entropy
    with pytest.raises(StateRecoveryError, match="entropy"):
        call(path, c, 3500.0, 5.0e6, 1.6)                                                # in the band: the exact judgement needs it


@pytest.mark.fast
def test_n14_the_separation_warning_is_recorded_when_the_condition_holds_and_not_otherwise():
    # choked, eps > 1, use_separation, p_e < sep_ratio p_a  -> recorded once per code, regime stays choked
    c, path = numeric_path(Gas(T_m=T_M), p_a=2.0e6, use_separation=True, sep_ratio=0.4)
    nz, m = call(path, c, 3500.0, 5.0e6, 1.7)
    assert path.last.numeric and path.last.p_e < 0.4 * c.p_a and nz["regime"] == "choked"
    w = path.warnings()
    assert [x["code"] for x in w] == [SEPARATION_WARNING_CODE] and w[0]["severity"] == "warning" and w[0]["context"]["evaluations"] == 1
    assert 0.0 < w[0]["context"]["min_pe_over_pa"] < 0.4 and w[0]["context"]["first_time_s"] == 0.0
    for kw, eps in ((dict(use_separation=False), 1.7), (dict(use_separation=True), 1.0)):          # no separation model / eps = 1
        c2, p2 = numeric_path(Gas(T_m=T_M), p_a=2.0e6, sep_ratio=0.4, **kw)
        call(p2, c2, 3500.0, 5.0e6, eps)
        assert p2.last.numeric is (eps > 1.0) and p2.warnings() == []
    c3, p3 = numeric_path(Gas(T_m=T_M), p_a=1.0e5, use_separation=True, sep_ratio=0.4)       # p_e above 0.4 p_a: no warning
    call(p3, c3, 3500.0, 5.0e6, 1.7)
    assert p3.last.numeric and p3.last.p_e >= 0.4 * c3.p_a and p3.warnings() == []


@pytest.mark.fast
def test_n14b_closed_form_separates_where_numerical_path_stays_choked():
    """H-27 (ROADMAP item 3, report 419 section 1): the same chamber state, area ratio, p_a and sep_ratio give two regimes.

    The closed form (nozzle_state_from_chamber -> gribs.nozzle._nozzle_flow, nozzle.py:160) sets regime = "separated" when
    use_separation, eps > 1 and p_e < sep_ratio p_a, and takes the thrust of the separated flow (exit at p_sep, area eps_sep At).
    The numerical path (numerical_path.py, around lines 334-341) has no separation branch: it keeps regime = "choked" with the full exit
    area, and only records SEPARATION_WARNING_CODE (test_n14).  This test pins that present difference; it does not say which is right.
    Only the two regimes and the sign and non-zero of the thrust difference are asserted, no magnitude.  No CEA, no module variable changed.
    """
    c, path = numeric_path(Gas(T_m=T_M), p_a=2.0e6, use_separation=True, sep_ratio=0.4)
    T, p, eps = 3500.0, 5.0e6, 1.7
    cf = closed(c, T, p, eps)
    nz, m = call(path, c, T, p, eps)
    assert path.last.numeric and cf["regime"] == "separated" and nz["regime"] == "choked"
    diff = nz["F"] - cf["F"]
    assert diff != 0.0 and diff < 0.0


@pytest.mark.fast
def test_n15_a_throat_at_the_plateau_entry_is_recorded_as_one_warning_with_the_count_and_the_first_time():
    c, path = numeric_path(Gas(T_m=T_M), LADDER_300, p_a=1.0e5, Cd=1.0, eta_thrust=1.0)
    for k in range(3):
        path.nozzle(rec=NOT_PLATEAU, p_stag=5.0e6, T_stag=2340.0 + 0.001 * k, R_eff=R_GAS, gamma_s=1.4, Yg=1.0, At=At0, Ae=1.0 * At0, c=c,
                    B_e=B_E, key=("kink", k), t=0.5 + k)
        assert path.last.numeric and path.last.throat_class == "kink_at_plateau_entry"
    w = path.warnings()
    assert [x["code"] for x in w] == [KINK_WARNING_CODE] and w[0]["context"] == {"evaluations": 3, "first_time_s": 0.5}
    assert "independent confirmation" in w[0]["message"] and "report 282" in w[0]["message"]
    assert path.provenance()["throat_kink_evaluations"] == 3


# -------------------------------------------------------------------------------- the runs of the existing synthetic tests
@pytest.mark.integration
def test_n16_the_run_through_the_plateau_records_the_numerical_path_in_the_provenance_and_the_warning():
    c, run = case_b()
    prov = run["provenance"]
    assert prov["numerical_path_evaluations"] > 0 and prov["closed_form_evaluations"] > 0 and prov["numerical_path_switches"] > 0
    assert prov["gamma_s_min"] == prov["gamma_s_max"] == 1.2                             # the states off the plateau
    assert prov["gamma_s_plateau_interpolated_min"] is not None and prov["gamma_s_plateau_interpolated_max"] is not None
    assert abs(prov["gamma_s_plateau_interpolated_min"] - 1.2) < 1.0e-9 and abs(prov["gamma_s_plateau_interpolated_max"] - 1.2) < 1.0e-9
    assert run["stop_burn"] == "burnout"
    codes = [w["code"] for w in run["warnings"]]
    assert codes == ([KINK_WARNING_CODE] if prov["throat_kink_evaluations"] else [])
    assert run["integration_budget"]["rhs_calls"] < 2000


@pytest.mark.integration
def test_n17_the_gamma_range_is_none_when_no_state_is_off_a_plateau():
    # the provenance of a run whose declared states never left a plateau cannot be made cheaply; the helper is checked directly
    import gribs.simulation.energy_integrator as ei
    assert ei._finite_or_none(math.inf) is None and ei._finite_or_none(-math.inf) is None and ei._finite_or_none(1.2) == 1.2


# ------------------------------------------------------------------------------------- Yg rounded at the entry (H-26)
@pytest.mark.fast
def test_round_gas_mass_fraction():
    from gribs.energy.numerical_path import YG_ROUNDOFF_TOL, round_gas_mass_fraction
    assert YG_ROUNDOFF_TOL == 1.0e-12
    assert round_gas_mass_fraction(1.0000000000000002) == 1.0
    assert round_gas_mass_fraction(1.0 + 1.0e-9) == 1.0 + 1.0e-9
    assert round_gas_mass_fraction(0.85) == 0.85
    assert round_gas_mass_fraction(0.0) == 0.0


@pytest.mark.fast
def test_nozzle_entry_rounds_yg_above_one_by_roundoff():
    """Yg = 1 + 1 ulp reaches nozzle_state_from_chamber (p_stag > p_a, closed form, T_stag <= T_m) without ThermochemistryError."""
    yg = 1.0000000000000002
    c, path = numeric_path(None)
    nz, margin = path.nozzle(rec=NOT_PLATEAU, p_stag=2.0e6, T_stag=1500.0, R_eff=R_GAS, gamma_s=1.4, Yg=yg, At=At0, Ae=4.0 * At0,
                             c=c, B_e=B_E, key=("yg", 1), t=0.0)
    assert nz["regime"] == "choked" and nz["gas_mass_fraction"] == 1.0 and margin is None
    ref = closed(c, 1500.0, 2.0e6, 4.0)
    assert nz["mdot"] == ref["mdot"] and nz["F"] == ref["F"]


class _Cold:
    """A frozen ideal gas that reports the condensed species 'C(gr)' (mass fraction 0.01) at T below T_cut (synthetic backend)."""

    def __init__(self, T_cut, species="C(gr)"):
        self.inner, self.T_cut, self.species = Gas(gamma=1.2, report_gamma_s=1.2), T_cut, species

    def tp(self, T, p, B_e):
        st = self.inner.tp(T, p, B_e)
        if self.T_cut is not None and T < self.T_cut:
            st = dataclasses.replace(st, condensed_mass_fraction={self.species: 0.01})
        return st


def _undeclared_run(provider, eps=30.0):
    settings = dataclasses.replace(DEFAULT_SETTINGS, p_floor_ratio=1.0e-5, T_ladder_K=(300.0, 400.0, 500.0) + _LADDER_REST)
    c, path = numeric_path(provider, settings, p_a=1.0e3, Cd=1.0, eta_thrust=1.0)
    r, _margin = call(path, c, 2909.0, 5.0e6, eps, gamma=1.2)
    return path, r


@pytest.mark.fast
def test_n18_an_undeclared_condensed_species_is_recorded_at_its_first_point_without_changing_the_flow():
    T_cut, eps = 1500.0, 30.0
    path, r = _undeclared_run(_Cold(T_cut), eps)
    d = path.last.undeclared_condensed
    assert d is not None and d["species"] == ["C(gr)"]
    assert d["T_K"] < T_cut and 1.0 <= d["area_ratio"] <= eps * (1.0 + 1.0e-6) and 0.0 < d["p_Pa"] < 5.0e6
    cache = path._exp._cache
    above = [p for p in cache if p > d["p_Pa"] and cache[p].status == "ok" and cache[p].region == "single_phase"
             and p <= path.last.p_t]
    assert above and cache[min(above)].T_K >= T_cut           # the previous point on the supersonic side is above the threshold
    # (b) no condensed species: no record; (c) the flow is the same
    path0, r0 = _undeclared_run(_Cold(None), eps)
    assert path0.last.undeclared_condensed is None
    gam = 1.2
    assert r["regime"] == "choked" and r0["regime"] == "choked"
    T_e = [2909.0 - x["ve"] ** 2 / (2.0 * gam / (gam - 1.0) * R_GAS) for x in (r, r0)]
    assert r["pe"] == r0["pe"] and r["ve"] == r0["ve"] and T_e[0] == T_e[1]


@pytest.mark.fast
def test_n19_a_declared_species_is_not_recorded():
    declared = make_config().energy.condensed.phases[0].species
    path, _ = _undeclared_run(_Cold(1500.0, species=declared))
    assert path.last.undeclared_condensed is None


def _T_exit(eps):
    _p, r = _undeclared_run(_Cold(None), eps)
    return 2909.0 - r["ve"] ** 2 / (2.0 * 1.2 / 0.2 * R_GAS)


@pytest.mark.fast
def test_n20_the_diagnostic_considers_only_points_inside_the_exit_and_takes_the_highest_pressure():
    eps = 3.0
    T_cut_down = 0.5 * (_T_exit(eps) + _T_exit(30.0))          # the species appears only below the exit of eps = 3
    path, r = _undeclared_run(_Cold(T_cut_down), eps)
    assert path.last.undeclared_condensed is None                 # (a) downstream of the exit only
    T_cut_in = 0.5 * (_T_exit(eps) + 2909.0)                      # (b) the species appears inside the exit
    path, r = _undeclared_run(_Cold(T_cut_in), eps)
    d = path.last.undeclared_condensed
    assert d is not None and d["species"] == ["C(gr)"] and d["p_Pa"] >= r["pe"] and d["area_ratio"] <= eps * (1.0 + 1.0e-6)
    cache = path._exp._cache
    higher = [p for p in cache if d["p_Pa"] < p <= path.last.p_t and cache[p].status == "ok" and cache[p].region == "single_phase"]
    assert all(cache[p].T_K >= T_cut_in for p in higher)


@pytest.mark.fast
def test_n21_undeclared_condensed_matches_within_rel_1e8_after_an_earlier_call_with_a_larger_eps():
    """The diagnostic of a call at eps 3 agrees with that of a fresh path to rel 1e-8 after an earlier call with eps 30.

    Points downstream of the exit do not enter (see n22). Different cached points inside the exit change T and p by a
    relative difference of about 1e-10 (report 404), so the comparison is approximate; the tolerance rel=1e-8 is that
    difference times 100. The assert compares T_K, p_Pa and area_ratio, each with the same rel=1e-8. The value of about
    1e-10 was measured for T and p only; the relative difference of area_ratio was not measured in report 404.
    """
    T_cut = 0.5 * (_T_exit(3.0) + 2909.0)
    settings = dataclasses.replace(DEFAULT_SETTINGS, p_floor_ratio=1.0e-5, T_ladder_K=(300.0, 400.0, 500.0) + _LADDER_REST)

    def run(first):
        c, path = numeric_path(_Cold(T_cut), settings, p_a=1.0e3, Cd=1.0, eta_thrust=1.0)
        if first is not None:
            call(path, c, 2909.0, 5.0e6, first, gamma=1.2)
        call(path, c, 2909.0, 5.0e6, 3.0, gamma=1.2)
        return path.last.undeclared_condensed

    fresh, warm = run(None), run(30.0)
    assert fresh is not None and fresh["species"] == ["C(gr)"]
    assert warm is not None and fresh["species"] == warm["species"]
    for k in ("T_K", "p_Pa", "area_ratio"):         # the point is found by a bracket search: equal to the solver tolerance
        assert warm[k] == pytest.approx(fresh[k], rel=1.0e-8)


@pytest.mark.fast
def test_n22_points_downstream_of_the_exit_cached_by_an_earlier_larger_eps_call_do_not_set_the_diagnostic():
    T_cut = 0.5 * (_T_exit(3.0) + _T_exit(30.0))          # the species appears only downstream of the exit of eps = 3
    settings = dataclasses.replace(DEFAULT_SETTINGS, p_floor_ratio=1.0e-5, T_ladder_K=(300.0, 400.0, 500.0) + _LADDER_REST)
    c, path = numeric_path(_Cold(T_cut), settings, p_a=1.0e3, Cd=1.0, eta_thrust=1.0)
    call(path, c, 2909.0, 5.0e6, 30.0, gamma=1.2)
    big = path.last.undeclared_condensed
    assert big is not None and big["species"] == ["C(gr)"]        # the downstream point is in the cache now
    call(path, c, 2909.0, 5.0e6, 3.0, gamma=1.2)
    assert path.last.undeclared_condensed is None
