"""ROADMAP item 4 (AUTO-20261201-01), recorded 2026-12-01: what the numerical nozzle path does when the isentrope needs a temperature
below the lowest point of the T_lo ladder (500 K, NumericalPathSettings.T_ladder_K[0]).  Synthetic ideal gas (every number is an
ASSUMED INPUT, no CEA); no assignment and no monkeypatch of module variables.

Source (HEAD of this unit):
  src/gribs/energy/numerical_path.py:74   T_ladder_K = (500, 800, 1000, 1200, 1500, 1800); p_floor = p_0 * p_floor_ratio (1e-3), line 232
  src/gribs/energy/numerical_path.py:233  T_lo = self._T_lo(s_0, p_stag, p_floor, B_e)
  src/gribs/energy/numerical_path.py:254-283  _T_lo: the first ladder point with a converged equilibrium at p_0 and p_floor and
      s(T, p_floor) < s_0 is returned; if none, StateRecoveryError "no lower end of T_bracket in (...) K ..." (lines 281-283), with the
      tail "the isentrope reaches p_floor below T_ladder[0] = 500 K ..." (line 277) when the lowest point converged.
  src/gribs/energy/numerical_path.py:157-159, 189-205  the gate: no declared transition or "no-flow" -> closed form; T_stag <= T_m
      (line 193) -> closed form; closed-form exit above the band -> closed form; otherwise (or on the plateau, line 191) -> _numerical.

Result recorded here: the error is NOT caught inside NumericalPath.nozzle (lines 153-166) and there is no switch to the closed form for
this case; the exception propagates from nozzle() before _count() runs, so n_numeric and n_closed do not change.  The temperature
T(p_floor) = T_stag (p_floor / p_0)^((gamma - 1) / gamma) of the isentrope of an ideal gas is what is compared with 500 K.
Reachability through run_simulation: the gate sends a run to _numerical only when T_stag > T_m (or on the plateau) and the closed-form
exit temperature is below T_m exp(-band (gamma - 1) / gamma); T(p_floor) < 500 K then needs T_stag below 500 / (p_floor_ratio)^((gamma-1)/gamma)
(plain ideal gas without latent term; gamma 1.4: 3597 K, 1.2: 1581 K), so it is reachable for a declared transition with T_m under that value (shown below with the synthetic T_m = 2000 K, gamma = 1.4,
T_stag = 2200 K; the provider's latent entropy LATENT / T_m lowers T(p_floor) to 462 K, see _t_floor_with_latent).  Recorded only: the 500 K lower end is the limit of the applicability of the numerical path; this is not changed here.

AUTO-20261201-27 (tests tlo08-tlo13): the cases (a) ladder passes (control), (b) the closed-form exit is below 500 K, (c) the exit is not
reached down to p_floor, (d) a declared T_m at or below 500 K.  Added lines of src read: numerical_path.py:317-320 (StateRecoveryError
"the numerical nozzle flow failed (throat: ...; exit: not_found ...)" naming p_floor and the last grid point), 136 (T_m of the first
declared transition), 193-194 (T_stag <= T_m).  The reason for 500 K and for p_floor_ratio = 1e-3 and their effect on results are not
decided here; the numbers below are the recorded present behaviour of the synthetic providers.
"""
import dataclasses
import math
from types import SimpleNamespace

import pytest

from gribs.energy.exceptions import StateRecoveryError
from gribs.energy.numerical_path import DEFAULT_SETTINGS, NumericalPath
from test_energy_isentrope import LATENT, RU, T_M, Gas
from test_energy_numerical_path import call, closed, make_config, numeric_path

P0, EPS = 5.0e6, 1.8


def _t_floor(T_c, gamma=1.4):
    """T at p_floor of the isentrope of the plain ideal gas (no latent term)."""
    return T_c * DEFAULT_SETTINGS.p_floor_ratio ** ((gamma - 1.0) / gamma)


def _t_floor_with_latent(T_c, gamma=1.4):
    """The Gas(T_m=T_M) provider adds LATENT / T_m to the entropy above T_m, so s_0 of a chamber above T_m is larger by that and the
    isentrope reaches p_floor at T_c (p_floor/p_0)^((gamma-1)/gamma) exp(+(LATENT / T_m) / c_p), c_p = gamma/(gamma-1) R."""
    R = RU / 24.0
    cp = gamma / (gamma - 1.0) * R
    return _t_floor(T_c, gamma) * math.exp((LATENT / T_M) / cp)


@pytest.mark.fast
def test_tlo01_the_default_ladder_starts_at_500_k_and_p_floor_ratio_is_1e_3():
    assert DEFAULT_SETTINGS.T_ladder_K[0] == 500.0 and DEFAULT_SETTINGS.p_floor_ratio == 1.0e-3
    assert _t_floor_with_latent(2200.0) < 500.0 < _t_floor_with_latent(3700.0)
    assert abs(_t_floor_with_latent(2200.0) - 461.6) < 1.0


@pytest.mark.fast
def test_tlo02_an_isentrope_below_500_k_at_p_floor_raises_state_recovery_error_with_the_ladder_in_the_message():
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    p_floor = P0 * DEFAULT_SETTINGS.p_floor_ratio
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, 2200.0, P0, EPS)
    msg = str(caught.value)
    assert type(caught.value) is StateRecoveryError
    assert msg.startswith("no lower end of T_bracket in (500.0, 800.0, 1000.0, 1200.0, 1500.0, 1800.0) K ")
    assert f"p_floor = {p_floor!r} Pa" in msg and "p_floor_ratio = 0.001;" in msg
    assert "the isentrope reaches p_floor below T_ladder[0] = 500 K" in msg
    assert "T = 500 K: s(T, p_floor) = " in msg and "T = 1800 K: s(T, p_floor) = " in msg
    assert "raise p_floor_ratio or extend T_ladder downward" in msg


@pytest.mark.fast
def test_tlo03_there_is_no_switch_to_the_closed_form_the_counters_do_not_move_and_the_gate_chose_the_numerical_path():
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    with pytest.raises(StateRecoveryError):
        call(path, c, 2200.0, P0, EPS)
    assert (path.n_numeric, path.n_closed, path.n_switches) == (0, 0, 0)
    assert path.last is None                                     # no record: nozzle() did not return
    assert path.stats["exp_built"] == 0                          # the Expansion was not built
    # the same chamber is a normal numerical evaluation when the ladder starts below T(p_floor) = 462 K (a 300 K point added)
    low = dataclasses.replace(DEFAULT_SETTINGS, T_ladder_K=(300.0,) + DEFAULT_SETTINGS.T_ladder_K)
    c2, path2 = numeric_path(Gas(T_m=T_M), low, p_a=1.0e5)
    call(path2, c2, 2200.0, P0, EPS)
    assert path2.last.numeric and path2.last.gate_reason.startswith("the closed-form exit is below")


@pytest.mark.fast
def test_tlo04_the_error_repeats_at_every_call_it_is_not_cached():
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    for _ in range(2):
        with pytest.raises(StateRecoveryError, match="no lower end of T_bracket"):
            call(path, c, 2200.0, P0, EPS)
    assert path.n_numeric == path.n_closed == 0


@pytest.mark.fast
def test_tlo05_with_t_floor_above_500_k_the_same_call_returns_a_numerical_state():
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    assert _t_floor(3700.0) > 500.0
    nz, margin = call(path, c, 3700.0, P0, EPS)
    assert path.last.numeric and margin is not None and nz["regime"] == "choked"


@pytest.mark.fast
def test_tlo06_the_gate_returns_the_closed_form_for_t_stag_at_or_below_t_m_without_reaching_the_ladder():
    """T_stag <= T_m (line 193): no ladder, no error, even though T(p_floor) < 500 K there."""
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    assert _t_floor(1500.0) < 500.0
    nz, margin = call(path, c, 1500.0, P0, EPS)
    assert path.last.gate_reason == "T_stag <= T_m" and not path.last.numeric and margin is None
    assert (path.n_numeric, path.n_closed) == (0, 1)


@pytest.mark.fast
def test_tlo07_on_the_plateau_with_a_low_isentrope_the_same_error_is_raised():
    """rec.on_plateau (line 191) goes to _numerical without the T_stag > T_m test; gamma = 1.4, p_floor_ratio 1e-3: T(p_floor) = 0.139 T_m = 278 K (plain), 0.21 T_m = 420 K with the latent term."""
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    with pytest.raises(StateRecoveryError, match="no lower end of T_bracket"):
        call(path, c, T_M, P0, EPS, rec=SimpleNamespace(on_plateau=True, phi=0.4))
    assert (path.n_numeric, path.n_closed) == (0, 0)


# ------------------------------------------------------------------------------------------- AUTO-20261201-27: cases (a)-(d)
def _closed_form_T_e(c, T, eps, gamma=1.4):
    """T_e of the closed-form isentrope at the closed-form exit pressure (the gate's own formula, numerical_path.py:198)."""
    return T * (closed(c, T, P0, eps)["pe"] / P0) ** ((gamma - 1.0) / gamma)


def _numerical_exit(path, nz):
    return path._exp.state_at(nz["pe"]).T_K, path._exp.T_bracket[0]


def path_with_T_m(T_m, provider):
    """A NumericalPath whose declared transition has melting_temperature_K = T_m (dataclasses.replace of the configuration)."""
    c = make_config()
    tr = dataclasses.replace(c.energy.condensed.transitions[0], melting_temperature_K=T_m)
    energy = dataclasses.replace(c.energy, condensed=dataclasses.replace(c.energy.condensed, transitions=(tr,)))
    c2 = type("ConfigWithEnergyTm", (type(c),), {"energy": energy})(**dataclasses.asdict(c))
    return c2, NumericalPath(c2, SimpleNamespace(provider=provider))


@pytest.mark.fast
def test_tlo08_case_a_control_the_ladder_stops_at_500_k_and_the_numerical_exit_is_above_it():
    """Gas(T_m = 2000 K), T_stag 4000 K, p_0 5e6 Pa, area ratio 8: numerical path, T_lo = 500 K, p_e = 91505.35 Pa, T_e = 1926.24 K."""
    c, path = numeric_path(Gas(T_m=T_M))
    nz, margin = call(path, c, 4000.0, P0, 8.0)
    T_e, T_lo = _numerical_exit(path, nz)
    assert path.last.numeric and path.last.gate_reason == "the closed-form exit is below the band" and nz["regime"] == "choked"
    assert T_lo == 500.0
    assert nz["pe"] == pytest.approx(91505.35351589703, rel=1e-9) and T_e == pytest.approx(1926.2399342307583, rel=1e-9)


@pytest.mark.fast
def test_tlo09_case_b_an_exit_below_500_k_is_not_returned_it_is_either_the_ladder_error_or_the_not_found_at_p_floor():
    """Case (b) cannot be made to return a numerical exit below 500 K with this provider: a ladder point is accepted only when
    s(T_lo, p_floor) < s_0, i.e. T(p_floor) > T_lo >= 500 K, so every p_e >= p_floor has T_e > 500 K; an exit that needs T < 500 K is
    either the 'no lower end' error (tlo02, tlo12) or the not_found at p_floor (tlo10, tlo13).  Recorded here for Gas(T_m = 2000 K),
    T_stag 2500 K, area ratio 25: closed-form T_e = 631.62 K (above 500 K), numerical p_e = 14354.80 Pa at T_e = 709.17 K, no error;
    T(p_floor) = 524.67 K (tlo10, area ratio 60)."""
    c, path = numeric_path(Gas(T_m=T_M))
    assert _closed_form_T_e(c, 2500.0, 25.0) == pytest.approx(631.620445924147, rel=1e-9)
    nz, margin = call(path, c, 2500.0, P0, 25.0)
    T_e, T_lo = _numerical_exit(path, nz)
    assert path.last.numeric and T_lo == 500.0 and nz["regime"] == "choked"
    assert nz["pe"] == pytest.approx(14354.798028871222, rel=1e-9) and T_e == pytest.approx(709.1656788700955, rel=1e-9)
    assert T_e > 500.0


@pytest.mark.fast
@pytest.mark.parametrize("T, eps, last_T, last_G_ratio", [(2500.0, 60.0, "524.66588", "51.32168"), (4000.0, 100.0, "839.46542", "54.41467"),
                                                          (4000.0, 1.0e4, "839.46542", "54.41467")])
def test_tlo10_case_c_the_exit_below_p_floor_raises_state_recovery_error_naming_p_floor_and_the_last_grid_point(T, eps, last_T, last_G_ratio):
    """The supersonic scan ends at p_floor = 5000 Pa with the area ratio of the last grid point below the requested one: the call raises
    StateRecoveryError (not_found in the message), with no return of the closed form."""
    c, path = numeric_path(Gas(T_m=T_M))
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, T, P0, eps)
    msg = str(caught.value)
    assert type(caught.value) is StateRecoveryError
    assert msg.startswith("the numerical nozzle flow failed (throat: single_phase_high ; exit: not_found not_found: ")
    assert "the grid ends at p_floor = 5000.0 Pa" in msg and f"the requested area ratio is {eps!r}" in msg
    assert f"last grid point: p = 5000.0 Pa, T = {last_T}" in msg and f"K, area ratio = {last_G_ratio}" in msg
    assert (path.n_numeric, path.n_closed) == (0, 0)


@pytest.mark.fast
def test_tlo11_case_d_t_m_below_500_k_with_t_stag_at_or_below_t_m_or_a_closed_form_exit_above_the_band_gives_the_closed_form():
    """Declared T_m = 450 K (Gas(T_m = 450)): T_stag 400 K -> gate 'T_stag <= T_m'; T_stag 4000 K, area ratio 3 -> 'above the band'.
    Both return the closed form unchanged (p_e = 236493.46 Pa) and do not build the Expansion."""
    for T, reason in [(400.0, "T_stag <= T_m"), (4000.0, "the closed-form exit is above the band")]:
        c, path = path_with_T_m(450.0, Gas(T_m=450.0))
        nz, margin = call(path, c, T, P0, 3.0)
        assert path.T_m == 450.0 and not path.last.numeric and path.last.gate_reason == reason and margin is None
        assert nz == closed(c, T, P0, 3.0) and nz["pe"] == pytest.approx(236493.45841475294, rel=1e-9)
        assert path.stats["exp_built"] == 0 and (path.n_numeric, path.n_closed) == (0, 1)


@pytest.mark.fast
@pytest.mark.parametrize("T, eps, rec, s_0, s_500", [(450.0, 3.0, SimpleNamespace(on_plateau=True, phi=0.4), "5822.958", "9677.153"),
                                                     (1000.0, 10.0, None, "8124.508", "9677.153")])
def test_tlo12_case_d_t_m_below_500_k_with_the_plateau_or_a_chamber_above_t_m_raises_the_ladder_error(T, eps, rec, s_0, s_500):
    """Declared T_m = 450 K: on the plateau (T_stag = T_m, phi = 0.4) and for T_stag = 1000 K, area ratio 10 (closed-form exit below the
    band), s(500 K, p_floor) is above s_0 (3854.19 and 1552.64 J/(kg K) above), so no ladder point is accepted:
    StateRecoveryError 'no lower end of T_bracket', counters unchanged."""
    c, path = path_with_T_m(450.0, Gas(T_m=450.0))
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, T, P0, eps, **({"rec": rec} if rec is not None else {}))
    msg = str(caught.value)
    assert type(caught.value) is StateRecoveryError
    assert msg.startswith("no lower end of T_bracket in (500.0, 800.0, 1000.0, 1200.0, 1500.0, 1800.0) K ")
    assert f"(s_0 = {s_0}" in msg and f"T = 500 K: s(T, p_floor) = {s_500}" in msg and "p_floor = 5000.0 Pa" in msg
    assert "the isentrope reaches p_floor below T_ladder[0] = 500 K" in msg
    assert (path.n_numeric, path.n_closed) == (0, 0) and path.last is None


@pytest.mark.fast
@pytest.mark.parametrize("eps", [70.0, 200.0])
def test_tlo13_case_d_t_m_below_500_k_with_a_closed_form_exit_below_the_band_not_found_at_p_floor(eps):
    """Declared T_m = 450 K, T_stag 4000 K: area ratios 70 and 200 pass the ladder (T_lo = 500 K) and the scan ends at p_floor = 5000 Pa
    at T = 555.80 K with area ratio 38.75, below the requested one: StateRecoveryError (throat single_phase_above_plateau, exit not_found)."""
    c, path = path_with_T_m(450.0, Gas(T_m=450.0))
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, 4000.0, P0, eps)
    msg = str(caught.value)
    assert msg.startswith("the numerical nozzle flow failed (throat: single_phase_above_plateau ; exit: not_found not_found: ")
    assert f"the requested area ratio is {eps!r}" in msg and "last grid point: p = 5000.0 Pa, T = 555.79819" in msg
    assert "K, area ratio = 38.7537830" in msg and (path.n_numeric, path.n_closed) == (0, 0)
