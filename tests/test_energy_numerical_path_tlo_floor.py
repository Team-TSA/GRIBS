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
"""
import dataclasses
import math
from types import SimpleNamespace

import pytest

from gribs.energy.exceptions import StateRecoveryError
from gribs.energy.numerical_path import DEFAULT_SETTINGS
from test_energy_isentrope import LATENT, RU, T_M, Gas
from test_energy_numerical_path import call, numeric_path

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
