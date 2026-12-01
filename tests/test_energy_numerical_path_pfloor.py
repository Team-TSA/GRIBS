"""ROADMAP item 4 (AUTO-20261201-02), recorded 2026-12-01: what the numerical nozzle path does when the requested area ratio needs an
exit pressure below p_floor = p_0 * p_floor_ratio (1e-3).  Synthetic ideal gas (every number is an ASSUMED INPUT, no CEA); no
assignment and no monkeypatch.  The behaviour is recorded only; it is not changed here.

Source (HEAD of this unit):
  src/gribs/energy/numerical_path.py:232  p_floor = p_stag * self.s.p_floor_ratio
  src/gribs/energy/isentrope_flow.py:303-320  _supersonic_pressure: the grid of the supersonic branch ends at p_floor; if G* / G has not
      reached eps there, _Failed("not_found: the supersonic branch does not reach the area ratio on the grid; the grid ends at
      p_floor = ... Pa, the requested area ratio is ...") is raised (informative last grid point appended when state_at(p_floor) is ok).
  src/gribs/energy/numerical_path.py:317-320  a classification outside the accepted ones -> StateRecoveryError("the numerical nozzle
      flow failed (throat: ... exit: ...)"); not caught in nozzle(), no switch to the closed form, the counters do not move.
The T(p_floor) < 500 K case (the T_lo ladder) is pinned in test_energy_numerical_path_tlo_floor.py.
"""
import math

import pytest

from gribs.energy.exceptions import StateRecoveryError
from gribs.energy.numerical_path import DEFAULT_SETTINGS
from test_energy_isentrope import T_M, Gas
from test_energy_numerical_path import call, numeric_path

P0, T_C = 5.0e6, 3700.0          # T(p_floor) > 500 K here (tlo05), so the ladder is not involved


def _ideal_area_ratio_at_p_floor(gamma=1.4):
    """A_e / A_t of the plain ideal gas at p / p_0 = p_floor_ratio (no latent term, so only a reference for the size)."""
    r = DEFAULT_SETTINGS.p_floor_ratio
    M2 = 2.0 / (gamma - 1.0) * (r ** (-(gamma - 1.0) / gamma) - 1.0)
    return math.sqrt(1.0 / M2 * ((2.0 / (gamma + 1.0)) * (1.0 + 0.5 * (gamma - 1.0) * M2)) ** ((gamma + 1.0) / (gamma - 1.0)))


@pytest.mark.fast
def test_pf01_the_reference_area_ratio_at_p_floor_is_about_38_8_for_gamma_1_4():
    assert abs(_ideal_area_ratio_at_p_floor() - 38.75) < 0.1


@pytest.mark.fast
def test_pf02_an_area_ratio_beyond_p_floor_raises_state_recovery_error_naming_p_floor_and_the_area_ratio():
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    eps = 100.0
    p_floor = P0 * DEFAULT_SETTINGS.p_floor_ratio
    with pytest.raises(StateRecoveryError) as caught:
        call(path, c, T_C, P0, eps)
    msg = str(caught.value)
    assert type(caught.value) is StateRecoveryError
    assert msg.startswith("the numerical nozzle flow failed (throat: ")
    assert "not_found" in msg and "the supersonic branch does not reach the area ratio on the grid" in msg
    assert f"the grid ends at p_floor = {p_floor!r} Pa, the requested area ratio is {eps!r}" in msg


@pytest.mark.fast
def test_pf03_there_is_no_closed_form_fallback_and_the_counters_do_not_move():
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    with pytest.raises(StateRecoveryError):
        call(path, c, T_C, P0, 100.0)
    assert (path.n_numeric, path.n_closed, path.n_switches) == (0, 0, 0)
    assert path.last is None


@pytest.mark.fast
def test_pf04_an_area_ratio_below_the_p_floor_value_returns_a_choked_exit_above_p_floor():
    c, path = numeric_path(Gas(T_m=T_M), p_a=1.0e5)
    nz, _ = call(path, c, T_C, P0, 8.0)
    assert path.last.numeric and nz["regime"] == "choked"
    assert nz["pe"] > P0 * DEFAULT_SETTINGS.p_floor_ratio
