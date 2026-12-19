"""ROADMAP item 4 (AUTO-20261219-58): what NumericalPath._T_lo does when the provider raises or does not converge at a ladder point.

Source read: src/gribs/energy/numerical_path.py:254-283 (_T_lo).  For each T in T_ladder_K (500, 800, 1000, 1200, 1500, 1800) the two
calls provider.tp(T, p_0) and provider.tp(T, p_floor) are made in ONE try block (line 259); a StateRecoveryError from either is recorded
as (T, "raised") and the next point is tried (lines 260-262).  A point is accepted when both states are converged and
s(T, p_floor) < s_0 (line 263).  Without an accepted point StateRecoveryError "no lower end of T_bracket in ..." (lines 281-283) is
raised; its tail is "the isentrope reaches p_floor below T_ladder[0] ..." (line 277) only if the FIRST ladder point has a converged
entropy (notes[0][2] is not None), otherwise "; the equilibrium did not converge or raised at the lower end of T_ladder, so
s(T_ladder[0], p_floor) is not available" (line 280), whatever the points above gave.
Synthetic providers defined in this file (ASSUMED INPUT, no CEA); no assignment to module variables, no monkeypatch.
Report 854 Q1 (p_c >= 5 MPa: CEA returns gamma_s < 1 at 500 K -> StateRecoveryError; T_c >= 2000 K: _T_lo = 800) has this form.
"""
from types import SimpleNamespace

import pytest

from gribs.energy.exceptions import StateRecoveryError
from test_energy_numerical_path import numeric_path

P_0, P_FLOOR, S_0 = 5.0e6, 5.0e3, 9000.0
TAIL_NO_LOW = "; the equilibrium did not converge or raised at the lower end of T_ladder, so s(T_ladder[0], p_floor) is not available"
TAIL_LOW = "; the isentrope reaches p_floor below T_ladder[0] = 500 K"


class Stub:
    """tp(T, p): raises at (T, p) in `raise_at`, not converged at those in `unconv`, else converged with s = s_of(T) at p_floor."""

    def __init__(self, s_of, raise_at=(), unconv=()):
        self.s_of, self.raise_at, self.unconv, self.calls = s_of, set(raise_at), set(unconv), []

    def tp(self, T, p, B_e):
        self.calls.append((T, p))
        if (T, p) in self.raise_at:
            raise StateRecoveryError(f"synthetic failure at T = {T} K, p = {p} Pa")
        return SimpleNamespace(converged=(T, p) not in self.unconv, entropy_J_per_kgK=self.s_of(T))


def _t_lo(provider):
    _, path = numeric_path(provider)
    return path._T_lo(S_0, P_0, P_FLOOR, None)


def _error(provider):
    with pytest.raises(StateRecoveryError) as caught:
        _t_lo(provider)
    assert type(caught.value) is StateRecoveryError
    return str(caught.value)


@pytest.mark.fast
def test_tlop01_500_k_raises_and_800_k_has_s_below_s_0_returns_800():
    prov = Stub(lambda T: S_0 - 100.0 if T >= 800.0 else S_0 + 100.0, raise_at=[(500.0, P_0)])
    assert _t_lo(prov) == 800.0
    assert prov.calls == [(500.0, P_0), (800.0, P_0), (800.0, P_FLOOR)]     # p_floor is not asked once the p_0 call raised


@pytest.mark.fast
def test_tlop02_500_k_raises_and_every_point_from_800_k_has_s_above_s_0_gives_the_no_low_tail():
    prov = Stub(lambda T: S_0 + 50.0, raise_at=[(500.0, P_0)])
    msg = _error(prov)
    assert msg.startswith("no lower end of T_bracket in (500.0, 800.0, 1000.0, 1200.0, 1500.0, 1800.0) K ")
    assert "T = 500 K: raised; T = 800 K: s(T, p_floor) = 9050.0 J/(kg K), s - s_0 = 50 J/(kg K)" in msg
    assert "T = 1800 K: s(T, p_floor) = 9050.0 J/(kg K), s - s_0 = 50 J/(kg K)" in msg
    assert msg.endswith(TAIL_NO_LOW) and TAIL_LOW not in msg
    assert [c for c in prov.calls if c[0] == 500.0] == [(500.0, P_0)]


@pytest.mark.fast
@pytest.mark.parametrize("p_fail", [P_0, P_FLOOR])
def test_tlop03_a_raise_at_p_0_or_at_p_floor_is_treated_the_same(p_fail):
    prov = Stub(lambda T: S_0 - 1.0 if T >= 800.0 else S_0 + 1.0, raise_at=[(500.0, p_fail)])
    assert _t_lo(prov) == 800.0
    prov = Stub(lambda T: S_0 + 1.0, raise_at=[(500.0, p_fail)])
    msg = _error(prov)
    assert "T = 500 K: raised;" in msg and msg.endswith(TAIL_NO_LOW)
    assert [c for c in prov.calls if c[0] == 500.0] == [(500.0, P_0), (500.0, P_FLOOR)][: 1 if p_fail == P_0 else 2]


@pytest.mark.fast
@pytest.mark.parametrize("bad, why", [((500.0, P_0), "no convergence at p_0 = 5000000 Pa"),
                                      ((500.0, P_FLOOR), "no convergence at p_floor = 5000 Pa")])
def test_tlop04_a_non_converged_state_at_500_k_is_skipped_and_gives_the_no_low_tail(bad, why):
    assert _t_lo(Stub(lambda T: S_0 - 1.0 if T >= 800.0 else S_0 + 1.0, unconv=[bad])) == 800.0
    msg = _error(Stub(lambda T: S_0 + 1.0, unconv=[bad]))
    assert f"T = 500 K: {why};" in msg and msg.endswith(TAIL_NO_LOW)


@pytest.mark.fast
def test_tlop05_control_a_converged_500_k_with_s_above_s_0_gives_the_low_tail_instead():
    msg = _error(Stub(lambda T: S_0 + 1.0))
    assert TAIL_LOW in msg and TAIL_NO_LOW not in msg
    assert "T = 500 K: s(T, p_floor) = 9001.0 J/(kg K), s - s_0 = 1 J/(kg K)" in msg
