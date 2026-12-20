"""NumericalPath._T_lo, the branch where the provider does not converge or raises at the lower end of T_ladder (report 855 section 1;
report 854 Q1: tp at 500 K raised StateRecoveryError, s - s_0 > 0 at 800 K, message ends with "... so s(T_ladder[0], p_floor) is not
available").  A synthetic provider (no CEA) is passed as an argument; _T_lo reads only .provider and .s, so a SimpleNamespace stands in
for self.  No GRIBS module variable is modified.  Recorded values only.
"""
from types import SimpleNamespace

import pytest

from gribs.energy.exceptions import StateRecoveryError
from gribs.energy.numerical_path import NumericalPath, NumericalPathSettings

S_0 = 100.0
P_0 = 1.0e6
P_FLOOR = 1.0e3
LADDER = (500.0, 800.0, 1000.0)
TAIL_LOWER_END = "the equilibrium did not converge or raised at the lower end of T_ladder, so s(T_ladder[0], p_floor) is not available"


class _Provider:
    """behaviour[T] = "raise" | ("state", converged_at_p0, converged_at_pfloor, s_at_pfloor)"""

    def __init__(self, behaviour):
        self.behaviour, self.calls = behaviour, []

    def tp(self, T, p, B_e):
        self.calls.append((T, p))
        b = self.behaviour[T]
        if b == "raise":
            raise StateRecoveryError("synthetic: gamma_s <= 1")
        _, c0, c1, s = b
        at_floor = p == P_FLOOR
        return SimpleNamespace(converged=c1 if at_floor else c0, entropy_J_per_kgK=s if at_floor else 0.0)


def _t_lo(behaviour):
    prov = _Provider(behaviour)
    me = SimpleNamespace(provider=prov, s=NumericalPathSettings(T_ladder_K=LADDER))
    return NumericalPath._T_lo(me, S_0, P_0, P_FLOOR, None), prov


def _error(behaviour):
    with pytest.raises(StateRecoveryError) as ei:
        _t_lo(behaviour)
    return str(ei.value)


def test_lowest_step_raises_next_step_returned():
    T, prov = _t_lo({500.0: "raise", 800.0: ("state", True, True, 50.0), 1000.0: "raise"})
    assert T == 800.0
    assert prov.calls == [(500.0, P_0), (800.0, P_0), (800.0, P_FLOOR)]     # 1000 K is not asked


def test_lowest_step_not_converged_at_p_floor_next_step_returned():
    T, prov = _t_lo({500.0: ("state", True, False, 50.0), 800.0: ("state", True, True, 99.0), 1000.0: "raise"})
    assert T == 800.0
    assert prov.calls == [(500.0, P_0), (500.0, P_FLOOR), (800.0, P_0), (800.0, P_FLOOR)]


def test_lowest_step_raises_next_step_has_s_above_s0_report_854_form():
    msg = _error({500.0: "raise", 800.0: ("state", True, True, 130.0), 1000.0: ("state", True, True, 140.0)})
    assert msg.startswith(f"no lower end of T_bracket in {LADDER} K satisfies s(T, p_floor) < s_0 with a converged equilibrium at both "
                          "pressures (s_0 = 100.0 J/(kg K)); p_floor = 1000.0 Pa, p_floor_ratio = 0.001; per ladder point: ")
    assert "T = 500 K: raised" in msg
    assert "T = 800 K: s(T, p_floor) = 130.0 J/(kg K), s - s_0 = 30 J/(kg K)" in msg
    assert "T = 1000 K: s(T, p_floor) = 140.0 J/(kg K), s - s_0 = 40 J/(kg K)" in msg
    assert msg.endswith(TAIL_LOWER_END)


def test_all_steps_raise():
    msg = _error({500.0: "raise", 800.0: "raise", 1000.0: "raise"})
    assert "T = 500 K: raised; T = 800 K: raised; T = 1000 K: raised" in msg
    assert msg.endswith(TAIL_LOWER_END)


def test_lowest_step_not_converged_at_p_0_and_at_p_floor_notes():
    msg = _error({500.0: ("state", False, True, 50.0), 800.0: ("state", True, False, 50.0), 1000.0: "raise"})
    assert "T = 500 K: no convergence at p_0 = 1000000 Pa" in msg
    assert "T = 800 K: no convergence at p_floor = 1000 Pa" in msg
    assert msg.endswith(TAIL_LOWER_END)


def test_lowest_step_converged_with_s_above_s0_uses_the_other_tail():
    msg = _error({500.0: ("state", True, True, 130.0), 800.0: "raise", 1000.0: "raise"})
    assert "the isentrope reaches p_floor below T_ladder[0] = 500 K (s(T_ladder[0], p_floor) - s_0 = 30 J/(kg K) > 0" in msg
    assert TAIL_LOWER_END not in msg
