"""Recorded CEATPProvider gamma_s values of the g5 composition at 500 K (report 862, Q1 and Q3), pinned as they were measured.

Needs the official NASA CEA package: without it the module is skipped ("not executable", never "passed").  The values are
conditioned on the assumed g5 composition and the (T, p) states below; they are not a claim about a real propellant.
Nothing of the product is changed or patched.
"""
import pytest

cea = pytest.importorskip("cea")

from gribs.energy.cea_tp import CEATPProvider  # noqa: E402
from gribs.energy.exceptions import StateRecoveryError  # noqa: E402

NAMES = ["NH4CLO4(I)", "AL(cr)", "C4H6,butadiene"]
WT = [68.0, 18.0, 14.0]
ATOMIC = {"N": 14.0067, "H": 1.00794, "Cl": 35.453, "O": 15.9994, "Al": 26.9815, "C": 12.0107}
FORMULAS = {"NH4CLO4(I)": {"N": 1, "H": 4, "Cl": 1, "O": 4}, "AL(cr)": {"Al": 1}, "C4H6,butadiene": {"C": 4, "H": 6}}


def _element_fractions():
    out = {e: 0.0 for e in ATOMIC}
    for name, wt in zip(NAMES, WT):
        mass = sum(ATOMIC[e] * n for e, n in FORMULAS[name].items())
        for e, n in FORMULAS[name].items():
            out[e] += wt / 100.0 * ATOMIC[e] * n / mass
    return out


ELEMENTS = _element_fractions()
B_E = {e: 2.0 * f for e, f in ELEMENTS.items()}


def _provider():
    return CEATPProvider(NAMES, WT, ELEMENTS, cache=None)


def test_report862_q3_gamma_s_at_2_mpa_500_k():
    state = _provider().tp(500.0, 2.0e6, B_E)
    assert state.converged
    assert state.gamma_s == pytest.approx(1.0681730039287878, rel=1e-9)


def test_report862_q1_gamma_s_below_1_at_5_mpa_500_k_raises_with_the_value():
    with pytest.raises(StateRecoveryError) as info:
        _provider().tp(500.0, 5.0e6, B_E)
    assert "0.86393" in str(info.value)
    assert "gamma_s = 0.8639365999094452" in str(info.value)
