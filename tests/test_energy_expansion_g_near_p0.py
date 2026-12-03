"""ROADMAP item 4 (report 463 s.5 (1)): the value of the real Expansion._G (src/gribs/energy/isentrope_flow.py:141) at p_0, at
p = exp(ln p_0) and at p_0 (1 - 1e-12), and whether the ends of the bracket that _root_ratio (:278-:283) hands to brentq have the same
sign (the ValueError path of test_energy_numpath_subsonic_brentq.py).

Recorded on 2026-12-04; the behaviour is not changed and the tests do not judge it.
  * exp(ln p_0) vs p_0 in binary64: p_0 = 1e6 -> 999999.9999999995 (< p_0); 5e6 -> 5000000.000000003 (> p_0); 1.5e6 -> 1500000.000000001 (> p_0).
  * Expansion._G(exp(ln p_0)) is 0.0 in all three, also for p_0 = 1e6 where exp(ln p_0) < p_0: the state at that p is computed (p is not
    >= p_0) but G = 0.0 there (u rounds to 0 within 5e-16 relative of p_0).  Hence f(a) = G* / G -> +inf - eps = +inf at the first end
    of the bracket, f(a) and f(b) have different signs, and brentq does not raise ValueError for these states.
  * _G(p_0 (1 - 1e-12)) is positive (values below).
The CEA part is skipped without the official cea package (same condition as test_energy_h26_closed_vs_numerical.py).
"""
import math

import pytest

import test_energy_plateau_integration as tpl
from gribs.energy.isentrope_flow import Expansion
from test_energy_isentrope import B_E, RU

# p_0 -> (exp(ln p_0), (<, ==, >) of exp(ln p_0) against p_0, G(p_0 (1 - 1e-12)))   [synthetic PlateauProvider, 3000 K, p_floor = 1e3]
SYNTH = {
    1.0e6: (999999.9999999995, (True, False, False), 0.0016599737902085005),
    5.0e6: (5000000.000000003, (False, False, True), 0.008283953559694475),
    1.5e6: (1500000.000000001, (False, False, True), 0.002489960685312751),
}


def _synthetic(p0, T_m):
    prov = tpl.PlateauProvider()
    st = prov.tp(3000.0, p0, B_E)
    h = st.u_J_per_kg + st.n_gas_per_kg * RU * 3000.0
    return Expansion(prov, B_E, st.entropy_J_per_kgK, h, p0, 1.0e3, (100.0, 5000.0), T_m=T_m, d_relative=1.0e-9)


def _f_first_end(exp, G_star, eps, x):
    """f at the first end of the bracket of _root_ratio, written as in isentrope_flow.py:280-282."""
    G = exp._G(math.exp(x))
    return (G_star / G if G > 0.0 else math.inf) - eps


@pytest.mark.parametrize("T_m", [tpl.T_M, None])
@pytest.mark.parametrize("p0", sorted(SYNTH))
def test_synthetic_G_at_p0_and_just_below(p0, T_m):
    q, cmp_, g_minus = SYNTH[p0]
    exp = _synthetic(p0, T_m)
    assert math.exp(math.log(p0)) == q
    assert (q < p0, q == p0, q > p0) == cmp_
    assert exp._G(p0) == 0.0
    assert exp._G(q) == 0.0
    assert exp._G(p0 * (1.0 - 1.0e-12)) == pytest.approx(g_minus, rel=1.0e-9)


@pytest.mark.parametrize("p0", sorted(SYNTH))
def test_synthetic_first_end_of_the_bracket_is_plus_inf_so_no_value_error(p0):
    """f(a) = +inf for any G* and eps, so f(a) f(b) < 0 whenever f(b) <= 0 (the entry condition of the bracket): no ValueError."""
    exp = _synthetic(p0, tpl.T_M)
    for G_star, eps in ((1.0, 10.0), (1.0, 1000.0), (1.0, 1.0e6)):
        assert _f_first_end(exp, G_star, eps, math.log(p0)) == math.inf


# ---------------------------------------------------------------------------------------------------- CEA (g2, single phase)
@pytest.fixture(scope="module")
def cea_state():
    pytest.importorskip("cea")
    import test_energy_h26_closed_vs_numerical as h26
    prov, B_e, c, path, r, T_c = h26._chamber_and_path(h26.P_C)
    return path._exp, h26.P_C, r, h26.AT


def test_cea_g2_G_at_p0_and_just_below(cea_state):
    exp, p0, r, At = cea_state
    q = math.exp(math.log(p0))
    assert p0 == 1.5e6 and exp.p_0 == p0 and exp.plateau == "present"
    assert q == 1500000.000000001 and (q < p0, q == p0, q > p0) == (False, False, True)
    assert exp._G(p0) == 0.0
    assert exp._G(q) == 0.0
    assert exp._G(p0 * (1.0 - 1.0e-12)) == pytest.approx(0.0017537268793124336, rel=1.0e-6)


def test_cea_g2_first_end_of_the_bracket_is_plus_inf_so_no_value_error(cea_state):
    exp, p0, r, At = cea_state
    G_star = r.nz["mdot"] / At
    assert _f_first_end(exp, G_star, 10.0, math.log(p0)) == math.inf
