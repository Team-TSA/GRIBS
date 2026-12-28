"""gribs.energy.isentrope_flow.separated_exit (reports 932 section 5 and 936 section 5) with the SYNTHETIC providers of
tests/test_energy_isentrope.py (every number is an ASSUMED INPUT, not data).  No CEA, no monkeypatch.  The energy run calls the
function only on request (tests/test_energy_numerical_separation.py); nothing here says that sep_ratio has any particular value.

The momentum balance checked: with F_att = eta Cd mdot_i v_e + (p_e - p_a) A_e and the wall pressure p_a downstream of separation,
    F_sep - F_att = int_{A_sep}^{A_e} (p_a - p) dA + (1 - eta Cd) mdot_i (v_e - v_sep).
The integral is evaluated by parts, [(p_a - p) A] + int A dp with A(p) = mdot_i / G(p) (dp = p dln p), by Gauss-Legendre in ln p.
u_sep and u_e do not enter the integral, so the check needs u du = -v dp to hold on the isentrope.

Tolerances.  Closed form: T1_TOL (1e-8 relative), as in the other isentrope tests.  Balance: the quadrature is made with N_Q and
2 N_Q points per interval; their difference must be at most Q_TOL |F_att| = 1e-10 |F_att| (two decades above the relative root
tolerance ROOT_RTOL <= 1e-12 of p_e and T), and the balance must close to 2 Q_TOL |F_att| (quadrature plus roots).
"""
import dataclasses
import math

import numpy as np
import pytest

from gribs.energy.exceptions import StateRecoveryError
from gribs.energy.isentrope_flow import Expansion, exit_state, find_throat, separated_exit
from test_energy_isentrope import B_E, T1_TOL, T_M, D_REL, Gas, _stagnation, rel
from test_energy_isentrope_flow import (KINK, N_GRID, R_GAS, XTOL, area_ratio, closed_throat, ideal_expansion,
                                        isothermal_expansion)

T0, P0, A_T, SEP = 3000.0, 5.0e6, 1.0e-3, 0.4
N_Q, Q_TOL = 32, 1.0e-10
PAIRS = [(1.0, 1.0), (0.95, 0.98)]


def throat_and_exit(exp, eps, p_a, eta=1.0):
    th = find_throat(exp, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)
    ex = exit_state(exp, th, eps=eps, p_a=p_a, eta=eta, A_t=A_T, n_grid=N_GRID)
    return th, ex


def separated(exp, th, ex, eps, p_a, sep_ratio=SEP, eta=1.0, Cd=1.0):
    return separated_exit(exp, th, ex, eps=eps, p_a=p_a, sep_ratio=sep_ratio, eta=eta, Cd=Cd, A_t=A_T)


def integral_A_dp(exp, mdot_i, p_from, p_to, n, breaks):
    """int_{p_from}^{p_to} A dp, split at the pressures of breaks that lie inside."""
    edges = [p_from] + sorted(b for b in breaks if p_from < b < p_to) + [p_to]
    nodes, weights = np.polynomial.legendre.leggauss(n)
    total = 0.0
    for a, b in zip(edges, edges[1:]):
        xa, xb = math.log(a), math.log(b)
        for z, w in zip(nodes, weights):
            p = math.exp(0.5 * (xa + xb) + 0.5 * (xb - xa) * float(z))
            total += 0.5 * (xb - xa) * float(w) * mdot_i / exp.state_at(p).G * p
    return total


def check_balance(exp, th, ex, eps, p_a, sep_ratio, eta, Cd):
    sp = separated(exp, th, ex, eps, p_a, sep_ratio, eta, Cd)
    assert sp is not None and sp.classification == "separated"
    mdot_i, A_e, p_e, v_e = th.G_star * A_T, eps * A_T, ex.p_e_Pa, ex.u_e_m_per_s
    F_att = eta * Cd * mdot_i * v_e + (p_e - p_a) * A_e
    breaks = (exp.p_low, exp.p_high) if exp.has_plateau else ()
    coarse, fine = (integral_A_dp(exp, mdot_i, p_e, sp.p_sep_Pa, n, breaks) for n in (N_Q, 2 * N_Q))
    assert abs(fine - coarse) <= Q_TOL * abs(F_att)
    # int_{A_sep}^{A_e} (p_a - p) dA by parts; int_{p_sep}^{p_e} A dp = -fine
    A_lower = mdot_i / exp.state_at(sep_ratio * p_a).G            # made here: sp.A_sep_m2 would cancel against the one in F_sep
    wall = (p_a - p_e) * A_e - (p_a - sep_ratio * p_a) * A_lower - fine
    expected = wall + (1.0 - eta * Cd) * mdot_i * (v_e - sp.v_sep_m_per_s)
    assert abs((sp.F_sep_N - F_att) - expected) <= 2.0 * Q_TOL * abs(F_att)
    assert abs(sp.F_sep_N - F_att) > 1.0e-4 * abs(F_att)          # the compared difference is far above the tolerance
    return sp


@pytest.mark.fast
@pytest.mark.parametrize("gamma", [1.2, 1.4])
@pytest.mark.parametrize("eta, Cd", PAIRS)
def test_s01_an_ideal_gas_gives_the_constant_gamma_formulae(gamma, eta, Cd):
    eps, p_a, g = 8.0, 1.0e6, gamma
    _, exp = ideal_expansion(g, T0, P0)
    th, ex = throat_and_exit(exp, eps, p_a)
    sp = separated(exp, th, ex, eps, p_a, eta=eta, Cd=Cd)
    p_sep = SEP * p_a
    M = math.sqrt(2.0 / (g - 1.0) * ((P0 / p_sep) ** ((g - 1.0) / g) - 1.0))
    ratio = area_ratio(M, g)
    v = M * math.sqrt(g * R_GAS * T0 / (1.0 + 0.5 * (g - 1.0) * M * M))
    F = eta * Cd * closed_throat(g, T0, P0)[1] * A_T * v + (p_sep - p_a) * ratio * A_T
    assert sp.classification == "separated" and sp.p_sep_Pa == p_sep and sp.state.p_Pa == p_sep
    assert 1.0 < ratio < eps
    assert rel(sp.A_sep_m2 / A_T, ratio) <= T1_TOL and rel(sp.v_sep_m_per_s, v) <= T1_TOL and rel(sp.F_sep_N, F) <= T1_TOL


@pytest.mark.fast
@pytest.mark.parametrize("gamma", [1.2, 1.4])
@pytest.mark.parametrize("eta, Cd", PAIRS)
def test_s02_the_separated_minus_attached_thrust_is_the_wall_pressure_integral(gamma, eta, Cd):
    eps, p_a = 8.0, 1.0e6
    _, exp = ideal_expansion(gamma, T0, P0)
    th, ex = throat_and_exit(exp, eps, p_a)
    check_balance(exp, th, ex, eps, p_a, SEP, eta, Cd)


@pytest.mark.fast
@pytest.mark.parametrize("eta, Cd", PAIRS)
def test_s03_separation_starts_where_p_sep_passes_the_exit_pressure(eta, Cd):
    eps = 8.0
    _, exp = ideal_expansion(1.2, T0, P0)
    p_e = throat_and_exit(exp, eps, 1.0e5)[1].p_e_Pa                 # the choked exit pressure does not depend on p_a
    differences = []
    for d in (1.0e-3, 1.0e-4, 1.0e-5):
        below, above = p_e * (1.0 - d) / SEP, p_e * (1.0 + d) / SEP
        th, ex = throat_and_exit(exp, eps, below)
        assert ex.classification == "choked_supersonic" and separated(exp, th, ex, eps, below, eta=eta, Cd=Cd) is None
        th, ex = throat_and_exit(exp, eps, above)
        sp = separated(exp, th, ex, eps, above, eta=eta, Cd=Cd)
        assert sp is not None and sp.classification == "separated"
        F_att = eta * Cd * th.G_star * A_T * ex.u_e_m_per_s + (ex.p_e_Pa - above) * eps * A_T
        differences.append(abs(sp.F_sep_N - F_att) / abs(F_att))
    for a, b in zip(differences, differences[1:]):                  # first order in d: a tenth of d gives about a tenth
        assert 9.0 < a / b < 11.0, differences
    assert differences[-1] < 1.0e-4


@pytest.mark.fast
def test_s04_no_separation_when_p_sep_is_not_below_the_throat_pressure():
    eps, p_a = 8.0, 0.9 * P0
    _, exp = ideal_expansion(1.2, T0, P0)
    th, ex = throat_and_exit(exp, eps, p_a)
    assert ex.classification == "choked_supersonic"
    assert separated(exp, th, ex, eps, p_a, sep_ratio=th.p_t_Pa * (1.0 + 1.0e-6) / p_a) is None
    assert separated(exp, th, ex, eps, p_a, sep_ratio=th.p_t_Pa * (1.0 - 1.0e-3) / p_a).classification == "separated"


@pytest.mark.fast
@pytest.mark.parametrize("eta, Cd", PAIRS)
def test_s05_the_balance_holds_with_the_exit_and_the_separation_point_inside_the_plateau(eta, Cd):
    eps, p_a, p_sep = 1.15, 0.75 * P0, 0.45 * P0
    _, exp = isothermal_expansion(0.8, P0)
    th, ex = throat_and_exit(exp, eps, p_a)
    assert exp.has_plateau and exp.p_low < ex.p_e_Pa < p_sep < min(th.p_t_Pa, exp.p_high)
    sp = check_balance(exp, th, ex, eps, p_a, p_sep / p_a, eta, Cd)
    assert sp.state.region == "plateau"


@pytest.mark.fast
@pytest.mark.parametrize("eta, Cd", PAIRS)
def test_s06_the_balance_holds_across_the_upper_end_of_the_plateau(eta, Cd):
    eps, p_a, p_sep = 1.5, 0.8 * P0, 0.35 * P0
    gas = Gas(T_m=T_M)                                               # a latent jump at T_M, the chamber above it
    s_0, h_0 = _stagnation(gas, T0, P0)
    exp = Expansion(gas, B_E, s_0, h_0, P0, 1.0e-4 * P0, (100.0, 5000.0), T_m=T_M, d_relative=D_REL)
    th, ex = throat_and_exit(exp, eps, p_a)
    assert exp.has_plateau and exp.p_low < ex.p_e_Pa < exp.p_high < p_sep < th.p_t_Pa
    sp = check_balance(exp, th, ex, eps, p_a, p_sep / p_a, eta, Cd)
    assert sp.state.region == "single_phase" and ex.state.region == "plateau"


@pytest.mark.fast
def test_s07_an_unchoked_exit_and_an_area_ratio_of_one_are_not_separated():
    _, exp = ideal_expansion(1.2, T0, P0)
    for eps, p_a, expected in ((8.0, 0.999 * P0, "unchoked_subsonic"), (1.0, 1.0e6, "choked_sonic")):
        th, ex = throat_and_exit(exp, eps, p_a)
        assert ex.classification == expected
        # p_sep in the middle of (p_e, p_t) or at 0.4 p_a: neither is separated
        for sep_ratio in (SEP, 0.5 * th.p_t_Pa / p_a):
            assert separated(exp, th, ex, eps, p_a, sep_ratio=sep_ratio) is None


@dataclasses.dataclass(frozen=True)
class FailingGas(Gas):
    """Gas that cannot give a state inside a pressure window."""
    p_window: tuple = (0.0, 0.0)

    def tp(self, T, p, B_e):
        if self.p_window[0] < p < self.p_window[1]:
            raise StateRecoveryError("no state in the window")
        return super().tp(T, p, B_e)


@pytest.mark.fast
def test_s08_a_state_that_cannot_be_recovered_gives_no_value():
    eps, p_a = 8.0, 1.0e6
    _, exp = ideal_expansion(1.2, T0, P0)
    th, ex = throat_and_exit(exp, eps, p_a)
    gas = FailingGas(gamma=1.2, p_window=(0.99 * SEP * p_a, 1.01 * SEP * p_a))
    s_0, h_0 = _stagnation(Gas(gamma=1.2), T0, P0)
    failing = Expansion(gas, B_E, s_0, h_0, P0, 1.0e-4 * P0, (100.0, 5000.0))
    sp = separated(failing, th, ex, eps, p_a)
    assert sp.classification == "state_error" and "no state in the window" in sp.message
    assert sp.p_sep_Pa == SEP * p_a and sp.A_sep_m2 is None and sp.v_sep_m_per_s is None and sp.F_sep_N is None


@pytest.mark.fast
@pytest.mark.parametrize("name", ["eps", "p_a", "sep_ratio", "eta", "Cd", "A_t"])
@pytest.mark.parametrize("value", [0.0, -1.0, math.nan, math.inf])
def test_s09_invalid_inputs_raise(name, value):
    _, exp = ideal_expansion(1.2, T0, P0)
    th, ex = throat_and_exit(exp, 8.0, 1.0e6)
    args = dict(eps=8.0, p_a=1.0e6, sep_ratio=SEP, eta=1.0, Cd=1.0, A_t=A_T)
    args[name] = value
    with pytest.raises(StateRecoveryError):
        separated_exit(exp, th, ex, **args)
