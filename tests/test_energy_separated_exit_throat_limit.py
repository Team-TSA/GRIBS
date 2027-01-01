"""gribs.energy.isentrope_flow.separated_exit with the separation pressure p_sep next to, at and above the throat pressure p_t
(ROADMAP 3, contract 164 s.11 H-27), with the SYNTHETIC providers of tests/test_energy_isentrope.py (every number is an ASSUMED INPUT,
not data; nothing here is a statement about a real propellant, and the effect on a run is not evaluated).  No CEA, no monkeypatch.

p_sep = p_t (1 + d) with p_t = throat.p_t_Pa, the throat pressure found by find_throat, and sep_ratio = 1 (a setting of this test
only: p_a = p_sep, so p_sep is the float p_t (1 + d) itself and d = 0 gives p_sep == p_t exactly).  The mass flux at p_sep is G,
G* is the one of the throat; by continuity A_sep / A_t = G* / G(p_sep).

Behaviour of the code (separated_exit requires p_e < p_sep < p_t and 1 - 1e-6 <= A_sep / A_t < eps, and takes a computed ratio
in [1 - 1e-6, 1] as 1):

    p_sep < p_t   the separated value is returned; where the computed G* / G is 1 or below (within 1e-6), with A_sep = A_t.
    p_sep = p_t   excluded by p_sep < p_t (and G* / G is 1 to rounding).
    p_sep > p_t   G* / G > 1 on the subsonic side too, below eps, so the area condition does not exclude it; p_sep < p_t does.
                  The thrust is then the attached one, while next below p_t it is the separated one (the assert on F below).

For |d| < 1e-4 only a bound on |G* / G - 1| is asserted on the ratio (with a smooth throat G* / G - 1 is of the order of d^2,
which can be below the rounding of G).  Run with -s to print the table of every point.

At the corner throat (t02) G* / G - 1 just below p_high is about -d_relative, not rounding.  The single-phase state at p_high
is at T_m (1 + d_relative) and the plateau state at T_m, so v differs by the relative d_relative and G of the plateau side starts
above G*.  With d_relative above 1e-6 the ratio is below 1 - 1e-6 there and no separated value is returned.
"""
import dataclasses
import math

import pytest

from gribs.energy.isentrope_flow import Expansion, exit_state, find_throat, separated_exit
from test_energy_isentrope import B_E, D_REL, T_M, Gas, _stagnation, rel
from test_energy_isentrope_flow import (KINK, N_GRID, R_GAS, XTOL, _kink_expansion, area_ratio, closed_throat,
                                      ideal_expansion)

T0, P0, A_T, EPS, SEP = 3000.0, 5.0e6, 1.0e-3, 8.0, 1.0
OFFSETS = [0.0] + [s * 10.0 ** -k for k in (2, 4, 6, 8, 10, 12) for s in (-1.0, 1.0)]
D_FIXED = 1.0e-4                     # from this |d| on the result of a point is asserted
A_TOL = 1.0e-9                       # relative, A_sep / A_t against G* / G(p_sep)
#: Allowance in |G* / G - 1| for the rounding and the root tolerance (ROOT_RTOL = 1e-12) of the states and for the error of G* of
#: find_throat; three decades above ROOT_RTOL.  The corner throat has in addition the offset -D_REL (module docstring).
NOISE = 1.0e-9


def _smooth(gamma):
    return ideal_expansion(gamma, T0, P0)[1]


def _kink():
    return _kink_expansion()[1]


def _bound_smooth(d):
    # G is stationary at the throat: G* / G - 1 = c d^2 + O(d^3); for the ideal gas c = (gamma + 1) / (2 gamma^2) < 1, 1 is used
    return d * d + NOISE


def _bound_kink(d):
    # G has a corner at p_high: G* / G - 1 is first order in d.  On the subsonic side |d ln G / d ln p| is (1 / M^2 - 1) / gamma
    # (single-phase ideal gas, isentropic); 100 still holds for M above 0.09 with gamma = 1.4.  D_REL is the offset of the plateau side
    return 100.0 * abs(d) + D_REL + NOISE


CASES = {"smooth_g12": (lambda: _smooth(1.2), "single_phase", _bound_smooth, 1.2),
         "smooth_g14": (lambda: _smooth(1.4), "single_phase", _bound_smooth, 1.4),
         "kink": (_kink, "kink_at_plateau_entry", _bound_kink, None)}


@pytest.mark.fast
@pytest.mark.parametrize("xtol", [XTOL, 1.0e-6])
@pytest.mark.parametrize("case", list(CASES))
def test_t01_separation_pressure_next_to_the_throat_pressure(case, xtol):
    make, classification, bound, gamma = CASES[case]
    exp = make()
    th = find_throat(exp, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=xtol)
    assert th.classification == classification
    thrust_differences = {}
    print(f"\n{case} ln_p_xtol={xtol:g} p_t={th.p_t_Pa!r} p_t/p0={th.p_t_Pa / exp.p_0!r} G*={th.G_star!r}")
    print("| d | p_sep/p_t | G*/G-1 | returned | (F_sep-F_att)/(p0 A_t) |")
    for d in sorted(OFFSETS):
        p_sep = th.p_t_Pa * (1.0 + d)
        p_a = p_sep / SEP
        ex = exit_state(exp, th, eps=EPS, p_a=p_a, eta=1.0, A_t=A_T, n_grid=N_GRID)
        assert ex.classification == "choked_supersonic" and ex.p_e_Pa < p_sep
        ratio = th.G_star / exp.state_at(p_sep).G
        sp = separated_exit(exp, th, ex, eps=EPS, p_a=p_a, sep_ratio=SEP, eta=1.0, Cd=1.0, A_t=A_T)
        dF = None if sp is None else (sp.F_sep_N - ex.F_N) / (exp.p_0 * A_T)
        print(f"| {d:+.0e} | {p_sep / th.p_t_Pa!r} | {ratio - 1.0:+.3e} | {'no' if sp is None else 'yes'} | "
              f"{'-' if dF is None else format(dF, '+.9e')} |")
        assert (sp is not None) == (d < 0.0), (d, sp)        # returned exactly below p_t
        if sp is not None:                                   # what any returned value satisfies
            assert sp.classification == "separated" and p_sep < th.p_t_Pa and 1.0 <= sp.A_sep_m2 / A_T < EPS
            assert rel(sp.A_sep_m2 / A_T, ratio) <= A_TOL
            if ratio <= 1.0 - 1.0e-12:                       # taken as 1 (1e-12: above the rounding of the two quotients)
                assert sp.A_sep_m2 == A_T
            F = th.G_star * A_T * exp.state_at(p_sep).u_m_per_s + (p_sep - p_a) * sp.A_sep_m2
            assert rel(sp.F_sep_N, F) <= A_TOL
        if abs(d) < D_FIXED:
            assert abs(ratio - 1.0) < bound(d), (d, ratio)
            continue
        assert 1.0 < ratio < EPS, (d, ratio)                 # both sides of the throat
        if gamma is not None:                                # independent of the code: the area ratio of the ideal gas
            M = math.sqrt(2.0 / (gamma - 1.0) * ((exp.p_0 / p_sep) ** ((gamma - 1.0) / gamma) - 1.0))
            assert (M > 1.0) == (d < 0.0) and rel(ratio, area_ratio(M, gamma)) <= A_TOL
        if sp is not None:
            thrust_differences[d] = dF
    # the separated thrust does not approach the attached one as p_sep rises to p_t, so the return to the attached value is a step
    assert sorted(thrust_differences) == [-1.0e-2, -1.0e-4]
    assert all(abs(v) > 0.1 for v in thrust_differences.values()), thrust_differences


@pytest.mark.fast
@pytest.mark.parametrize("d_relative", [D_REL, 1.0e-7, 1.0e-5])
def test_t02_below_a_corner_throat_the_range_without_a_value_follows_d_relative(d_relative):
    """G* / G - 1 next below p_high is -d_relative: a value with A_sep = A_t where that is within 1e-6, none where it is beyond."""
    gas = Gas(T_m=T_M, report_gamma_s=1.4)
    s_0, h_0 = _stagnation(gas, 2340.0, P0)                       # the chamber of _kink_expansion, with d_relative varied
    exp = Expansion(gas, B_E, s_0, h_0, P0, 1.0e-3 * P0, (100.0, 5000.0), T_m=T_M, d_relative=d_relative)
    th = find_throat(exp, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)
    assert th.classification == "kink_at_plateau_entry"
    within = d_relative < 1.0e-6
    for d, returned in ((-1.0e-3 * d_relative, within), (-d_relative, within), (-100.0 * d_relative, True),
                        (0.0, False), (1.0e-3 * d_relative, False), (100.0 * d_relative, False)):
        p_sep = th.p_t_Pa * (1.0 + d)
        ex = exit_state(exp, th, eps=EPS, p_a=p_sep, eta=1.0, A_t=A_T, n_grid=N_GRID)
        ratio = th.G_star / exp.state_at(p_sep).G
        sp = separated_exit(exp, th, ex, eps=EPS, p_a=p_sep, sep_ratio=SEP, eta=1.0, Cd=1.0, A_t=A_T)
        print(f"\nd_relative={d_relative:g} d={d:+.0e} G*/G-1={ratio - 1.0:+.3e} returned={sp is not None}")
        assert (sp is not None) == returned, (d, ratio)
        if d == -1.0e-3 * d_relative:
            assert rel(1.0 - ratio, d_relative) <= 1.0e-2, ratio
        if sp is not None:
            assert sp.A_sep_m2 == A_T if ratio <= 1.0 else rel(sp.A_sep_m2 / A_T, ratio) <= A_TOL


@pytest.mark.fast
@pytest.mark.parametrize("gamma", [1.2, 1.4])
def test_t03_the_ratio_is_taken_as_one_within_the_slack_and_gives_no_value_beyond_it(gamma):
    """A copy of the throat with G* made smaller by the relative k puts G* / G(p_sep) next below the throat at 1 - k.  F is
    compared with the constant-gamma formulae; sep_ratio, eta and Cd are not 1, so that the pressure term with A_sep = A_t counts."""
    exp = _smooth(gamma)
    th = find_throat(exp, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)
    sep_ratio, eta, Cd = 0.8, 0.95, 0.98
    p_a = th.p_t_Pa * (1.0 - 1.0e-8) / sep_ratio
    p_sep = sep_ratio * p_a
    assert p_sep < th.p_t_Pa
    ex = exit_state(exp, th, eps=EPS, p_a=p_a, eta=eta, A_t=A_T, n_grid=N_GRID)
    assert ex.classification == "choked_supersonic" and ex.p_e_Pa < p_sep
    u = math.sqrt(2.0 * gamma / (gamma - 1.0) * R_GAS * T0 * (1.0 - (p_sep / P0) ** ((gamma - 1.0) / gamma)))
    mdot = closed_throat(gamma, T0, P0)[1] * A_T

    def call(G_star):
        return separated_exit(exp, dataclasses.replace(th, G_star=G_star), ex, eps=EPS, p_a=p_a, sep_ratio=sep_ratio, eta=eta,
                              Cd=Cd, A_t=A_T)

    for k in (1.0e-9, 5.0e-7):
        sp = call(th.G_star * (1.0 - k))
        assert sp is not None and sp.classification == "separated" and sp.A_sep_m2 == A_T, k
        # G* of the copy is k below the closed form: the momentum term is scaled by the same factor
        F = eta * Cd * mdot * (1.0 - k) * u + (p_sep - p_a) * A_T
        assert rel(sp.F_sep_N, F) <= A_TOL, k
    for G_star in (th.G_star * (1.0 - 2.0e-6), th.G_star * (1.0 - 1.0e-5), math.nan, math.inf, th.G_star * 2.0 * EPS):
        assert call(G_star) is None, G_star
