"""H-25 (2) (ROADMAP item 1): the CURRENT results of the numerical path (gribs.energy.isentrope_flow find_throat, supersonic_limit,
exit_state) for a synthetic isentrope on which G = rho u has more than one maximum, has a minimum below the throat (X2), and where
mdot depends or does not depend on the back pressure.  Recorded 2026-12-01 from the code of src/gribs/energy/isentrope_flow.py:
find_throat (the FIRST grid maximum from p_0, lines 197-242), supersonic_limit (the first minimum below p_t, lines 379-414),
_subsonic_pressure (first crossing from p_0, lines 286-297), _supersonic_pressure (first root below p_t or the fold, lines 300-320),
exit_state (lines 323-362).  These tests PIN what the code does; they do NOT judge whether it is correct.  Every number is the
output of the code for an ASSUMED synthetic input (no CEA, no data); relative tolerance 1e-6.  No monkeypatch, no assignment.

Case A: Gas(T_m = 2000 K, cp from gamma = 1.4, M = 24, n(p) = n0 exp(0.3 x + 0.03 x^3), x = ln(p / 1e6 Pa)), chamber T_0 = 2340 K,
p_0 = 5e6 Pa, p_floor = 5e3 Pa (n_grid 200, kink_dlnp 1e-3, ln_p_xtol 1e-10).  G has (scan step 0.01 in ln p) a maximum at 2.744e6 Pa on
the plateau (p_low = 2.1327e6, p_high = 4.1918e6), a minimum at the plateau exit p_low, a second maximum at 1.732e6 Pa (single phase,
below the plateau) and a second minimum at 4.5e4 Pa.
Case B: single phase (no transition), n(p) = n0 exp(0.03 x^3), T_0 = 3000 K, p_0 = 5e6 Pa, p_floor = 5e3 Pa: one maximum and a smooth
minimum below it.
"""
import math

import pytest

from gribs.energy.isentrope_flow import Expansion, exit_state, find_throat, supersonic_limit
from test_energy_isentrope import B_E, D_REL, T_M, Gas, _stagnation

N_GRID, KINK, XTOL = 200, 1.0e-3, 1.0e-10
A_T, ETA = 1.0e-3, 1.0
TOL = 1.0e-6


def _expansion(T0, plateau, **gas_kw):
    p0 = 5.0e6
    gas = Gas(T_m=T_M if plateau else None, report_gamma_s=1.4, **gas_kw)
    s_0, h_0 = _stagnation(gas, T0, p0)
    kw = {"T_m": T_M, "d_relative": D_REL} if plateau else {}
    return Expansion(gas, B_E, s_0, h_0, p0, 1.0e-3 * p0, (100.0, 5000.0), **kw)


def _a():
    return _expansion(2340.0, True, c3=0.03, alpha=0.3)


def _b():
    return _expansion(3000.0, False, c3=0.03)


def _throat(exp):
    return find_throat(exp, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)


def _limit(exp, th):
    return supersonic_limit(exp, th, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)


def _exit(exp, th, eps, p_a):
    return exit_state(exp, th, eps=eps, p_a=p_a, eta=ETA, A_t=A_T, n_grid=N_GRID)


def _close(a, b):
    assert a == pytest.approx(b, rel=TOL), (a, b)


def _extrema(exp):
    """Local extrema of G on the scan p_0 exp(-0.01 k), k = 1..559 (k, p, G, kind)."""
    ps = [exp.p_0 * math.exp(-0.01 * k) for k in range(1, 560)]
    Gs = [exp._G(p) for p in ps]
    return [(k, ps[k], Gs[k], "max" if Gs[k] > Gs[k - 1] else "min") for k in range(1, len(Gs) - 1)
            if (Gs[k] - Gs[k - 1]) * (Gs[k + 1] - Gs[k]) < 0]


@pytest.mark.fast
def test_m01_case_a_g_has_two_maxima_and_two_minima_and_the_throat_is_the_first_maximum_on_the_plateau():
    exp = _a()
    ext = _extrema(exp)
    rec = [(59, 2744058.180470132, 4213.460948491004, "max"), (84, 2137074.6597436336, 4070.351815770998, "min"),
           (105, 1732279.0516502871, 4150.190448983635, "max"), (470, 45023.8879121828, 1295.376184314772, "min")]
    assert [e[3] for e in ext] == [r[3] for r in rec] and [e[0] for e in ext] == [r[0] for r in rec]
    for e, r in zip(ext, rec):
        _close(e[1], r[1])
        _close(e[2], r[2])
    th = _throat(exp)
    assert th.classification == "inside_plateau" and th.state.region == "plateau"
    _close(th.p_t_Pa, 2737207.271371306)
    _close(th.G_star, 4213.479573821497)
    _close(th.state.T_K, 2000.0)
    _close(exp.p_high, 4191795.891436044)
    _close(exp.p_low, 2132697.520555985)
    # the throat is the maximum of the plateau (the first from p_0); the single-phase maximum below it is lower and is not used
    assert th.G_star > ext[2][2] and th.p_t_Pa > ext[2][1]


@pytest.mark.fast
def test_m02_case_a_the_fold_is_the_kink_at_the_plateau_exit_and_the_later_rise_and_fall_are_not_considered():
    exp = _a()
    th = _throat(exp)
    lim = _limit(exp, th)
    assert lim.classification == "kink_at_plateau_exit"
    _close(lim.p_Pa, 2132697.520555985)
    _close(lim.G_min, 4068.2440794748422)
    _close(lim.eps_max, 1.0356997986132146)
    # G below the fold rises to 4150 and then falls to 1295 (ratio G* / G = 3.25): the second minimum is not used by supersonic_limit
    _close(th.G_star / 1295.376184314772, 3.252707302203756)


@pytest.mark.fast
@pytest.mark.parametrize("eps, p_e", [(1.01, 2412682.580266319), (1.02, 2280750.8014766974), (1.03, 2181276.410650219)])
def test_m03_case_a_an_area_ratio_below_the_fold_takes_the_first_root_below_the_throat(eps, p_e):
    exp = _a()
    th = _throat(exp)
    ex = _exit(exp, th, eps, 1.0e3)
    assert ex.classification == "choked_supersonic" and ex.state.region == "plateau"
    _close(ex.p_e_Pa, p_e)
    _close(ex.mdot_kg_per_s, 4.213479573821497)
    # eps = 1.02 is also reached again by G* / G below p_low (second maximum 4150.19 gives G* / G = 1.0152 < 1.02): the first root is returned
    assert p_e > exp.p_low


@pytest.mark.fast
@pytest.mark.parametrize("eps, p_sub", [(1.04, 3368878.759165381), (2.0, 4655054.373695003), (3.0, 4844237.604495484),
                                         (5.0, 4943408.456047037)])
def test_m04_case_a_an_area_ratio_beyond_the_fold_is_out_of_range_also_where_a_second_solution_exists_below_it(eps, p_sub):
    exp = _a()
    th = _throat(exp)
    ex = _exit(exp, th, eps, 1.0e3)
    assert ex.classification == "out_of_range" and ex.choked is True
    assert ex.p_e_Pa is None and ex.mdot_kg_per_s is None and ex.F_N is None and ex.state is None
    _close(ex.p_sub_Pa, p_sub)
    _close(ex.fold_p_Pa, 2124338.686570803)
    assert "no continuous isentropic solution" in ex.message


@pytest.mark.fast
def test_m05_case_a_mdot_is_the_throat_value_for_every_back_pressure_below_p_sub_and_follows_g_at_p_a_above_it():
    exp = _a()
    th = _throat(exp)
    mdot_choked = 4.213479573821497
    # eps = 1.0: p_sub = p_t = 2.7372e6 Pa
    for p_a in (1.0e3, 1.0e6, 2.0e6, 2.5e6, 2.7e6):
        ex = _exit(exp, th, 1.0, p_a)
        assert ex.classification == "choked_sonic"
        assert ex.mdot_kg_per_s == th.G_star * A_T
        _close(ex.mdot_kg_per_s, mdot_choked)
    for p_a, mdot, region in ((3.0e6, 4.18590747951947, "plateau"), (4.0e6, 3.525054136340929, "plateau"),
                              (4.9e6, 1.122491031813255, "single_phase")):
        ex = _exit(exp, th, 1.0, p_a)
        assert ex.classification == "unchoked_subsonic" and ex.choked is False and ex.state.region == region
        _close(ex.p_e_Pa, p_a)
        _close(ex.mdot_kg_per_s, mdot)
        _close(ex.p_sub_Pa, 2737207.271371306)
    # eps = 1.02: p_sub = 3.1904e6 Pa; p_a = 3.0e6 is below it (choked), 4.0e6 and 4.9e6 above it
    _close(_exit(exp, th, 1.02, 3.0e6).mdot_kg_per_s, mdot_choked)
    for p_a, mdot in ((4.0e6, 3.5955552190677476), (4.9e6, 1.1449408524495202)):
        ex = _exit(exp, th, 1.02, p_a)
        assert ex.classification == "unchoked_subsonic"
        _close(ex.mdot_kg_per_s, mdot)
        _close(ex.p_sub_Pa, 3190403.5460348483)


@pytest.mark.fast
def test_m06_case_b_a_single_phase_maximum_and_a_smooth_minimum_below_it():
    exp = _b()
    ext = _extrema(exp)
    assert [(e[0], e[3]) for e in ext] == [(63, "max"), (542, "min")]  # k as in _extrema (index into the scan list)
    _close(ext[1][1], 21915.47901334388)
    _close(ext[1][2], 449.9694234838338)
    th = _throat(exp)
    assert th.classification == "single_phase" and th.state.region == "single_phase"
    _close(th.p_t_Pa, 2640632.45206638)
    _close(th.G_star, 3870.0104314974656)
    _close(th.state.T_K, 2369.4799197874477)
    lim = _limit(exp, th)
    assert lim.classification == "smooth_minimum"
    _close(lim.p_Pa, 21833.294190624285)
    _close(lim.G_min, 449.96703438618476)
    _close(lim.eps_max, 8.600653238468185)


@pytest.mark.fast
@pytest.mark.parametrize("eps, p_e", [(2.0, 506625.4127657818), (8.0, 34769.231215106396), (8.5, 26157.761117707192)])
def test_m07_case_b_an_area_ratio_below_the_minimum_is_choked_supersonic(eps, p_e):
    exp = _b()
    th = _throat(exp)
    ex = _exit(exp, th, eps, 1.0e3)
    assert ex.classification == "choked_supersonic"
    _close(ex.p_e_Pa, p_e)
    _close(ex.mdot_kg_per_s, 3.8700104314974655)


@pytest.mark.fast
@pytest.mark.parametrize("eps, p_sub", [(8.7, 4983010.790889723), (20.0, 4996791.766720864)])
def test_m08_case_b_an_area_ratio_above_eps_max_is_out_of_range_with_the_fold_at_the_grid_point_before_the_minimum(eps, p_sub):
    exp = _b()
    th = _throat(exp)
    ex = _exit(exp, th, eps, 1.0e3)
    assert ex.classification == "out_of_range" and ex.p_e_Pa is None and ex.mdot_kg_per_s is None
    _close(ex.p_sub_Pa, p_sub)
    _close(ex.fold_p_Pa, 21980.052053702857)


@pytest.mark.fast
def test_m09_case_b_mdot_does_not_depend_on_p_a_while_choked_and_does_above_p_sub():
    exp = _b()
    th = _throat(exp)
    for p_a in (1.0e3, 1.0e6, 2.0e6, 2.5e6, 2.7e6, 3.0e6, 4.0e6):
        ex = _exit(exp, th, 2.0, p_a)
        assert ex.classification == "choked_supersonic" and ex.mdot_kg_per_s == th.G_star * A_T
        _close(ex.mdot_kg_per_s, 3.8700104314974655)
    ex = _exit(exp, th, 2.0, 4.9e6)
    assert ex.classification == "unchoked_subsonic"
    _close(ex.mdot_kg_per_s, 2.144922223462872)
    _close(ex.p_sub_Pa, 4661633.93303734)
    for p_a, mdot in ((1.0e3, 3.8700104314974655), (3.0e6, 3.8206619506211736)):
        ex = _exit(exp, th, 1.0, p_a)
        _close(ex.mdot_kg_per_s, mdot)
