"""ROADMAP item 4 / item 1 (report 459 s.5 (2)): the ValueError that brentq raises inside isentrope_flow._root_ratio (:278-:283), reached from
_subsonic_pressure (:286-:297) through exit_state (:340) and NumericalPath._numerical, for a SYNTHETIC G.

Recorded on 2026-12-02 for a synthetic G (the Gaussian bumps of test_energy_h25_multi_max_x2.SyntheticExpansion, no CEA, no monkeypatch);
the behaviour is not changed and the test does not judge it.  Recorded for a synthetic G; NOT confirmed for a CEA state (whether a real
isentrope enters this path is not tested here).

Code read:
  - _subsonic_pressure scans x = ln p on n_grid points from x0 = ln p_0 down to ln p_t.  The first point xs[0] is never tested; the first
    tested point is xs[1], and when G*/G(xs[1]) <= eps the bracket is [xs[0], xs[1]] (:293-:294).
  - Expansion._G(p) is 0 for p >= p_0 (SyntheticExpansion._G, the same form as the real one), so f(xs[0]) = +inf - eps = +inf and the signs
    differ.  But xs[0] = ln p_0 and _root_ratio evaluates exp(x) = exp(ln p_0), which is 999999.9999999995 < p_0 = 1e6 in binary64
    (asserted below).  So _G(exp(xs[0])) is NOT 0: it is G just below p_0.  If G* / G(exp(xs[0])) <= eps as well, then f(a) <= 0 and
    f(b) <= 0, and brentq raises ValueError("f(a) and f(b) must have different signs").
  - Condition (synthetic G): G(p_0^-) > 0 and eps >= G* / G(p_0^-), with G*/G(xs[1]) <= eps (the latter follows when G rises from p_0 to the
    throat).  A G that is 0 just below p_0 (G* / G = inf) does not give it.
  - The exception is the bare scipy ValueError: it is not a _Failed and not wrapped in a GribsError (it leaves exit_state and _numerical).
"""
import math

import pytest

from test_energy_h25_multi_max_x2 import C1, P0, SyntheticExpansion, run

MSG = "f(a) and f(b) must have different signs"
NEAR_P0 = ((1000.0, -0.05, 0.3),)     # bump maximum 1000 at x = ln(p/p_0) = -0.05; G(p_0^-) = 1000 exp(-(0.05/0.3)^2) = 972.6


def test_premise_exp_log_p0_is_below_p0():
    """The premise of the mechanism: exp(ln p_0) < p_0 in binary64, so _G(exp(xs[0])) is G just below p_0, not 0."""
    assert math.exp(math.log(P0)) < P0
    assert math.exp(math.log(P0)) == 999999.9999999995
    assert SyntheticExpansion(C1).G(math.exp(math.log(P0))) == pytest.approx(1000.0 * math.exp(-6.25), rel=1.0e-9)


@pytest.mark.parametrize("bumps, eps", [(C1, 1000.0), (NEAR_P0, 1.5), (NEAR_P0, 2.0), (NEAR_P0, 10.0)])
def test_subsonic_brentq_valueerror_recorded(bumps, eps):
    """G(p_0^-) > 0 and eps above G* / G(p_0^-): the bare ValueError of brentq (not a GribsError) leaves NumericalPath._numerical."""
    with pytest.raises(ValueError) as ei:
        run(bumps, eps, 1.0e5)
    assert type(ei.value) is ValueError and str(ei.value) == MSG


def test_boundary_in_eps_for_single_bump():
    """C1: G* / G(p_0^-) = 1000 / (1000 exp(-6.25)) = exp(6.25) = 518.0; eps just below it gets a bracket with different signs
    (no ValueError), eps just above it raises."""
    thr = math.exp(6.25)
    r, _ = run(C1, thr * 0.999, 1.0e5)
    assert r.exit_class == "choked_supersonic"
    with pytest.raises(ValueError, match="different signs"):
        run(C1, thr * 1.001, 1.0e5)


def test_neighbouring_eps_where_subsonic_root_is_found():
    """The near-p_0 bump with eps = 1.01 (< G* / G(p_0^-) = 1.028 for the refined maximum): the subsonic root is found, the nozzle is
    choked; recorded p_t, p_e (p_a = 1e5).  The same G with eps = 1.5 raises (above)."""
    r, _ = run(NEAR_P0, 1.01, 1.0e5)
    assert (r.throat_class, r.exit_class) == ("single_phase", "choked_supersonic")
    assert r.p_t == pytest.approx(951229.4245007467, rel=1.0e-6) and r.p_e == pytest.approx(923185.2101705163, rel=1.0e-6)
