"""ROADMAP item 4 (report 521 s.5 (1)): the ends a, b of the bracket that _polish_maximum (src/gribs/energy/isentrope_flow.py:176-194)
hands to brentq, the signs of d(a), d(b), and the branch that find_throat's call takes.

Recorded on 2026-12-04; the behaviour is not changed and the tests do not judge it.  The values passed to _polish_maximum (x_m, G_m, lo,
hi) are obtained by repeating the steps of find_throat (:206-:234: the grid in ln p, the first grid maximum, minimize_scalar on [lo, hi])
on the real Expansion; _polish_maximum itself is not patched or wrapped.  a, b, h, the range condition (:185), d(a), d(b) and the
branch are obtained by repeating the expressions of :178-:194 on the same Expansion.  The returned (x, g) is checked against the real
find_throat: p_t_Pa == exp(x), G_star == g.

Result: in all of the three synthetic PlateauProvider states (p_0 = 1e6, 5e6, 1.5e6 Pa, T_m = tpl.T_M, p_floor = 1e3) and the CEA g2
single phase state (1.5e6 Pa), the same branch is taken: the range condition of :185 is true, d(a) > 0 > d(b) (so :188 does not return),
brentq returns a root x, and :194 takes (x, g) because g / G_m is 1 - 2.7e-15 .. 1 - 4.3e-15 (synthetic) and 1 - 2.6e-13 (CEA g2), above 1 - 1e-12 (_POLISH_ACCEPT_REL).
No exception is caught at :192 and the fall back to (x_m, G_m) is not taken.  a = x_m - 1e-4 and b = x_m + 1e-4 (_POLISH_HALF_WIDTH),
neither is clipped to lo or hi.  The CEA part is skipped without the official cea package.
"""
import math

import pytest
from scipy.optimize import brentq, minimize_scalar

import test_energy_plateau_integration as tpl
from gribs.energy.isentrope_flow import _POLISH_ACCEPT_REL, _POLISH_DLNP, _POLISH_HALF_WIDTH, find_throat
from test_energy_expansion_g_near_p0 import _synthetic

N_GRID, KINK, XTOL = 200, 1.0e-3, 1.0e-10


def _trace(exp):
    """Repeat find_throat up to the call of _polish_maximum, then the body of _polish_maximum; return the recorded quantities."""
    x0, x1 = math.log(exp.p_0), math.log(exp.p_floor)
    xs = [x0 + (x1 - x0) * i / (N_GRID - 1) for i in range(N_GRID)]
    Gs = [0.0] + [exp._G(math.exp(x)) for x in xs[1:]]
    i = next(i for i in range(1, N_GRID - 1) if Gs[i] > Gs[i - 1] and Gs[i] >= Gs[i + 1])
    lo, hi = xs[i + 1], xs[i - 1]
    m = minimize_scalar(lambda x: -exp._G(math.exp(x)), bounds=(lo, hi), method="bounded", options={"xatol": XTOL})
    x_m, G_m = (float(m.x), float(-m.fun)) if -m.fun > Gs[i] else (xs[i], Gs[i])
    a, b = max(lo, x_m - _POLISH_HALF_WIDTH), min(hi, x_m + _POLISH_HALF_WIDTH)
    h = _POLISH_DLNP

    def d(x):
        return exp._G(math.exp(x + h)) - exp._G(math.exp(x - h))

    in_range = a - h > math.log(exp.p_floor) - 1.0e-9 and b + h <= math.log(exp.p_0)
    rec = dict(i=i, lo=lo, hi=hi, x_m=x_m, G_m=G_m, a=a, b=b, in_range=in_range, a_clipped=a == lo, b_clipped=b == hi)
    if not in_range:
        rec["branch"] = "return_185"
        return rec
    da, db = d(a), d(b)
    rec.update(da=da, db=db)
    if not (da * db < 0.0):
        rec["branch"] = "return_188"
        return rec
    x = brentq(d, a, b, xtol=1.0e-13, rtol=1.0e-14, maxiter=200)
    g = exp._G(math.exp(x))
    rec.update(x=x, g=g, g_over_G_m=g / G_m)
    rec["branch"] = "brentq_take_194" if g >= G_m * (1.0 - _POLISH_ACCEPT_REL) else "brentq_fall_back_194"
    return rec


# p_0 -> (grid index i, x_m, d(a), d(b), x of brentq, g at x)
SYNTH = {
    1.0e6: (16, 13.260585639043569, 2.430919380458363e-06, -2.431838197480829e-06, 13.260585638205699, 749.0561727609695),
    5.0e6: (13, 14.870023554040397, 1.2154341220593778e-05, -1.2159494417574024e-05, 14.870023550653242, 3745.2808638048577),
    1.5e6: (15, 13.66605074876957, 3.646325694717234e-06, -3.6478279525908874e-06, 13.666050746162181, 1123.5842591414432),
}


def _check(exp, rec, th, expected):
    i, x_m, da, db, x, g = expected
    assert rec["branch"] == "brentq_take_194"
    assert rec["i"] == i
    assert rec["in_range"] is True and rec["a_clipped"] is False and rec["b_clipped"] is False
    assert rec["x_m"] == pytest.approx(x_m, rel=1.0e-9)
    assert rec["a"] == pytest.approx(rec["x_m"] - _POLISH_HALF_WIDTH, abs=1.0e-12)
    assert rec["b"] == pytest.approx(rec["x_m"] + _POLISH_HALF_WIDTH, abs=1.0e-12)
    assert rec["lo"] < rec["a"] < rec["b"] < rec["hi"]
    assert rec["da"] > 0.0 > rec["db"]
    assert rec["da"] == pytest.approx(da, rel=1.0e-6)
    assert rec["db"] == pytest.approx(db, rel=1.0e-6)
    assert rec["x"] == pytest.approx(x, abs=1.0e-9) and rec["x"] < rec["x_m"]
    assert 0.0 < 1.0 - rec["g_over_G_m"] < _POLISH_ACCEPT_REL
    assert rec["g"] == pytest.approx(g, rel=1.0e-9)
    assert th.classification == "single_phase_high"
    assert th.p_t_Pa == pytest.approx(math.exp(rec["x"]), rel=1.0e-12)
    assert th.G_star == pytest.approx(rec["g"], rel=1.0e-12)


@pytest.mark.parametrize("p0", sorted(SYNTH))
def test_synthetic_polish_takes_the_brentq_root(p0):
    exp = _synthetic(p0, tpl.T_M)
    rec = _trace(exp)
    th = find_throat(exp, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)
    i, x_m, da, db, x, g = SYNTH[p0]
    _check(exp, rec, th, (i, x_m, da, db, x, g))


# ---------------------------------------------------------------------------------------------------- CEA (g2, single phase)
def test_cea_g2_polish_takes_the_brentq_root():
    pytest.importorskip("cea")
    import test_energy_h26_closed_vs_numerical as h26
    prov, B_e, c, path, r, T_c = h26._chamber_and_path(h26.P_C)
    exp = path._exp
    rec = _trace(exp)
    th = find_throat(exp, n_grid=N_GRID, kink_dlnp=KINK, ln_p_xtol=XTOL)
    _check(exp, rec, th, (16, 13.659488876289828, 3.036661610167357e-06, -3.0444120966421906e-06, 13.659488767334597, 967.9855414565403))
    assert rec["g_over_G_m"] == pytest.approx(1.0 - 2.6e-13, abs=1.0e-13)
    assert th.p_t_Pa == pytest.approx(855540.5474006563, rel=1.0e-9)
