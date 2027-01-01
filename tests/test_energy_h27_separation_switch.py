"""H-27 (ROADMAP item 3): record of the present behaviour when the closed form and the numerical path are switched.

Not a judgement of which is right; a record of what the code does now.  No CEA (synthetic Gas backend), src/ unchanged.

Where the decisions are made (by function and step):
- closed form: src/gribs/nozzle.py, _nozzle_flow, choked branch: ``if c.use_separation and eps > 1.0 and pe < c.sep_ratio * c.p_a``
  then the separated flow (p_sep = sep_ratio p_a, A_eff = eps_sep At, the separation branch) and regime = "separated" (set in that
  branch); thrust F in _nozzle_flow after the branch.  Reached through nozzle_from_state.nozzle_state_from_chamber.
- numerical path: src/gribs/energy/numerical_path.py, NumericalPath._numerical: regime = "choked" if ex.choked else "subsonic"; F uses
  the full A_e; ``sep`` (the warning record, SEPARATION_WARNING_CODE) is computed when ex.choked and use_separation and eps > 1 and
  pe < sep_ratio p_a.  By default (numerical_path_separation = false) no separation branch changes the regime or the thrust.

Chamber: T = 3500 K, p_0 = 5e6 Pa, eps = 1.7 (At = 1e-3 m^2), gamma = 1.4, R = Ru/24, Yg = 1, use_separation = True, sep_ratio = 0.4.
p_a = 2.0e6 Pa (p_e < 0.4 p_a: separating side) and p_a = 1.0e5 Pa (p_e > 0.4 p_a: not separating).
Tolerance: rel 1e-6 on the recorded numbers (the numerical path solves with ln_p_xtol 1e-10 and the closed form is analytic).
No exception is raised in either path for these states (recorded as None).
"""
import pytest

from test_energy_isentrope import T_M, Gas
from test_energy_numerical_path import call, closed, numeric_path

T, P0, EPS, SEP = 3500.0, 5.0e6, 1.7, 0.4


def _record(p_a):
    c, path = numeric_path(Gas(T_m=T_M), p_a=p_a, use_separation=True, sep_ratio=SEP)
    cf = closed(c, T, P0, EPS)
    nz, _ = call(path, c, T, P0, EPS)
    codes = [w["code"] for w in path.warnings()]
    return dict(c=c, cf=cf, nz=nz, numeric=path.last.numeric, codes=codes)


#: p_a -> (closed regime, closed pe, closed F, numerical regime, numerical pe, numerical F, warning codes of the numerical path)
RECORDED = {
    2.0e6: ("separated", 800000.0, 3982.1303133848505, "choked", 655319.2696185155, 3726.342989552278, ["W_ENERGY_SEPARATION_NOT_MODELLED"]),
    1.0e5: ("choked", 630292.4045416832, 6955.047511872428, "choked", 655319.2696185155, 6956.342989552279, []),
}


@pytest.mark.fast
@pytest.mark.parametrize("p_a", sorted(RECORDED))
def test_h27_regime_pe_and_thrust_of_the_two_paths(p_a):
    """Present behaviour: at p_a = 2e6 (numerical p_e < sep_ratio p_a, and the closed form's p_e = p_sep) the closed form reports
    "separated" and the numerical path "choked" with a warning only; at p_a = 1e5 both report "choked" (no separation judged
    in either).  The two paths' p_e differ by their own thermodynamics (closed form: ideal gas gamma = 1.4; numerical: the synthetic
    Gas), so they are recorded separately."""
    cr, cpe, cF, nr, npe, nF, codes = RECORDED[p_a]
    r = _record(p_a)
    assert r["numeric"] is True
    assert r["cf"]["regime"] == cr and r["nz"]["regime"] == nr
    assert r["cf"]["pe"] == pytest.approx(cpe, rel=1e-6) and r["nz"]["pe"] == pytest.approx(npe, rel=1e-6)
    assert r["cf"]["F"] == pytest.approx(cF, rel=1e-6) and r["nz"]["F"] == pytest.approx(nF, rel=1e-6)
    assert r["codes"] == codes
    assert (r["nz"]["pe"] < SEP * p_a) is (p_a == 2.0e6)      # the numerical p_e against sep_ratio p_a
    assert r["nz"]["A_eff"] == EPS * 1.0e-3                    # the numerical path keeps the full exit area
