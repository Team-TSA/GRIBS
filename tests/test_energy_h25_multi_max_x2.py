"""H-25 remainder (2) (contract 164 section 11, ROADMAP item 1): what the numerical path (src/gribs/energy/numerical_path.py) returns for a
G = rho u with two maxima, for a G with a minimum on the supersonic side (X2), and for different back pressures p_a at one chamber state.

These are RECORDED values of what the code returns on 2026-12-02; no behaviour is changed and the test does not judge whether they are
correct.  No CEA and no monkeypatch: a synthetic expansion (SyntheticExpansion) replaces the Expansion through a subclass of NumericalPath
that overrides _expansion (the same override point that NumericalPath._numerical calls, numerical_path.py:310).  The synthetic expansion gives
the attributes that gribs.energy.isentrope_flow reads (p_0, p_floor, plateau "none", has_plateau, p_high, p_low, _cache, _G, state_at) and a
FlowState "ok" with G(p) = sum of Gaussian bumps in x = ln(p / p_0) (the shape is chosen; it is not an isentrope of a gas, so T and u are
arbitrary: u = 1000 + 100 ln(p_0 / p) m/s, T = 1000 K).  The throat, exit and mass-flow code (find_throat, exit_state, NumericalPath._numerical)
is the real one, with DEFAULT_SETTINGS (n_grid = 400, p_floor_ratio is not used because the expansion is given).

Code read (line numbers of 2026-12-02):
  - throat: isentrope_flow.find_throat (:197) takes the FIRST grid index i (from p_0 downward, n_grid points equally spaced in ln p) with
    G_i > G_{i-1} and G_i >= G_{i+1} (:216-:219), so a second, larger maximum at lower p is not looked at; the maximum is then refined in
    [p_{i+1}, p_{i-1}] (:233) and polished (:235).
  - exit: isentrope_flow.exit_state (:323) scans from p_t downward (_supersonic_pressure, :300) and takes the first grid point with
    G* / G >= eps; if G rises (G > previous G, :310) before that, the result is "out_of_range" with fold_p_Pa, and
    NumericalPath._numerical (:312-:316) raises ExitOutOfRangeError.  A minimum of G on the supersonic side is that case (X2).
  - back pressure: p_a enters only through exit_state (p_a >= p_sub gives p_e = p_a and mdot = G(p_a) A_e, :341-:346; otherwise
    mdot = G* A_t, :357), the thrust F (:331) and the margin (:336-:340).  p_sub is the subsonic root of G* / G = eps (:340), independent of p_a.
Cost / exceptions: the exception message is asserted as a prefix and the numbers it carries.
"""
from types import SimpleNamespace

import pytest

from gribs.constants import TWO_PHASE_HOMOGENEOUS
from gribs.energy.exceptions import ExitOutOfRangeError
from gribs.energy.isentrope_flow import FlowState
from gribs.energy.numerical_path import NumericalPath

import math

TOL = 1.0e-6
P0, P_FLOOR, AT = 1.0e6, 1.0e3, 1.0e-3


class SyntheticExpansion:
    """G(p) = sum A_i exp(-((ln(p / p_0) - x_i) / w_i)^2); no plateau."""

    def __init__(self, bumps):
        self.bumps = bumps
        self.p_0, self.p_floor = P0, P_FLOOR
        self.plateau, self.p_high, self.p_low = "none", math.inf, 0.0
        self.has_plateau = False
        self._cache = {}

    def G(self, p):
        x = math.log(p / P0)
        return sum(A * math.exp(-(((x - xi) / w) ** 2)) for A, xi, w in self.bumps)

    def _G(self, p):
        return 0.0 if p >= self.p_0 else self.G(p)

    def state_at(self, p):
        if p not in self._cache:
            self._cache[p] = FlowState("ok", p, "single_phase", 1000.0, 30.0, 1.0e6, 1.0, 1000.0 + 100.0 * math.log(P0 / p), self.G(p))
        return self._cache[p]


class SyntheticPath(NumericalPath):
    def __init__(self, c, exp):
        super().__init__(c, SimpleNamespace(provider=None))
        self._syn = exp

    def _expansion(self, rec, p_stag, T_stag, B_e, key):
        return self._syn


def make_c(p_a):
    return SimpleNamespace(
        energy=SimpleNamespace(condensed=SimpleNamespace(transitions=[], phases=[]), recovery=SimpleNamespace(root_tolerance=1.0e-10)),
        p_a=p_a, eta_thrust=0.95, Cd=0.9, two_phase_mode=TWO_PHASE_HOMOGENEOUS, use_separation=False, sep_ratio=0.4)


def run(bumps, eps, p_a):
    c = make_c(p_a)
    path = SyntheticPath(c, SyntheticExpansion(bumps))
    return path._numerical(SimpleNamespace(on_plateau=False, phi=None), P0, 3000.0, 1.0, AT, eps * AT, c, {}, ("k",), None, "test"), path


# bumps (A, x_i, w): (a1) the first (higher p) maximum is the smaller; (a2) the first is the larger; (b) one maximum and a rise at the exit side
A1 = ((1000.0, -1.5, 0.6), (1500.0, -3.5, 0.6))
A2 = ((1500.0, -1.5, 0.6), (1000.0, -3.5, 0.6))
B1 = ((1000.0, -2.5, 0.9), (600.0, -5.5, 0.9))
C1 = ((1000.0, -1.5, 0.6),)


COLD = {"throat_warm": 0, "throat_cold": 1, "exit_warm": 0, "exit_cold": 1, "exp_built": 0, "gate_exact": 0}

# name: (bumps, eps, p_a) -> (throat_class, exit_class, p_t, p_e, mdot, F, regime, margin)
VALUES = {
    "a1": (A1, 2.0, 1.0e5, ("single_phase", "choked_supersonic", 223120.151342333, 135113.24549711982, 0.9000201812350719,
                            1096.389891464045, "choked", 1.8025402356310778)),
    "a2": (A2, 2.0, 1.0e5, ("single_phase", "choked_supersonic", 223125.71291103069, 135272.96746702772, 1.350013452294075,
                            1609.6203380552422, "choked", 1.802565161660173)),
    "b_eps2": (B1, 2.0, 2.0e4, ("single_phase", "choked_supersonic", 82082.79001453618, 38752.86277378427, 0.9000080712870637,
                                1170.4379660959921, "choked", 2.4119960986959414)),
    "c_1e4": (C1, 2.0, 1.0e4, ("single_phase", "choked_supersonic", 223130.1601483453, 135398.53116292617, 0.9,
                               1276.7571138782585, "choked", 4.1051701859877126)),
    "c_1e5": (C1, 2.0, 1.0e5, ("single_phase", "choked_supersonic", 223130.1601483453, 135398.53116292617, 0.9,
                               1096.7571138782585, "choked", 1.8025850929936669)),
    "c_6e5": (C1, 2.0, 6.0e5, ("single_phase", "unchoked_subsonic", 223130.1601483453, 600000.0, 0.11881658257024036,
                               118.64173615772104, "subsonic", -13.14940053873289)),
}


@pytest.mark.parametrize("name", list(VALUES))
def test_h25_recorded_values(name):
    """(a) two maxima: the first from p_0 downward is the throat, also when the second (lower p) is larger (a1: G* = 1000 of the
    first bump, mdot = Cd G* A_t = 0.9; the larger 1500 at lower p is not used; a2: the first is the larger, mdot = 0.9 * 1500 * A_t =
    1.35).  (c) the same chamber state with p_a = 1e4, 1e5 (choked): p_t, p_e and mdot are the same (mdot = 0.9 is the ideal G* A_t * Cd),
    only F (= eta mdot u_e + (p_e - p_a) A_e) and the margin change; p_a = 6e5 is above p_sub: p_e = p_a, mdot = Cd G(p_a) A_e.
    (b) eps = 2 on the shape with a rise at the exit side is the same kind of result as the single maximum."""
    bumps, eps, p_a, (tc, ec, p_t, p_e, mdot, F, regime, margin) = VALUES[name]
    r, path = run(bumps, eps, p_a)
    assert (r.throat_class, r.exit_class, r.nz["regime"]) == (tc, ec, regime) and path.stats == COLD
    assert r.p_t == pytest.approx(p_t, rel=TOL) and r.p_e == pytest.approx(p_e, rel=TOL) and r.nz["pe"] == r.p_e
    assert r.nz["mdot"] == pytest.approx(mdot, rel=TOL) and r.nz["F"] == pytest.approx(F, rel=TOL)
    assert r.margin == pytest.approx(margin, rel=TOL)


def test_h25_first_maximum_is_taken_not_the_larger():
    """a1 and a2 differ in which of the two maxima is larger; the throat pressure is that of the first one in both (within the shift of
    the neighbouring bump), and G* follows the first one: 1000 (a1) and 1500 (a2), not the larger of the two (1500 in a1)."""
    r1, _ = run(A1, 2.0, 1.0e5)
    r2, _ = run(A2, 2.0, 1.0e5)
    assert r1.p_t == pytest.approx(P0 * math.exp(-1.5), rel=1.0e-3) and r2.p_t == pytest.approx(P0 * math.exp(-1.5), rel=1.0e-3)
    assert r1.nz["mdot"] / 0.9 / AT == pytest.approx(1000.0, rel=1.0e-3) and r2.nz["mdot"] / 0.9 / AT == pytest.approx(1500.0, rel=1.0e-3)


def test_h25_back_pressure_does_not_change_mdot_when_choked():
    """(c): p_a = 1e4 and 1e5 give the same p_t, p_e and mdot (to the last digit); p_a = 6e5 (>= p_sub) gives p_e = p_a and a smaller mdot."""
    a, b, u = (run(C1, 2.0, p)[0] for p in (1.0e4, 1.0e5, 6.0e5))
    assert (a.p_t, a.p_e, a.nz["mdot"]) == (b.p_t, b.p_e, b.nz["mdot"])
    assert a.nz["F"] != b.nz["F"] and u.p_e == 6.0e5 and u.nz["mdot"] < a.nz["mdot"] and u.nz["F"] < b.nz["F"]


# X2: G = 1000 at p_t (first maximum), falls to a minimum (the fold at p_fold) and rises to the second maximum at the exit side
FOLD_B = 16911.877720068074
EXIT_B = {5.0: (25779.38514405873, 0.9000080712870637), 9.0: (19908.577168465592, 0.9000080712870637)}


@pytest.mark.parametrize("eps", sorted(EXIT_B))
def test_h25_x2_area_ratio_before_the_minimum_is_reached(eps):
    p_e, mdot = EXIT_B[eps]
    r, _ = run(B1, eps, 2.0e4)
    assert r.exit_class == "choked_supersonic" and r.p_e == pytest.approx(p_e, rel=TOL) and r.nz["mdot"] == pytest.approx(mdot, rel=TOL)


@pytest.mark.parametrize("eps, p_fold, bumps", [(20.0, FOLD_B, B1), (100.0, FOLD_B, B1), (20.0, 86400.13989979717, A1)])
def test_h25_x2_area_ratio_beyond_the_minimum_raises(eps, p_fold, bumps):
    """The ratio G* / G_min of B1 lies between 9 and 20: eps = 20 and 100 raise ExitOutOfRangeError with the grid point before G rises
    (fold p = 16911.877720068074 Pa, a grid point of the 400-point scan from p_t to p_floor, not the pressure of the minimum); A1 (two
    maxima) with eps = 20 raises likewise at p = 86400.13989979717 Pa (the valley between the maxima).  The message is the one of
    numerical_path.py:313-316 (its text speaks of the exit of the plateau; there is no plateau here)."""
    with pytest.raises(ExitOutOfRangeError) as ei:
        run(bumps, eps, 2.0e4 if bumps is B1 else 1.0e5)
    msg = str(ei.value)
    assert msg.startswith("E_ENERGY_EXIT_OUT_OF_RANGE: the isentropic flow of the chamber state (p = 1000000 Pa, T = 3000 K) has no continuous "
                          "solution at the area ratio %g: G stops decreasing at p = " % eps)
    assert float(msg.split("at p = ")[1].split(" Pa")[0]) == pytest.approx(p_fold, rel=TOL)
