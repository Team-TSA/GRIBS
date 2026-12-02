"""H-26 (ROADMAP item 2): the closed form and the numerical path at the same chamber state of the golden g2 propellant, single phase.

The values below are RECORDED values of what the code returns on 2026-11-30 (CEA 3.3.4 bundled thermo.lib); the test pins them at relative
1e-6 and does not change any behaviour.  Chamber: p_c = 1.5 MPa, HP equilibrium of the g2 reactants (NH4ClO4 86 wt%, C4H6 14 wt%) at
298.15 K; area ratio eps = 10 and p_a = 1 kPa (choked).  Without the official cea package the module is skipped.

Where the values come from:
  * closed form: gribs.energy.nozzle_from_state.nozzle_state_from_chamber (src/gribs/energy/nozzle_from_state.py:22) with the gamma_s
    and R_eff of the chamber state (CEATPProvider.tp / .derived, src/gribs/energy/cea_tp.py:257); it returns p_e, Me and v_e from
    gribs.nozzle._nozzle_flow (src/gribs/nozzle.py:143).  That dict has no T_e; T_e,closed is taken from the returned values through the
    relation the body uses for v_e (nozzle.py:157), T_e = v_e^2 / (gamma_s R_eff Me^2), and no isentropic formula is written here.
  * numerical path: NumericalPath._numerical (src/gribs/energy/numerical_path.py:309) with DEFAULT_SETTINGS (grid, continuation,
    tolerances unchanged); p_e is the record's pe and T_e is Expansion.state_at(p_e).T_K (src/gribs/energy/isentrope_flow.py:114).
  * gamma_s on the path: CEATPProvider.tp(T, p).gamma_s at the chamber, the throat and the exit of the path.
  * single phase: the condensed mass fraction of the TP equilibrium is 0 at the chamber and at every cached state of the Expansion
    between p_e and p_0 (not decided from the declared species).
The tolerance rel 1e-6 is for reproducing the recorded numbers; it is not a physical tolerance.  v_e, G* = mdot/At and c* = p_c At/mdot
(Cd = 1) of both paths are also pinned (relative difference (numerical - closed)/closed); which of the two paths is correct is not decided.
The cause of the difference (whether it is the change of gamma_s along the path) is not decided by this test (H-26).
The p_e relative differences of the gamma_s swaps (b) throat and (c) exit, defined as (p_e_num - p_e_closed)/p_e_num, were checked against the
values of report 481 (S0: (b) -0.14252964376507177, (c) 0.05112278571106244; S-/S+ in REPORT_481_REL_P_E).

Which quantity of the H-26 question (contract 164 s11, report 282 (c), 294-298) each record is: p_e_closed/p_e_num/rel_p_e = the p_e difference of
the closed form and the numerical isentrope; c_star_*, G_star_*, ve_* = the mass-flow and exit-velocity side of the same pair;
gamma_chamber/gamma_throat/gamma_exit = gamma_s at three points of the path (the quantity whose change along the path is the candidate
explanation); the signature test records that the closed-form functions take gamma as an argument (one value for the whole path).
"""
import json
from pathlib import Path

import pytest

import gribs.thermo

cea = pytest.importorskip("cea")

from gribs.energy.cea_tp import CEATPProvider  # noqa: E402
from gribs.energy.elements import element_mass_fractions  # noqa: E402
from gribs.energy.nozzle_from_state import nozzle_state_from_chamber  # noqa: E402
from gribs.energy.numerical_path import DEFAULT_SETTINGS  # noqa: E402
from test_energy_numerical_path import NOT_PLATEAU, numeric_path  # noqa: E402
from test_energy_run_outputs import FORMULAS  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
G2 = ROOT / "cases" / "golden" / "g2_single_phase_cea.json"
P_C, AT, EPS, P_A = 1.5e6, 1.0e-3, 10.0, 1.0e3
TOL = 1.0e-6

# (p_e,num - p_e,closed) / p_e,num = -0.1771 and the same form for T_e = -0.1671: the closed form is above the numerical path.
RECORD = dict(
    T_c=2909.009889448683,
    p_e_closed=21111.91963498231, T_e_closed=1626.0196463111477,
    p_e_num=17935.93955640513, T_e_num=1393.2324410484748,
    rel_p_e=-0.17707352707056828, rel_T_e=-0.16708425558013076,
    gamma_chamber=1.1579913925279293, gamma_throat=1.1687779222185783, gamma_exit=1.2365171537993165,
    p_t_num=855540.5539599119,
    ve_closed=2527.059486751483, ve_num=2505.561670028754, rel_ve=-0.008507048146446268,
    # G* = mdot / At, c* = p_c At / mdot (Cd = 1); the mdot returned by _nozzle_flow is the split result of nozzle.py:177 (mdot_total = mdot_total_reference, nozzle.py:74), equal to mdot_ref of nozzle.py:152 at Cd = 1; for the numerical path it is the 'mdot' of its nz dict
    G_star_closed=966.2994308052737, G_star_num=967.9855414564137, rel_G_star=0.0017449152895959582,
    c_star_closed=1552.3138606735622, c_star_num=1549.6099226266613, rel_c_star=-0.0017418758637687281,
)


SWAPPED = {}  # filled by the values fixture: closed-form p_e, c*, v_e with gamma_s swapped (see test_h26_closed_form_with_swapped_gamma_s)

# gamma_s swap, R_eff of the chamber unchanged (rows: gamma_s of the RECORD line 53).
RECORD_SWAPPED = dict(
    a_chamber=dict(p_e=21111.91963498231, c_star=1552.3138606735622, v_e=2527.059486751483),
    b_throat=dict(p_e=20492.3426319717, c_star=1547.1118467388756, v_e=2514.113440216579),
    c_exit=dict(p_e=17019.004361936695, c_star=1516.12213528254, v_e=2437.8680520532967),
)


def _chamber_and_path(p_c):
    """HP equilibrium of the g2 reactants at p_c (298.15 K), then the numerical path; returns the objects the swap needs."""
    import numpy as np
    doc = json.loads(G2.read_text(encoding="utf-8"))
    reactants_doc = doc["propellant"]["reactants"]
    names = [r["name"] for r in reactants_doc]
    wt = [float(r["wt_percent"]) for r in reactants_doc]
    assert names == list(FORMULAS) and wt == [86.0, 14.0]
    elements = element_mass_fractions(dict(zip(names, wt)), FORMULAS)
    B_e = {e: 2.0 * f for e, f in elements.items()}
    module = gribs.thermo.import_official_cea_module()
    gribs.thermo.pin_bundled_cea_database(module, False)
    reactants = module.Mixture(names)
    products = module.Mixture(names, products_from_reactants=True)
    solver = module.EqSolver(products, reactants=reactants, transport=False, ions=False, trace=1.0e-10, insert=[])
    solution = module.EqSolution(solver)
    weights = np.array(wt, dtype=float)
    h_c = float(reactants.calc_property(module.ENTHALPY, weights, np.array([298.15] * 2)))
    solver.solve(solution, module.HP, h_c / float(module.R), p_c / 1.0e5, weights)
    assert bool(solution.converged)
    T_c = float(solution.T)
    prov = CEATPProvider(names, wt, elements)

    c, path = numeric_path(prov, DEFAULT_SETTINGS, p_a=P_A, Cd=1.0, eta_thrust=1.0)
    r = path._numerical(NOT_PLATEAU, p_c, T_c, 1.0, AT, EPS * AT, c, B_e, (T_c, p_c, EPS), None, "test")
    assert r.numeric
    return prov, B_e, c, path, r, T_c


def _swapped_closed_form(p_c, prov, B_e, c, path, r, T_c):
    """Closed form with gamma_s of (a) chamber, (b) throat, (c) exit of the numerical path (R_eff of the chamber kept)."""
    exp = path._exp
    T_t, T_e = exp.state_at(r.p_t).T_K, exp.state_at(r.p_e).T_K
    ch = prov.tp(T_c, p_c, B_e)
    R_eff = prov.derived(T_c, p_c, B_e)["R_eff"]
    out = {}
    for label, g in (("a_chamber", ch.gamma_s), ("b_throat", prov.tp(T_t, r.p_t, B_e).gamma_s), ("c_exit", prov.tp(T_e, r.p_e, B_e).gamma_s)):
        sw = nozzle_state_from_chamber(p_c, T_c, R_eff, g, 1.0, AT, EPS * AT, c)
        assert sw["regime"] == "choked"
        out[label] = dict(p_e=sw["pe"], c_star=p_c * AT / sw["mdot"], v_e=sw["ve"])
    return out


@pytest.fixture(scope="module")
def values():
    prov, B_e, c, path, r, T_c = _chamber_and_path(P_C)
    exp = path._exp
    T_t, T_e = exp.state_at(r.p_t).T_K, exp.state_at(r.p_e).T_K

    ch = prov.tp(T_c, P_C, B_e)
    R_eff = prov.derived(T_c, P_C, B_e)["R_eff"]
    cl = nozzle_state_from_chamber(P_C, T_c, R_eff, ch.gamma_s, 1.0, AT, EPS * AT, c)
    assert cl["regime"] == "choked"
    T_e_closed = cl["ve"] ** 2 / (ch.gamma_s * R_eff * cl["Me"] ** 2)

    # gamma_s swapped (R_eff of the chamber kept): (a) chamber, (b) throat, (c) exit; same product function and arguments otherwise
    SWAPPED.update(_swapped_closed_form(P_C, prov, B_e, c, path, r, T_c))

    path_points = [(T_c, P_C)] + [(s.T_K, p) for p, s in sorted(exp._cache.items()) if r.p_e <= p <= P_C and s.status == "ok"]
    condensed = [sum(prov.tp(T, p, B_e).condensed_mass_fraction.values()) for T, p in path_points]
    return dict(
        n_path_points=len(path_points), max_condensed_mass_fraction=max(condensed),
        p_e_closed=cl["pe"], T_e_closed=T_e_closed, p_e_num=r.p_e, T_e_num=T_e,
        rel_p_e=(r.p_e - cl["pe"]) / r.p_e, rel_T_e=(T_e - T_e_closed) / T_e,
        gamma_chamber=ch.gamma_s, gamma_throat=prov.tp(T_t, r.p_t, B_e).gamma_s, gamma_exit=prov.tp(T_e, r.p_e, B_e).gamma_s,
        p_t_num=r.p_t, T_c=T_c,
        ve_closed=cl["ve"], ve_num=r.nz["ve"], rel_ve=(r.nz["ve"] - cl["ve"]) / cl["ve"],
        G_star_closed=cl["mdot"] / AT, G_star_num=r.nz["mdot"] / AT, rel_G_star=(r.nz["mdot"] - cl["mdot"]) / cl["mdot"],
        c_star_closed=P_C * AT / cl["mdot"], c_star_num=P_C * AT / r.nz["mdot"],
        rel_c_star=(P_C * AT / r.nz["mdot"] - P_C * AT / cl["mdot"]) / (P_C * AT / cl["mdot"]))


def test_h26_g2_closed_form_vs_numerical_path_single_phase(values):
    """Recorded 2026-11-30 (see the module docstring for the source of each value).  The cause of the difference between the closed
    form and the numerical path is not decided by this test (H-26)."""
    assert values["max_condensed_mass_fraction"] == 0.0 and values["n_path_points"] >= 3
    for key, recorded in RECORD.items():
        assert values[key] == pytest.approx(recorded, rel=TOL), key
    assert set(values) - {"n_path_points", "max_condensed_mass_fraction"} == set(RECORD)


def test_h26_closed_form_functions_take_gamma_as_an_argument():
    """(v) Recorded signatures (2026-12-02): the closed-form functions take gamma as an explicit argument, so gamma is one constant for
    the whole path (not re-evaluated along the isentrope).  nozzle_from_state.py:22 has 'gamma_s'; nozzle.py:143 (_nozzle_flow) has 'g'."""
    import inspect
    from gribs.nozzle import _nozzle_flow
    assert list(inspect.signature(nozzle_state_from_chamber).parameters) == [
        "p_stag", "T_stag", "R_eff", "gamma_s", "Yg", "At", "Ae", "c", "Yc"]
    assert list(inspect.signature(_nozzle_flow).parameters) == [
        "p0", "At", "Ae", "c", "split_model", "Yg", "Yc", "R", "T0", "g", "eps", "sq", "p_thr"]


def test_h26_closed_form_with_swapped_gamma_s(values):
    """Recorded 2026-12-02 (AUTO-20261202-31): the closed form (nozzle_state_from_chamber) with gamma_s of (a) the chamber, (b) the throat,
    (c) the exit of the numerical path (RECORD gamma_chamber/gamma_throat/gamma_exit), R_eff of the chamber kept; p_e, c* = p_c At / mdot and
    v_e at rel 1e-6.  The path-mean (d) and the S-/S+ states are not pinned here.  Report 481 (AUTO-20261202-30, run r728) gives the
    relative differences (num - closed)/num for p_e and (num - closed)/closed for v_e, c*: (b) -0.14252964376507177, -0.0034015052984605223,
    0.0016146705185220646; (c) 0.05112278571106244, 0.027767547927148768, 0.022087790003725873."""
    assert values["gamma_chamber"] > 0
    for label, rec in RECORD_SWAPPED.items():
        assert SWAPPED[label] == pytest.approx(rec, rel=TOL), label


# S- (p_c x 0.5) and S+ (p_c x 2): p_c, T_c (HP), numerical p_e, v_e, c*, and the closed form with gamma_s swapped; the p_c and T_c are those of
# the states of report 481 (out/measure.json 'states'), 750000.0 / 2865.3969486062897 and 3000000.0 / 2948.265848400876.
RECORD_OFF_DESIGN = {
    0.5: dict(
        p_c=750000.0, T_c=2865.3969486062897, p_e_num=9053.564941322478, ve_num=2501.0898192216227, c_star_num=1544.7763728799193,
        swapped=dict(
            a_chamber=dict(p_e=10767.142124941643, c_star=1547.2035263551952, v_e=2521.755351584777),
            b_throat=dict(p_e=10480.441497262296, c_star=1542.4732479598424, v_e=2509.957470874457),
            c_exit=dict(p_e=8512.464813319717, c_star=1507.7903222521616, v_e=2424.516727561259))),
    2.0: dict(
        p_c=3000000.0, T_c=2948.265848400876, p_e_num=35598.51603620547, ve_num=2509.1679220431347, c_star_num=1553.4674555044533,
        swapped=dict(
            a_chamber=dict(p_e=41373.51082621796, c_star=1556.3544034241, v_e=2530.55346668171),
            b_throat=dict(p_e=40090.504279154884, c_star=1550.8760025928902, v_e=2516.949770379923),
            c_exit=dict(p_e=34029.64686582749, c_star=1523.5230993824587, v_e=2449.735782221273))),
}
# Relative differences of report 481 s9 (R_fixed): rel_p_e = (p_e_num - p_e_closed)/p_e_num, rel_ve and rel_c_star = (num - closed)/closed.
REPORT_481_REL_P_E = {
    0.5: dict(a_chamber=-0.18927098824883754, b_throat=-0.15760383508461098, c_exit=0.05976652639152245),
    2.0: dict(a_chamber=-0.16222571705347083, b_throat=-0.12618470495736672, c_exit=0.04407119579878796),
}


@pytest.mark.parametrize("k", [0.5, 2.0])
def test_h26_closed_form_with_swapped_gamma_s_off_design(k):
    """Recorded 2026-12-02 (AUTO-20261202-33): the same swap as above at S- (k = 0.5) and S+ (k = 2.0) of report 481; p_e, c*, v_e of
    (a) chamber, (b) throat, (c) exit at rel 1e-6.  The p_e values are also checked against report 481 s9 through
    p_e_closed = p_e_num (1 - rel_p_e).  The path-mean (d) is not pinned."""
    rec = RECORD_OFF_DESIGN[k]
    p_c = P_C * k
    assert p_c == rec["p_c"]
    prov, B_e, c, path, r, T_c = _chamber_and_path(p_c)
    assert T_c == pytest.approx(rec["T_c"], rel=TOL)
    assert r.p_e == pytest.approx(rec["p_e_num"], rel=TOL)
    assert r.nz["ve"] == pytest.approx(rec["ve_num"], rel=TOL)
    assert p_c * AT / r.nz["mdot"] == pytest.approx(rec["c_star_num"], rel=TOL)
    swapped = _swapped_closed_form(p_c, prov, B_e, c, path, r, T_c)
    for label, expected in rec["swapped"].items():
        assert swapped[label] == pytest.approx(expected, rel=TOL), label
        assert swapped[label]["p_e"] == pytest.approx(r.p_e * (1.0 - REPORT_481_REL_P_E[k][label]), rel=TOL), label
