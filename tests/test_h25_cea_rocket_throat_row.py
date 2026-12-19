"""H-25 (report 667, run r841, section 5 Q2): the CEA rocket-problem throat row (ae_at = 1) at five w_Al values.

Recorded values only; no judgement of the model is made here.  The inputs follow runs/r841.../tools/q2_rocket.py and scanlib.py:
reactants NH4CLO4(I) / AL(cr) / C4H6,butadiene (g5 names), w_Al given, binder : oxidizer mass ratio k = 1.5 times the g5 ratio
(14 : 68), p_c = 1 MPa, HP chamber at 298.15 K reactant enthalpy, RocketSolver(transport=False, trace=1e-10), supar = [4.0],
hc = h0 / R, iac = True.  Recorded (report 667 Q2 table): Mach 0.904156 (w_Al 0.072) and 0.900426 (0.076); Mach within 1e-4 of 1
at w_Al 0.060, 0.068, 0.080.  Skipped when the cea package or its bundled database cannot be opened.
The GRIBS module variables are not modified.
"""
import pytest

K_RATIO = 1.5
P_C = 1.0e6
G5_WT = {"NH4CLO4(I)": 68.0, "AL(cr)": 18.0, "C4H6,butadiene": 14.0}

# w_Al: (P_row [Pa], T_row [K], Mach) from report 667 Q2
RECORDED_ROWS = {
    0.072: (597135.59, 2344.16350, 0.904156),
    0.076: (570962.98, 2367.54827, 0.900426),
}
MACH_NEAR_ONE = (0.060, 0.068, 0.080)


def _composition(w_al):
    ratio = K_RATIO * G5_WT["C4H6,butadiene"] / G5_WT["NH4CLO4(I)"]
    ox = (1.0 - w_al) / (1.0 + ratio)
    names = list(G5_WT)
    wt = [100.0 * ox, 100.0 * w_al, 100.0 * ratio * ox]
    return names, wt


def _rocket_throat_row(cea, w_al):
    import numpy as np
    names, wt = _composition(w_al)
    w = np.array(wt, dtype=float)
    reactants = cea.Mixture(names)
    products = cea.Mixture(names, products_from_reactants=True)
    h0 = float(reactants.calc_property(cea.ENTHALPY, w, np.array([298.15] * len(names))))
    rs = cea.RocketSolver(products, reactants=reactants, transport=False, trace=1.0e-10)
    rsol = cea.RocketSolution(rs)
    rs.solve(rsol, w, P_C / 1.0e5, supar=[4.0], hc=h0 / float(cea.R), iac=True)
    assert bool(rsol.converged)
    ae_at = np.asarray(rsol.ae_at, dtype=float).ravel()
    rows = [k for k in range(len(ae_at)) if abs(ae_at[k] - 1.0) <= 1e-9]
    assert len(rows) == 1
    k = rows[0]
    return (float(np.asarray(rsol.P, dtype=float).ravel()[k]) * 1.0e5,
            float(np.asarray(rsol.T, dtype=float).ravel()[k]),
            float(np.asarray(rsol.Mach, dtype=float).ravel()[k]))


@pytest.fixture(scope="module")
def cea_module():
    pytest.importorskip("cea")
    import gribs.thermo as thermo
    try:
        cea = thermo.import_official_cea_module()
        thermo.pin_bundled_cea_database(cea, False)
    except Exception as exc:  # the package or the database is not available in this environment
        pytest.skip(f"CEA not readable: {exc!r}")
    return cea


@pytest.mark.parametrize("w_al", sorted(RECORDED_ROWS))
def test_h25_cea_rocket_throat_row_equals_the_report_667_recorded_values(cea_module, w_al):
    p_row, t_row, mach = _rocket_throat_row(cea_module, w_al)
    p_rec, t_rec, m_rec = RECORDED_ROWS[w_al]
    assert p_row == pytest.approx(p_rec, rel=1.0e-5)
    assert t_row == pytest.approx(t_rec, rel=1.0e-5)
    assert mach == pytest.approx(m_rec, rel=1.0e-5)


# Report 867 Q2 (r995 tools q2_row.py / lib995.py CeaChamber): w_Al: (T of SP(s0) at p_row [K], row h - SP h [J/kg] or None)
# s0 = entropy attribute of the HP chamber solution (EqSolver, ions=False, trace=1e-10) x 1000; SP argument s0 / R.
RECORDED_SP = {
    0.072: (2328.77990, 33010.30),
    0.076: (2331.46883, None),
}
F_UNIT = 1000.0


def _row_and_sp(cea, w_al):
    import numpy as np
    names, wt = _composition(w_al)
    w = np.array(wt, dtype=float)
    reactants = cea.Mixture(names)
    products = cea.Mixture(names, products_from_reactants=True)
    h0 = float(reactants.calc_property(cea.ENTHALPY, w, np.array([298.15] * len(names))))
    eq = cea.EqSolver(products, reactants=reactants, transport=False, ions=False, trace=1.0e-10, insert=[])
    sol = cea.EqSolution(eq)
    eq.solve(sol, cea.HP, h0 / float(cea.R), P_C / 1.0e5, w)
    assert bool(sol.converged)
    s_attr = float(sol.entropy)
    s0 = s_attr * F_UNIT
    rs = cea.RocketSolver(products, reactants=reactants, transport=False, trace=1.0e-10)
    rsol = cea.RocketSolution(rs)
    rs.solve(rsol, w, P_C / 1.0e5, supar=[4.0], hc=h0 / float(cea.R), iac=True)
    assert bool(rsol.converged)
    ae_at = np.asarray(rsol.ae_at, dtype=float).ravel()
    rows = [k for k in range(len(ae_at)) if abs(ae_at[k] - 1.0) <= 1e-9]
    assert len(rows) == 1
    k = rows[0]
    p_row = float(np.asarray(rsol.P, dtype=float).ravel()[k]) * 1.0e5
    s_row = float(np.asarray(rsol.entropy, dtype=float).ravel()[k]) * F_UNIT
    h_row = float(np.asarray(rsol.enthalpy, dtype=float).ravel()[k]) * F_UNIT
    eq.solve(sol, cea.SP, s0 / float(cea.R), p_row / 1.0e5, w)
    assert bool(sol.converged)
    return s0, s_row, p_row, h_row, float(sol.T), float(sol.enthalpy) * F_UNIT


@pytest.mark.parametrize("w_al", sorted(RECORDED_SP))
def test_h25_cea_rocket_throat_row_s_equals_s0_and_sp_temperature_equals_the_report_867_values(cea_module, w_al):
    s0, s_row, _p_row, h_row, t_sp, h_sp = _row_and_sp(cea_module, w_al)
    assert abs(s_row - s0) <= 1.0e-8 * abs(s0)
    t_rec, dh_rec = RECORDED_SP[w_al]
    assert t_sp == pytest.approx(t_rec, rel=1.0e-5)
    if dh_rec is not None:
        assert (h_row - h_sp) == pytest.approx(dh_rec, rel=1.0e-3)


@pytest.mark.parametrize("w_al", MACH_NEAR_ONE)
def test_h25_cea_rocket_throat_row_mach_is_within_1e_4_of_one_at_the_other_states(cea_module, w_al):
    _, _, mach = _rocket_throat_row(cea_module, w_al)
    assert abs(mach - 1.0) <= 1.0e-4


# Report 872 (r999 tools lib999.py): s0 isentrope at w_Al 0.072, p_coex = where the condensed set changes from AL2O3(L) to AL2O3(L)+AL2O3(a)
# (gamma_s > 1 above, <= 1 below); a_gs = sqrt(gamma_s n R_u T), R_u = 8314.51; dA/a = a_plat / a_single - 1.
P_COEX_REC = 594615.051
DA_OVER_A_REC = -0.0970029
A_SINGLE_REC = 1050.176
A_PLAT_REC = 948.306
R_U = 8314.51


def _sp_point(cea, eq, sol, w, s_arg, p):
    eq.solve(sol, cea.SP, s_arg, p / 1.0e5, w)
    assert bool(sol.converged)
    gs, n, t = float(sol.gamma_s), float(sol.n), float(sol.T)
    mf = dict(sol.mass_fractions)
    cond = sorted(k for k, v in mf.items() if k.startswith("AL2O3(") and float(v) > 0.0)
    return {"gs": gs, "cond": cond, "a": (gs * n * R_U * t) ** 0.5}


def test_h25_cea_s0_isentrope_p_coex_and_sound_speed_jump_equal_the_report_872_values(cea_module):
    import math
    import numpy as np
    cea = cea_module
    names, wt = _composition(0.072)
    w = np.array(wt, dtype=float)
    reactants = cea.Mixture(names)
    products = cea.Mixture(names, products_from_reactants=True)
    h0 = float(reactants.calc_property(cea.ENTHALPY, w, np.array([298.15] * len(names))))
    eq = cea.EqSolver(products, reactants=reactants, transport=False, ions=False, trace=1.0e-10, insert=[])
    sol = cea.EqSolution(eq)
    eq.solve(sol, cea.HP, h0 / float(cea.R), P_C / 1.0e5, w)
    assert bool(sol.converged)
    s_arg = float(sol.entropy) * F_UNIT / float(cea.R)
    ln_hi = math.log(594629.009)
    ln_lo = ln_hi - 1.0e-4
    hi = _sp_point(cea, eq, sol, w, s_arg, math.exp(ln_hi))
    lo = _sp_point(cea, eq, sol, w, s_arg, math.exp(ln_lo))
    assert hi["cond"] == ["AL2O3(L)"] and hi["gs"] > 1.0
    assert lo["cond"] == ["AL2O3(L)", "AL2O3(a)"] and lo["gs"] <= 1.0
    while ln_hi - ln_lo > 1.0e-8:
        mid = 0.5 * (ln_hi + ln_lo)
        pt = _sp_point(cea, eq, sol, w, s_arg, math.exp(mid))
        if pt["gs"] <= 1.0:
            ln_lo, lo = mid, pt
        else:
            ln_hi, hi = mid, pt
    assert hi["cond"] == ["AL2O3(L)"] and lo["cond"] == ["AL2O3(L)", "AL2O3(a)"]
    p_coex = math.exp(0.5 * (ln_hi + ln_lo))
    assert p_coex == pytest.approx(P_COEX_REC, rel=1.0e-6)
    assert hi["a"] == pytest.approx(A_SINGLE_REC, rel=1.0e-5)
    assert lo["a"] == pytest.approx(A_PLAT_REC, rel=1.0e-5)
    assert (lo["a"] / hi["a"] - 1.0) == pytest.approx(DA_OVER_A_REC, abs=1.0e-6)
