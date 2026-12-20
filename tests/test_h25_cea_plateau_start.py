"""H-25 remainder (1) (report 877, run r1003, sections 5 Q2 and Q3): chamber states that the CEA HP equilibrium places on the
AL2O3 T_m plateau, passed through the product numerical path (CEATPProvider, eps = 4).

Recorded values only; no judgement of the model is made here.  Inputs follow runs/r1003.../tools/lib1003.py (run_state): reactants
NH4CLO4(I) / AL(cr) / C4H6,butadiene, w_Al and binder : oxidizer ratio k * 14/68 given, p_c = 1 MPa, HP at 298.15 K reactant enthalpy
(EqSolver, ions=False, trace=1e-10), recover_state (settings 1e-6, 1e-10, 1e-6; T search 500-5000 K; start 3000 K), T_m = 2327 K,
At = 1e-3 m2, p_a = 1 kPa, NumericalPath._numerical with the default settings.  Skipped when the cea package or its bundled database
cannot be opened.  The GRIBS module variables are not modified.
"""
import math
from decimal import Context, Decimal
from types import SimpleNamespace

import pytest

RU = 8314.51
T_M = 2327.0
AT0 = 1.0e-3
P_C = 1.0e6
EPS = 4.0
ATOMIC = {"N": 14.0067, "H": 1.00794, "Cl": 35.453, "O": 15.9994, "Al": 26.9815, "C": 12.0107}
FORMULAS = {"NH4CLO4(I)": {"N": 1, "H": 4, "Cl": 1, "O": 4}, "AL(cr)": {"Al": 1}, "C4H6,butadiene": {"C": 4, "H": 6}}
NAMES = ["NH4CLO4(I)", "AL(cr)", "C4H6,butadiene"]

# id: (w_Al, k, phi_hp, phi_recover, p_low [Pa], p_t [Pa], T_t [K], p_e [Pa], T_e [K], c* [m/s])  (report 877 Q1/Q2)
RECORDED = {
    "p1_w0.200_phi0.95": ("0.200", "1.7228249892", 0.9499999969, 0.9500001289, 844076.9974, 574879.6402, 2214.292786,
                          52058.02582, 1866.013004, 1458.865535),
    "p1_w0.080_phi0.95": ("0.080", "1.78417198294", None, 0.9500001294, 859863.4831, 556195.8109, 2152.177174,
                          37557.53462, 1213.834194, 1518.385396),
}
# CEA rocket (RocketSolver, iac=True, supar=[4.0]) at p1_w0.200_phi0.95, report 877 Q3
ROCKET_THROAT = {"P_Pa": 574887.0727, "T_K": 2214.295884, "Mach": 0.9999868499}
ROCKET_EXIT_MACH = 2.501987548


def _composition(w_str, k_str):
    c = Context(prec=40)
    w, k = Decimal(w_str), Decimal(k_str)
    ratio = c.divide(c.multiply(k, Decimal(14)), Decimal(68))
    ox = c.divide(c.subtract(Decimal(1), w), c.add(Decimal(1), ratio))
    return [float(c.multiply(ox, 100)), float(c.multiply(w, 100)), float(c.multiply(c.multiply(ratio, ox), 100))]


def _element_fractions(wt):
    out = {e: 0.0 for e in ATOMIC}
    for name, w in zip(NAMES, wt):
        mass = sum(ATOMIC[e] * n for e, n in FORMULAS[name].items())
        for e, n in FORMULAS[name].items():
            out[e] += w / 100.0 * ATOMIC[e] * n / mass
    return out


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


def _through_product_path(cea, w_str, k_str, p_c=P_C, eps=EPS, hp_on_plateau=True):
    import numpy as np
    from gribs.constants import TWO_PHASE_HOMOGENEOUS
    from gribs.energy.cea_tp import CEATPProvider
    from gribs.energy.config_model import CondensedData, CondensedPhaseSpec, PhaseTransitionSpec, RecoverySettings
    from gribs.energy.numerical_path import DEFAULT_SETTINGS, NumericalPath
    from gribs.energy.recovery import recover_state

    wt = _composition(w_str, k_str)
    fr = _element_fractions(wt)
    prov = CEATPProvider(NAMES, wt, fr, cache=None)
    phases = []
    for n in list(getattr(prov, "_condensed_names", ())):
        if n == "AL2O3(a)":
            phases.append(CondensedPhaseSpec(n, "solid", 3990.0, 1300.0, -1.6e7, 298.15))
        elif n == "AL2O3(L)":
            phases.append(CondensedPhaseSpec(n, "liquid", 3000.0, 1300.0, -1.5e7, 298.15))
        else:
            phases.append(CondensedPhaseSpec(n, "liquid" if n.endswith("(L)") else "solid", 3000.0, None, None, None))
    cond = CondensedData("neglected", tuple(phases), (PhaseTransitionSpec("AL2O3(a)", "AL2O3(L)", T_M),), 0.5)
    recovery = RecoverySettings(1.0e-6, 1.0e-10, 1.0e-6)
    cfg = SimpleNamespace(energy=SimpleNamespace(condensed=cond, recovery=recovery), p_a=1.0e3, Cd=1.0, eta_thrust=1.0,
                          two_phase_mode=TWO_PHASE_HOMOGENEOUS, use_separation=False, sep_ratio=0.4)

    reactants = cea.Mixture(NAMES)
    products = cea.Mixture(NAMES, products_from_reactants=True)
    solver = cea.EqSolver(products, reactants=reactants, transport=False, ions=False, trace=1.0e-10, insert=[])
    sol = cea.EqSolution(solver)
    w = np.array(wt, dtype=float)
    h_c = float(reactants.calc_property(cea.ENTHALPY, w, np.array([298.15] * len(NAMES))))
    solver.solve(sol, cea.HP, h_c / float(cea.R), p_c / 1.0e5, w)
    assert bool(sol.converged)
    mf = {str(k): float(v) for k, v in dict(sol.mass_fractions).items()}
    s, liq = mf.get("AL2O3(a)", 0.0), mf.get("AL2O3(L)", 0.0)
    phi_hp = liq / (liq + s)
    if hp_on_plateau:
        assert abs(float(sol.T) - T_M) < 1.0e-2
    else:  # chamber above the plateau (report 882): the plateau is entered during the expansion
        assert float(sol.T) > T_M
    V = float(sol.n) * RU * float(sol.T) / p_c
    rec = recover_state(float(sol.energy) * 1000.0, V, fr, prov, cond, recovery, T_search_K=(500.0, 5000.0), starts_K=(3000.0,))
    path = NumericalPath(cfg, SimpleNamespace(provider=prov), DEFAULT_SETTINGS)
    r = path._numerical(rec, rec.p_Pa, rec.T_K, rec.Yg, AT0, eps * AT0, cfg, fr, "h25_plateau_start", None, "test")
    exp = path._exp
    return phi_hp, rec, r, exp


@pytest.mark.parametrize("state_id", sorted(RECORDED))
def test_h25_cea_plateau_start_numerical_path_equals_the_report_877_values(cea_module, state_id):
    w_str, k_str, phi_hp_rec, phi_rec, p_low, p_t, t_t, p_e, t_e, cstar = RECORDED[state_id]
    phi_hp, rec, r, exp = _through_product_path(cea_module, w_str, k_str)
    if phi_hp_rec is not None:
        assert phi_hp == pytest.approx(phi_hp_rec, abs=1.0e-6)
    assert 0.9 < phi_hp < 1.0
    assert rec.on_plateau is True
    assert rec.phi == pytest.approx(phi_rec, abs=1.0e-6)
    assert exp.plateau == "present"
    assert exp.p_low == pytest.approx(p_low, rel=1.0e-5)
    assert math.isinf(exp.p_high)
    assert r.throat_class == "single_phase_low"
    assert r.exit_class == "choked_supersonic"
    assert r.p_t < exp.p_low  # throat_position outside_plateau
    assert r.p_t == pytest.approx(p_t, rel=1.0e-5)
    assert r.p_e == pytest.approx(p_e, rel=1.0e-5)
    st_t = exp.state_at(r.p_t)
    assert st_t.region == "single_phase"
    assert st_t.T_K == pytest.approx(t_t, rel=1.0e-5)
    assert exp.state_at(r.p_e).T_K == pytest.approx(t_e, rel=1.0e-5)
    cstar_prod = rec.p_Pa * AT0 / r.nz["mdot_total_reference"]
    assert cstar_prod == pytest.approx(cstar, rel=1.0e-5)
    assert math.log(rec.p_Pa / exp.p_low) < 0.5  # below the isothermal-plateau choking threshold ln(p0/p) = 1/2


def test_h25_cea_plateau_start_product_throat_vs_cea_rocket_equals_the_report_877_values(cea_module):
    import numpy as np
    cea = cea_module
    w_str, k_str = RECORDED["p1_w0.200_phi0.95"][:2]
    wt = _composition(w_str, k_str)
    w = np.array(wt, dtype=float)
    reactants = cea.Mixture(NAMES)
    products = cea.Mixture(NAMES, products_from_reactants=True)
    h_c = float(reactants.calc_property(cea.ENTHALPY, w, np.array([298.15] * len(NAMES))))
    rs = cea.RocketSolver(products, reactants=reactants, transport=False, trace=1.0e-10)
    rsol = cea.RocketSolution(rs)
    rs.solve(rsol, w, P_C / 1.0e5, supar=[EPS], hc=h_c / float(cea.R), iac=True)
    assert bool(rsol.converged)
    mach = np.asarray(rsol.Mach, dtype=float).ravel()
    ae = np.asarray(rsol.ae_at, dtype=float).ravel()
    p_arr = np.asarray(rsol.P, dtype=float).ravel() * 1.0e5
    t_arr = np.asarray(rsol.T, dtype=float).ravel()
    ith = [i for i in range(len(mach)) if abs(mach[i] - 1.0) < 1.0e-4 and abs(ae[i] - 1.0) < 1.0e-6]
    assert len(ith) == 1
    i = ith[0]
    assert p_arr[i] == pytest.approx(ROCKET_THROAT["P_Pa"], rel=1.0e-6)
    assert t_arr[i] == pytest.approx(ROCKET_THROAT["T_K"], rel=1.0e-6)
    assert mach[i] == pytest.approx(ROCKET_THROAT["Mach"], abs=1.0e-6)
    iex = min(range(len(ae)), key=lambda j: abs(ae[j] - EPS))
    assert mach[iex] == pytest.approx(ROCKET_EXIT_MACH, rel=1.0e-6)

    _phi_hp, _rec, r, exp = _through_product_path(cea, w_str, k_str)
    assert r.p_t / p_arr[i] - 1.0 == pytest.approx(-1.293e-5, abs=1.0e-7)
    assert exp.state_at(r.p_t).T_K / t_arr[i] - 1.0 == pytest.approx(-1.4e-6, abs=3.0e-7)
    assert p_arr[i] < exp.p_low  # the rocket throat row is also below p_low


# Rows of report 877 section 5 (Q2) not pinned above: id: (w_Al, k, p_c [Pa], eps, p_low, p_t, T_t, p_e)
EXTRA = {
    "p1_w0.200_phi0.95_eps10": ("0.200", "1.7228249892", 1.0e6, 10.0, 844076.9974, 574879.6414, 2214.292786, 16405.73101),
    "p3_w0.080_phi0.95_eps4": ("0.080", "1.79411531862", 3.0e6, 4.0, 2580471.865, 1665199.717, 2144.875348, 114073.5369),
    "p7_w0.200_phi0.95_eps4": ("0.200", "7.57777348571", 7.0e6, 4.0, 6124691.709, 4086031.773, 2256.507906, 371637.1591),
}


@pytest.mark.parametrize("row_id", sorted(EXTRA))
def test_h25_cea_plateau_start_remaining_report_877_rows_equal_the_recorded_values(cea_module, row_id):
    w_str, k_str, p_c, eps, p_low, p_t, t_t, p_e = EXTRA[row_id]
    phi_hp, rec, r, exp = _through_product_path(cea_module, w_str, k_str, p_c=p_c, eps=eps)
    assert 0.9 < phi_hp < 1.0
    assert rec.on_plateau is True
    assert exp.plateau == "present"
    assert exp.p_low == pytest.approx(p_low, rel=1.0e-6)
    assert math.isinf(exp.p_high)
    assert r.throat_class == "single_phase_low"
    assert r.exit_class == "choked_supersonic"
    assert r.p_t < exp.p_low  # throat_position outside_plateau
    assert r.p_t / p_c == pytest.approx(p_t / p_c, rel=1.0e-6)
    assert r.p_e == pytest.approx(p_e, rel=1.0e-5)
    st_t = exp.state_at(r.p_t)
    assert st_t.region == "single_phase"
    assert st_t.T_K - T_M == pytest.approx(t_t - T_M, abs=2.0e-3)
    assert math.log(rec.p_Pa / exp.p_low) < 0.5


def test_h25_cea_plateau_start_eps10_product_throat_vs_cea_rocket_within_1_463e_5(cea_module):
    import numpy as np
    cea = cea_module
    w_str, k_str, p_c, eps = EXTRA["p1_w0.200_phi0.95_eps10"][:4]
    wt = _composition(w_str, k_str)
    w = np.array(wt, dtype=float)
    reactants = cea.Mixture(NAMES)
    products = cea.Mixture(NAMES, products_from_reactants=True)
    h_c = float(reactants.calc_property(cea.ENTHALPY, w, np.array([298.15] * len(NAMES))))
    rs = cea.RocketSolver(products, reactants=reactants, transport=False, trace=1.0e-10)
    rsol = cea.RocketSolution(rs)
    rs.solve(rsol, w, p_c / 1.0e5, supar=[eps], hc=h_c / float(cea.R), iac=True)
    assert bool(rsol.converged)
    mach = np.asarray(rsol.Mach, dtype=float).ravel()
    ae = np.asarray(rsol.ae_at, dtype=float).ravel()
    p_arr = np.asarray(rsol.P, dtype=float).ravel() * 1.0e5
    ith = [i for i in range(len(mach)) if abs(mach[i] - 1.0) < 1.0e-4 and abs(ae[i] - 1.0) < 1.0e-6]
    assert len(ith) == 1
    _phi_hp, _rec, r, exp = _through_product_path(cea, w_str, k_str, p_c=p_c, eps=eps)
    assert abs(r.p_t / p_arr[ith[0]] - 1.0) <= 1.463e-5
    assert p_arr[ith[0]] < exp.p_low


# Report 882 (run r1007): chamber above the plateau (HP T > T_m), plateau entered during the expansion; k = 1.5, p_c = 1 MPa, eps = 4.
# id: (w_Al, throat_class, p_t [Pa])
ABOVE = {
    "w0.068_on_plateau": ("0.068", "inside_plateau", 619407.491358),
    "w0.072_edge_kink": ("0.072", "kink_at_plateau_entry", 594615.452603),
    "w0.076_edge_kink": ("0.076", "kink_at_plateau_entry", 564894.975061),
}


@pytest.mark.parametrize("row_id", sorted(ABOVE))
def test_h25_cea_plateau_entered_during_expansion_equals_the_report_882_values(cea_module, row_id):
    w_str, throat_class, p_t = ABOVE[row_id]
    _phi_hp, rec, r, exp = _through_product_path(cea_module, w_str, "1.5", hp_on_plateau=False)
    assert rec.on_plateau is False
    assert exp.plateau == "present"
    assert r.throat_class == throat_class
    assert r.exit_class == "choked_supersonic"
    assert r.p_t == pytest.approx(p_t, rel=1.0e-6)
    if throat_class == "inside_plateau":  # throat_position on_plateau
        assert exp.p_low < r.p_t < exp.p_high
    else:  # throat_position edge_kink: the throat sits at the plateau entry
        assert r.p_t == pytest.approx(exp.p_high, rel=1.0e-6)


# Report 882 (run r1007) single-phase throat rows: same setup (k = 1.5, p_c = 1 MPa, eps = 4, hp_on_plateau=False).
# id: (w_Al, throat_class, p_t [Pa])
SINGLE_PHASE = {
    "w0.060_single_phase_low": ("0.060", "single_phase_low", 552121.631853),
    "w0.080_single_phase_high": ("0.080", "single_phase_high", 560095.604531),
}


@pytest.mark.parametrize("row_id", sorted(SINGLE_PHASE))
def test_h25_cea_single_phase_throat_rows_equal_the_report_882_values(cea_module, row_id):
    w_str, throat_class, p_t = SINGLE_PHASE[row_id]
    _phi_hp, _rec, r, _exp = _through_product_path(cea_module, w_str, "1.5", hp_on_plateau=False)
    assert r.throat_class == throat_class
    assert r.exit_class == "choked_supersonic"
    assert r.p_t == pytest.approx(p_t, rel=1.0e-6)
