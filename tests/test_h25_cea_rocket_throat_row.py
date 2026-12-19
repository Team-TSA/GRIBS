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


@pytest.mark.parametrize("w_al", MACH_NEAR_ONE)
def test_h25_cea_rocket_throat_row_mach_is_within_1e_4_of_one_at_the_other_states(cea_module, w_al):
    _, _, mach = _rocket_throat_row(cea_module, w_al)
    assert abs(mach - 1.0) <= 1.0e-4
