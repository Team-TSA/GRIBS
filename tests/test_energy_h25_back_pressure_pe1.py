"""H-25 remainder (2) (ROADMAP item 1): the numerical path's p_e1 / p_c at w_Al 0.068, eps 1.05 (p_c = 1 MPa, k = 1.5).

Source: report 825 (run AUTO-20261219-22), Q2 table, row w_Al 0.068, eps 1.05: product p_e1 = 710613 Pa (p_c = 1e6 Pa).  The values are
RECORDED values of what the code returned in that run (real CEA, bundled thermo.lib); the test pins them.  No behaviour is changed.

Input: built the way tests/test_energy_h25_exit_out_of_range_w064.py builds it (g5 composition with w_Al set, k = 1.5, HP state at
p_c = 1 MPa, recover_state with the declared AL2O3 transition at T_m = 2327 K, DEFAULT_SETTINGS, A_t = 1e-3 m^2), with eps = 1.05.
The nozzle is choked when p_a < p_e1 (ExitState.p_sub_Pa) and unchoked_subsonic when p_a >= p_e1.
Without the official cea package the module is skipped.
"""
from types import SimpleNamespace

import numpy as np
import pytest

cea = pytest.importorskip("cea")

from gribs.constants import TWO_PHASE_HOMOGENEOUS  # noqa: E402
from gribs.energy.cea_tp import CEATPProvider  # noqa: E402
from gribs.energy.config_model import CondensedData, CondensedPhaseSpec, PhaseTransitionSpec, RecoverySettings  # noqa: E402
from gribs.energy.numerical_path import DEFAULT_SETTINGS, NumericalPath  # noqa: E402
from gribs.energy.recovery import recover_state  # noqa: E402
import gribs.thermo as th  # noqa: E402

RU = 8314.51
P_C, K, EPS, AT, T_M, W_AL = 1.0e6, 1.5, 1.05, 1.0e-3, 2327.0, 0.068
ATOMIC = {"N": 14.0067, "H": 1.00794, "Cl": 35.453, "O": 15.9994, "Al": 26.9815, "C": 12.0107}
FORMULAS = {"NH4CLO4(I)": {"N": 1, "H": 4, "Cl": 1, "O": 4}, "AL(cr)": {"Al": 1}, "C4H6,butadiene": {"C": 4, "H": 6}}
NAMES = ["NH4CLO4(I)", "AL(cr)", "C4H6,butadiene"]
G5_WT = {"NH4CLO4(I)": 68.0, "AL(cr)": 18.0, "C4H6,butadiene": 14.0}
PE1_RECORDED_PA = 710613.0


def composition(w_al):
    ratio = K * G5_WT["C4H6,butadiene"] / G5_WT["NH4CLO4(I)"]
    ox = (1.0 - w_al) / (1.0 + ratio)
    return [100.0 * v for v in (ox, w_al, ratio * ox)]


def element_fractions(wt):
    out = {e: 0.0 for e in ATOMIC}
    for name, w in zip(NAMES, wt):
        mass = sum(ATOMIC[e] * n for e, n in FORMULAS[name].items())
        for e, n in FORMULAS[name].items():
            out[e] += w / 100.0 * ATOMIC[e] * n / mass
    return out


def hp_state(wt):
    m = th.import_official_cea_module()
    th.pin_bundled_cea_database(m, False)
    reactants = m.Mixture(NAMES)
    products = m.Mixture(NAMES, products_from_reactants=True)
    solver = m.EqSolver(products, reactants=reactants, transport=False, ions=False, trace=1.0e-10, insert=[])
    sol = m.EqSolution(solver)
    w = np.array(wt, dtype=float)
    h_c = float(reactants.calc_property(m.ENTHALPY, w, np.array([298.15] * len(NAMES))))
    solver.solve(sol, m.HP, h_c / float(m.R), P_C / 1.0e5, w)
    assert bool(sol.converged)
    return float(sol.T), float(sol.energy) * 1000.0, float(sol.n)


def exit_at(p_a):
    wt = composition(W_AL)
    B_e = element_fractions(wt)
    prov = CEATPProvider(NAMES, wt, B_e, cache=None)
    phases = []
    for n in getattr(prov, "_condensed_names", ()):
        if n == "AL2O3(a)":
            phases.append(CondensedPhaseSpec(n, "solid", 3990.0, 1300.0, -1.6e7, 298.15))
        elif n == "AL2O3(L)":
            phases.append(CondensedPhaseSpec(n, "liquid", 3000.0, 1300.0, -1.5e7, 298.15))
        else:
            phases.append(CondensedPhaseSpec(n, "liquid" if n.endswith("(L)") else "solid", 3000.0, None, None, None))
    trs = (PhaseTransitionSpec("AL2O3(a)", "AL2O3(L)", T_M),)
    cond = CondensedData("neglected", tuple(phases), trs, 0.5)
    recovery = RecoverySettings(1.0e-6, 1.0e-10, 1.0e-6)
    cfg = SimpleNamespace(energy=SimpleNamespace(condensed=cond, recovery=recovery), p_a=p_a, Cd=1.0, eta_thrust=1.0,
                          two_phase_mode=TWO_PHASE_HOMOGENEOUS, use_separation=False, sep_ratio=0.4)
    T, u, n_gas = hp_state(wt)
    V = n_gas * RU * T / P_C
    rec = recover_state(u, V, B_e, prov, cond, recovery, T_search_K=(500.0, 5000.0), starts_K=(3000.0,))
    path = NumericalPath(cfg, SimpleNamespace(provider=prov), DEFAULT_SETTINGS)
    exp = path._expansion(rec, rec.p_Pa, rec.T_K, B_e, ("w", W_AL))
    _, ex = path._path(exp, rec.p_Pa, AT, EPS * AT, cfg)
    return rec, ex


def test_h25_w068_eps105_pe1_and_regime_around_it():
    """Recorded (report 825 Q2): p_e1 = 710613 Pa (0.710613 p_c); p_a/p_c 0.65 is choked, 0.75 is unchoked_subsonic."""
    rec, below = exit_at(0.65 * P_C)
    assert rec.p_Pa == pytest.approx(P_C, rel=1.0e-6)
    assert below.classification == "choked_supersonic" and below.choked is True
    assert below.p_sub_Pa / P_C == pytest.approx(PE1_RECORDED_PA / P_C, rel=1.0e-3)
    _, above = exit_at(0.75 * P_C)
    assert above.classification == "unchoked_subsonic" and above.choked is False
    assert above.p_sub_Pa / P_C == pytest.approx(PE1_RECORDED_PA / P_C, rel=1.0e-3)
