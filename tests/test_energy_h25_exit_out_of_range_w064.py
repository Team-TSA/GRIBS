"""H-25 remainder (2) (ROADMAP item 1): the numerical path raises ExitOutOfRangeError at w_Al 0.064 (p_c = 1 MPa, k = 1.5, eps = 4).

Source: report 369 (run r617, runs/r617_auto_auto-20261127-08), contract 164 section 11 H-25.  The values below are RECORDED values of
what the code returned in that run (real CEA, bundled thermo.lib); the test pins them and does not judge whether they are correct.  No
behaviour is changed.

Input (the way tools/g617chamber.py of r617 builds it): the composition of cases/golden/g5_high_condensed_ap_al.json with the Al weight
fraction set to w_Al and the binder / AP mass ratio set to k * (14 / 68) (composition()); the chamber is the HP state at p_c = 1 MPa (reactants at 298.15 K), V_free = n_gas R T / p_c, recovered with
recover_state (T search 500-5000 K, start 3000 K, tolerances 1e-6, 1e-10, 1e-6) with the declared transition AL2O3(a) -> AL2O3(L) at
T_m = 2327 K (assumed condensed data), then NumericalPath._numerical with DEFAULT_SETTINGS, A_t = 1e-3 m^2, eps = 4, p_a = 1000 Pa,
Cd = eta_thrust = 1, no flow separation.
Recorded: w_Al 0.064 raises ExitOutOfRangeError (code E_ENERGY_EXIT_OUT_OF_RANGE); the message carries G stops decreasing at
p = 569099.2907921495 Pa.  As a contrast w_Al 0.068 goes through with throat_class inside_plateau.
Without the official cea package the module is skipped.
"""
import re
from types import SimpleNamespace

import numpy as np
import pytest

cea = pytest.importorskip("cea")

from gribs.constants import TWO_PHASE_HOMOGENEOUS  # noqa: E402
from gribs.energy.cea_tp import CEATPProvider  # noqa: E402
from gribs.energy.config_model import CondensedData, CondensedPhaseSpec, PhaseTransitionSpec, RecoverySettings  # noqa: E402
from gribs.energy.exceptions import ExitOutOfRangeError  # noqa: E402
from gribs.energy.numerical_path import DEFAULT_SETTINGS, NumericalPath  # noqa: E402
from gribs.energy.recovery import recover_state  # noqa: E402
import gribs.thermo as th  # noqa: E402

TOL = 1.0e-6
RU = 8314.51
P_C, K, EPS, AT, T_M = 1.0e6, 1.5, 4.0, 1.0e-3, 2327.0
ATOMIC = {"N": 14.0067, "H": 1.00794, "Cl": 35.453, "O": 15.9994, "Al": 26.9815, "C": 12.0107}
FORMULAS = {"NH4CLO4(I)": {"N": 1, "H": 4, "Cl": 1, "O": 4}, "AL(cr)": {"Al": 1}, "C4H6,butadiene": {"C": 4, "H": 6}}
NAMES = ["NH4CLO4(I)", "AL(cr)", "C4H6,butadiene"]
G5_WT = {"NH4CLO4(I)": 68.0, "AL(cr)": 18.0, "C4H6,butadiene": 14.0}
FOLD_P = 569099.2907921495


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


def run(w_al):
    wt = composition(w_al)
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
    cfg = SimpleNamespace(energy=SimpleNamespace(condensed=cond, recovery=recovery), p_a=1000.0, Cd=1.0, eta_thrust=1.0,
                          two_phase_mode=TWO_PHASE_HOMOGENEOUS, use_separation=False, sep_ratio=0.4)
    T, u, n_gas = hp_state(wt)
    V = n_gas * RU * T / P_C
    rec = recover_state(u, V, B_e, prov, cond, recovery, T_search_K=(500.0, 5000.0), starts_K=(3000.0,))
    path = NumericalPath(cfg, SimpleNamespace(provider=prov), DEFAULT_SETTINGS)
    return path._numerical(rec, rec.p_Pa, rec.T_K, rec.Yg, AT, EPS * AT, cfg, B_e, ("w", w_al), None, "test")


def test_h25_w064_raises_exit_out_of_range():
    """Recorded (report 369, run r617): w_Al 0.064 raises ExitOutOfRangeError; the message names the pressure at which G stops decreasing."""
    with pytest.raises(ExitOutOfRangeError) as caught:
        run(0.064)
    assert type(caught.value) is ExitOutOfRangeError
    assert ExitOutOfRangeError.code == "E_ENERGY_EXIT_OUT_OF_RANGE" and caught.value.code == "E_ENERGY_EXIT_OUT_OF_RANGE"
    msg = str(caught.value)
    assert msg.startswith("E_ENERGY_EXIT_OUT_OF_RANGE")
    m = re.search(r"G stops decreasing at p = ([0-9.eE+-]+) Pa", msg)
    assert m is not None and float(m.group(1)) == pytest.approx(FOLD_P, rel=TOL)


def test_h25_w068_goes_through_inside_plateau():
    """Control (report 369): w_Al 0.068 gives no exception and the throat is inside the plateau."""
    r = run(0.068)
    assert r.throat_class == "inside_plateau"
