"""H-25 remainder (2) (ROADMAP item 1): n_grid dependence of the ExitOutOfRangeError of the numerical path.

Source: report 830 (run r967, tools/core967.py), contract 164 section 11 H-25.  p_c = 1 MPa, k = 1.5, eps = 4, A_t = 1e-3 m^2.
RECORDED values of what the code returned in that run (real CEA); the test pins them and does not judge whether they are correct.
No behaviour is changed.  The input is built like run() of test_energy_h25_exit_out_of_range_w064.py, with the settings
dataclasses.replace(DEFAULT_SETTINGS, n_grid=...) (n_grid is passed to find_throat and exit_state by NumericalPath._numerical).
Recorded: w_Al 0.064 goes through with n_grid 200 and raises ExitOutOfRangeError (code E_ENERGY_EXIT_OUT_OF_RANGE) with
"G stops decreasing at p = 569099.2908 Pa" with n_grid 400; w_Al 0.060 raises it with n_grid 800 (p = 609588.4705 Pa).
Without the official cea package the module is skipped.
"""
import dataclasses
import re
from types import SimpleNamespace

import pytest

pytest.importorskip("cea")

from gribs.constants import TWO_PHASE_HOMOGENEOUS  # noqa: E402
from gribs.energy.cea_tp import CEATPProvider  # noqa: E402
from gribs.energy.config_model import CondensedData, CondensedPhaseSpec, PhaseTransitionSpec, RecoverySettings  # noqa: E402
from gribs.energy.exceptions import ExitOutOfRangeError  # noqa: E402
from gribs.energy.numerical_path import DEFAULT_SETTINGS, NumericalPath  # noqa: E402
from gribs.energy.recovery import recover_state  # noqa: E402
import test_energy_h25_exit_out_of_range_w064 as w064  # noqa: E402


def run(w_al, n_grid):
    wt = w064.composition(w_al)
    B_e = w064.element_fractions(wt)
    prov = CEATPProvider(w064.NAMES, wt, B_e, cache=None)
    phases = []
    for n in getattr(prov, "_condensed_names", ()):
        if n == "AL2O3(a)":
            phases.append(CondensedPhaseSpec(n, "solid", 3990.0, 1300.0, -1.6e7, 298.15))
        elif n == "AL2O3(L)":
            phases.append(CondensedPhaseSpec(n, "liquid", 3000.0, 1300.0, -1.5e7, 298.15))
        else:
            phases.append(CondensedPhaseSpec(n, "liquid" if n.endswith("(L)") else "solid", 3000.0, None, None, None))
    trs = (PhaseTransitionSpec("AL2O3(a)", "AL2O3(L)", w064.T_M),)
    cond = CondensedData("neglected", tuple(phases), trs, 0.5)
    recovery = RecoverySettings(1.0e-6, 1.0e-10, 1.0e-6)
    cfg = SimpleNamespace(energy=SimpleNamespace(condensed=cond, recovery=recovery), p_a=1000.0, Cd=1.0, eta_thrust=1.0,
                          two_phase_mode=TWO_PHASE_HOMOGENEOUS, use_separation=False, sep_ratio=0.4)
    T, u, n_gas = w064.hp_state(wt)
    V = n_gas * w064.RU * T / w064.P_C
    rec = recover_state(u, V, B_e, prov, cond, recovery, T_search_K=(500.0, 5000.0), starts_K=(3000.0,))
    settings = dataclasses.replace(DEFAULT_SETTINGS, n_grid=n_grid)
    path = NumericalPath(cfg, SimpleNamespace(provider=prov), settings)
    return path._numerical(rec, rec.p_Pa, rec.T_K, rec.Yg, w064.AT, w064.EPS * w064.AT, cfg, B_e, ("w", w_al), None, "test")


def test_h25_w064_ngrid200_goes_through():
    run(0.064, 200)


def test_h25_w064_ngrid400_raises_exit_out_of_range():
    with pytest.raises(ExitOutOfRangeError) as caught:
        run(0.064, 400)
    assert type(caught.value) is ExitOutOfRangeError
    assert caught.value.code == "E_ENERGY_EXIT_OUT_OF_RANGE"
    m = re.search(r"G stops decreasing at p = ([0-9.eE+-]+) Pa", str(caught.value))
    assert m is not None and float(m.group(1)) == pytest.approx(569099.2908, rel=1.0e-3)


def test_h25_w060_ngrid800_raises_exit_out_of_range():
    with pytest.raises(ExitOutOfRangeError) as caught:
        run(0.060, 800)
    assert caught.value.code == "E_ENERGY_EXIT_OUT_OF_RANGE"
    m = re.search(r"G stops decreasing at p = ([0-9.eE+-]+) Pa", str(caught.value))
    assert m is not None and float(m.group(1)) == pytest.approx(609588.4705, rel=1.0e-3)
