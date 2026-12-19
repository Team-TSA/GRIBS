"""H-25 remainder (ROADMAP items 4, 1): the number of provider tp calls of a cold find_throat of the numerical path.

Source: report 835 (run r971), contract 164 section 11 H-25.  w_Al 0.072, p_c = 1 MPa, k = 1.5, eps = 4, A_t = 1e-3 m^2.
RECORDED values of what the code returned in that run (real CEA); the test pins them and does not judge whether they are correct.
No behaviour is changed.  The input is built like run() of test_energy_h25_exit_range_ngrid.py.  The provider object is wrapped by a
counting object (no product module variable is rewritten); the expansion is built first, then the counter is reset and find_throat
(cold, no hint) is called with the settings dataclasses.replace(DEFAULT_SETTINGS, n_grid=...).
Recorded: n_grid 200 / 400 / 800 give 166 / 324 / 624 tp calls; the throat class is kink_at_plateau_entry with
p_t = 594615.4526 Pa and G* = 654.3231 (n_grid 400).  Without the official cea package the module is skipped.
"""
import dataclasses
from types import SimpleNamespace

import pytest

pytest.importorskip("cea")

from gribs.constants import TWO_PHASE_HOMOGENEOUS  # noqa: E402
from gribs.energy.cea_tp import CEATPProvider  # noqa: E402
from gribs.energy.config_model import CondensedData, CondensedPhaseSpec, PhaseTransitionSpec, RecoverySettings  # noqa: E402
from gribs.energy.isentrope_flow import find_throat  # noqa: E402
from gribs.energy.numerical_path import DEFAULT_SETTINGS, NumericalPath  # noqa: E402
from gribs.energy.recovery import recover_state  # noqa: E402
import test_energy_h25_exit_out_of_range_w064 as w064  # noqa: E402


class CountingProvider:
    """Wraps a provider object; counts the calls of tp and forwards everything else."""

    def __init__(self, inner):
        self._inner = inner
        self.n_tp = 0

    def tp(self, T, p, B_e):
        self.n_tp += 1
        return self._inner.tp(T, p, B_e)

    def reset(self):
        self.n_tp = 0

    def __getattr__(self, name):
        return getattr(self._inner, name)


def cold_throat(w_al, n_grid):
    wt = w064.composition(w_al)
    B_e = w064.element_fractions(wt)
    prov = CEATPProvider(w064.NAMES, wt, B_e, cache=None)
    counter = CountingProvider(prov)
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
    path = NumericalPath(cfg, SimpleNamespace(provider=counter), settings)
    exp = path._expansion(rec, rec.p_Pa, rec.T_K, B_e, ("w", w_al))
    counter.reset()
    th = find_throat(exp, n_grid=settings.n_grid, kink_dlnp=settings.kink_dlnp, ln_p_xtol=settings.ln_p_xtol)
    return th, counter.n_tp


@pytest.fixture(scope="module")
def results():
    return {n: cold_throat(0.072, n) for n in (200, 400, 800)}


def test_h25_w072_ngrid400_cold_throat_recorded(results):
    th, n_tp = results[400]
    assert th.classification == "kink_at_plateau_entry"
    assert th.p_t_Pa == pytest.approx(594615.4526, rel=1.0e-6)
    assert th.G_star == pytest.approx(654.3231, rel=1.0e-6)
    assert n_tp == 324


def test_h25_w072_tp_calls_per_ngrid_recorded(results):
    assert [results[n][1] for n in (200, 400, 800)] == [166, 324, 624]
    assert results[200][1] < results[400][1] < results[800][1]


def test_h25_w072_throat_same_for_all_ngrid(results):
    ref, _ = results[400]
    for n in (200, 800):
        th, _ = results[n]
        assert th.classification == ref.classification
        assert th.p_t_Pa == pytest.approx(ref.p_t_Pa, rel=1.0e-6)
