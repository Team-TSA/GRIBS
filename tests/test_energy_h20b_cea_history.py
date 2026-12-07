"""H-20 (b) (ROADMAP item 8): does the CEA result for one state depend on the states evaluated before it?

Recorded on 2026-12-01 with CEA 3.3.4 (bundled thermo.lib).  The test only RECORDS the relative differences and does not judge whether
any value is correct.  No behaviour is changed.

Where history can enter (read from the source):
  * src/gribs/energy/cea_tp.py:215: CEATPProvider.tp_detail builds a NEW cea.EqSolution for every TP state ("C18", module docstring
    cea_tp.py:17-20); the EqSolver (cea_tp.py:180) is shared.  No cache is used when cache=None (cea_tp.py:244).  An initial estimate is
    not passed to solve (cea_tp.py:216).
  * src/gribs/thermo.py:1939 + :2025: the legacy backend builds ONE EqSolution and calls solver.solve(solution, cea.HP, h_R, p_bar,
    weights) for every point of the pressure grid, i.e. a REUSED EqSolution.
  * There is no HP call in src/gribs/energy/.  HP is therefore evaluated here with the CEA objects directly, built as the legacy
    backend builds them (tests/test_energy_cea_tp.py:47-61).
Input: the g5 propellant (NH4CLO4(I) 68 / AL(cr) 18 / C4H6,butadiene 14 wt%; tests/test_energy_cea_tp.py:24-40, B_E = 2 kg).
  TP point: T = 3000 K, p = 3.0e6 Pa.  TP far state: T = 1800 K, p = 1.0e4 Pa.
  HP point: h = reactant enthalpy at 298.15 K [J/kg], p = 3.0e6 Pa.  HP far state: h = h_c - 3.0e6 J/kg, p = 1.0e3 Pa.
Paths: (i) a new object, (ii) right after the far state, (iii) the same state twice in a row.  For the provider (TP) the paths are
(i) a new provider, (ii) the same provider after the far state, (iii) the same state twice.  For the reused EqSolution the paths are
(i) a new EqSolution, (ii) the EqSolution that has just solved the far state, (iii) the EqSolution that has just solved the same state.
Quantities: T, M_CEA (EqSolution.M), gamma_s, the total condensed mass fraction; the value is |x - x_(i)| / |x_(i)|.
Without the official cea package the module is skipped.

Added by AUTO-20261202-16 (test_provider_history_hot_and_cold_predecessor_gives_identical_state, provider / TP only):
  Targets: condensed_phase = (3000 K, 3.0e6 Pa, condensed phases present) and single_phase = (4500 K, 3.0e6 Pa, no condensed phase).
  Predecessor states: HOT = (4500 K, 1.0e7 Pa) and COLD = (1800 K, 1.0e4 Pa), each solved on the same provider just before the target.
  Quantities compared with a fresh provider: T_K, R_eff (prov.derived()["R_eff"]), gamma_s, Yg and the mass fraction of each condensed
  phase; the value is |x - x_fresh| / |x_fresh| and the tolerance is abs 1.0e-12 around 0.
  Why no carry-over is expected (source lines read on 2026-12-02): cea_tp.py:215 builds a NEW EqSolution per call, cea_tp.py:216
  passes no initial estimate to solve, cea_tp.py:244 skips the cache when cache=None.  Values of the asserts are unchanged.
"""
import pytest

import gribs.thermo

cea = pytest.importorskip("cea")

from test_energy_cea_tp import B_E, NAMES, WT, provider  # noqa: E402

ABS = 5.0e-9      # the recorded zeros are 0 to 1.3e-13 at most (hp_reused_far)
TP_POINT, TP_FAR = (3000.0, 3.0e6), (1800.0, 1.0e4)
P_HP, P_HP_FAR, DH_FAR = 3.0e6, 1.0e3, 3.0e6
KEYS = ("T", "M", "gamma_s", "condensed")

# recorded relative differences to path (i)
RECORD = dict(
    tp_provider_far={"T": 0.0, "M": 0.0, "gamma_s": 0.0, "condensed": 0.0},
    tp_provider_twice={"T": 0.0, "M": 0.0, "gamma_s": 0.0, "condensed": 0.0},
    tp_reused_far={"T": 0.0, "M": 3.8487e-08, "gamma_s": 8.931e-09, "condensed": 1.2464e-08},
    tp_reused_twice={"T": 0.0, "M": 3.8487e-08, "gamma_s": 8.931e-09, "condensed": 1.2464e-08},
    hp_reused_far={"T": 0.0, "M": 0.0, "gamma_s": 0.0, "condensed": 0.0},
    hp_reused_twice={"T": 2.4067e-08, "M": 4.1184e-08, "gamma_s": 7.042e-09, "condensed": 1.3558e-07},
)


def rel(a, b):
    return {k: abs(a[k] - b[k]) / abs(b[k]) if b[k] != 0.0 else abs(a[k] - b[k]) for k in KEYS}


@pytest.fixture(scope="module")
def diffs():
    import numpy as np
    out = {}

    # TP through the provider
    def prov_vals(prov, T, p):
        d = prov.tp_detail(T, p, B_E)
        return dict(T=d.T_K, M=d.M_CEA, gamma_s=d.gamma_s, condensed=sum(d.condensed_mass_fraction.values()))

    base = prov_vals(provider(), *TP_POINT)
    prov = provider()
    prov_vals(prov, *TP_FAR)
    out["tp_provider_far"] = rel(prov_vals(prov, *TP_POINT), base)
    prov = provider()
    prov_vals(prov, *TP_POINT)
    out["tp_provider_twice"] = rel(prov_vals(prov, *TP_POINT), base)

    # reused EqSolution, built as the legacy backend builds it
    module = gribs.thermo.import_official_cea_module()
    gribs.thermo.pin_bundled_cea_database(module, False)
    reactants = module.Mixture(NAMES)
    products = module.Mixture(NAMES, products_from_reactants=True)
    solver = module.EqSolver(products, reactants=reactants, transport=False, ions=False, trace=1.0e-10, insert=[])
    n_gas = int(solver.num_gas)
    cond_names = tuple(products.species_names)[n_gas:]
    weights = np.array(WT, dtype=float)
    h_c = float(reactants.calc_property(module.ENTHALPY, weights, np.array([298.15] * 3)))

    def solve(sol, mode, a, p):
        solver.solve(sol, mode, a, p / 1.0e5, weights)
        assert bool(sol.converged)
        mf = dict(sol.mass_fractions)
        return dict(T=float(sol.T), M=float(sol.M), gamma_s=float(sol.gamma_s), condensed=sum(float(mf[k]) for k in cond_names))

    def tp(sol, T, p):
        return solve(sol, module.TP, T, p)

    def hp(sol, h, p):
        return solve(sol, module.HP, h / float(module.R), p)

    base = tp(module.EqSolution(solver), *TP_POINT)
    sol = module.EqSolution(solver)
    tp(sol, *TP_FAR)
    out["tp_reused_far"] = rel(tp(sol, *TP_POINT), base)
    sol = module.EqSolution(solver)
    tp(sol, *TP_POINT)
    out["tp_reused_twice"] = rel(tp(sol, *TP_POINT), base)

    base = hp(module.EqSolution(solver), h_c, P_HP)
    sol = module.EqSolution(solver)
    hp(sol, h_c - DH_FAR, P_HP_FAR)
    out["hp_reused_far"] = rel(hp(sol, h_c, P_HP), base)
    sol = module.EqSolution(solver)
    hp(sol, h_c, P_HP)
    out["hp_reused_twice"] = rel(hp(sol, h_c, P_HP), base)
    return out


@pytest.mark.parametrize("name", sorted(RECORD))
def test_recorded_history_differences(diffs, name):
    assert set(diffs[name]) == set(RECORD[name])
    for key, recorded in RECORD[name].items():
        assert diffs[name][key] == pytest.approx(recorded, abs=ABS), (name, key)


# --- AUTO-20261202-16: hot / cold predecessor, condensed and single-phase target states, through the provider ---------------------
# Source (read 2026-12-02): src/gribs/energy/cea_tp.py:215 builds a NEW EqSolution per call; cea_tp.py:216 passes no initial
# estimate; cea_tp.py:244 uses no cache when cache=None; the lock at :212 only serialises calls.  No solution is carried over
# between calls, so the three paths (fresh provider / after a hot state / after a cold state) are pinned to a difference of 0.
# Quantities: T_K, R_eff (derived(), F-21), gamma_s, Yg and each condensed mass fraction.
TARGETS = {"condensed_phase": (3000.0, 3.0e6), "single_phase": (4500.0, 3.0e6)}
HOT, COLD = (4500.0, 1.0e7), (1800.0, 1.0e4)


def _vals(prov, T, p):
    d = prov.tp_detail(T, p, B_E)
    out = dict(T=d.T_K, R_eff=prov.derived(T, p, B_E)["R_eff"], gamma_s=d.gamma_s, Yg=d.Yg)
    out.update({"cond_" + k: v for k, v in d.condensed_mass_fraction.items()})
    return out


@pytest.mark.parametrize("target", sorted(TARGETS))
def test_provider_history_hot_and_cold_predecessor_gives_identical_state(target):
    T, p = TARGETS[target]
    fresh = _vals(provider(), T, p)
    assert fresh["gamma_s"] > 1.0
    assert any(k.startswith("cond_") for k in fresh) == (target == "condensed_phase")
    for prev in (HOT, COLD):
        prov = provider()
        _vals(prov, *prev)
        after = _vals(prov, T, p)
        assert set(after) == set(fresh)
        worst = max(abs(after[k] - fresh[k]) / abs(fresh[k]) for k in fresh)
        assert worst == pytest.approx(0.0, abs=1.0e-12), (target, prev)


# --- AUTO-20261207-40: report 631 history (3000 K, 2e6 Pa first), through the provider ---------------------------------------------
# Report 631 Q1: on ONE reused EqSolution, solving (3000 K, 2e6 Pa) first changed the (2317 K, 1e5 Pa) solution to gamma_s 0.99760,
# T 2327 K; sharing only the EqSolver (mode d) differed from a new EqSolution (mode a) by 0 (Q3, report 632).  The provider builds a
# new EqSolution per state (cea_tp.py:215), so the same history is expected to change nothing.  Tolerance: exact (recorded max 0).
H20_PREV, H20_TARGET = (3000.0, 2.0e6), (2317.0, 1.0e5)


def test_provider_report_631_history_does_not_change_gamma_s_and_t_at_2317_k_1e5_pa():
    def vals(prov, T, p):
        d = prov.tp_detail(T, p, B_E)
        out = dict(T=d.T_K, M=d.M_CEA, gamma_s=d.gamma_s)
        out.update({"cond_" + k: v for k, v in d.condensed_mass_fraction.items()})
        return out

    fresh = vals(provider(), *H20_TARGET)
    prov = provider()
    vals(prov, *H20_PREV)
    after = vals(prov, *H20_TARGET)
    assert fresh["gamma_s"] > 1.0
    assert fresh["T"] == pytest.approx(H20_TARGET[0], abs=1.0e-6)
    assert set(after) == set(fresh)
    for k in fresh:
        assert after[k] == fresh[k], (k, after[k], fresh[k])
