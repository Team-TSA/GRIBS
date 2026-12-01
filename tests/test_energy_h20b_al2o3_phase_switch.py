"""H-20 (b) (ROADMAP item 8, rest): states across the Al2O3 solid/liquid switch, evaluated with a NEW EqSolution per state and with a REUSED one.

Recorded on 2026-12-01 with CEA 3.3.4 (bundled thermo.lib).  Only RECORDS values; no behaviour is changed.
Same propellant and same CEA objects as tests/test_energy_h20b_cea_history.py (g5: NH4CLO4(I) 68 / AL(cr) 18 / C4H6,butadiene 14 wt%).

Scan done beforehand (TP, p = 3.0e6 Pa and 1.0e5 Pa, T = 2250..2410 K in 10 K steps, new EqSolution each): the only condensed species with
positive mass fraction is AL2O3(a) up to 2320 K and AL2O3(L) from 2330 K (condensed mass fraction 0.339..0.340, gamma_s 1.186 -> 1.180 at
3.0e6 Pa).  The switch lies between 2320 K and 2330 K in this CEA database (not scanned finer than 10 K).  The states used here are
S = 2300 K (AL2O3(a)) and L = 2360 K (AL2O3(L)), both at p = 3.0e6 Pa.

Paths: "provider" = CEATPProvider.tp_detail (new EqSolution per state, cea_tp.py:215); "reused" = ONE EqSolution solved for every state in
sequence (legacy-backend style, cea_tp.py:17-20).  Sequences: S,L,S and L,S,L.  Reference for each state = a new EqSolution solved for that
state.  Recorded: exception (type, message start), phase name, gamma_s, and |x - x_ref| / |x_ref| for M and the condensed mass fraction.

Recorded (reference: S gamma_s 1.186901, M 28.170072, condensed 0.339238; L gamma_s 1.179517, M 28.163182, condensed 0.339032):
  provider path: all differences 0, no exception.
  reused S,L,S: the solve at L raises RuntimeError ("EqSolver.solve failed with CEA_FORTRAN_A"); the following S state gives gamma_s 0.999460.
  reused L,S,L: S state gamma_s 0.999394, relative difference of M 9.775e-5, of condensed 3.0662e-4; last L state gamma_s 0.999380.
  gamma_s < 1 is the failure noted at cea_tp.py:17-20.  The cause is not investigated here.
Tolerance: differences use abs = ABS (5e-9) as in test_energy_h20b_cea_history.py.  The recorded M and condensed differences of 0 to 8.3e-10
are below ABS, so they are pinned only as "not above about ABS".  The 9.775e-5 and 3.0662e-4 are far above ABS and are checked with
rel = 0.1.  gamma_s values are absolute values checked with rel = 1e-5.
Without the official cea package the module is skipped.
"""
import pytest

import gribs.thermo

cea = pytest.importorskip("cea")

from test_energy_cea_tp import B_E, NAMES, WT, provider  # noqa: E402

ABS = 5.0e-9
P = 3.0e6
S_T, L_T = 2300.0, 2360.0
KEYS = ("M", "gamma_s", "condensed")
SEQS = {"SLS": (S_T, L_T, S_T), "LSL": (L_T, S_T, L_T)}
EXC_RUNTIME = ("RuntimeError", "EqSolver.solve failed with CEA_FORTRAN_A")
# reused path, per sequence and position: (exception, phase, gamma_s, rel diff of M, rel diff of condensed)
REUSED = {
    "SLS": [(None, "AL2O3(a)", 1.186901, 0.0, 0.0),
            (EXC_RUNTIME, None, None, None, None),
            (None, "AL2O3(a)", 0.999460, 4.438e-10, 1.107e-10)],
    "LSL": [(None, "AL2O3(L)", 1.179517, 8.316e-10, 2.126e-10),
            (None, "AL2O3(a)", 0.999394, 9.775e-05, 3.0662e-04),
            (None, "AL2O3(L)", 0.999380, 8.316e-10, 2.126e-10)],
}
REF = {S_T: ("AL2O3(a)", 1.186901, 28.170072, 0.339238), L_T: ("AL2O3(L)", 1.179517, 28.163182, 0.339032)}


def rel(a, b):
    return {k: abs(a[k] - b[k]) / abs(b[k]) if b[k] != 0.0 else abs(a[k] - b[k]) for k in KEYS}


@pytest.fixture(scope="module")
def results():
    import numpy as np
    module = gribs.thermo.import_official_cea_module()
    gribs.thermo.pin_bundled_cea_database(module, False)
    reactants = module.Mixture(NAMES)
    products = module.Mixture(NAMES, products_from_reactants=True)
    solver = module.EqSolver(products, reactants=reactants, transport=False, ions=False, trace=1.0e-10, insert=[])
    cond_names = tuple(products.species_names)[int(solver.num_gas):]
    weights = np.array(WT, dtype=float)

    def solve(sol, T):
        try:
            solver.solve(sol, module.TP, T, P / 1.0e5, weights)
            if not bool(sol.converged):
                return None, ("NotConverged", "")
            mf = dict(sol.mass_fractions)
            ph = sorted(k for k in cond_names if float(mf[k]) > 0.0)
            return dict(M=float(sol.M), gamma_s=float(sol.gamma_s), condensed=sum(float(mf[k]) for k in cond_names), phase=ph), None
        except Exception as e:  # recorded, not judged
            return None, (type(e).__name__, str(e)[:40])

    out = {"ref": {T: solve(module.EqSolution(solver), T) for T in (S_T, L_T)}}
    for name, seq in SEQS.items():
        sol = module.EqSolution(solver)
        out["reused_" + name] = [solve(sol, T) for T in seq]
        prov = provider()
        lst = []
        for T in seq:
            try:
                d = prov.tp_detail(T, P, B_E)
                lst.append((dict(M=d.M_CEA, gamma_s=d.gamma_s, condensed=sum(d.condensed_mass_fraction.values()),
                                 phase=sorted(k for k, v in d.condensed_mass_fraction.items() if v > 0.0)), None))
            except Exception as e:
                lst.append((None, (type(e).__name__, str(e)[:40])))
        out["provider_" + name] = lst
    return out


def test_reference_states(results):
    for T, (phase, g, M, c) in REF.items():
        v, exc = results["ref"][T]
        assert exc is None
        assert v["phase"] == [phase]
        assert v["gamma_s"] == pytest.approx(g, rel=1e-5)
        assert v["M"] == pytest.approx(M, rel=1e-6)
        assert v["condensed"] == pytest.approx(c, rel=1e-5)


@pytest.mark.parametrize("name", sorted(SEQS))
def test_provider_path_has_no_history(results, name):
    for T, (v, exc) in zip(SEQS[name], results["provider_" + name]):
        assert exc is None
        assert v["phase"] == [REF[T][0]]
        assert all(d == pytest.approx(0.0, abs=ABS) for d in rel(v, results["ref"][T][0]).values())


@pytest.mark.parametrize("name", sorted(SEQS))
def test_reused_path_after_switch(results, name):
    for T, (v, exc), rec in zip(SEQS[name], results["reused_" + name], REUSED[name]):
        r_exc, r_phase, r_g, r_dM, r_dc = rec
        assert exc == r_exc
        if r_exc is not None:
            assert v is None
            continue
        assert v["phase"] == [r_phase]
        assert v["gamma_s"] == pytest.approx(r_g, rel=1e-5)
        d = rel(v, results["ref"][T][0])
        assert d["M"] == pytest.approx(r_dM, rel=0.1, abs=ABS)
        assert d["condensed"] == pytest.approx(r_dc, rel=0.1, abs=ABS)


def test_reused_gamma_s_below_one_after_a_switch(results):
    # reused-path states that follow a switch or the failed solve have gamma_s < 1; a new EqSolution gives 1.18 to 1.19 for them
    assert results["reused_SLS"][2][0]["gamma_s"] < 1.0
    assert results["reused_LSL"][1][0]["gamma_s"] < 1.0
    assert results["reused_LSL"][2][0]["gamma_s"] < 1.0
