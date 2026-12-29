"""H-25 remainder (1) (contract 164 section 11, ROADMAP item 1) and the cost of the continuation (ROADMAP item 4): G*, c*, v_e, mdot and
the number of CEA evaluations of the numerical path for a chamber that starts on the Al2O3 melting plateau and for a throat at the kink.

Report 454 skipped the research unit; this file records the values instead.  They are RECORDED values of what the code returns on
2026-12-02 (CEA 3.3.4 bundled thermo.lib); no behaviour is changed and the test does not judge whether they are correct.  The
states, p_0, A_t, eps, p_a and the settings are those of tests/test_energy_h25_plateau_cea.py (g5 propellant, AL2O3(a) -> AL2O3(L) at
T_m = 2327 K, p_0 = 3.0e6 Pa, A_t = 1e-3 m^2, eps = 4, p_a = 101325 Pa, DEFAULT_SETTINGS); that file pins p, T and gamma_s, this one adds
what it does not pin: G* = max G at the throat, c* = p_0 / G*, v_e, the Cd-scaled mdot and the cost.
  (a) start on the plateau: rec = (on_plateau=True, phi=0.5), T_stag = T_m.   (b) throat at the kink: T_stag = 2500 K.
  (s) single-phase reference: T_stag = 3300 K with NO declared transition (the path does not touch a plateau); (s*) the same with a declared
      transition, whose isentrope reaches T_m at the exit (Expansion.plateau "present", CEA T_e = T_m).
Cost: the CEA evaluations are counted by a wrapper provider that delegates tp() unchanged and counts calls (no monkeypatch).  The count is the
number of provider.tp calls of one NumericalPath._numerical call, including the T_lo ladder, the plateau pressures, the throat search and the
exit search; the step count is the number of cached states of the Expansion (len(exp._cache)) and NumericalPath.stats (cold or warm search).
A second call with p_0 = 3.1e6 Pa on the same NumericalPath uses the continuation (stats throat_warm = exit_warm = 1) and is counted too; a
cold call at p_0 = 3.1e6 Pa is the comparison.  Wall-clock times are not asserted (they are in the report).
Without the official cea package the module is skipped.
"""
from types import SimpleNamespace

import pytest

import gribs.config.loader

cea = pytest.importorskip("cea")

from gribs.energy.numerical_path import NumericalPath  # noqa: E402
from test_energy_cea_tp import B_E, provider, write_g5_energy_case  # noqa: E402

TOL = 1.0e-6
P0, AT, EPS = 3.0e6, 1.0e-3, 4.0
T_M = 2327.0


class CountingProvider:
    """Delegates tp() unchanged and counts the calls."""

    def __init__(self, inner):
        self.inner, self.n = inner, 0

    def tp(self, T, p, B_e):
        self.n += 1
        return self.inner.tp(T, p, B_e)


REC_PLATEAU = SimpleNamespace(on_plateau=True, phi=0.5)
REC_OFF = SimpleNamespace(on_plateau=False, phi=None)

# throat_class, p_t, T_t, G*, p_e, T_e, v_e, mdot, n_tp, n_cache
RECORDS = {
    "a": ("single_phase_low", 1689862.437394511, 2217.5327259013775, 2278.1688079382616, 129024.98601477142, 1441.1759048131169,
          1876.7085354733065, 2.2781688079382616, 2493, 258),
    "b": ("kink_at_plateau_entry", 1852892.8656212252, 2327.0000023269918, 2234.9478112535194, 140651.2914880901, 1666.491509545996,
          # n_tp: 24 of them are the two states (p_low and just below it) of the fold diagnostic (exit_beyond_fold), not kept in the cache
          1953.05175807138, 2.2349478112535195, 1883, 212),
    "s*": ("single_phase_high", 1732637.4478315734, 3120.8012595318046, 1896.312351917041, 144417.55669800093, 2327.0,
           2262.3780582290083, 1.896312351917041, 2372, 261),
    "s": ("single_phase", 1732637.4478315734, 3120.8012595318046, 1896.312351917041, 145057.49467331832, 2327.0000000004757,
          2252.37731511912, 1.896312351917041, 2692, 261),
}
# second evaluation at p_0 = 3.1e6 Pa: (p_t, p_e, n_tp warm, n_tp cold)
SECOND = {"s*": (1790176.6365689284, 149372.81661505095, 480, 2382), "s": (1790176.6365689284, 150236.5289066125, 770, 2696)}


def evaluate(path, prov, rec, T_stag, p0, key, c):
    n0 = prov.n
    r = path._numerical(rec, p0, T_stag, 1.0, AT, EPS * AT, c, B_E, key, None, "test")
    exp = path._exp
    return r, exp, prov.n - n0


def make(c):
    prov = CountingProvider(provider())
    return NumericalPath(c, SimpleNamespace(provider=prov)), prov


@pytest.fixture(scope="module")
def cases(tmp_path_factory):
    out = {}
    cfg = {}
    for with_tr in (True, False):
        d = tmp_path_factory.mktemp("h25sk_%s" % with_tr)
        cfg[with_tr] = gribs.config.loader.load_json_configuration(write_g5_energy_case(d, with_transition=with_tr)).config
    for name, rec, T, tr in (("a", REC_PLATEAU, T_M, True), ("b", REC_OFF, 2500.0, True), ("s*", REC_OFF, 3300.0, True),
                             ("s", REC_OFF, 3300.0, False)):
        path, prov = make(cfg[tr])
        r, exp, n = evaluate(path, prov, rec, T, P0, (name,), cfg[tr])
        out[name] = dict(r=r, exp=exp, n=n, stats=dict(path.stats), p_t_state=exp.state_at(r.p_t), T_e=exp.state_at(r.p_e).T_K)
        if name in SECOND:
            r2, exp2, n2 = evaluate(path, prov, rec, T, 3.1e6, (name, 2), cfg[tr])
            out[name]["second"] = (r2.p_t, r2.p_e, n2, dict(path.stats))
            path_c, prov_c = make(cfg[tr])
            r3, _, n3 = evaluate(path_c, prov_c, rec, T, 3.1e6, (name, 3), cfg[tr])
            out[name]["cold"] = (r3.p_t, r3.p_e, n3)
    return out


@pytest.mark.parametrize("name", ["a", "b", "s*", "s"])
def test_h25_state_values_and_cost(cases, name):
    cls, p_t, T_t, G, p_e, T_e, v_e, mdot, n_tp, n_cache = RECORDS[name]
    d = cases[name]
    r = d["r"]
    assert r.throat_class == cls and r.exit_class == "choked_supersonic" and r.nz["regime"] == "choked"
    assert r.p_t == pytest.approx(p_t, rel=TOL) and d["p_t_state"].T_K == pytest.approx(T_t, rel=TOL)
    assert d["p_t_state"].G == pytest.approx(G, rel=TOL)
    assert P0 / d["p_t_state"].G == pytest.approx(P0 / G, rel=TOL)       # c* = p_0 / G*
    assert r.p_e == pytest.approx(p_e, rel=TOL) and d["T_e"] == pytest.approx(T_e, rel=TOL)
    assert r.nz["ve"] == pytest.approx(v_e, rel=TOL) and r.nz["mdot"] == pytest.approx(mdot, rel=TOL)
    # cost of the cold search: tp calls and cached states (the cold search is used: no previous evaluation)
    assert d["n"] == n_tp and len(d["exp"]._cache) == n_cache
    assert d["stats"] == {"throat_warm": 0, "throat_cold": 1, "exit_warm": 0, "exit_cold": 1, "exp_built": 1, "gate_exact": 0}


def test_h25_kink_is_p_high_and_plateau_start_is_on_the_plateau(cases):
    """(b): the throat is p_high; (a): CEA T at p_0 is T_m with phi = 0.5 (the chamber is on the plateau)."""
    b = cases["b"]
    assert b["exp"].plateau == "present" and b["r"].p_t == b["exp"].p_high
    a = cases["a"]
    st0 = a["exp"].state_at(P0)
    assert st0.region == "plateau" and st0.phi == 0.5 and st0.T_K == pytest.approx(T_M, rel=TOL)
    assert cases["s*"]["exp"].plateau == "present"      # (s*): the declared transition is met on the path (CEA T_e = T_m)


@pytest.mark.parametrize("name", ["s*", "s"])
def test_h25_continuation_cost(cases, name):
    """The second evaluation at p_0 = 3.1e6 Pa on the same path (continuation) uses fewer tp calls than the cold one and gives the same
    p_t and p_e (the cold result) at relative 1e-8."""
    p_t, p_e, n_warm, n_cold = SECOND[name]
    d = cases[name]
    p_t2, p_e2, n2, stats = d["second"]
    assert (n2, d["cold"][2]) == (n_warm, n_cold) and n2 < d["cold"][2]
    assert stats["throat_warm"] == 1 and stats["exit_warm"] == 1 and stats["throat_cold"] == 1 and stats["exit_cold"] == 1
    assert p_t2 == pytest.approx(p_t, rel=TOL) and p_e2 == pytest.approx(p_e, rel=TOL)
    assert p_t2 == pytest.approx(d["cold"][0], rel=1e-8) and p_e2 == pytest.approx(d["cold"][1], rel=1e-8)
