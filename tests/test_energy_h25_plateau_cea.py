"""H-25 remainder (1) (ROADMAP item 1): the numerical path with the real CEA provider, starting on the melting plateau and with a throat
at the kink (the entry of the plateau).

The values below are RECORDED values of what the code returns on 2026-12-01 (CEA 3.3.4 bundled thermo.lib); the test pins them at relative
1e-6, only records them and does not judge whether they are correct.  No behaviour is changed.

Input: the g5 propellant (NH4ClO4 68 wt%, Al 18 wt%, C4H6 14 wt%; tests/test_energy_cea_tp.py B_E, 2 kg of main-propellant products) with
the declared transition AL2O3(a) -> AL2O3(L) at T_m = 2327 K (write_g5_energy_case(with_transition=True)), p_0 = 3.0e6 Pa, A_t = 1e-3 m^2,
eps = 4, p_a = 101325 Pa, DEFAULT_SETTINGS.  The chambers are chosen states (TP at the given T_stag, not an HP result of the propellant).
  (a) start on the plateau: rec = (on_plateau=True, phi=0.5), T_stag = T_m.  NumericalPath._expansion (src/gribs/energy/numerical_path.py:217,
      the on_plateau branch at :221) builds s_0 and h_0 from the two sides T_m -+ d.
  (b) throat at the kink: rec not on the plateau, T_stag = 2500 K; the maximum of G is at p_high (Throat.classification
      "kink_at_plateau_entry", src/gribs/energy/isentrope_flow.py:162, :245).
Chain: NumericalPath._numerical (numerical_path.py:309) -> find_throat / exit_state (isentrope_flow.py:197, :323); the recovered states
are Expansion.state_at (isentrope_flow.py:114) and the plateau is Expansion.plateau / p_low / p_high (isentrope_flow.py:90).
(recovery.py: the on_plateau and phi of the chamber record come from the energy recovery; here they are given as inputs.)
That the chamber of (a) is on the plateau is not read from the declared species: it is the CEA result Expansion.state_at(p_0).T_K equal to
T_m at relative 1e-6 with phi = 0.5, and the condensed mass fraction of the CEA TP equilibrium at T_m -+ d (> 0 on the solid side).
gamma_s of the path: CEATPProvider.tp(T, p).gamma_s at the throat and the exit.  Without the official cea package the module is skipped.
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

RECORD_A = dict(
    throat_class="single_phase_low", exit_class="choked_supersonic", regime="choked", plateau="present", region_0="plateau",
    p_low=2296869.199696865, p_high=float("inf"), p_t=1689862.437394511, T_t=2217.5327259013775, gamma_throat=1.189561528101721,
    p_e=129024.98601477142, T_e=1441.1759048131169, gamma_exit=1.2105914676317422,
    T_0=2327.0, phi_0=0.5, condensed_lo=0.3391343651823556, condensed_hi=0.339134365151461,
)
RECORD_B = dict(
    throat_class="kink_at_plateau_entry", exit_class="choked_supersonic", regime="choked", plateau="present",
    p_low=1088698.644321181, p_high=1852892.8656212252, p_t=1852892.8656212252, T_t=2327.0000023269918, gamma_throat=1.1795918330889759,
    p_e=140651.2914880901, T_e=1666.491509545996, gamma_exit=1.20531729571868,
)


def check(got, record):
    assert set(got) == set(record)
    for key, recorded in record.items():
        if isinstance(recorded, str):
            assert got[key] == recorded, key
        else:
            assert got[key] == pytest.approx(recorded, rel=TOL), key


@pytest.fixture(scope="module")
def values(tmp_path_factory):
    c = gribs.config.loader.load_json_configuration(write_g5_energy_case(tmp_path_factory.mktemp("h25"), with_transition=True)).config
    prov = provider()

    def run(rec, T_stag, key):
        path = NumericalPath(c, SimpleNamespace(provider=prov))
        r = path._numerical(rec, P0, T_stag, 1.0, AT, EPS * AT, c, B_E, key, None, "test")
        exp = path._exp
        T_t, T_e = exp.state_at(r.p_t).T_K, exp.state_at(r.p_e).T_K
        return dict(
            throat_class=r.throat_class, exit_class=r.exit_class, regime=r.nz["regime"], plateau=exp.plateau,
            p_low=exp.p_low, p_high=exp.p_high, p_t=r.p_t, T_t=T_t, gamma_throat=prov.tp(T_t, r.p_t, B_E).gamma_s,
            p_e=r.p_e, T_e=T_e, gamma_exit=prov.tp(T_e, r.p_e, B_E).gamma_s), exp

    a, exp_a = run(SimpleNamespace(on_plateau=True, phi=0.5), T_M, ("a",))
    st0 = exp_a.state_at(P0)
    d = exp_a.d_relative
    a.update(T_0=st0.T_K, phi_0=st0.phi, region_0=st0.region,
             condensed_lo=sum(prov.tp(T_M * (1.0 - d), P0, B_E).condensed_mass_fraction.values()),
             condensed_hi=sum(prov.tp(T_M * (1.0 + d), P0, B_E).condensed_mass_fraction.values()))
    b, _ = run(SimpleNamespace(on_plateau=False, phi=None), 2500.0, ("b",))
    return dict(a=a, b=b)


def test_h25a_start_on_the_plateau(values):
    """Recorded 2026-12-01: the chamber is on the plateau (CEA T_0 = T_m, phi = 0.5, condensed mass fraction > 0 on both sides of T_m);
    the throat is below the plateau (single_phase_low) with gamma_s > 1.  Whether these values are correct is not decided here."""
    a = values["a"]
    assert a["T_0"] == pytest.approx(T_M, rel=TOL) and a["phi_0"] == 0.5 and a["condensed_lo"] > 0.0 and a["condensed_hi"] > 0.0
    check(a, RECORD_A)


def test_h25b_throat_at_the_kink(values):
    """Recorded 2026-12-01: the throat is the kink at p_high (p_t = p_high, CEA T_t equal to T_m at relative 1e-6); gamma_s at the
    throat and the exit is the CEA value of the TP state.  Whether these values are correct is not decided here."""
    b = values["b"]
    assert b["T_t"] == pytest.approx(T_M, rel=TOL) and b["p_t"] == b["p_high"]
    check(b, RECORD_B)
