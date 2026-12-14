"""H-22 (ROADMAP items 8 and 10): L_calc of the p11 condition (recovery.latent_heat_from_provider) and the latent-heat check.

Recorded values of report 731 (AUTO-20261211-01, run r877_auto_auto-20261211-01, CEA 3.3.4 bundled thermo.lib).  The test only
RECORDS them; the product code is not changed.  Input: the p11 case of tests/test_energy_cea_tp.py:302 (write_g5_energy_case,
with_transition=True; T_m = 2327 K, tolerance 0.5, L_input = 1.0e6 J/kg).  The t = 0 state is built as in the report
(energy_integrator.py:216-220 through the public initial_state_from_fill): V_free0 = geometry(0.0, c)[3], p_fill = c.p0_init,
T_fill = initial_fill.temperature_K, M0 = start.mass_kg, B_e0 = {k: M0 v} with v the element mass fractions.  d_relative is the
default (effective 1e-9 / 10 root_tolerance).  The provider has cache=None.
Report 731 Q1 (default d):  L_calc 1092571.6763053525 J/kg, latent_heat_check relative_difference 0.08472824100510593,
  accepted True, no LatentHeatMismatchError.
Report 731 Q2:  L_calc - L_CEA = 0.023805948672816157 J/kg  (L_CEA = 1092571.6524994038 J/kg of reports 590 and 592).
The report gives no repeat-run difference, so the tolerance of L_calc is the unit's rel = 1e-9 (about 1.1e-3 J/kg), the value used for
report 635 in test_energy_h22_lcalc_energy_g5.py; L_calc - L_CEA is compared with abs = 1e-3 J/kg and relative_difference with
abs = 1e-9.  Without the official cea package the module is skipped.
"""
import pytest

cea = pytest.importorskip("cea")

from test_energy_cea_tp import write_g5_energy_case  # noqa: E402

RECORDED_L_CALC = 1092571.6763053525          # report 731 Q1
RECORDED_L_CEA = 1092571.6524994038           # reports 590, 592
RECORDED_L_CALC_MINUS_L_CEA = 0.023805948672816157   # report 731 Q2
RECORDED_REL_DIFF = 0.08472824100510593       # report 731 Q1
L_INPUT, TOL = 1.0e6, 0.5


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    import gribs.config.loader
    import gribs.thermo
    from gribs.config import geometry
    from gribs.energy import recovery, wiring
    from gribs.energy.cea_tp import CEATPProvider
    from gribs.energy.elements import element_mass_fractions
    from gribs.energy.initial import initial_state_from_fill
    path = write_g5_energy_case(tmp_path_factory.mktemp("h22p11"), with_transition=True)
    c = gribs.config.loader.load_json_configuration(path).config
    e = c.energy
    gribs.thermo.pin_bundled_cea_database(gribs.thermo.import_official_cea_module(), False)
    names, wt = wiring._reactants(c)
    fractions = element_mass_fractions(wt, e.propellant_formulas)
    provider = CEATPProvider(names, [wt[n] for n in names], fractions,
                             products_from_reactants=c.cea_py_products_from_reactants, product_species=c.cea_py_product_species,
                             omit_species=c.cea_py_omit_species, insert_species=c.cea_py_insert_species, ions=c.cea_py_ions,
                             trace=c.cea_py_trace, smooth_truncation=c.cea_py_smooth_truncation,
                             truncation_width=c.cea_py_truncation_width, element_tolerance=e.initial_fill.element_tolerance,
                             cache=None)
    V_free0 = geometry(0.0, c)[3]
    start = initial_state_from_fill(e.initial_fill.temperature_K, c.p0_init, dict(fractions), V_free0, provider, e.condensed)
    M0 = start.mass_kg
    B_e0 = {k: M0 * v for k, v in fractions.items()}
    return recovery, e, M0, V_free0, B_e0, provider


def test_report_731_l_calc_of_p11_at_default_d(setup):
    recovery, e, M0, V_free0, B_e0, provider = setup
    L = recovery.latent_heat_from_provider(e.condensed.transitions[0], V_free0, B_e0, provider, e.condensed, e.recovery)
    assert L == pytest.approx(RECORDED_L_CALC, rel=1.0e-9)


def test_report_731_l_calc_minus_l_cea_of_p11(setup):
    recovery, e, M0, V_free0, B_e0, provider = setup
    L = recovery.latent_heat_from_provider(e.condensed.transitions[0], V_free0, B_e0, provider, e.condensed, e.recovery)
    assert L - RECORDED_L_CEA == pytest.approx(RECORDED_L_CALC_MINUS_L_CEA, abs=1.0e-3)


def test_report_731_latent_heat_check_of_p11_is_accepted_with_recorded_relative_difference(setup):
    from gribs.energy.exceptions import LatentHeatMismatchError
    recovery, e, M0, V_free0, B_e0, provider = setup
    assert recovery.latent_heat(e.condensed.transitions[0], e.condensed.phases) == L_INPUT
    assert e.condensed.latent_heat_check_tolerance_rel == TOL
    try:
        records = recovery.latent_heat_check(M0, V_free0, B_e0, provider, e.condensed, e.recovery)
    except LatentHeatMismatchError as exc:  # pragma: no cover - recorded outcome is acceptance
        pytest.fail(f"report 731 recorded accepted=True, got {exc}")
    assert len(records) == 1
    rec = records[0]
    assert rec["accepted"] is True and rec["tolerance_rel"] == TOL
    assert rec["L_input_J_per_kg"] == L_INPUT
    assert rec["L_calc_J_per_kg"] == pytest.approx(RECORDED_L_CALC, rel=1.0e-9)
    assert rec["relative_difference"] == pytest.approx(RECORDED_REL_DIFF, abs=1.0e-9)


# Report 731 Q3 (run r877): d dependence of L_calc - L_CEA, d = factor * (default d_relative) T_m, other inputs as above.
RECORDED_D_DEPENDENCE = ((0.1, 0.0033), (10.0, 0.2292))   # (factor, L_calc - L_CEA [J/kg]) of the report's display digits


@pytest.mark.parametrize("factor, recorded", RECORDED_D_DEPENDENCE)
def test_report_731_q3_l_calc_minus_l_cea_of_p11_at_scaled_d(setup, factor, recorded):
    """Report 731 Q3 (run r877) and AUTO-20261214-06: L_calc - L_CEA of p11 with d_relative = factor x default (1/10 and 10 times;
    the default 0.0238 J/kg is fixed above).  Recorded values 0.0033 and 0.2292 J/kg (4 decimals), compared with abs = 5e-5.  The 1/10
    value (d about 2.3e-7 K) does not separate the effect of the CEA numerical resolution (limit of report 731 section 5).  The
    product code is not changed; d is passed through the public d_relative argument of recovery.latent_heat_from_provider."""
    from gribs.energy.isentrope import default_d_relative
    recovery, e, M0, V_free0, B_e0, provider = setup
    d = factor * default_d_relative(e.recovery.root_tolerance)
    L = recovery.latent_heat_from_provider(e.condensed.transitions[0], V_free0, B_e0, provider, e.condensed, e.recovery,
                                           d_relative=d)
    assert L - RECORDED_L_CEA == pytest.approx(recorded, abs=5.0e-5)
