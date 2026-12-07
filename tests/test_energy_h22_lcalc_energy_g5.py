"""H-22 (ROADMAP items 8 and 10): L_calc of the energy_g5 input (recovery.latent_heat_from_provider) and the latent-heat check.

Recorded values of report 635 (AUTO-20261207-41, run r817_auto_auto-20261207-41, CEA 3.3.4 bundled thermo.lib).  The test only
RECORDS them; the product code is not changed.  Input: the golden g5 energy case of tests/test_energy_cea_tp.py:238
(write_g5_energy_case, with_transition=True; T_m = 2327 K, tolerance 0.5, L_input = 1.0e6 J/kg from the declared phase data).
V_free is computed as in the report (tools/measure.py vfree_for_p): V_free = M n_gas_per_kg(T_m, p_target) RU T_m / p_target for
p_target = 1e6, 3e6, 7e6 Pa, B_E = 1 kg of the g5 element masses.  d_relative is the default (effective 1e-9).
Report 635 Q1 (L_calc, default d):  1e6 Pa 1092571.6768185403, 3e6 Pa 1092571.6764298496, 7e6 Pa 1092571.6767739765 J/kg
  (L_CEA = 1092571.6524994038 J/kg of reports 590 and 592).
Report 635 Q2 (latent_heat_check): relative_difference 0.08472824143501487, 0.08472824110939993, 0.08472824139768279, tolerance_rel 0.5,
  accepted True, no LatentHeatMismatchError.
The report gives no repeat-run difference, so the tolerance is the unit's rel = 1e-9 (relative_difference: abs 1e-9, the same
L_calc spread seen through |L_calc - L_input| / L_calc).  Without the official cea package the module is skipped.
"""
import math

import pytest

cea = pytest.importorskip("cea")

from test_energy_cea_tp import write_g5_energy_case  # noqa: E402

P_TARGETS = (1.0e6, 3.0e6, 7.0e6)
RECORDED_L_CALC = (1092571.6768185403, 1092571.6764298496, 1092571.6767739765)         # report 635 Q1
RECORDED_REL_DIFF = (0.08472824143501487, 0.08472824110939993, 0.08472824139768279)    # report 635 Q2
L_INPUT, TOL = 1.0e6, 0.5


@pytest.fixture(scope="module")
def setup(tmp_path_factory):
    import gribs.config.loader
    import gribs.thermo
    from gribs.energy import recovery, wiring
    from gribs.energy.cea_tp import CEATPProvider
    from gribs.energy.elements import element_mass_fractions
    path = write_g5_energy_case(tmp_path_factory.mktemp("h22"), with_transition=True)
    c = gribs.config.loader.load_json_configuration(path).config
    e = c.energy
    gribs.thermo.pin_bundled_cea_database(gribs.thermo.import_official_cea_module(), False)
    names, wt = wiring._reactants(c)
    fractions = element_mass_fractions(wt, e.propellant_formulas)
    B_e = {k: 1.0 * v for k, v in fractions.items()}
    provider = CEATPProvider(names, [wt[n] for n in names], fractions,
                             products_from_reactants=c.cea_py_products_from_reactants, product_species=c.cea_py_product_species,
                             omit_species=c.cea_py_omit_species, insert_species=c.cea_py_insert_species, ions=c.cea_py_ions,
                             trace=c.cea_py_trace, smooth_truncation=c.cea_py_smooth_truncation,
                             truncation_width=c.cea_py_truncation_width, element_tolerance=e.initial_fill.element_tolerance,
                             cache=None)
    return recovery, e, B_e, provider


def _v_free(recovery, e, B_e, provider, p_target):
    T_m = float(e.condensed.transitions[0].melting_temperature_K)
    M = math.fsum(B_e.values())
    st = provider.tp(T_m, p_target, B_e)
    return M * st.n_gas_per_kg * recovery._RU * T_m / p_target


@pytest.mark.parametrize("i", range(3))
def test_report_635_l_calc_of_energy_g5_at_default_d(setup, i):
    recovery, e, B_e, provider = setup
    V = _v_free(recovery, e, B_e, provider, P_TARGETS[i])
    L = recovery.latent_heat_from_provider(e.condensed.transitions[0], V, B_e, provider, e.condensed, e.recovery)
    assert L == pytest.approx(RECORDED_L_CALC[i], rel=1.0e-9)


@pytest.mark.parametrize("i", range(3))
def test_report_635_latent_heat_check_of_energy_g5_is_accepted_with_recorded_relative_difference(setup, i):
    from gribs.energy.exceptions import LatentHeatMismatchError
    recovery, e, B_e, provider = setup
    assert recovery.latent_heat(e.condensed.transitions[0], e.condensed.phases) == L_INPUT
    assert e.condensed.latent_heat_check_tolerance_rel == TOL
    V = _v_free(recovery, e, B_e, provider, P_TARGETS[i])
    try:
        records = recovery.latent_heat_check(math.fsum(B_e.values()), V, B_e, provider, e.condensed, e.recovery)
    except LatentHeatMismatchError as exc:  # pragma: no cover - recorded outcome is acceptance
        pytest.fail(f"report 635 recorded accepted=True, got {exc}")
    assert len(records) == 1
    rec = records[0]
    assert rec["accepted"] is True and rec["tolerance_rel"] == TOL
    assert rec["L_input_J_per_kg"] == L_INPUT
    assert rec["L_calc_J_per_kg"] == pytest.approx(RECORDED_L_CALC[i], rel=1.0e-9)
    assert rec["relative_difference"] == pytest.approx(RECORDED_REL_DIFF[i], abs=1.0e-9)
