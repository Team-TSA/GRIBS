"""L_input of recovery.latent_heat when the two phases differ in c_p and reference_temperature_K.

Question of report 539 section 5 ("the difference of L2 and the latent heat at T_m"): is
L(T_m) = dh_ref + int_{T_ref,l}^{T_m} cp_l dT - int_{T_ref,s}^{T_m} cp_s dT
what the product code returns?  recovery.py:63-65 computes h(phase) = enthalpy_reference_J_kg + cp_J_kgK (T_m - reference_temperature_K)
for each phase and returns h_liquid - h_solid, which is that form for constant cp.  The existing tests
(test_energy_recovery_plateau.py, test_energy_latent_heat_check.py) use the same cp and T_ref for both phases, where the integral
terms cancel; the three cases here (equal; cp differs; T_ref differs) compare against the formula, rel 1e-12.
recovery.py:55-60 raises StateRecoveryError ('missing') when a cp is None.
"""
import pytest

from gribs.energy.config_model import CondensedPhaseSpec, PhaseTransitionSpec
from gribs.energy.exceptions import StateRecoveryError
from gribs.energy.recovery import latent_heat

T_M = 2327.0
H_S_REF = -1.6e7
H_L_REF = -1.5e7
DH_REF = H_L_REF - H_S_REF
TRANSITION = PhaseTransitionSpec("OX(s)", "OX(L)", T_M)


def _phases(cp_s, cp_l, tref_s, tref_l):
    return (CondensedPhaseSpec("OX(s)", "solid", 3900.0, cp_s, H_S_REF, tref_s),
            CondensedPhaseSpec("OX(L)", "liquid", 3000.0, cp_l, H_L_REF, tref_l))


@pytest.mark.fast
def test_equal_cp_and_tref_give_the_difference_of_the_reference_enthalpies():
    assert latent_heat(TRANSITION, _phases(1300.0, 1300.0, 298.15, 298.15)) == pytest.approx(1.0e6, rel=1.0e-12)


@pytest.mark.fast
def test_different_cp_adds_the_cp_difference_times_the_interval_from_tref():
    value = latent_heat(TRANSITION, _phases(1300.0, 1500.0, 298.15, 298.15))
    assert value == pytest.approx(DH_REF + (1500.0 - 1300.0) * (T_M - 298.15), rel=1.0e-12)


@pytest.mark.fast
def test_different_tref_adds_cp_times_the_difference_of_the_intervals():
    value = latent_heat(TRANSITION, _phases(1300.0, 1300.0, 298.15, 1000.0))
    assert value == pytest.approx(DH_REF + 1300.0 * ((T_M - 1000.0) - (T_M - 298.15)), rel=1.0e-12)


@pytest.mark.fast
def test_a_missing_cp_raises_state_recovery_error():
    with pytest.raises(StateRecoveryError, match="missing"):
        latent_heat(TRANSITION, _phases(None, 1500.0, 298.15, 298.15))
