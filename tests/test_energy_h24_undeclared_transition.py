"""H-24 (ROADMAP item 5): what the user is shown when the energy recovery stops at a phase transition that is not declared.

Pins the CURRENT behaviour only (nothing is changed by this file).  Synthetic provider, no CEA.

Where it stops: gribs/energy/recovery.py, _Solver.solve_from, the raise after the loop over `self.cond.transitions`
(recovery.py:206-208): the energy residual jumps at the root T and no declared transition has T_m within 1e-6 relative of T.
The exception type is NoRootOutsidePlateauError (a StateRecoveryError, a GribsError; exceptions.py:10).  The message is
    "the energy residual jumps at T = <T:.10g> K, where no phase transition is declared (a transition needs T_m and the data of
     both phases in energy_model.condensed)".
Contents of the message today:
  - exception type: NoRootOutsidePlateauError                                     (pinned below)
  - T of the stop (.10g, K): included                                             (pinned below)
  - species name: not included                                                    (pinned below, test_h24_b2)
  - p: not included                                                               (pinned below, test_h24_b2)
  - time t: not included (the recovery has no time argument; gribs/simulation/energy_integrator.py
    does not wrap the exception)                                                  (pinned below, test_h24_b2)
The command line (EnergyOutcome.write_and_report, energy_postprocess.py:167) prints
"Simulation failed: NoRootOutsidePlateauError: <message>" to stderr and returns EXIT_CODE_SIMULATION = 4  (pinned below).
The absences are recorded values of today's behaviour, not a requirement; adding them later is a decision of the people and
would change test_h24_b2 and the full-text assert of test_h24_c.
"""
import dataclasses
import re

import pytest

from gribs.constants import R_UNIVERSAL
from gribs.energy.config_model import CondensedData, CondensedPhaseSpec, RecoverySettings
from gribs.energy.exceptions import NoRootOutsidePlateauError, StateRecoveryError
from gribs.energy.provider import TPState
from gribs.energy.recovery import recover_state
from gribs.errors import GribsError
from gribs.simulation.energy_postprocess import EXIT_CODE_SIMULATION, EnergyOutcome

RU, M = R_UNIVERSAL, 1.0
B_E = {"X": M}
T_JUMP = 2327.0
SOLID = CondensedPhaseSpec("OX(s)", "solid", 3990.0, 1300.0, -1.6e7, 298.15)
LIQUID = CondensedPhaseSpec("OX(L)", "liquid", 3000.0, 1300.0, -1.5e7, 298.15)
NO_TRANSITION = CondensedData("neglected", (SOLID, LIQUID), ())
RECOVERY = RecoverySettings(phase_fraction_tolerance=1.0e-6, root_tolerance=1.0e-10, plateau_edge_tolerance=1.0e-6)
YG, MG, CV_G, U_G0 = 0.6, 28.0, 900.0, -3.0e6
V_FREE = M * (YG / MG) * RU * T_JUMP / 3.0e6


def _h(phase, T):
    return phase.enthalpy_reference_J_kg + phase.cp_J_kgK * (T - phase.reference_temperature_K)


@dataclasses.dataclass(frozen=True)
class Melting:
    """Ideal gas plus one condensed species that is solid below T_JUMP and liquid above (a jump of the energy at T_JUMP)."""

    def tp(self, T, p, B_e):
        phase = LIQUID if T > T_JUMP else SOLID
        yc = 1.0 - YG
        u = YG * (U_G0 + CV_G * (T - 300.0)) + yc * _h(phase, T)
        return TPState(u_J_per_kg=u, n_gas_per_kg=YG / MG, Yg=YG, condensed_mass_fraction={phase.species: yc})


def _centre_energy():
    from gribs.energy import recovery
    s = recovery._Solver(0.0, V_FREE, B_E, Melting(), NO_TRANSITION, RECOVERY)
    return 0.5 * (s.residual(T_JUMP * (1 - 1e-6)) + s.residual(T_JUMP * (1 + 1e-6)))


def _stop():
    with pytest.raises(NoRootOutsidePlateauError) as info:
        recover_state(_centre_energy(), V_FREE, B_E, Melting(), NO_TRANSITION, RECOVERY,
                      T_search_K=(300.0, 6000.0), starts_K=(600.0, 1500.0, 3500.0, 5000.0))
    return info.value


@pytest.mark.fast
def test_h24_a_the_stop_is_a_NoRootOutsidePlateauError_of_the_error_hierarchy():
    exc = _stop()
    assert type(exc) is NoRootOutsidePlateauError
    assert isinstance(exc, StateRecoveryError) and isinstance(exc, GribsError)


@pytest.mark.fast
def test_h24_b_the_message_names_the_undeclared_state_and_contains_T():
    msg = str(_stop())
    assert "no phase transition is declared" in msg
    assert "energy_model.condensed" in msg
    m = re.search(r"jumps at T = (\S+) K", msg)
    assert m is not None
    assert float(m.group(1)) == pytest.approx(T_JUMP, rel=1e-6)


@pytest.mark.fast
def test_h24_b2_the_message_does_not_contain_species_name_p_or_time():
    msg = str(_stop())
    for name in ("OX(s)", "OX(L)", "OX"):
        assert name not in msg
    assert not re.search(r"\bp\s*=", msg) and "Pa" not in msg
    assert not re.search(r"\bt\s*=", msg) and " s" not in msg.replace(" simulation", "")
    # the only number in the message is T
    assert len(re.findall(r"\d+\.?\d*", msg)) == 1


@pytest.mark.fast
def test_h24_c_the_command_line_prints_type_and_message_and_returns_code_4(capsys, tmp_path):
    exc = _stop()
    code = EnergyOutcome(error=exc).write_and_report(tmp_path, {}, {})
    assert code == EXIT_CODE_SIMULATION == 4
    err = capsys.readouterr().err
    assert err == f"Simulation failed: NoRootOutsidePlateauError: {exc}\n"
