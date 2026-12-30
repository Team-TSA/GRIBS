"""H-24 (ROADMAP item 5): what the user is shown when the energy recovery stops at a phase transition that is not declared.

Synthetic provider, no CEA.

Where it stops: gribs/energy/recovery.py, _Solver.solve_from, the raise after the loop over `self.cond.transitions`: the energy
residual jumps at the root T and no declared transition has T_m within 1e-6 relative of T.
The exception type is NoRootOutsidePlateauError (a StateRecoveryError, a GribsError).  The message is
    "the energy residual jumps at T = <T:.10g> K, where no phase transition is declared (a transition needs T_m and the data of
     both phases in energy_model.condensed); below the jump: <side>; above the jump: <side>"
with <side> = "condensed species <names | none>, p = <p:.10g> Pa" at T (1 -+ d), or "not available" when that evaluation raises a
GribsError.  gribs/simulation/energy_integrator.py (_EnergyModel.terms with a t) appends "; evaluation time t = <t:.10g> s".
The command line (EnergyOutcome.write_and_report) prints "Simulation failed: NoRootOutsidePlateauError: <message>" to stderr and
returns EXIT_CODE_SIMULATION = 4.

Tests h24_d..h24_f: the same stop reached through run_model_energy with the synthetic provider of
test_energy_plateau_integration.py (T_m = 2000 K) and a phase table of the solid only (the configuration check passes it).  A
phase table with the solid and the liquid of one species and no transition does not reach the recovery: energy_validation.py
raises ConfigurationError (exit code 2) with the species names in the message and no T, t or p.  The declared configuration burns
out (the control).
"""
import copy
import dataclasses
import re
import sys
from dataclasses import asdict
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gribs.config
import gribs.config.loader
import gribs.simulation.energy_integrator as ei
import test_energy_plateau_integration as P
from gribs.config import Config
from gribs.constants import R_UNIVERSAL
from gribs.energy.config_model import CondensedData, CondensedPhaseSpec, RecoverySettings
from gribs.energy.exceptions import NoRootOutsidePlateauError, StateRecoveryError
from gribs.energy.provider import TPState
from gribs.energy.recovery import recover_state
from gribs.errors import ConfigurationError, GribsError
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
SIDES = re.compile(r"; below the jump: condensed species (.+?), p = (\S+) Pa; above the jump: condensed species (.+?), p = (\S+) Pa")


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


class Recording(Melting):
    """Melting that keeps every T it is asked for."""

    def __init__(self):
        object.__setattr__(self, "seen", [])

    def tp(self, T, p, B_e):
        self.seen.append(T)
        return super().tp(T, p, B_e)


class FailingAt(Melting):
    """Melting that raises a GribsError subclass at exactly the given temperatures."""

    def __init__(self, temperatures):
        object.__setattr__(self, "temperatures", tuple(temperatures))

    def tp(self, T, p, B_e):
        if T in self.temperatures:
            raise StateRecoveryError("synthetic failure")
        return super().tp(T, p, B_e)


def _centre_energy():
    from gribs.energy import recovery
    s = recovery._Solver(0.0, V_FREE, B_E, Melting(), NO_TRANSITION, RECOVERY)
    return 0.5 * (s.residual(T_JUMP * (1 - 1e-6)) + s.residual(T_JUMP * (1 + 1e-6)))


def _stop(provider=None):
    with pytest.raises(NoRootOutsidePlateauError) as info:
        recover_state(_centre_energy(), V_FREE, B_E, Melting() if provider is None else provider, NO_TRANSITION, RECOVERY,
                      T_search_K=(300.0, 6000.0), starts_K=(600.0, 1500.0, 3500.0, 5000.0))
    return info.value


def _side_temperatures():
    """The two temperatures of the message evaluations: the last two distinct T the provider is asked for."""
    provider = Recording()
    _stop(provider)
    distinct = list(dict.fromkeys(reversed(provider.seen)))
    above, below = distinct[0], distinct[1]
    assert below < T_JUMP < above
    return below, above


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
def test_h24_b2_the_message_contains_the_species_and_p_of_both_sides_and_no_time():
    msg = str(_stop())
    m = SIDES.search(msg)
    assert m is not None
    assert (m.group(1), m.group(3)) == ("OX(s)", "OX(L)")
    for value in (m.group(2), m.group(4)):                                    # p = M n R_u T / V_free = 3.0e6 Pa at T_JUMP
        assert float(value) == pytest.approx(3.0e6, rel=1e-6)
    assert float(m.group(2)) < float(m.group(4))
    assert "evaluation time" not in msg


@pytest.mark.fast
def test_h24_b3_a_side_whose_evaluation_fails_is_not_available_and_the_stop_is_kept():
    below, above = _side_temperatures()
    for temperatures, expected in (((below,), ("not available", "condensed species OX(L)")),
                                   ((above,), ("condensed species OX(s)", "not available")),
                                   ((below, above), ("not available", "not available"))):
        exc = _stop(FailingAt(temperatures))
        assert type(exc) is NoRootOutsidePlateauError
        assert exc.__cause__ is None and exc.__context__ is None
        low, high = str(exc).split("; below the jump: ")[1].split("; above the jump: ")
        assert low.startswith(expected[0]) and high.startswith(expected[1])


@pytest.mark.fast
def test_h24_c_the_command_line_prints_type_and_message_and_returns_code_4(capsys, tmp_path):
    exc = _stop()
    code = EnergyOutcome(error=exc).write_and_report(tmp_path, {}, {})
    assert code == EXIT_CODE_SIMULATION == 4
    err = capsys.readouterr().err
    assert err == f"Simulation failed: NoRootOutsidePlateauError: {exc}\n"


# ---- the same stop through run_model_energy, the configuration check and the declared control ---------------------------------

MESSAGE_2000 = ("the energy residual jumps at T = 2000 K, where no phase transition is declared (a transition needs "
                "T_m and the data of both phases in energy_model.condensed)")
SOLID_ONLY = {"species": "OX(s)", "phase": "solid", "density_kg_m3": 3990.0}
LIQUID_ONLY = {"species": "OX(L)", "phase": "liquid", "density_kg_m3": 3000.0}


def _run(phases):
    """phases None: the declared configuration of the plateau test; else a phase table without any transition."""
    energy = copy.deepcopy(P.ENERGY)
    if phases is not None:
        energy["condensed"] = {"volume": "neglected", "phases": phases, "transitions": []}
    c0 = gribs.config.loader.configuration_from_document(
        {**P.G1, "two_phase_model": {**P.G1["two_phase_model"], "mode": "homogeneous_equilibrium"}, "energy_model": energy}).config
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    c = sub(**{**asdict(c0), "rtol": 1.0e-8, "R_p": 0.0045, "t_max": 1.0, "blowdown": True, "blowdown_tmax": 0.3,
               "max_step_blow": 0.005})
    return ei.run_model_energy(c, ei.EnergyRunInputs(provider=P.PlateauProvider(), element_fractions=P.FRACTIONS))


@pytest.mark.integration
def test_h24_d_a_declared_transition_runs_through_the_plateau_and_burns_out():
    result = _run(None)
    assert result["stop_burn"] == "burnout" and result["sol_blow"] is not None


@pytest.mark.fast
def test_h24_e_a_solid_and_a_liquid_of_one_species_without_the_transition_stop_at_the_configuration_check():
    with pytest.raises(ConfigurationError) as info:
        _run([SOLID_ONLY, LIQUID_ONLY])
    message = str(info.value)
    assert message.startswith("E_ENERGY_UNDECLARED_PHASE_TRANSITION: energy_model.condensed: the solid 'OX(s)' and the liquid "
                              "'OX(L)' of one species need exactly one declared transition, found 0. Rule: ")
    assert "'OX(s)'" in message and "'OX(L)'" in message                      # contained: the species names
    assert "T = " not in message and " K" not in message and "2000" not in message and "Pa" not in message   # no T, no p


@pytest.mark.integration
def test_h24_f_an_undeclared_plateau_stops_run_model_energy_with_species_p_and_time_in_the_message():
    with pytest.raises(NoRootOutsidePlateauError) as info:
        _run([SOLID_ONLY])
    error = info.value
    assert type(error) is NoRootOutsidePlateauError
    message = str(error)
    assert message.startswith(MESSAGE_2000 + "; below the jump: ")
    m = SIDES.search(message)
    assert m is not None and (m.group(1), m.group(3)) == ("OX(s)", "OX(L)")
    time = re.search(r"; evaluation time t = (\S+) s$", message)
    assert time is not None and float(time.group(1)) > 0.0
    cause = error.__cause__                                                   # the stop of the recovery, without the time
    assert type(cause) is NoRootOutsidePlateauError
    assert message == f"{cause}; evaluation time t = {time.group(1)} s"
