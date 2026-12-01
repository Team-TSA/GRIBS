"""H-24 (ROADMAP 3-5): the present behaviour when a condensed species has a melting plateau that is not declared (a record, not a requirement).

The chemistry is the SYNTHETIC provider of test_energy_plateau_integration.py (assumed inputs, not data): one condensed species OX,
solid below T_m = 2000 K and liquid above, so the energy residual of the recovery jumps at T = 2000 K.  Recorded here:

* declared transition (the control): the run goes through the plateau and burns out;
* the solid and the liquid of one species in the phase table without the transition: rejected by the configuration check before any
  run (energy_validation.py:41 raises, :70 is the caller; ConfigurationError, exit code 2 by test_energy_exit_codes x12);
* only the solid in the phase table and no transition (passes the configuration check): the run stops inside the recovery,
  recovery.py:206 (_Solver.solve_from), NoRootOutsidePlateauError (exceptions.py:10, a StateRecoveryError, a GribsError), raised from
  the right-hand side of the integration (energy_integrator.py:88 recover -> recovery.py:284 recover_state).  Nothing wraps it on the
  way up (run_model_energy lets it out); the command line ends with code 4 (EnergyOutcome.write_and_report, as x12 for an error
  that is not a ConfigurationError or a ThermochemistryError).
The message carries T (to 10 significant digits) and no species name, no time, no p.  Which of these the user should be shown is not
decided here.  No assignment and no monkeypatch.
"""
import copy
import sys
from dataclasses import asdict
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gribs.config
import gribs.config.loader
import gribs.simulation.energy_integrator as ei
import gribs.simulation.energy_postprocess as ep
import test_energy_plateau_integration as P
from gribs.config import Config
from gribs.energy.exceptions import NoRootOutsidePlateauError, StateRecoveryError
from gribs.errors import ConfigurationError, GribsError

MESSAGE = ("the energy residual jumps at T = 2000 K, where no phase transition is declared (a transition needs "
           "T_m and the data of both phases in energy_model.condensed)")
SOLID = {"species": "OX(s)", "phase": "solid", "density_kg_m3": 3990.0}
LIQUID = {"species": "OX(L)", "phase": "liquid", "density_kg_m3": 3000.0}


def run(phases, transitions):
    energy = copy.deepcopy(P.ENERGY)
    if phases is not None:                       # None: the declared configuration of the plateau test, unchanged
        energy["condensed"] = {"volume": "neglected", "phases": phases, "transitions": []}
    c0 = gribs.config.loader.configuration_from_document(
        {**P.G1, "two_phase_model": {**P.G1["two_phase_model"], "mode": "homogeneous_equilibrium"}, "energy_model": energy}).config
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    c = sub(**{**asdict(c0), "rtol": 1.0e-8, "R_p": 0.0045, "t_max": 1.0, "blowdown": True, "blowdown_tmax": 0.3,
               "max_step_blow": 0.005})
    return ei.run_model_energy(c, ei.EnergyRunInputs(provider=P.PlateauProvider(), element_fractions=P.FRACTIONS))


@pytest.mark.integration
def test_h24_a_declared_transition_runs_through_the_plateau_and_burns_out():
    result = run(None, [])
    assert result["stop_burn"] == "burnout" and result["sol_blow"] is not None


@pytest.mark.fast
def test_h24_a_solid_and_a_liquid_of_one_species_without_the_transition_are_rejected_by_the_configuration_check():
    with pytest.raises(ConfigurationError) as info:
        run([SOLID, LIQUID], [])
    message = str(info.value)
    assert message.startswith("E_ENERGY_UNDECLARED_PHASE_TRANSITION: energy_model.condensed: the solid 'OX(s)' and the liquid "
                              "'OX(L)' of one species need exactly one declared transition, found 0. Rule: ")
    assert "'OX(s)'" in message and "'OX(L)'" in message                     # the species names are in the message
    assert "T = " not in message and " K" not in message and "2000" not in message   # no temperature; no time; no pressure


@pytest.mark.integration
def test_h24_an_undeclared_plateau_stops_the_run_in_the_recovery_with_a_message_that_has_T_only():
    with pytest.raises(NoRootOutsidePlateauError) as info:
        run([SOLID], [])
    error = info.value
    assert type(error) is NoRootOutsidePlateauError and isinstance(error, StateRecoveryError) and isinstance(error, GribsError)
    assert not isinstance(error, ConfigurationError)
    assert str(error) == MESSAGE
    assert "T = 2000 K" in str(error)                                        # contained: the temperature
    for absent in ("OX", "OX(s)", "OX(L)", "t = ", "time", " p = ", "Pa", "p ="):   # not contained: species, time, p
        assert absent not in str(error), absent
    assert error.__cause__ is None and error.__context__ is None             # nothing is chained to it


@pytest.mark.integration
def test_h24_the_command_line_outcome_of_the_stopped_run_is_exit_code_4(tmp_path, capsys):
    with pytest.raises(NoRootOutsidePlateauError) as info:
        run([SOLID], [])
    outcome = ep.EnergyOutcome(error=info.value)
    assert outcome.unexpected is False
    assert outcome.write_and_report(tmp_path / "unused", {}, {}) == 4
    err = capsys.readouterr().err
    assert "T = 2000 K" in err and "no phase transition is declared" in err
    assert "OX" not in err and "Traceback" not in err and not (tmp_path / "unused").exists()
