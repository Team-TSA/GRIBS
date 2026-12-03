"""ROADMAP 4: the split of the growth of the accepted steps, with NumericalPathSettings passed to run_model_energy.

The run is the one of test_energy_plateau_integration.py (G1, homogeneous_equilibrium, the synthetic PlateauProvider, FRACTIONS,
rtol 1e-8, blowdown), run three ways: (a) the default (no argument), (b) gate_band = 1e-6 (fewer exact judgements inside the band),
(c) gate_band = 1e3 (states with T_stag > T_m are sent to the numerical path, fewer switches to the closed form).
The gate (numerical_path.py:147-163) sends on_plateau always to the numerical path and T_stag <= T_m always to the closed form, so
gate_band alone never gives "closed form only" or "numerical path only".

The values are a record of the present behaviour of this clone, not a requirement.  They are not compared with the 262 -> 393 of
the reference tree (not reproducible in this clone, report 461).  Integers are compared with ==, reals with approx(rel=1e-9);
rel = |a - b| / |b| with b the recorded value.  Read from each run: the number of accepted steps (len(sol.t) - 1 per phase),
the number of right-hand-side evaluations (integration_budget["rhs_calls"], both phases), n_numeric, n_closed, n_switches,
n_kink and stats of NumericalPath.  No monkeypatch and no setattr.
"""
import dataclasses
from dataclasses import asdict

import pytest

import gribs.config.loader
import gribs.simulation.energy_integrator as ei
from gribs.config import Config
from gribs.energy.numerical_path import DEFAULT_SETTINGS
from test_energy_plateau_integration import FRACTIONS, G1, ENERGY, PlateauProvider

EXPECTED = {
    "default": {"steps_burn": 245, "steps_blow": 148, "rhs_calls": 948, "n_numeric": 898, "n_closed": 1168, "n_switches": 46,
                "n_kink": 68, "stats": {"throat_warm": 734, "throat_cold": 9, "exit_warm": 0, "exit_cold": 743, "exp_built": 743,
                                        "gate_exact": 100}},
    "gate_band_1e-6": {"steps_burn": 253, "steps_blow": 155, "rhs_calls": 994, "n_numeric": 897, "n_closed": 1229, "n_switches": 52,
                       "n_kink": 86, "stats": {"throat_warm": 631, "throat_cold": 16, "exit_warm": 0, "exit_cold": 647,
                                               "exp_built": 646, "gate_exact": 5}},
    "gate_band_1e3": {"steps_burn": 240, "steps_blow": 148, "rhs_calls": 928, "n_numeric": 780, "n_closed": 1212, "n_switches": 48,
                      "n_kink": 175, "stats": {"throat_warm": 532, "throat_cold": 483, "exit_warm": 0, "exit_cold": 1015,
                                               "exp_built": 1015, "gate_exact": 701}},
}   # all values are integers (compared with ==); no real-valued record is taken


def run_with(settings):
    c0 = gribs.config.loader.configuration_from_document(
        {**G1, "two_phase_model": {**G1["two_phase_model"], "mode": "homogeneous_equilibrium"}, "energy_model": ENERGY}).config
    sub = type("ConfigWithEnergy", (Config,), {"energy": c0.energy})
    c = sub(**{**asdict(c0), "rtol": 1.0e-8, "R_p": 0.0045, "t_max": 1.0, "blowdown": True, "blowdown_tmax": 0.3,
               "max_step_blow": 0.005})
    kw = {} if settings is None else {"numerical_path_settings": settings}
    run = ei.run_model_energy(c, ei.EnergyRunInputs(provider=PlateauProvider(), element_fractions=FRACTIONS), **kw)
    n = run["model"].numeric
    return {"steps_burn": run["sol_burn"].t.size - 1, "steps_blow": run["sol_blow"].t.size - 1,
            "rhs_calls": run["integration_budget"]["rhs_calls"], "n_numeric": n.n_numeric, "n_closed": n.n_closed,
            "n_switches": n.n_switches, "n_kink": n.n_kink, "stats": dict(n.stats)}


CASES = {"default": None,
         "gate_band_1e-6": dataclasses.replace(DEFAULT_SETTINGS, gate_band=1.0e-6),
         "gate_band_1e3": dataclasses.replace(DEFAULT_SETTINGS, gate_band=1.0e3)}


@pytest.mark.integration
@pytest.mark.parametrize("name", list(CASES))
def test_step_growth_split_records(name):
    got = run_with(CASES[name])
    assert got == EXPECTED.get(name), repr(got)


@pytest.mark.integration
def test_settings_argument_none_equals_default_settings():
    assert run_with(None) == run_with(DEFAULT_SETTINGS)
