"""ROADMAP 4: the split of the growth of the accepted steps, with NumericalPathSettings passed to run_model_energy.

The run is the one of test_energy_plateau_integration.py (G1, homogeneous_equilibrium, the synthetic PlateauProvider, FRACTIONS,
rtol 1e-8, blowdown), run three ways: (a) the default (no argument), (b) gate_band = 1e-6 (fewer exact judgements inside the band),
(c) gate_band = 1e3 (every state with T_stag > T_m that is not on_plateau goes to the exact judgement inside the band, gate_exact,
numerical_path.py:189-205; there the numerical path or the closed form is decided; however, a state whose closed-form exit pressure does not satisfy
0 < pe < p_stag gets the closed form at numerical_path.py:196-197, before the band is judged).  Five more runs change one item of
NumericalPathSettings from the default: continuation=False, bracket_width 0.02 and 0.1, p_floor_ratio 1e-4, T_ladder_K without 500 K.
The numbers are listed in EXPECTED; the cause of a difference is not judged here.
The gate (numerical_path.py:147-163) sends on_plateau always to the numerical path and T_stag <= T_m always to the closed form, so
gate_band alone never gives "closed form only" or "numerical path only".

The values are a record of the present behaviour of this clone, not a requirement.  They are not compared with the 262 -> 393 of
the reference tree (not reproducible in this clone, report 461).  Integers are compared with ==; there is no real-valued record now.  Read from each run: the number of accepted steps (len(sol.t) - 1 per phase),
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
    "continuation_false": {"steps_burn": 274, "steps_blow": 161, "rhs_calls": 1071, "n_numeric": 1061, "n_closed": 1217,
                           "n_switches": 42, "n_kink": 61, "stats": {"throat_warm": 0, "throat_cold": 850, "exit_warm": 0,
                                                                     "exit_cold": 850, "exp_built": 850, "gate_exact": 99}},
    "bracket_width_0.02": {"steps_burn": 249, "steps_blow": 148, "rhs_calls": 941, "n_numeric": 879, "n_closed": 1180,
                           "n_switches": 46, "n_kink": 68, "stats": {"throat_warm": 721, "throat_cold": 13, "exit_warm": 0,
                                                                     "exit_cold": 734, "exp_built": 734, "gate_exact": 106}},
    "bracket_width_0.1": {"steps_burn": 240, "steps_blow": 148, "rhs_calls": 921, "n_numeric": 834, "n_closed": 1171,
                          "n_switches": 48, "n_kink": 69, "stats": {"throat_warm": 691, "throat_cold": 12, "exit_warm": 0,
                                                                    "exit_cold": 703, "exp_built": 703, "gate_exact": 106}},
    "p_floor_ratio_1e-4": {"steps_burn": 249, "steps_blow": 148, "rhs_calls": 952, "n_numeric": 894, "n_closed": 1185,
                           "n_switches": 44, "n_kink": 74, "stats": {"throat_warm": 731, "throat_cold": 12, "exit_warm": 0,
                                                                     "exit_cold": 743, "exp_built": 743, "gate_exact": 103}},
    "T_ladder_800_up": {"steps_burn": 256, "steps_blow": 148, "rhs_calls": 967, "n_numeric": 892, "n_closed": 1219,
                        "n_switches": 50, "n_kink": 101, "stats": {"throat_warm": 729, "throat_cold": 11, "exit_warm": 0,
                                                                   "exit_cold": 740, "exp_built": 740, "gate_exact": 102}},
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
         "gate_band_1e3": dataclasses.replace(DEFAULT_SETTINGS, gate_band=1.0e3),
         "continuation_false": dataclasses.replace(DEFAULT_SETTINGS, continuation=False),
         "bracket_width_0.02": dataclasses.replace(DEFAULT_SETTINGS, bracket_width=0.02),
         "bracket_width_0.1": dataclasses.replace(DEFAULT_SETTINGS, bracket_width=0.1),
         "p_floor_ratio_1e-4": dataclasses.replace(DEFAULT_SETTINGS, p_floor_ratio=1.0e-4),
         "T_ladder_800_up": dataclasses.replace(DEFAULT_SETTINGS, T_ladder_K=(800.0, 1000.0, 1200.0, 1500.0, 1800.0))}


@pytest.mark.integration
@pytest.mark.parametrize("name", list(CASES))
def test_step_growth_split_records(name):
    try:
        got = run_with(CASES[name])
    except Exception as e:
        got = {"error": type(e).__name__, "msg": str(e)[:120]}
    assert got == EXPECTED.get(name), repr(got)


@pytest.mark.integration
def test_settings_argument_none_equals_default_settings():
    assert run_with(None) == run_with(DEFAULT_SETTINGS)
