"""H-25 remainder (1) (ROADMAP item 1): gribs.run_simulation with the real CEA provider, the chamber starting on the melting plateau.

The values below are RECORDED values of what the code returns on 2026-12-01 (CEA 3.3.4 bundled thermo.lib); the test pins them at relative
1e-6, only records them and does not judge whether they are correct.  No behaviour is changed.

Input: the g5 energy case of write_g5_energy_case(with_transition=True) (tests/test_energy_cea_tp.py: AL2O3(a) -> AL2O3(L) declared at
T_m = 2327 K, assumed condensed-phase data), with initial_fill.temperature_K = 2327 K (the TP fill state is on the plateau, the same
declared T_m), recovery.start_temperatures_K = [2327], solver.burning_time_limit_s = 1e-5 (13 history rows; about 35 s per run),
other settings as in the case file, DEFAULT_SETTINGS of the numerical path.  The history temperature is 2327 K in the first rows (the
chamber stays on the plateau).
Recorded: the run completes (run_passed True, no exception); the evaluation counters of the dispatcher read through the public
summary["energy_model"]["provenance"] (numerical_path_evaluations 64, closed_form_evaluations 5, numerical_path_switches 1,
throat_kink_evaluations 0); the first 4 rows of p, T, thrust and mdot_out.  The nozzle regime is not a column of the public history or
summary, so it is not recorded here (the regime of the numerical path at a chosen plateau chamber is pinned in test_energy_h25_plateau_cea.py).
Without the official cea package the module is skipped.
"""
import json

import pytest

import gribs

cea = pytest.importorskip("cea")

from test_energy_cea_tp import write_g5_energy_case  # noqa: E402

TOL = 1.0e-6
T_M = 2327.0

RECORD = dict(
    n_rows=13,
    time_s=[0.0, 1.0294775981173363e-08, 2.0589551962346726e-08, 4.117910392469345e-08],
    pressure_Pa=[2000000.0000004647, 1999977.4310908448, 1999954.8627829365, 1999909.728483359],
    temperature_K=[2327.0, 2327.0, 2327.0, 2327.0],
    thrust_N=[67.2430290184366, 67.28282431114113, 67.28202776464803, 67.28043469087342],
    mdot_out_kg_s=[0.04404362320135213, 0.04410176291013705, 0.04410110635069445, 0.04409979326391474],
)
COUNTERS = dict(numerical_path_evaluations=64, closed_form_evaluations=5, numerical_path_switches=1, throat_kink_evaluations=0)


@pytest.mark.integration
def test_h25_run_simulation_from_the_plateau_with_cea(tmp_path):
    """Recorded 2026-12-01: run_simulation from a chamber at T_m with the CEA provider completes; the numerical path is used for 64
    evaluations and the closed form for 5 (1 switch); the first rows are the recorded values.  Whether they are correct is not decided."""
    path = write_g5_energy_case(tmp_path, with_transition=True)
    doc = json.loads(path.read_text(encoding="utf-8"))
    doc["energy_model"]["initial_fill"]["temperature_K"] = T_M
    doc["energy_model"]["recovery"]["start_temperatures_K"] = [T_M]
    doc["solver"]["burning_time_limit_s"] = 1.0e-5
    path.write_text(json.dumps(doc), encoding="utf-8")
    res = gribs.run_simulation(path)
    assert res.run_passed is True
    prov = res.summary["energy_model"]["provenance"]
    assert {k: prov[k] for k in COUNTERS} == COUNTERS
    h = res.history
    assert len(h["time_s"]) == RECORD["n_rows"]
    for key in ("time_s", "pressure_Pa", "temperature_K", "thrust_N", "mdot_out_kg_s"):
        assert h[key][:4].tolist() == pytest.approx(RECORD[key], rel=TOL), key
