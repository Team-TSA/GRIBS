"""H-25 (report 895, run r1017, section 5 Q2): run_simulation (the run entry) with the CEA provider for the golden g5 propellant at
eps = 100, p_a = 101325 Pa, T_fill = 3000 K, p_c = 5 MPa raises StateRecoveryError.  The message carries 'throat: single_phase_high',
'exit: not_found' and 'the supersonic branch does not reach the area ratio on the grid'.

Recorded values only; no judgement of the model is made here.  Inputs follow runs/r1017.../tools/common1017.py (build_q2_doc): golden g5
with the energy_model of tests/test_energy_cea_tp.py write_g5_energy_case (with_transition=True), nozzle.expansion_ratio = 100, flow
separation off, initial chamber pressure 5e6 Pa, burning_time_limit 2e-4 s, maximum_burning_step 5e-5 s, blowdown off, CEA cache off.
Skipped when the cea package or its bundled database cannot be opened.  The GRIBS module variables are not modified.
"""
import copy
import json
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
GOLDEN = REPO / "cases" / "golden" / "g5_high_condensed_ap_al.json"
SOLID = {"species": "AL2O3(a)", "phase": "solid", "density_kg_m3": 3990.0, "cp_J_kgK": 1300.0,
         "enthalpy_reference_J_kg": -1.6e7, "reference_temperature_K": 298.15}
LIQUID = {"species": "AL2O3(L)", "phase": "liquid", "density_kg_m3": 3000.0, "cp_J_kgK": 1300.0,
          "enthalpy_reference_J_kg": -1.5e7, "reference_temperature_K": 298.15}
P_C = 5.0e6


def _doc(out_dir):
    doc = copy.deepcopy(json.loads(GOLDEN.read_text(encoding="utf-8")))
    doc["output"]["directory"] = out_dir
    doc["nozzle"]["expansion_ratio"] = 100.0
    doc["nozzle"]["flow_separation"]["enabled"] = False
    doc["environment"]["initial_chamber_pressure_Pa"] = P_C
    doc["solver"].update(burning_time_limit_s=2.0e-4, maximum_burning_step_s=5.0e-5)
    doc["solver"]["blowdown"]["enabled"] = False
    doc["two_phase_model"]["mode"] = "homogeneous_equilibrium"
    doc["energy_model"] = {
        "initial_fill": {"temperature_K": 3000.0, "composition": "main_propellant_products", "element_tolerance": 1.0e-6},
        "wall": {"adiabatic": True},
        "burn_surface": {"form": "a", "grain_far_temperature_K": 293.0,
                         "solid_enthalpy": {"reference_J_kg": -1.4e6, "reference_temperature_K": 293.0, "cp_J_kgK": 1300.0}},
        "condensed": {"volume": "neglected", "latent_heat_check_tolerance_rel": 0.5,
                      "transitions": [{"solid_species": "AL2O3(a)", "liquid_species": "AL2O3(L)", "melting_temperature_K": 2327.0}],
                      "phases": [dict(SOLID), dict(LIQUID)]},
        "recovery": {"phase_fraction_tolerance": 1.0e-6, "root_tolerance": 1.0e-10, "plateau_edge_tolerance": 1.0e-6,
                     "temperature_search_K": [500.0, 5000.0], "start_temperatures_K": [3000.0]},
        "propellant_formulas": {"NH4CLO4(I)": {"N": 1, "H": 4, "Cl": 1, "O": 4}, "AL(cr)": {"Al": 1},
                                "C4H6,butadiene": {"C": 4, "H": 6}},
    }
    th = doc.setdefault("thermochemistry", {})
    if not isinstance(th.get("cea_python"), dict):
        th["cea_python"] = {}
    th["cea_python"]["cache_enabled"] = False
    return doc


@pytest.fixture(scope="module")
def cea_available():
    pytest.importorskip("cea")
    import gribs.thermo as thermo
    try:
        cea = thermo.import_official_cea_module()
        thermo.pin_bundled_cea_database(cea, False)
    except Exception as exc:  # the package or the database is not available in this environment
        pytest.skip(f"CEA not readable: {exc!r}")


def test_run_entry_eps_100_not_found_raises_state_recovery_error(cea_available, tmp_path):
    import gribs.config
    import gribs.config.loader as loader
    from gribs.api import run_simulation
    from gribs.energy.exceptions import StateRecoveryError

    cfg_path = tmp_path / "cfg_q2.json"
    cfg_path.write_text(json.dumps(_doc(str(tmp_path / "run"))), encoding="utf-8")
    cfg = loader.load_json_configuration(cfg_path).config
    gribs.config.validate(cfg)

    with pytest.raises(StateRecoveryError) as info:
        run_simulation(str(cfg_path))
    message = str(info.value)
    assert "throat: single_phase_high" in message
    assert "exit: not_found" in message
    assert "the supersonic branch does not reach the area ratio on the grid" in message
