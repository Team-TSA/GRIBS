"""H-25 remainder (1) (report 890, run r1013, section 5 Q1): run_simulation (the run entry) passed with the CEA provider for the
report 882 states w_Al 0.068 (on_plateau), 0.072 (edge_kink) and 0.076 (edge_kink; report 890 section 5 Q3) at p_c = 1 MPa, eps = 4, p_a = 101325 Pa.

Recorded values only; no judgement of the model is made here.  Inputs follow runs/r1013.../tools/lib1013.py (build_doc): golden g5 with the
reactants NH4CLO4(I) / AL(cr) / C4H6,butadiene (w_Al given, binder : oxidizer = 1.5 * 14/68), the initial fill at the CEA HP temperature
(recorded), R_t0 from the report (mass balance with c* of report 882), burning_time_limit 2e-4 s, blowdown off, flow separation off.
The t = 0 row is rebuilt from the run history with the product parts (recover_state, NumericalPath.nozzle), as in lib1013.read_rows.
Skipped when the cea package or its bundled database cannot be opened.  The GRIBS module variables are not modified.
Not included now: the report 900 w_Al 0.072 rows 16 and 17 pin (past 2e-4 s). 6f1b997 was reverted by 570f2ae, and its re-add 0cc0f82
was reverted by 94ce14e after CI run 50634836488 failed; the cause of that failure has not been confirmed (log body not read; reports 907, 908).
"""
import copy
import json
import math
from decimal import Context, Decimal
from pathlib import Path
from types import SimpleNamespace

import pytest

REPO = Path(__file__).resolve().parents[1]
GOLDEN = REPO / "cases" / "golden" / "g5_high_condensed_ap_al.json"
NAMES = ["NH4CLO4(I)", "AL(cr)", "C4H6,butadiene"]
KINK_CODE = "W_ENERGY_THROAT_AT_PLATEAU_ENTRY"
SOLID = {"species": "AL2O3(a)", "phase": "solid", "density_kg_m3": 3990.0, "cp_J_kgK": 1300.0,
         "enthalpy_reference_J_kg": -1.6e7, "reference_temperature_K": 298.15}
LIQUID = {"species": "AL2O3(L)", "phase": "liquid", "density_kg_m3": 3000.0, "cp_J_kgK": 1300.0,
          "enthalpy_reference_J_kg": -1.5e7, "reference_temperature_K": 298.15}

# w_Al: (T_fill [K] = CEA HP T, R_t0 [m], t=0 p_t [Pa], throat_class, throat_position, kink warning, provenance)
#   (report 890 section 5 Q1; runs/r1013_auto_auto-20261220-28/out/q1/run_<w>.json, rows_<w>.json, row index 0)
RECORDED = {
    "0.068": (2527.3917995938823, 0.0027391580805696957, 619407.492477, "inside_plateau", "on_plateau", False,
              {"numerical_path_evaluations": 65, "closed_form_evaluations": 0, "numerical_path_switches": 0,
               "throat_kink_evaluations": 0}),
    "0.072": (2547.922796853901, 0.0027349514575411237, 594615.452583, "kink_at_plateau_entry", "edge_kink", True,
              {"numerical_path_evaluations": 62, "closed_form_evaluations": 0, "numerical_path_switches": 0,
               "throat_kink_evaluations": 62}),
    # report 890 section 5 Q3; runs/r1013_auto_auto-20261220-28/out/q3/run_0.076.json, summary_Q3.json (row_t0, index 0)
    "0.076": (2568.0613581892712, 0.002737329011078411, 564894.975062, "kink_at_plateau_entry", "edge_kink", True,
              {"numerical_path_evaluations": 55, "closed_form_evaluations": 0, "numerical_path_switches": 0,
               "throat_kink_evaluations": 55}),
}


def _composition(w_str):
    c = Context(prec=40)
    w = Decimal(w_str)
    ratio = c.divide(c.multiply(Decimal("1.5"), Decimal(14)), Decimal(68))
    ox = c.divide(c.subtract(Decimal(1), w), c.add(Decimal(1), ratio))
    return [float(c.multiply(ox, 100)), float(c.multiply(w, 100)), float(c.multiply(c.multiply(ratio, ox), 100))]


def _doc(w_str, T_fill, R_t0, out_dir):
    doc = copy.deepcopy(json.loads(GOLDEN.read_text(encoding="utf-8")))
    dens = {r["name"]: r["density_kg_m3"] for r in doc["propellant"]["reactants"]}
    doc["propellant"]["reactants"] = [{"name": n, "wt_percent": float(w), "temperature_K": 298.15, "density_kg_m3": dens[n]}
                                      for n, w in zip(NAMES, _composition(w_str))]
    doc["nozzle"].update(initial_throat_radius_m=R_t0, expansion_ratio=4.0, discharge_coefficient=1.0, thrust_efficiency=1.0)
    doc["nozzle"]["flow_separation"]["enabled"] = False
    doc["environment"] = {"ambient_pressure_Pa": 101325.0, "initial_chamber_pressure_Pa": 1.0e6}
    doc["solver"]["burning_time_limit_s"] = 2.0e-4
    doc["solver"]["maximum_burning_step_s"] = 5.0e-5
    doc["solver"]["blowdown"]["enabled"] = False
    doc["output"]["directory"] = out_dir
    doc["two_phase_model"]["mode"] = "homogeneous_equilibrium"
    doc["energy_model"] = {
        "initial_fill": {"temperature_K": T_fill, "composition": "main_propellant_products", "element_tolerance": 1.0e-6},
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
    return doc


def _find(obj, key):
    if isinstance(obj, dict):
        if key in obj:
            return obj[key]
        for v in obj.values():
            r = _find(v, key)
            if r is not None:
                return r
    elif isinstance(obj, list):
        for v in obj:
            r = _find(v, key)
            if r is not None:
                return r
    return None


@pytest.fixture(scope="module")
def cea_available():
    pytest.importorskip("cea")
    import gribs.thermo as thermo
    try:
        cea = thermo.import_official_cea_module()
        thermo.pin_bundled_cea_database(cea, False)
    except Exception as exc:  # the package or the database is not available in this environment
        pytest.skip(f"CEA not readable: {exc!r}")


def _t0_row(cfg, history):
    """Row index 0 rebuilt with the product parts (lib1013.read_rows)."""
    from gribs.constants import R_UNIVERSAL
    from gribs.energy.numerical_path import DEFAULT_SETTINGS, NumericalPath
    from gribs.energy.recovery import recover_state
    from gribs.energy.wiring import build_energy_inputs

    inputs = build_energy_inputs(cfg)
    M, E, V = float(history["mass_kg"][0]), float(history["total_energy_J"][0]), float(history["free_volume_m3"][0])
    Rt = max(float(history["throat_radius_m"][0]), 1.0e-9)
    B_e = {k: M * v for k, v in inputs.element_fractions.items()}
    rs = cfg.energy.recovery_search
    rec = recover_state(E, V, B_e, inputs.provider, cfg.energy.condensed, cfg.energy.recovery,
                        T_search_K=rs.temperature_search_K, starts_K=rs.start_temperatures_K)
    path = NumericalPath(cfg, SimpleNamespace(provider=inputs.provider), DEFAULT_SETTINGS)
    R_eff = R_UNIVERSAL * rec.n_gas_kmol / rec.m_total_kg
    At = math.pi * Rt * Rt
    Ae = cfg.eps_nozzle * math.pi * cfg.R_t0 ** 2
    path.nozzle(rec=rec, p_stag=rec.p_Pa, T_stag=rec.T_K, R_eff=R_eff, gamma_s=rec.gamma_s, Yg=rec.Yg, At=At, Ae=Ae, c=cfg,
                B_e=B_e, key=(M, E, V))
    last = path.last
    exp = path._exp
    # lib1013.throat_position
    if last.throat_class == "kink_at_plateau_entry":
        position = "edge_kink"
    elif last.throat_class == "inside_plateau":
        position = "on_plateau"
    elif exp.plateau == "present" and last.p_t in (exp.p_high, exp.p_low):
        position = "edge_kink"
    else:
        position = "outside_plateau"
    return {"numeric": path.n_numeric == 1, "throat_class": last.throat_class, "throat_position": position,
            "exit_class": last.exit_class, "p_t": last.p_t, "plateau_present": exp.plateau == "present",
            "gate_reason": last.gate_reason, "gate_x": last.gate_x, "p_c": rec.p_Pa, "T_c": rec.T_K}


@pytest.mark.parametrize("w_str", ["0.068", "0.072", "0.076"])
def test_run_entry_throat_row(cea_available, tmp_path, w_str):
    import gribs.config
    import gribs.config.loader as loader
    from gribs.api import run_simulation

    T_fill, R_t0, p_t_rec, cls_rec, pos_rec, kink_rec, prov_rec = RECORDED[w_str]
    cfg_path = tmp_path / f"cfg_{w_str}.json"
    cfg_path.write_text(json.dumps(_doc(w_str, T_fill, R_t0, str(tmp_path / "run"))), encoding="utf-8")
    cfg = loader.load_json_configuration(cfg_path).config
    gribs.config.validate(cfg)
    assert cfg.p_a >= cfg.p_fit_min

    result = run_simulation(str(cfg_path))
    summary = result.summary
    for key, want in prov_rec.items():
        assert _find(summary, key) == want, key
    codes = [w.get("code") for w in (_find(summary, "warnings") or []) if isinstance(w, dict)]
    assert (KINK_CODE in codes) is kink_rec

    row = _t0_row(cfg, result.history)
    assert row["numeric"] is True
    assert row["throat_class"] == cls_rec
    assert row["exit_class"] == "choked_supersonic"
    assert abs(math.log(row["p_t"] / p_t_rec)) < 1.0e-6
    assert row["throat_position"] == pos_rec
    assert row["plateau_present"] is True


# energy_g5 input (golden g5 + the energy_model of tests/test_energy_cea_tp.py: 3000 K / 2.0e6 Pa initial fill, R_t0 3 mm, p_a 101325 Pa,
# flow separation on with pressure_ratio 0.4, blowdown on but not reached) with only the expansion ratio and the end time changed.
# Report 919 (AUTO-20261221-13, run r1037) section 5 Q2, out/q2_eps10/rows.json row index 0 and out/q2_eps100/run.json.
G5_GATE_X_EPS10_T0 = -2.17721309605   # report 919 section 5 Q2, index 0 gate_x of eps 10 (recorded; absolute difference bound below)
G5_GATE_X_ABS_TOL = 1.0e-6


def _doc_g5(eps, t_end, out_dir):
    doc = _doc("0.068", 3000.0, 0.003, out_dir)      # reuses the energy_model block; everything else is reset below from the golden
    gold = json.loads(GOLDEN.read_text(encoding="utf-8"))
    for key in ("propellant", "nozzle", "environment", "solver", "two_phase_model"):
        doc[key] = copy.deepcopy(gold[key])
    doc["output"]["directory"] = out_dir
    doc["nozzle"]["expansion_ratio"] = eps
    doc["solver"]["burning_time_limit_s"] = t_end
    doc["energy_model"]["initial_fill"]["temperature_K"] = 3000.0
    return doc


def test_energy_g5_eps10_numerical_path_at_t0(cea_available, tmp_path):
    """Report 919 section 5 Q2 (run r1037, out/q2_eps10): energy_g5 with eps 10 chooses the numerical path from the first row
    (gate_reason "the closed-form exit is below the band", throat_class single_phase_high, exit_class choked_supersonic, not on the plateau);
    the eps 1.0 run of report 909 Q2 / report 919 control 1 chose the closed form in every row (gate_x 1.49042743531 at index 0).
    Here the run is shortened to 2e-5 s (report: 2e-3 s); only the t = 0 row and the provenance counters are recorded."""
    import gribs.config
    import gribs.config.loader as loader
    from gribs.api import run_simulation

    cfg_path = tmp_path / "cfg_g5_eps10.json"
    cfg_path.write_text(json.dumps(_doc_g5(10.0, 2.0e-5, str(tmp_path / "run"))), encoding="utf-8")
    cfg = loader.load_json_configuration(cfg_path).config
    gribs.config.validate(cfg)
    result = run_simulation(str(cfg_path))
    assert (_find(result.summary, "numerical_path_evaluations") or 0) > 0
    assert _find(result.summary, "closed_form_evaluations") == 0
    row = _t0_row(cfg, result.history)
    assert row["numeric"] is True
    assert row["gate_reason"] == "the closed-form exit is below the band"
    assert row["throat_class"] == "single_phase_high"
    assert row["exit_class"] == "choked_supersonic"
    assert row["throat_position"] == "outside_plateau"
    assert abs(row["gate_x"] - G5_GATE_X_EPS10_T0) < G5_GATE_X_ABS_TOL


def test_energy_g5_eps100_not_found_exception(cea_available, tmp_path):
    """Report 919 section 5 Q2 (run r1037, out/q2_eps100/run.json, run_elapsed_s 7.69 s): energy_g5 with eps 100 stops run_simulation at the
    initial state with StateRecoveryError (stage run); the message names throat single_phase_high, exit not_found, requested area ratio 100.0
    and the last grid point area ratio 77.27583169177406 at p_floor 2000 Pa (the supersonic branch does not reach the area ratio on the grid)."""
    from gribs.api import run_simulation
    from gribs.energy.exceptions import StateRecoveryError

    cfg_path = tmp_path / "cfg_g5_eps100.json"
    cfg_path.write_text(json.dumps(_doc_g5(100.0, 2.0e-3, str(tmp_path / "run"))), encoding="utf-8")
    with pytest.raises(StateRecoveryError) as info:
        run_simulation(str(cfg_path))
    msg = str(info.value)
    assert "throat: single_phase_high" in msg
    assert "exit: not_found" in msg
    assert "the requested area ratio is 100.0" in msg
    last_ar = float(msg.rsplit("area ratio = ", 1)[1].rstrip(")"))
    assert abs(last_ar / 77.27583169177406 - 1.0) < 1.0e-6
