"""H-24 (ROADMAP item 5): a condensed table with a solid and a liquid of one species and no transitions passes
load_json_configuration and is rejected at the later gribs.config.validate stage (report 657 section 5.2, run r832, q2).

Measured in report 657: for the energy_g5 input with AL2O3(a) and AL2O3(L) in energy_model.condensed and no transitions,
load_json_configuration raised nothing; the start of run_simulation (gribs.config.validate) raised ConfigurationError whose message
starts with 'E_ENERGY_UNDECLARED_PHASE_TRANSITION: energy_model.condensed: ', contains 'AL2O3(a)', 'AL2O3(L)' and 'found 0',
contains no T, t or p value, and whose code attribute is None.  This test needs no CEA: run_simulation is not called.
No assignment and no monkeypatch.
The code attribute None is asserted as a recorded value (reports 657 and 659 section 5).  The r832 q2 input already had
density-only phases (no cp_J_kgK, enthalpy_reference_J_kg, reference_temperature_K), the same as _write_without_transitions.
"""
import json

import pytest

import gribs.config
import gribs.config.loader
from gribs.energy.energy_validation import UNDECLARED_PHASE_TRANSITION_CODE
from gribs.errors import ConfigurationError

from test_energy_cea_tp import write_g5_energy_case

_PHASE_ONLY_KEYS = ("cp_J_kgK", "enthalpy_reference_J_kg", "reference_temperature_K")


def _write_without_transitions(tmp_path):
    path = write_g5_energy_case(tmp_path, with_transition=True)
    doc = json.loads(path.read_text(encoding="utf-8"))
    cond = doc["energy_model"]["condensed"]
    cond["transitions"] = []
    cond.pop("latent_heat_check_tolerance_rel", None)
    cond["phases"] = [{k: v for k, v in p.items() if k not in _PHASE_ONLY_KEYS} for p in cond["phases"]]
    assert [p["species"] for p in cond["phases"]] == ["AL2O3(a)", "AL2O3(L)"]
    out = tmp_path / "g5_energy_no_transitions.json"
    out.write_text(json.dumps(doc, indent=2) + "\n", encoding="utf-8")
    return out


@pytest.mark.fast
def test_report_657_q2_load_passes_and_validate_rejects_undeclared_phase_transition(tmp_path):
    cfg = gribs.config.loader.load_json_configuration(_write_without_transitions(tmp_path)).config
    assert cfg.energy.condensed.transitions == ()
    with pytest.raises(ConfigurationError) as info:
        gribs.config.validate(cfg)
    message = str(info.value)
    assert message.startswith(UNDECLARED_PHASE_TRANSITION_CODE + ": energy_model.condensed: "), message
    for text in ("AL2O3(a)", "AL2O3(L)", "found 0"):
        assert text in message, message
    assert "T = " not in message, message
    # Recorded value (reports 657 and 659): the code is only in the message text, the code attribute is None.
    assert getattr(info.value, "code", None) is None
