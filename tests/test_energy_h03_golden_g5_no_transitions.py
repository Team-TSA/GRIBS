"""H-03 (ROADMAP items 10, 5): the golden g5 input JSON declares no transitions.

Source: report 816 section Q2 (run r959). T_m_golden_g5 is null because the golden g5 JSON has no
transitions. Recorded reactants: NH4CLO4(I) 68.0, AL(cr) 18.0, C4H6,butadiene 14.0 (wt%).
The test only reads the JSON file; it does not import CEA and has no skip.
"""

import json
from pathlib import Path

G5 = Path(__file__).resolve().parents[1] / "cases" / "golden" / "g5_high_condensed_ap_al.json"


def _keys(obj):
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield k
            yield from _keys(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _keys(v)


def test_golden_g5_has_no_transitions_key():
    data = json.loads(G5.read_text(encoding="utf-8"))
    assert not [k for k in _keys(data) if "transition" in k.lower() and k != "transition_policy"]
    assert "energy_model" not in data


def test_golden_g5_reactant_names_and_weights():
    data = json.loads(G5.read_text(encoding="utf-8"))
    reactants = data["propellant"]["reactants"]
    assert [r["name"] for r in reactants] == ["NH4CLO4(I)", "AL(cr)", "C4H6,butadiene"]
    assert [r["wt_percent"] for r in reactants] == [68.0, 18.0, 14.0]
