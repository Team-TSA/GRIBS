"""H-13 (plan B): warning when the sampled equilibrium-pressure diagnostic has missing scan points."""
import copy

from gribs.simulation.postprocess import append_equilibrium_pressure_diagnostic_warning as f

CODE = "W_EQUILIBRIUM_PRESSURE_DIAGNOSTIC_INCOMPLETE"


def _warns(s):
    return [w for w in s.get("warnings", []) if w.get("code") == CODE]


def test_no_missing_leaves_summary_unchanged():
    s = {"a": 1}
    before = copy.deepcopy(s)
    f(s, {"p_eq_diag": {"n_sampled": 200, "n_missing": 0, "interp_skipped": False}})
    assert s == before


def test_diagnostic_off_leaves_summary_unchanged():
    s = {"a": 1, "warnings": []}
    before = copy.deepcopy(s)
    f(s, {})
    assert s == before


def test_missing_points_warn_once_with_context():
    s = {}
    res = {"p_eq_diag": {"n_sampled": 200, "n_missing": 3, "interp_skipped": False}}
    f(s, res)
    f(s, res)
    w = _warns(s)
    assert len(w) == 1
    assert w[0]["severity"] == "warning"
    assert w[0]["context"] == {"n_sampled": 200, "n_missing": 3, "interp_skipped": False}


def test_interp_skipped_warns():
    s = {"warnings": []}
    f(s, {"p_eq_diag": {"n_sampled": 5, "n_missing": 4, "interp_skipped": True}})
    w = _warns(s)
    assert len(w) == 1
    assert w[0]["context"]["interp_skipped"] is True
