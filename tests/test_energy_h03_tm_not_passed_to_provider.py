"""H-03: the declared T_m and transitions are not passed to CEATPProvider (recorded structure; behaviour unchanged).

Source: report 816 section 5 Q1 (run r959): src/gribs/energy/wiring.py:151-157 builds CEATPProvider(...) without T_m, transitions or a
latent heat, and CEATPProvider.__init__ has no argument of that kind.  Both facts are read from the source with ast, so the test
needs neither the CEA package nor an import of gribs.energy.cea_tp (no skip).
"""
import ast
from pathlib import Path

ENERGY = Path(__file__).resolve().parents[1] / "src" / "gribs" / "energy"
WIRING_KEYWORDS = {"products_from_reactants", "product_species", "omit_species", "insert_species", "ions", "trace",
                   "smooth_truncation", "truncation_width", "element_tolerance", "cache"}


def _tree(name):
    return ast.parse((ENERGY / name).read_text(encoding="utf-8"))


def _has_forbidden(name):
    return "T_m" in name or "transition" in name.lower() or "latent" in name.lower()   # T_m is case-sensitive: element_mass_...


def test_provider_init_signature_has_no_tm_transition_latent():
    cls = next(n for n in ast.walk(_tree("cea_tp.py")) if isinstance(n, ast.ClassDef) and n.name == "CEATPProvider")
    init = next(n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == "__init__")
    a = init.args
    names = {x.arg for x in a.posonlyargs + a.args + a.kwonlyargs}
    assert "self" in names and len(names) > 3
    assert not [n for n in names if _has_forbidden(n)], names


def test_wiring_call_keywords_recorded_and_without_tm():
    calls = [n for n in ast.walk(_tree("wiring.py"))
             if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id == "CEATPProvider"]
    assert len(calls) == 1
    kws = {k.arg for k in calls[0].keywords}
    assert None not in kws                      # no **kwargs that could carry T_m
    assert kws == WIRING_KEYWORDS
    assert not [k for k in kws if _has_forbidden(k)]
