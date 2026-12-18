"""PROGRAM_VERSION, the pyproject.toml [project] version (PEP 440) and the CITATION.cff version name the same release
(RELEASE_CHECKLIST.md section 2). Values are read from the files; no yaml dependency."""
import importlib
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent

# Recorded values at v0.8.0-alpha: PROGRAM_VERSION "0.8.0-alpha", pyproject.toml "0.8.0a0", CITATION.cff "0.8.0-alpha".


def _program_version():
    return importlib.import_module("gribs._version").PROGRAM_VERSION


def _pyproject_version():
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    try:
        import tomllib
    except ModuleNotFoundError:
        m = re.search(r'^\[project\].*?^version\s*=\s*"([^"]+)"', text, re.S | re.M)
        assert m, "no version line in [project] of pyproject.toml"
        return m.group(1)
    return tomllib.loads(text)["project"]["version"]


def _citation_version():
    m = re.search(r'^version:\s*["\']?([^"\'\s#]+)["\']?\s*(?:#.*)?$',
                  (ROOT / "CITATION.cff").read_text(encoding="utf-8"), re.M)
    assert m, "no top-level version line in CITATION.cff"
    return m.group(1)


def _to_pep440(program_version):
    m = re.fullmatch(r"(\d+\.\d+\.\d+)(-.+)?", program_version)
    if not m:
        pytest.fail(f"PROGRAM_VERSION {program_version!r} is not of the form X.Y.Z[-suffix]")
    if m.group(2) is None:
        return m.group(1)
    if m.group(2) == "-alpha":
        return m.group(1) + "a0"
    pytest.fail(f"PROGRAM_VERSION suffix {m.group(2)!r} has no PEP 440 mapping rule (only '-alpha' -> 'a0')")


def test_pyproject_version_is_pep440_form_of_program_version():
    assert _to_pep440(_program_version()) == _pyproject_version()


def test_citation_version_is_program_version():
    assert _citation_version() == _program_version()


def test_recorded_values_at_current_release():
    assert (_program_version(), _pyproject_version(), _citation_version()) == ("0.8.0-alpha", "0.8.0a0", "0.8.0-alpha")
