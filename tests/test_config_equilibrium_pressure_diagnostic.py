"""H-13: the optional key output.equilibrium_pressure_diagnostic of the JSON configuration (contract 164 §11 H-13).

The input is a copy of cases/golden/g1_reference_constant.json (backend reference_constant: no CEA).
"""
import json
from dataclasses import asdict
from pathlib import Path

import pytest

import gribs.api
import gribs.config
import gribs.config.loader
from gribs.errors import ConfigurationError
from test_energy_config_schema import document

ROOT = Path(__file__).resolve().parents[1]
G1 = json.loads((ROOT / "cases" / "golden" / "g1_reference_constant.json").read_text(encoding="utf-8"))
KEY = "equilibrium_pressure_diagnostic"


def with_output(doc, **output):
    return {**doc, "output": {**doc["output"], **output}}


def load(doc):
    return gribs.config.loader.configuration_from_document(doc).config


@pytest.mark.fast
def test_the_omitted_key_is_off_and_equals_an_explicit_off():
    assert KEY not in G1["output"]
    omitted = load(G1)
    assert omitted.equilibrium_pressure_diagnostic == "off"
    assert asdict(omitted) == asdict(load(with_output(G1, **{KEY: "off"})))


@pytest.mark.fast
def test_sampled_is_read_into_the_configuration():
    assert load(with_output(G1, **{KEY: "sampled"})).equilibrium_pressure_diagnostic == "sampled"


@pytest.mark.fast
@pytest.mark.parametrize("value", ["on", "Sampled", "", True, 1, None, ["sampled"]])
def test_other_values_are_rejected(value):
    with pytest.raises(ConfigurationError, match=KEY):
        load(with_output(G1, **{KEY: value}))


@pytest.mark.fast
def test_sampled_from_the_document_is_rejected_in_energy_mode():
    configuration = load(with_output(document(), **{KEY: "sampled"}))
    with pytest.raises(ConfigurationError, match=KEY):
        gribs.config.validate(configuration)


def test_a_run_from_a_json_file_records_sampled(tmp_path):
    doc = with_output(G1, directory=str(tmp_path / "out"), **{KEY: "sampled"})
    doc["solver"] = {**doc["solver"], "burning_time_limit_s": 0.1}
    path = tmp_path / "g1_sampled.json"
    path.write_text(json.dumps(doc), encoding="utf-8")

    result = gribs.api.run_simulation(path)

    assert result.resolved_configuration[KEY] == "sampled"
    assert result.original_configuration["output"][KEY] == "sampled"
    assert "p_eq" in result.history
    assert any(value == value for value in result.history["p_eq"])   # at least one value that is not NaN
