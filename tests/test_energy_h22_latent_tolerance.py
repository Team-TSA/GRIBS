"""H-22 (ROADMAP 8): the latent-heat check tolerance, pinned just inside and just outside its boundary (behaviour unchanged).

There is no tolerance constant in src/gribs.  The tolerance is the required config value
energy_model.condensed.latent_heat_check_tolerance_rel; the test is |L_calc - L_input| <= tol max(|L_input|, |L_calc|)
(src/gribs/energy/recovery.py:257), a miss raises LatentHeatMismatchError (recovery.py:258-262), a value <= 0 is a ConfigurationError
(src/gribs/energy/energy_validation.py:105-107).  test_energy_latent_heat_check.py:146-162 pins 2x and 0.5x of the relative difference;
this file pins 1 +- 1e-6 of it (the relative difference of h_liquid = -1.48e7 against the synthetic plateau is 1/6).
The values are recorded, not judged.  No monkeypatch, no assignment."""
import pytest

from gribs.energy.exceptions import LatentHeatMismatchError

from _latent_heat_helpers import run  # isort: skip

H_LIQUID = -1.48e7                                                  # L_input = 1.2e6 J/kg against the provider's plateau of ~1.0e6
EPS = 1.0e-6


@pytest.mark.integration
def test_h22_the_tolerance_boundary_is_the_relative_difference_to_1e_6():
    _, base = run(1.0, h_liquid=H_LIQUID)                          # tol = 1 accepts; read the relative difference
    rel = base["latent_heat_check"][0]["relative_difference"]
    assert rel == pytest.approx(1.0 / 6.0, rel=1.0e-6)
    _, inside = run(rel * (1.0 + EPS), h_liquid=H_LIQUID)
    rec = inside["latent_heat_check"][0]
    assert rec["accepted"] is True and rec["tolerance_rel"] == rel * (1.0 + EPS)
    tol_out = rel * (1.0 - EPS)
    with pytest.raises(LatentHeatMismatchError) as info:
        run(tol_out, h_liquid=H_LIQUID)
    text = str(info.value)
    for part in ("E_ENERGY_LATENT_HEAT_MISMATCH", "tolerance latent_heat_check_tolerance_rel = " + repr(tol_out),
                 "'OX(s)'", "'OX(L)'", "T_m = 7000 K"):
        assert part in text, (part, text)
