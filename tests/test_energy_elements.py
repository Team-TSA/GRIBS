"""A-6 stage 2, C9: element mass fractions from explicit reactant formulas (contract 164; PRE_REGISTRATION_C9).

The propellant is the one of the existing golden case g5 (AP / Al / HTPB-like); the atomic masses below are written out here
independently of the module's table (they are the values of the C7 test).  The tests check the bookkeeping of the formulas, not
an energy-mode run.  No assignment, no monkeypatch, no parametrize (the patch-site census stays as it is).
"""
import json
import math
from dataclasses import asdict, fields
from pathlib import Path

import pytest

import gribs.config.loader
from gribs.config import Config
from gribs.energy.config_model import EnergyModeSettings
from gribs.energy.elements import ATOMIC_MASS_KG_PER_KMOL, check_formulas, element_mass_fractions, reactant_element_rows
from gribs.energy.initial import ElementBasis, check_initial_fill
from gribs.errors import ConfigurationError

ROOT = Path(__file__).resolve().parents[1]
G1 = json.loads((ROOT / "cases" / "golden" / "g1_reference_constant.json").read_text(encoding="utf-8"))

NAMES = ["NH4CLO4(I)", "AL(cr)", "C4H6,butadiene"]
WT = {"NH4CLO4(I)": 68.0, "AL(cr)": 18.0, "C4H6,butadiene": 14.0}
FORMULAS = {"NH4CLO4(I)": {"N": 1, "H": 4, "Cl": 1, "O": 4}, "AL(cr)": {"Al": 1}, "C4H6,butadiene": {"C": 4, "H": 6}}
ATOMIC = {"N": 14.0067, "H": 1.00794, "Cl": 35.453, "O": 15.9994, "Al": 26.9815, "C": 12.0107}

FILL = {"temperature_K": 300.0, "composition": "main_propellant_products", "element_tolerance": 1.0e-6}
SOLID_H = {"reference_J_kg": -2.0e6, "reference_temperature_K": 293.0, "cp_J_kgK": 1300.0}
SURFACE = {"form": "a", "grain_far_temperature_K": 293.0, "solid_enthalpy": SOLID_H}
CONDENSED = {"volume": "neglected",
             "phases": [{"species": "Al2O3(a)", "phase": "solid", "density_kg_m3": 3990.0}],
             "transitions": []}
RECOVERY = {"phase_fraction_tolerance": 1.0e-6, "root_tolerance": 1.0e-10, "plateau_edge_tolerance": 1.0e-6, "temperature_search_K": [200.0, 8000.0], "start_temperatures_K": [600.0, 3000.0]}
ENERGY = {"initial_fill": FILL, "wall": {"adiabatic": True}, "burn_surface": SURFACE, "condensed": CONDENSED,
          "recovery": RECOVERY}


def expected_element_fractions():
    """The element mass fractions of the mixture, written out from the atomic masses above (independent of the module)."""
    out = {e: 0.0 for e in ATOMIC}
    for name, wt in WT.items():
        mass = sum(ATOMIC[e] * n for e, n in FORMULAS[name].items())
        for e, n in FORMULAS[name].items():
            out[e] += wt / 100.0 * ATOMIC[e] * n / mass
    return out


def document(energy):
    return {**G1, "two_phase_model": {**G1["two_phase_model"], "mode": "homogeneous_equilibrium"}, "energy_model": energy}


def raises_configuration_error(call):
    with pytest.raises(ConfigurationError):
        call()


@pytest.mark.fast
def test_f1_the_element_fractions_of_g5_equal_the_independent_computation():
    got, want = element_mass_fractions(WT, FORMULAS), expected_element_fractions()
    assert set(got) == set(want)
    for element in want:
        assert got[element] == pytest.approx(want[element], rel=1.0e-12, abs=0.0)
    for element in ATOMIC:                                              # the table has the values of the C7 test
        assert ATOMIC_MASS_KG_PER_KMOL[element] == ATOMIC[element]


@pytest.mark.fast
def test_f2_every_row_and_the_mixture_sum_to_one_and_the_weight_percent_is_normalised():
    rows = reactant_element_rows(FORMULAS)
    assert set(rows) == set(FORMULAS)
    for name, row in rows.items():
        assert math.fsum(row.values()) == pytest.approx(1.0, abs=1.0e-15)
        assert set(row) == set(FORMULAS[name])
    fractions = element_mass_fractions(WT, FORMULAS)
    assert math.fsum(fractions.values()) == pytest.approx(1.0, abs=1.0e-15)
    scaled = element_mass_fractions({k: 10.0 * v for k, v in WT.items()}, FORMULAS)      # 680 / 180 / 140
    for element, value in fractions.items():
        assert scaled[element] == pytest.approx(value, rel=1.0e-14, abs=0.0)


@pytest.mark.fast
def test_f3_a_missing_or_extra_formula_and_a_bad_weight_percent_are_rejected():
    without_al = {k: v for k, v in FORMULAS.items() if k != "AL(cr)"}
    raises_configuration_error(lambda: element_mass_fractions(WT, without_al))                 # reactant without a formula
    raises_configuration_error(lambda: element_mass_fractions(WT, {**FORMULAS, "H2O": {"H": 2, "O": 1}}))   # formula without a reactant
    raises_configuration_error(lambda: element_mass_fractions({}, FORMULAS))
    for bad in (-1.0, math.nan, math.inf, True):
        raises_configuration_error(lambda bad=bad: element_mass_fractions({**WT, "AL(cr)": bad}, FORMULAS))
    raises_configuration_error(lambda: element_mass_fractions({k: 0.0 for k in WT}, FORMULAS))   # no mass


@pytest.mark.fast
def test_f4_element_symbols_are_case_sensitive_and_unknown_symbols_and_bad_counts_are_rejected():
    for wrong in ("CL", "CO", "cl", "AL", "co", "Xx"):
        raises_configuration_error(lambda wrong=wrong: check_formulas({"R": {wrong: 1}}))
    check_formulas({"R": {"Cl": 1}})
    check_formulas({"R": {"Co": 1}})
    assert ATOMIC_MASS_KG_PER_KMOL["Cl"] != ATOMIC_MASS_KG_PER_KMOL["Co"]
    monoxide = reactant_element_rows({"CO": {"C": 1, "O": 1}})["CO"]                  # carbon monoxide: C and O
    cobalt = reactant_element_rows({"Co": {"Co": 1}})["Co"]                             # cobalt: the element Co
    assert set(monoxide) == {"C", "O"} and set(cobalt) == {"Co"} and cobalt["Co"] == 1.0
    for bad in (0, -1, 0.0, math.nan, math.inf, True, "1", None):
        raises_configuration_error(lambda bad=bad: check_formulas({"R": {"Cl": bad}}))
    raises_configuration_error(lambda: check_formulas({"R": {}}))
    raises_configuration_error(lambda: check_formulas({}))
    raises_configuration_error(lambda: check_formulas({"": {"Cl": 1}}))


@pytest.mark.fast
def test_f5_the_formulas_key_is_optional_parsed_and_does_not_change_the_configuration_fields():
    legacy_keys = {f.name for f in fields(Config)}
    plain = gribs.config.loader.configuration_from_document(document(ENERGY)).config
    assert isinstance(plain.energy, EnergyModeSettings) and plain.energy.propellant_formulas is None
    assert set(asdict(plain)) == legacy_keys == set(asdict(gribs.config.loader.configuration_from_document(G1).config))
    given = gribs.config.loader.configuration_from_document(document({**ENERGY, "propellant_formulas": FORMULAS})).config
    assert given.energy.propellant_formulas == {k: {e: float(n) for e, n in v.items()} for k, v in FORMULAS.items()}
    assert set(asdict(given)) == legacy_keys and "energy" not in asdict(given) and "propellant_formulas" not in asdict(given)
    for bad in ({"R": {"CL": 1}}, {"R": {"Cl": 0}}, {"R": {}}, {}, [], {"R": [1]}):
        with pytest.raises(ConfigurationError):
            gribs.config.loader.configuration_from_document(document({**ENERGY, "propellant_formulas": bad}))


@pytest.mark.fast
def test_f6_the_rows_make_an_element_basis_that_accepts_the_fill_of_the_mixture():
    basis = ElementBasis.from_mapping(reactant_element_rows(FORMULAS))
    fill = element_mass_fractions(WT, FORMULAS)
    weights = check_initial_fill(fill, fill, basis, element_tolerance=1.0e-9)
    assert set(weights) == set(FORMULAS)
    for name, wt in WT.items():
        assert weights[name] == pytest.approx(wt / 100.0, abs=1.0e-9)


# ---- H-17 (AUTO-20261130-08): origin of the atomic mass table and the paths it enters --------------------------------
# Where the table is: src/gribs/energy/elements.py:20-24 (ATOMIC_MASS_KG_PER_KMOL, 24 elements); the comment at line 19 and
# the module docstring say "IUPAC standard atomic weights as conventionally tabulated" and that there is no comparison with the
# atomic masses read directly from inside the CEA equilibrium calculation (H-17).  The code does not name an edition or a year
# of the IUPAC table; which edition is used cannot be read from the code (the values H 1.00794, C 12.0107, N 14.0067, O 15.9994
# are the digits of the 2005-2007 era tables, but the file states no edition).  Which table GRIBS uses is decided in contract
# 164 section 11 H-17, not here.
# Where the table enters (grep over src/gribs, the only users of ATOMIC_MASS_KG_PER_KMOL are in elements.py):
#   check_formulas (elements.py:41, symbol membership), reactant_element_rows (elements.py:53, mass fraction of each element
#   in a reactant), element_mass_fractions (elements.py:76, via reactant_element_rows).  Callers: energy/config_parse.py:19
#   (check_formulas), energy/wiring.py:29 (element_mass_fractions, reactant_element_rows).
# The table does NOT enter any molar mass or R_eff: the chamber R is R_UNIVERSAL / M with M given (energy/wiring.py:79,
# R_UNIVERSAL = 8314.51 J/(kmol K) at src/gribs/constants.py:72) or taken from CEA (EqSolution.M).  No function of src/gribs
# returns a molar mass from the table; the sum n_i M_i below is computed in the test.
EXPECTED_ATOMIC_MASS = {
    "H": 1.00794, "Li": 6.941, "B": 10.811, "C": 12.0107, "N": 14.0067, "O": 15.9994, "F": 18.9984, "Na": 22.9898,
    "Mg": 24.305, "Al": 26.9815, "Si": 28.0855, "P": 30.9738, "S": 32.065, "Cl": 35.453, "K": 39.0983, "Ca": 40.078,
    "Ti": 47.867, "Fe": 55.845, "Co": 58.9332, "Cu": 63.546, "Zn": 65.38, "Sr": 87.62, "Zr": 91.224, "Ba": 137.327,
}
SPECIES = {"H2O": {"H": 2, "O": 1}, "CO2": {"C": 1, "O": 2}, "AL2O3(a)": {"Al": 2, "O": 3}}


@pytest.mark.fast
def test_h17_a_the_atomic_mass_table_equals_the_recorded_values_exactly():
    assert dict(ATOMIC_MASS_KG_PER_KMOL) == EXPECTED_ATOMIC_MASS


@pytest.mark.fast
def test_h17_b_the_table_enters_only_through_the_element_mass_fractions_and_equals_the_hand_sum():
    """reactant_element_rows(formula)[e] = n_e M_e / sum(n_i M_i) with M_i from the table, rel 1e-12.  No molar mass or R_eff
    is returned from the table in src/gribs (see the comment above); R_u = 8314.51 at src/gribs/constants.py:72 is divided
    by an M that is given or comes from CEA (energy/wiring.py:79), so no R_u/M relation of the table is asserted."""
    for name, formula in SPECIES.items():
        molar_mass = sum(n * EXPECTED_ATOMIC_MASS[e] for e, n in formula.items())
        row = reactant_element_rows({name: formula})[name]
        assert set(row) == set(formula)
        for e, n in formula.items():
            assert row[e] == pytest.approx(n * EXPECTED_ATOMIC_MASS[e] / molar_mass, rel=1.0e-12)


# GRIBS sum n_i M_i versus the molar mass CEA holds for the species (cea 3.3.x bundled thermo.lib, opened as in
# gribs.thermo.pin_bundled_cea_database; M_CEA = 1 / weights_to_moles([1]) of a one-species Mixture).  Recorded relative
# differences (GRIBS - CEA) / CEA; no tolerance is judged here.
RECORDED_MOLAR_MASS = {  # name: (GRIBS sum n_i M_i, CEA M, (GRIBS - CEA) / CEA), measured with pytest -s
    "H2O": (18.01528, 18.01528, 0.0),
    "CO2": (44.0095, 44.0095, 0.0),
    "AL2O3(a)": (101.96119999999999, 101.961276, -7.453810209973285e-07),
}


def _cea_species_molar_mass(cea, name):
    import numpy
    return 1.0 / float(cea.Mixture([name]).weights_to_moles(numpy.array([1.0]))[0])


@pytest.mark.fast
def test_h17_c_the_difference_to_the_cea_species_molar_mass_equals_the_recorded_values():
    """Records the relative difference of sum n_i M_i (elements.py table) to the molar mass of the CEA species; the values are
    in RECORDED_MOLAR_MASS: H2O 0.0 (18.01528 both), CO2 0.0 (44.0095 both), AL2O3(a) -7.4538e-07 (101.9612 vs 101.961276).
    Which atomic mass table GRIBS should use is not decided here.  Skipped when the cea package or its bundled database cannot be opened."""
    import gribs.thermo as thermo
    try:
        cea = thermo.import_cea_without_auto_init()
        thermo.pin_bundled_cea_database(cea, transport=False)
    except Exception as exc:  # the package or the database is not available in this environment
        pytest.skip(f"CEA not readable: {exc!r}")
    measured = {name: _cea_species_molar_mass(cea, name) for name in SPECIES}
    for name, formula in SPECIES.items():
        gribs_m = sum(n * EXPECTED_ATOMIC_MASS[e] for e, n in formula.items())
        recorded = RECORDED_MOLAR_MASS[name]
        assert gribs_m == pytest.approx(recorded[0], rel=1.0e-12)
        assert measured[name] == pytest.approx(recorded[1], rel=1.0e-6)
        assert (gribs_m - measured[name]) / measured[name] == pytest.approx(recorded[2], rel=1.0e-6, abs=1.0e-12)


# H-17 recorded values without CEA (report 711, AUTO-20261209-08, Q1).  The atomic masses A_B are the values the cea 3.3.4 API
# returns for the single-atom species H, N, O, CL, C, AL (report 711 section 5, "(1b)" and the Q1 table); they are written here as
# constants, so no CEA import is needed.  Only Al differs from the GRIBS table: (A_B - A_table) / A_table = 1.4083724033127325e-06.
# Report 711 Q1: the element-wise w_in difference (table - B) is 0.0 for g1-g8; Al enters only through AL(cr) = {Al: 1},
# whose row is A_Al / A_Al = 1.  The module variable ATOMIC_MASS_KG_PER_KMOL is not modified.
CEA_334_ATOMIC_MASS = {"H": 1.00794, "N": 14.0067, "O": 15.9994, "Cl": 35.453, "C": 12.0107, "Al": 26.981538}
RECORDED_REL_ATOMIC_DIFF = {"H": 0.0, "N": 0.0, "O": 0.0, "Cl": 0.0, "C": 0.0, "Al": 1.4083724033127325e-06}
G3_WT = {"NH4NO3(IV)": 88.7, "AL(cr)": 0.7, "C": 10.6}
G3_FORMULAS = {"NH4NO3(IV)": {"N": 2, "H": 4, "O": 3}, "AL(cr)": {"Al": 1}, "C": {"C": 1}}


def _w_in_with_atomic_mass(wt, formulas, atomic_mass):
    """The element mass fractions of the mixture with a given atomic mass table (same algorithm as element_mass_fractions)."""
    total = sum(wt.values())
    out = {}
    for name, w in wt.items():
        molar = sum(n * atomic_mass[e] for e, n in formulas[name].items())
        for e, n in formulas[name].items():
            out[e] = out.get(e, 0.0) + w / total * n * atomic_mass[e] / molar
    return out


@pytest.mark.fast
def test_h17_d_the_atomic_mass_difference_to_cea_334_equals_the_recorded_values():
    """Report 711 Q1: only Al differs between the table and the cea 3.3.4 value, by 1.4083724033127325e-06 (relative)."""
    for e, a_b in CEA_334_ATOMIC_MASS.items():
        rel = (a_b - ATOMIC_MASS_KG_PER_KMOL[e]) / ATOMIC_MASS_KG_PER_KMOL[e]
        assert rel == pytest.approx(RECORDED_REL_ATOMIC_DIFF[e], rel=1.0e-9, abs=1.0e-15)


@pytest.mark.fast
@pytest.mark.parametrize("wt, formulas", [(WT, FORMULAS), (G3_WT, G3_FORMULAS)], ids=["g5", "g3"])
def test_h17_e_the_w_in_difference_between_the_table_and_cea_334_is_zero_for_g5_and_g3(wt, formulas):
    """Report 711 Q1: the element-wise w_in difference (table - cea 3.3.4 atomic masses) is 0.0 for the g5 and g3 reactants.
    The table side is the product element_mass_fractions; the cea 3.3.4 side uses the constants above."""
    table_side = element_mass_fractions(wt, formulas)
    b_side = _w_in_with_atomic_mass(wt, formulas, CEA_334_ATOMIC_MASS)
    assert set(table_side) == set(b_side)
    for e in table_side:
        assert abs(table_side[e] - b_side[e]) <= 1.0e-15
        assert abs(table_side[e] - b_side[e]) / table_side[e] <= 1.0e-14


@pytest.mark.fast
def test_h17_f_the_g5_w_in_equals_the_recorded_values():
    """Report 711 Q1 example: g5 w_in is Al 0.18, C 0.12434714896014898, Cl 0.2051939133737218, H 0.03898776239244847,
    N 0.08106759897474711, O 0.3704035762989338."""
    recorded = {"Al": 0.18, "C": 0.12434714896014898, "Cl": 0.2051939133737218, "H": 0.03898776239244847,
                "N": 0.08106759897474711, "O": 0.3704035762989338}
    got = element_mass_fractions(WT, FORMULAS)
    assert set(got) == set(recorded)
    for e, v in recorded.items():
        assert got[e] == pytest.approx(v, rel=1.0e-12)


# H-17 M_tot relative difference formula (report 715 section 5), synthetic composition, no CEA.  With n_k = y_k / M_k^B fixed,
# M_tot^X = sum_all n_k M_k^X / sum_gas n_k.  Only Al differs between the tables (delta), so
# r_Mtot = [w_Al d/(1+d)] / [1 - w_Al d/(1+d)] and R_eff = 8314.51 / M_tot gives r_Reff = -r_Mtot / (1 + r_Mtot).
SYNTH_SPECIES = {  # name: (element counts, mass fraction y_k, is_gas)
    "AL": ({"Al": 1}, 0.05, True),
    "ALO": ({"Al": 1, "O": 1}, 0.04, True),
    "AL2O3(L)": ({"Al": 2, "O": 3}, 0.30, False),
    "CO": ({"C": 1, "O": 1}, 0.20, True),
    "H2O": ({"H": 2, "O": 1}, 0.11, True),
    "HCL": ({"H": 1, "Cl": 1}, 0.30, True),
}
H17_FORMULA_TOL = 1.0e-12


def _synth_molar(atomic_mass, counts):
    return sum(c * atomic_mass[e] for e, c in counts.items())


def _synth_mtot(atomic_mass, n):
    total_mass = sum(n[k] * _synth_molar(atomic_mass, v[0]) for k, v in SYNTH_SPECIES.items())
    gas_moles = sum(n[k] for k, v in SYNTH_SPECIES.items() if v[2])
    return total_mass / gas_moles


@pytest.mark.fast
def test_h17_g_the_mtot_and_reff_relative_differences_equal_the_report_715_formulas():
    table = {e: ATOMIC_MASS_KG_PER_KMOL[e] for e in CEA_334_ATOMIC_MASS}
    delta = (CEA_334_ATOMIC_MASS["Al"] - table["Al"]) / table["Al"]
    assert delta == pytest.approx(RECORDED_REL_ATOMIC_DIFF["Al"], rel=1.0e-9)
    # n_k fixed on the B side
    n = {k: v[1] / _synth_molar(CEA_334_ATOMIC_MASS, v[0]) for k, v in SYNTH_SPECIES.items()}
    # Al element mass fraction on the B side
    w_al = sum(n[k] * v[0].get("Al", 0) * CEA_334_ATOMIC_MASS["Al"] for k, v in SYNTH_SPECIES.items()) / sum(
        n[k] * _synth_molar(CEA_334_ATOMIC_MASS, v[0]) for k, v in SYNTH_SPECIES.items())
    m_table = _synth_mtot(table, n)
    m_b = _synth_mtot(CEA_334_ATOMIC_MASS, n)
    r = (m_b - m_table) / m_table
    x = w_al * delta / (1.0 + delta)
    assert r == pytest.approx(x / (1.0 - x), rel=H17_FORMULA_TOL)
    r_reff = (8314.51 / m_b - 8314.51 / m_table) / (8314.51 / m_table)
    assert r_reff == pytest.approx(-r / (1.0 + r), rel=H17_FORMULA_TOL)


def test_h17_descriptions_in_the_run_output_do_not_say_not_audited():
    """The two descriptions of the atomic-mass table in the run output (wiring provenance, held items adopted) name H-17."""
    from gribs.energy import wiring
    from gribs.simulation.energy_postprocess import HELD_ITEMS_ADOPTED

    adopted = [item for item in HELD_ITEMS_ADOPTED if item.startswith("H-17")]
    assert len(adopted) == 1 and "not audited" not in adopted[0].lower()
    source = Path(wiring.__file__).read_text(encoding="utf-8")
    assert "not audited" not in source.lower() and "H-17)" in source
