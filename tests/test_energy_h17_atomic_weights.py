"""H-17 (ROADMAP item 7): the molar masses computed from the GRIBS atomic-mass table, and the molar masses CEA returns.

The values below are RECORDED values of what the code returns (CEA 3.3.4 bundled thermo.lib); the test only pins them and does not
judge the cause of the differences or which side is correct.  No behaviour is changed.

Path of the GRIBS table to a molar mass / R_eff (file:line at the time of writing):
  src/gribs/energy/elements.py:20  ATOMIC_MASS_KG_PER_KMOL  (IUPAC conventional digits; the docstring at elements.py:9-11 states there is no
      comparison with the masses inside the CEA equilibrium calculation (H-17); the energy-run record in wiring.py says the same)
  -> elements.py:47  reactant_element_rows: mass of each element = ATOMIC_MASS * atoms, normalised per reactant
  -> elements.py:59  element_mass_fractions: the mixture element mass fractions
  -> src/gribs/energy/cea_tp.py:157-158  CEATPProvider takes these as the element inventory (it only checks B_e against them, :195-206)
  The table does NOT enter M_CEA: CEA's TP result M = 1/n (cea_tp.py:223, :233-234) comes from the atomic masses inside CEA's thermo.lib,
  and R_eff = Yg * Ru / M_gas = Ru / M_CEA (test_energy_cea_tp.py p04).  The table enters the inventory B_e, i.e. the element mass
  fractions of the mixture.  Species molar masses are therefore computed here as sum(table mass * atoms) and compared with M_CEA of a
  CEATPProvider whose only reactant is that species and whose products are taken from the reactants (products_from_reactants=True),
  TP at 1000 K and 1e5 Pa.  For H2, N2, O2, CO2, H2O, HCL, CL2 the equilibrium mixture is the single gas, so M_CEA is the molar mass
  CEA uses for it.  Not compared (recorded as table values only): CO (at 1000 K CEA returns M = 36.07, a mixture, not the molar mass of
  CO), AL (the TP solve did not converge, last_error = 8) and the condensed AL2O3(a)/AL2O3(L) (no gas moles, no M_CEA).
  CEA species names are case-sensitive ("HCL", not "HCl").

Propellant (AP 68 / Al 18 / C4H6 14 wt%, tests/test_energy_cea_tp.py NAMES, WT, FORMULAS): the mean mass per kmol of atoms of the
element inventory, 1 / sum(Y_e / A_e), from the table and from the atomic masses derived from CEA (A_H = M(H2)/2, A_N = M(N2)/2,
A_O = M(O2)/2, A_Cl = M(HCL) - M(H2)/2, A_C = M(CO2) - M(O2); A_Al is not obtainable from CEA above and takes the table value).
Without the official cea package the module is skipped (the same importorskip as tests/test_energy_cea_tp.py).
"""
import math

import pytest

cea = pytest.importorskip("cea")

from gribs.energy.cea_tp import CEATPProvider  # noqa: E402
from gribs.energy.elements import ATOMIC_MASS_KG_PER_KMOL as TABLE, element_mass_fractions  # noqa: E402
from test_energy_cea_tp import FORMULAS, NAMES, WT  # noqa: E402

TOL = 1.0e-6
T_K, P_PA = 1000.0, 1.0e5

SPECIES = {                       # CEA name -> formula (single-gas equilibrium at T_K, P_PA)
    "H2": {"H": 2}, "N2": {"N": 2}, "O2": {"O": 2}, "CO2": {"C": 1, "O": 2}, "H2O": {"H": 2, "O": 1},
    "HCL": {"H": 1, "Cl": 1}, "CL2": {"Cl": 2},
}
TABLE_ONLY = {"CO": {"C": 1, "O": 1}, "AL": {"Al": 1}, "AL2O3": {"Al": 2, "O": 3}}


def table_mass(formula):
    return math.fsum(TABLE[e] * n for e, n in formula.items())


def cea_mass(name, formula):
    elements = element_mass_fractions({name: 100.0}, {name: formula})
    prov = CEATPProvider([name], [100.0], elements, products_from_reactants=True)
    return prov.tp_detail(T_K, P_PA, elements).M_CEA


def mean_atom_mass(fractions, masses):
    return 1.0 / math.fsum(y / masses[e] for e, y in fractions.items())


@pytest.fixture(scope="module")
def cea_masses():
    return {name: cea_mass(name, f) for name, f in SPECIES.items()}


def derived_atomic(m):
    return {"H": m["H2"] / 2.0, "N": m["N2"] / 2.0, "O": m["O2"] / 2.0, "Cl": m["HCL"] - m["H2"] / 2.0, "C": m["CO2"] - m["O2"],
            "Al": TABLE["Al"]}


TABLE_RECORD = {"H2": 2.01588, "N2": 28.0134, "O2": 31.9988, "CO2": 44.0095, "H2O": 18.01528, "HCL": 36.46094, "CL2": 70.906,
                "CO": 28.0101, "AL": 26.9815, "AL2O3": 101.9612}
CEA_RECORD = {"H2": 2.015879999999999, "N2": 28.013400000000033, "O2": 31.998800000000006, "CO2": 44.00949571069366,
              "H2O": 18.01527768980808, "HCL": 36.4609238083909, "CL2": 70.89221356763437}
REL_RECORD = {"H2": -6.6e-16, "N2": 1.1e-15, "O2": 2.2e-16, "CO2": -9.746e-08, "H2O": -1.2824e-07, "HCL": -4.4408e-07,
              "CL2": -1.9443e-04}
MEAN_TABLE, MEAN_CEA, MEAN_REL = 11.058088276535708, 11.05808750119538, -7.0115e-08


def test_h17a_table_molar_masses_of_representative_species():
    """Recorded: sum(ATOMIC_MASS_KG_PER_KMOL * atoms) [kg/kmol]; needs no CEA data (the module still needs the cea import)."""
    got = {name: table_mass(f) for name, f in {**SPECIES, **TABLE_ONLY}.items()}
    assert got == pytest.approx(TABLE_RECORD, rel=TOL)


def test_h17b_cea_molar_masses_and_relative_difference(cea_masses):
    """Recorded: M_CEA of the single-species TP equilibrium at 1000 K, 1e5 Pa, and (M_CEA - table) / table.  The CL2 entry is
    not decomposed here into atomic mass and dissociation; it is recorded as returned."""
    assert cea_masses == pytest.approx(CEA_RECORD, rel=TOL)
    rel = {name: (cea_masses[name] - table_mass(f)) / table_mass(f) for name, f in SPECIES.items()}
    assert rel == pytest.approx(REL_RECORD, abs=1.0e-8)


def test_h17c_propellant_mean_atom_mass_table_vs_cea(cea_masses):
    """Recorded: 1 / sum(Y_e / A_e) [kg/kmol of atoms] of the AP/Al/C4H6 element inventory with the table masses and with the
    CEA-derived masses (see the module docstring), and their relative difference (CEA - table) / table."""
    fractions = element_mass_fractions(dict(zip(NAMES, WT)), FORMULAS)
    m_table, m_cea = mean_atom_mass(fractions, TABLE), mean_atom_mass(fractions, derived_atomic(cea_masses))
    assert m_table == pytest.approx(MEAN_TABLE, rel=TOL)
    assert m_cea == pytest.approx(MEAN_CEA, rel=TOL)
    assert (m_cea - m_table) / m_table == pytest.approx(MEAN_REL, abs=1.0e-9)


REL_ATOMIC_RECORD = {"H": -6.6e-16, "N": 1.14e-15, "O": 2.2e-16, "Cl": -4.5670632e-07, "C": -3.5712376e-07, "Al": 0.0}
R_TABLE_RECORD = {"H2": 4124.5064190328785, "N2": 296.80474344420884, "O2": 259.8381814318037, "CO2": 188.92534566400437,
                  "H2O": 461.5254384056201, "HCL": 228.0388273039587, "CL2": 117.26102163427636}
R_CEA_RECORD = {"H2": 4124.506419032881, "N2": 296.8047434442085, "O2": 259.83818143180366, "CO2": 188.92536407727334,
                "H2O": 461.5254975894061, "HCL": 228.03892857170416, "CL2": 117.28382542417839}
REL_R_RECORD = {"H2": 6.6e-16, "N2": -1.15e-15, "O2": -2.2e-16, "CO2": 9.746320e-08, "H2O": 1.282352e-07, "HCL": 4.440812e-07,
                "CL2": 1.944703e-04}


def test_h17d_per_element_atomic_mass_difference_and_reff_of_species(cea_masses):
    """Recorded: (A_cea - A_table) / A_table per element (A_cea as in the module docstring; Al is the table value, so 0), and
    R_eff = Ru / M [J/(kg K)] with the table molar mass and with M_CEA (cea_tp.py:262 uses cea.R * n; Ru here is
    gribs.constants.R_UNIVERSAL), and their relative difference (R_cea - R_table) / R_table.  A record of the present behaviour,
    not a requirement.  CEA calls: 7 (the module fixture)."""
    from gribs.constants import R_UNIVERSAL as RU
    d = derived_atomic(cea_masses)
    rel_a = {e: (d[e] - TABLE[e]) / TABLE[e] for e in d}
    r_table = {n: RU / table_mass(f) for n, f in SPECIES.items()}
    r_cea = {n: RU / cea_masses[n] for n in SPECIES}
    rel_r = {n: (r_cea[n] - r_table[n]) / r_table[n] for n in SPECIES}
    assert rel_a == pytest.approx(REL_ATOMIC_RECORD, abs=1.0e-9), rel_a
    assert r_table == pytest.approx(R_TABLE_RECORD, rel=1.0e-9), r_table
    assert r_cea == pytest.approx(R_CEA_RECORD, rel=1.0e-9), r_cea
    assert rel_r == pytest.approx(REL_R_RECORD, abs=1.0e-9), rel_r
    assert RU / MEAN_CEA / (RU / MEAN_TABLE) - 1.0 == pytest.approx(-MEAN_REL / (1.0 + MEAN_REL), abs=1.0e-9)
