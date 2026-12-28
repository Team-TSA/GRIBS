"""H-23 (ROADMAP 6): the optional solid_enthalpy.reference_pressure_Pa of the burn-surface inflow (report 928 section 5).

With it, h_s(p) = h_s(p_ref) + (p - p_ref)/rho_p, so form (a) gives mdot*h_s(p) - p*A_b*r = mdot*(h_s(p_ref) - p_ref/rho_p)
= mdot*u_s (mdot = rho_p*A_b*r); it differs from the calculation without the key by mdot*(p - p_ref)/rho_p.  No CEA: the
analytic backend (ReferenceConstantProvider) is used.

Tolerances (rounding; eps = 2.2e-16).  Inflow term: the operands are mdot*h_s(p) and p*A_b*r.  Here |h_s| is 2e6..3e6 J/kg and
p/rho_p is at most 1.5e4 J/kg, so neither subtraction cancels more than a factor 1.01 and a handful of operations gives a
relative error of order 1e-15: REL = 1e-12.  Differences of two inflow terms (or of two right-hand sides) cancel the large
common part: the error is a few eps times the magnitude of the operands, not of the difference, so the tolerance is
ROUNDING = 64 eps times the sum of the magnitudes of the operands.
"""
import json
import math
import sys
from pathlib import Path

import pytest

import gribs.config.loader
import gribs.simulation.energy_integrator as ei
import gribs.simulation.energy_postprocess as ep
from gribs.config import geometry
from gribs.energy.balance import burn_surface_term, h_s_at_pressure
from gribs.energy.wiring import build_energy_inputs
from gribs.errors import ConfigurationError

ROOT = Path(__file__).resolve().parents[1]
G1 = json.loads((ROOT / "cases" / "golden" / "g1_reference_constant.json").read_text(encoding="utf-8"))

EPS = sys.float_info.epsilon
REL = 1.0e-12
ROUNDING = 64.0 * EPS

H_REF, P_REF = -2.0e6, 4.0e6
SOLID = {"reference_J_kg": H_REF, "reference_temperature_K": 293.0, "cp_J_kgK": 1300.0}
ENERGY = {
    "initial_fill": {"temperature_K": 300.0, "composition": "main_propellant_products", "element_tolerance": 1.0e-6},
    "wall": {"adiabatic": True},
    "burn_surface": {"form": "a", "grain_far_temperature_K": 293.0, "solid_enthalpy": SOLID},
    "condensed": {"volume": "neglected",
                  "phases": [{"species": "Al2O3(a)", "phase": "solid", "density_kg_m3": 3990.0}], "transitions": []},
    "recovery": {"phase_fraction_tolerance": 1.0e-6, "root_tolerance": 1.0e-10, "plateau_edge_tolerance": 1.0e-6,
                 "temperature_search_K": [200.0, 8000.0], "start_temperatures_K": [600.0, 3000.0]},
    "propellant_formulas": {"NH4CLO4(I)": {"N": 1, "H": 4, "Cl": 1, "O": 4}, "C4H6,butadiene": {"C": 4, "H": 6}},
}
PRESSURES = (1.0e5, 2.5e6, P_REF, 8.0e6, 2.0e7)


def energy_config(**solid_extra):
    surface = {**ENERGY["burn_surface"], "solid_enthalpy": {**SOLID, **solid_extra}}
    doc = {**G1, "two_phase_model": {**G1["two_phase_model"], "mode": "homogeneous_equilibrium"},
           "energy_model": {**ENERGY, "burn_surface": surface}}
    return gribs.config.loader.configuration_from_document(doc).config


@pytest.mark.fast
@pytest.mark.parametrize("p", PRESSURES)
def test_inflow_term_is_mdot_u_s_and_differs_from_the_constant_h_s_by_mdot_dp_over_rho(p):
    rho, Ab, r = 1750.0, 0.05, 0.01
    mdot = rho * Ab * r
    with_ref = burn_surface_term(mdot, h_s_at_pressure(H_REF, p, P_REF, rho), p, Ab, r)
    without = burn_surface_term(mdot, H_REF, p, Ab, r)
    assert with_ref == pytest.approx(mdot * (H_REF - P_REF / rho), rel=REL, abs=0.0)        # (a): no p on the right
    scale = abs(with_ref) + abs(without)
    assert abs((with_ref - without) - mdot * (p - P_REF) / rho) <= ROUNDING * scale         # (c)
    if p == P_REF:
        assert with_ref == without                                                          # (b)


@pytest.mark.fast
@pytest.mark.parametrize("p,T,x", ((6.0e6, 2800.0, 1.0e-3), (1.2e7, 3000.0, 3.0e-3), (2.5e6, 2400.0, 5.0e-3)))
def test_the_right_hand_side_of_the_integrator(p, T, x):
    c_old, c_new = energy_config(), energy_config(reference_pressure_Pa=P_REF)
    old = ei._EnergyModel(c_old, build_energy_inputs(c_old))
    new = ei._EnergyModel(c_new, build_energy_inputs(c_new))
    V = geometry(x, c_old)[3]
    prov = old.inputs.provider
    M = p * V / (prov.R * T)
    y = [M, M * prov.tp(T, p, {}).u_J_per_kg, x, c_old.R_t0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    k_old, k_new = old.terms(y, True), new.terms(y, True)
    dy_old, dy_new = old.rhs(True)(0.0, y), new.rhs(True)(0.0, y)
    mdot, p_rec, rho = k_old["mdot_burn"], k_old["p"], c_old.rho_p
    assert mdot > 0.0 and k_new["mdot_burn"] == mdot and k_new["p"] == p_rec
    # omitted: the previous expression, bit for bit
    assert k_old["burn_net"] == mdot * H_REF - p_rec * k_old["Ab"] * k_old["r"]
    assert k_new["burn_net"] == pytest.approx(mdot * (H_REF - P_REF / rho), rel=REL, abs=0.0)
    expected = mdot * (p_rec - P_REF) / rho
    scale = abs(k_old["burn_net"]) + abs(k_new["burn_net"]) + abs(k_old["mdot_out"] * k_old["H0_out"])
    for index in (ei.IE, ei.IWB):
        assert abs((dy_new[index] - dy_old[index]) - expected) <= ROUNDING * scale
    assert abs(expected) > 1.0e3 * ROUNDING * scale                  # the difference is resolved by the tolerance
    assert len(dy_new) == len(dy_old) == len(y)
    for index in range(len(y)):
        if index not in (ei.IE, ei.IWB):
            assert dy_new[index] == dy_old[index]


@pytest.mark.fast
def test_the_key_is_optional_and_read_as_a_float():
    assert energy_config().energy.burn_surface.solid_enthalpy.reference_pressure_Pa is None
    value = energy_config(reference_pressure_Pa=101325).energy.burn_surface.solid_enthalpy.reference_pressure_Pa
    assert type(value) is float and value == 101325.0


@pytest.mark.integration
@pytest.mark.parametrize("extra", ({}, {"reference_pressure_Pa": P_REF}))
def test_the_output_settings_carry_the_key_only_when_it_is_given(extra):
    surface = {**ENERGY["burn_surface"], "solid_enthalpy": {**SOLID, **extra}}
    doc = {**G1, "two_phase_model": {**G1["two_phase_model"], "mode": "homogeneous_equilibrium"},
           "solver": {**G1["solver"], "burning_time_limit_s": 0.002},
           "energy_model": {**ENERGY, "burn_surface": surface}}
    outcome = ep.run_energy_case(gribs.config.loader.configuration_from_document(doc))
    assert outcome.error is None
    solid = outcome.energy_model["settings"]["burn_surface"]["solid_enthalpy"]
    assert solid == {**SOLID, **extra}


def short_run(**solid_extra):
    """A 2 ms run of run_model_energy from the loaded configuration; the inputs (ReferenceConstantProvider) are built by it."""
    surface = {**ENERGY["burn_surface"], "solid_enthalpy": {**SOLID, **solid_extra}}
    doc = {**G1, "two_phase_model": {**G1["two_phase_model"], "mode": "homogeneous_equilibrium"},
           "solver": {**G1["solver"], "burning_time_limit_s": 0.002},
           "energy_model": {**ENERGY, "burn_surface": surface}}
    return ei.run_model_energy(gribs.config.loader.configuration_from_document(doc).config)


@pytest.mark.integration
@pytest.mark.parametrize("p_ref,sign", ((1.0e4, 1.0), (5.0e7, -1.0)))
def test_the_key_of_the_configuration_acts_over_the_whole_run(p_ref, sign):
    """p_ref below (above) every chamber pressure of both runs: mdot*(p - p_ref)/rho_p is positive (negative), and at the same
    times the run with the key has the larger (smaller) chamber energy and temperature.  The margin 1e-6 (relative) is above
    the solver's rtol, so the sign is not that of the integration error.

    Inflow: with the key, dW_burn/dt = c*mdot_burn with the constant c = h_s(p_ref) - p_ref/rho_p.  The solver's step is a
    linear combination of the right-hand sides, so W_burn = c*m_gen at every node up to the rounding of the accumulated sums
    (REL = 1e-12 allows some thousands of eps), whatever the pressure of the node."""
    old, new = short_run(), short_run(reference_pressure_Pa=p_ref)
    model = new["model"]
    rho = model.c.rho_p
    constant = H_REF - p_ref / rho
    t_end = min(old["sol_burn"].t[-1], new["sol_burn"].t[-1])
    for run in (old, new):
        for y in run["sol_burn"].y.T:
            assert sign * (run["model"].terms(y, True)["p"] - p_ref) > 0.0
    for t in (0.25 * t_end, 0.5 * t_end, t_end):
        y_old, y_new = old["sol_burn"].sol(t), new["sol_burn"].sol(t)
        assert sign * (y_new[ei.IE] - y_old[ei.IE]) > 1.0e-6 * abs(y_old[ei.IE])
        T_old, T_new = old["model"].terms(y_old, True)["T"], model.terms(y_new, True)["T"]
        assert sign * (T_new - T_old) > 1.0e-6 * T_old
    nodes = new["sol_burn"].y.T
    assert len(nodes) > 1 and nodes[-1][ei.IMG] > 0.0
    for y in nodes:
        k = model.terms(y, True)
        assert k["burn_net"] == pytest.approx(k["mdot_burn"] * constant, rel=REL, abs=0.0)
        assert y[ei.IWB] == pytest.approx(constant * y[ei.IMG], rel=REL, abs=0.0)


@pytest.mark.fast
@pytest.mark.parametrize("bad", (0.0, -1.0e5, math.nan, math.inf, "4.0e6", True, None))
def test_an_inadmissible_value_is_a_configuration_error(bad):
    with pytest.raises(ConfigurationError, match="reference_pressure_Pa|non-finite"):
        energy_config(reference_pressure_Pa=bad)
