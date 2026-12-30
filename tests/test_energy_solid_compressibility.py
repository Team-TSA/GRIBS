"""H-23 (ROADMAP 6): the optional solid_enthalpy.isothermal_compressibility_1_Pa (kappa_T) and volumetric_expansion_1_K
(alpha_V) of the burn-surface inflow (report 928 section 5).

With either of them the inflow is mdot*u_s(T, p), T = grain_far_temperature_K, rho = rho_p, dp = p - p_ref,
  u_s = h_s(T, p_ref) + (1 - alpha_V T) A/rho - (p/rho) exp(-kappa_T dp),   A = (1 - exp(-kappa_T dp))/kappa_T  (dp at 0).
The expected values are computed here from these expressions.  No CEA: the analytic backend (ReferenceConstantProvider).

Tolerances (rounding; eps = 2.2e-16).  |u_s| is 2e6 J/kg and the pressure terms are below 2e4 J/kg, so no sum cancels and
a handful of operations gives a relative error of order 1e-15: REL = 1e-12.  Differences of two such values cancel the large
common part: the error is a few eps times the magnitude of the operands, so the tolerance is ROUNDING = 64 eps times the sum
of the magnitudes of the operands.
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
from gribs.energy.balance import u_s_compressible
from gribs.energy.wiring import build_energy_inputs
from gribs.errors import ConfigurationError

ROOT = Path(__file__).resolve().parents[1]
G1 = json.loads((ROOT / "cases" / "golden" / "g1_reference_constant.json").read_text(encoding="utf-8"))

EPS = sys.float_info.epsilon
REL = 1.0e-12
ROUNDING = 64.0 * EPS

KAPPA_KEY, ALPHA_KEY = "isothermal_compressibility_1_Pa", "volumetric_expansion_1_K"
H_REF, T_REF, CP, T_GRAIN, P_REF = -2.0e6, 293.0, 1300.0, 313.0, 4.0e6
H_S = H_REF + CP * (T_GRAIN - T_REF)          # h_s(T_grain, p_ref)
KAPPA, ALPHA = 1.0e-8, 3.0e-4
SOLID = {"reference_J_kg": H_REF, "reference_temperature_K": T_REF, "cp_J_kgK": CP}
ENERGY = {
    "initial_fill": {"temperature_K": 300.0, "composition": "main_propellant_products", "element_tolerance": 1.0e-6},
    "wall": {"adiabatic": True},
    "burn_surface": {"form": "a", "grain_far_temperature_K": T_GRAIN, "solid_enthalpy": SOLID},
    "condensed": {"volume": "neglected",
                  "phases": [{"species": "Al2O3(a)", "phase": "solid", "density_kg_m3": 3990.0}], "transitions": []},
    "recovery": {"phase_fraction_tolerance": 1.0e-6, "root_tolerance": 1.0e-10, "plateau_edge_tolerance": 1.0e-6,
                 "temperature_search_K": [200.0, 8000.0], "start_temperatures_K": [600.0, 3000.0]},
    "propellant_formulas": {"NH4CLO4(I)": {"N": 1, "H": 4, "Cl": 1, "O": 4}, "C4H6,butadiene": {"C": 4, "H": 6}},
}
# pressures below, at and above p_ref
STATES = ((1.0e6, 2400.0, 1.0e-3), (2.5e6, 2400.0, 5.0e-3), (P_REF, 2800.0, 2.0e-3), (1.2e7, 3000.0, 3.0e-3))
KEYS = ({KAPPA_KEY: KAPPA, ALPHA_KEY: ALPHA}, {KAPPA_KEY: KAPPA}, {ALPHA_KEY: ALPHA}, {ALPHA_KEY: -ALPHA})


def document(solid_extra, **solver):
    surface = {**ENERGY["burn_surface"], "solid_enthalpy": {**SOLID, **solid_extra}}
    return {**G1, "two_phase_model": {**G1["two_phase_model"], "mode": "homogeneous_equilibrium"},
            "solver": {**G1["solver"], **solver}, "energy_model": {**ENERGY, "burn_surface": surface}}


def energy_config(**solid_extra):
    return gribs.config.loader.configuration_from_document(document(solid_extra)).config


def expected_u_s(p, rho, kappa, alpha):
    dp = p - P_REF
    decay = math.exp(-kappa * dp)
    A = dp if kappa == 0.0 else (1.0 - decay) / kappa
    return H_S + (1.0 - alpha * T_GRAIN) * A / rho - p / rho * decay


def model_and_state(c, p, T, x):
    model = ei._EnergyModel(c, build_energy_inputs(c))
    prov = model.inputs.provider
    M = p * geometry(x, c)[3] / (prov.R * T)
    y = [M, M * prov.tp(T, p, {}).u_J_per_kg, x, c.R_t0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
    return model, y


@pytest.mark.fast
@pytest.mark.parametrize("p,T,x", STATES)
@pytest.mark.parametrize("keys", KEYS)
def test_a_and_e_the_inflow_of_the_right_hand_side_is_mdot_u_s(keys, p, T, x):
    c = energy_config(reference_pressure_Pa=P_REF, **keys)
    model, y = model_and_state(c, p, T, x)
    k = model.terms(y, True)
    assert k["mdot_burn"] > 0.0 and k["mdot_burn"] == c.rho_p * k["Ab"] * k["r"]
    u = expected_u_s(k["p"], c.rho_p, keys.get(KAPPA_KEY, 0.0), keys.get(ALPHA_KEY, 0.0))
    assert k["burn_net"] == pytest.approx(k["mdot_burn"] * u, rel=REL, abs=0.0)
    dy = model.rhs(True)(0.0, y)
    assert dy[ei.IWB] == k["burn_net"]
    # the other right-hand sides are those of the run with the reference pressure only
    base, _ = model_and_state(energy_config(reference_pressure_Pa=P_REF), p, T, x)
    dy_base = base.rhs(True)(0.0, y)
    assert base.terms(y, True)["mdot_burn"] == k["mdot_burn"]
    for index in range(len(y)):
        if index not in (ei.IE, ei.IWB):
            assert dy[index] == dy_base[index]


@pytest.mark.fast
@pytest.mark.parametrize("p", (1.0e6, P_REF, 1.2e7))
def test_b_the_pressure_derivative_of_u_s(p):
    """du/dp|_T = -alpha_V T v + kappa_T p v, v = v_ref exp(-kappa_T dp).  Central difference, step 1e4 Pa: the truncation is
    of relative order (kappa_T step)^2 = 1e-8 and the rounding of the difference of values of 2e6 J/kg is below 1e-8 of the
    difference (0.1 J/kg or more), so 1e-6 is used."""
    rho, step = 1750.0, 1.0e4

    def u(q):
        return u_s_compressible(H_S, T_GRAIN, q, P_REF, rho, KAPPA, ALPHA)

    v = math.exp(-KAPPA * (p - P_REF)) / rho
    exact = -ALPHA * T_GRAIN * v + KAPPA * p * v
    assert (u(p + step) - u(p - step)) / (2.0 * step) == pytest.approx(exact, rel=1.0e-6, abs=0.0)


@pytest.mark.fast
@pytest.mark.parametrize("p,T,x", STATES)
def test_c_explicit_zeros_give_the_inflow_of_the_reference_pressure_alone(p, T, x):
    """Analytically mdot h_s(p) - p A_b r = mdot (h_s(p_ref) - p_ref/rho) = mdot u_s at kappa = alpha = 0; the two are
    computed by different operations, hence ROUNDING times the magnitudes of the operands (mdot h_s and p A_b r)."""
    zero, y = model_and_state(energy_config(reference_pressure_Pa=P_REF, **{KAPPA_KEY: 0.0, ALPHA_KEY: 0.0}), p, T, x)
    base, _ = model_and_state(energy_config(reference_pressure_Pa=P_REF), p, T, x)
    k0, kb = zero.terms(y, True), base.terms(y, True)
    scale = abs(kb["mdot_burn"] * H_S) + abs(kb["p"] * kb["Ab"] * kb["r"])
    assert abs(k0["burn_net"] - kb["burn_net"]) <= ROUNDING * scale


@pytest.mark.fast
@pytest.mark.parametrize("p", (1.0e6, P_REF, 1.2e7))
@pytest.mark.parametrize("kappa", (1.0e-12, 1.0e-16, 1.0e-20, 1.0e-300, 5.0e-324))
def test_d_u_s_is_continuous_at_zero_compressibility(kappa, p):
    """|u(kappa) - u(0)| <= kappa (|1 - alpha T| dp^2/2 + p |dp|)/rho to first order (factor 2 for the higher orders)."""
    rho = 1750.0
    dp = p - P_REF
    at_zero = u_s_compressible(H_S, T_GRAIN, p, P_REF, rho, 0.0, ALPHA)
    value = u_s_compressible(H_S, T_GRAIN, p, P_REF, rho, kappa, ALPHA)
    bound = 2.0 * kappa * (abs(1.0 - ALPHA * T_GRAIN) * dp * dp / 2.0 + p * abs(dp)) / rho
    assert abs(value - at_zero) <= bound + ROUNDING * (abs(value) + abs(at_zero))


@pytest.mark.fast
@pytest.mark.parametrize("key,bad", [(KAPPA_KEY, v) for v in (-1.0e-9, math.nan, math.inf, "1e-9", True, None)]
                         + [(ALPHA_KEY, v) for v in (math.nan, math.inf, -math.inf, "1e-4", False, None)])
def test_f_an_inadmissible_value_is_a_configuration_error(key, bad):
    with pytest.raises(ConfigurationError, match=f"{key}|non-finite"):
        energy_config(reference_pressure_Pa=P_REF, **{key: bad})


@pytest.mark.fast
@pytest.mark.parametrize("keys", ({KAPPA_KEY: KAPPA}, {ALPHA_KEY: ALPHA}, {KAPPA_KEY: 0.0}, {ALPHA_KEY: 0.0}))
def test_f_the_reference_pressure_is_required_with_either_key(keys):
    """Like the other cross-key rules it is a check of gribs.config.validate (energy_validation), which every run calls."""
    c = energy_config(**keys)
    with pytest.raises(ConfigurationError, match="reference_pressure_Pa is missing"):
        gribs.config.validate(c)
    with pytest.raises(ConfigurationError, match="reference_pressure_Pa is missing"):
        ei.run_model_energy(c)


@pytest.mark.fast
@pytest.mark.parametrize("extra", ({}, {"reference_pressure_Pa": P_REF}))
@pytest.mark.parametrize("p,T,x", STATES)
def test_g_the_omitted_keys_leave_the_inflow_as_before(extra, p, T, x):
    c = energy_config(**extra)
    solid = c.energy.burn_surface.solid_enthalpy
    assert solid.isothermal_compressibility_1_Pa is None and solid.volumetric_expansion_1_K is None
    model, y = model_and_state(c, p, T, x)
    k = model.terms(y, True)
    h_s = H_S if not extra else H_S + (k["p"] - P_REF) / c.rho_p
    assert k["burn_net"] == k["mdot_burn"] * h_s - k["p"] * k["Ab"] * k["r"]            # bit for bit


def settings_of_a_short_run(extra):
    loaded = gribs.config.loader.configuration_from_document(document(extra, burning_time_limit_s=0.002))
    outcome = ep.run_energy_case(loaded)
    assert outcome.error is None
    return outcome.energy_model["settings"]["burn_surface"]["solid_enthalpy"]


@pytest.mark.integration
@pytest.mark.parametrize("extra", ({}, {"reference_pressure_Pa": P_REF},
                                   {"reference_pressure_Pa": P_REF, KAPPA_KEY: KAPPA},
                                   {"reference_pressure_Pa": P_REF, ALPHA_KEY: ALPHA}))
def test_g_the_output_settings_carry_the_keys_only_when_they_are_given(extra):
    assert settings_of_a_short_run(extra) == {**SOLID, **extra}


@pytest.mark.integration
def test_h_the_keys_of_a_loaded_configuration_act_over_a_run():
    def run(**extra):
        return ei.run_model_energy(energy_config_short(reference_pressure_Pa=P_REF, **extra))

    def energy_config_short(**extra):
        return gribs.config.loader.configuration_from_document(document(extra, burning_time_limit_s=0.002)).config

    base, new = run(), run(**{KAPPA_KEY: KAPPA, ALPHA_KEY: ALPHA})
    model = new["model"]
    nodes = new["sol_burn"].y.T
    assert len(nodes) > 1 and nodes[-1][ei.IMG] > 0.0
    for y in nodes:
        k = model.terms(y, True)
        u = expected_u_s(k["p"], model.c.rho_p, KAPPA, ALPHA)
        assert k["burn_net"] == pytest.approx(k["mdot_burn"] * u, rel=REL, abs=0.0)
    t = min(base["sol_burn"].t[-1], new["sol_burn"].t[-1])
    y_base, y_new = base["sol_burn"].sol(t), new["sol_burn"].sol(t)
    # accumulated inflow per generated mass differs from that of the run without the keys by more than the solver tolerance
    assert abs(y_new[ei.IWB] / y_new[ei.IMG] - y_base[ei.IWB] / y_base[ei.IMG]) > 1.0e-6 * abs(H_S)


# the text of a run without kappa_T and alpha_V, written out so that a change of any byte is seen
FORM_A_TEXT = (
    "A: the burn-surface term is written on the solid side, form (a): mdot_burn*h_s - p*A_b*r, with h_s evaluated at the far "
    "temperature of the grain (T_grain_inf) on the absolute enthalpy basis; heat through the burn surface is included by that "
    "evaluation and not added separately (contract 164 sections 1b, 2b-4.3)")


@pytest.mark.integration
@pytest.mark.parametrize("extra,compressible", (
    ({}, False),
    ({"reference_pressure_Pa": P_REF}, False),
    ({"reference_pressure_Pa": P_REF, KAPPA_KEY: KAPPA}, True),
    ({"reference_pressure_Pa": P_REF, ALPHA_KEY: ALPHA}, True),
    ({"reference_pressure_Pa": P_REF, KAPPA_KEY: KAPPA, ALPHA_KEY: ALPHA}, True),
    ({"reference_pressure_Pa": P_REF, KAPPA_KEY: 0.0}, True),
    ({"reference_pressure_Pa": P_REF, ALPHA_KEY: 0.0}, True),
))
def test_i_the_interpretation_text_follows_the_inflow_of_the_right_hand_side(extra, compressible):
    loaded = gribs.config.loader.configuration_from_document(document(extra, burning_time_limit_s=0.002))
    outcome = ep.run_energy_case(loaded)
    assert outcome.error is None
    text = outcome.energy_model["burn_surface_interpretation"]
    if compressible:
        assert text == ep.BURN_SURFACE_INTERPRETATION_COMPRESSIBLE
        assert text.startswith("A:") and "mdot_burn*u_s(T, p)" in text
    else:
        assert text == FORM_A_TEXT
    # the same configuration in the right-hand side, at a pressure away from p_ref
    p, T, x = STATES[-1]
    model, y = model_and_state(loaded.config, p, T, x)
    k = model.terms(y, True)
    if compressible:
        u = u_s_compressible(H_S, T_GRAIN, k["p"], P_REF, loaded.config.rho_p,
                             extra.get(KAPPA_KEY, 0.0), extra.get(ALPHA_KEY, 0.0))
        assert k["burn_net"] == k["mdot_burn"] * u
    else:
        h_s = H_S if not extra else H_S + (k["p"] - P_REF) / loaded.config.rho_p
        assert k["burn_net"] == k["mdot_burn"] * h_s - k["p"] * k["Ab"] * k["r"]
