"""H-23 (ROADMAP 6): at which pressure h_s of the burn-surface inflow is evaluated, and mdot*h_s - p*A_b*r against mdot*u_s.

Recorded values only; no cause or correctness is judged here.  Where the inflow is built (read from the source):
- src/gribs/simulation/energy_integrator.py:75  self.h_s = h_s_for_burn_surface(...) is computed ONCE in the constructor.
- src/gribs/energy/balance.py:73-77  h_s_at(T, solid) = reference_J_kg + cp_J_kgK*(T - reference_temperature_K); no pressure argument.
- src/gribs/energy/balance.py:80-89  h_s_for_burn_surface(surface, *, products_enthalpy_basis) evaluates it at grain_far_temperature_K;
  no pressure argument.  So h_s does not depend on the chamber pressure p.
- src/gribs/simulation/energy_integrator.py:125  burn_net = burn_surface_term(mdot_burn, self.h_s, p, Ab, r, form=...) with the
  chamber pressure p of the recovered state (p_s of the formula is the chamber pressure).
- src/gribs/energy/balance.py:103-104  form "a": mdot*h_s - p_s*A_b*r (the p*A_b*r term is present).
- src/gribs/energy/balance.py:105-116  form "b": mdot*u_s, only after checking mdot = rho_s*A_b*r and h_s = u_s + p_s/rho_s (1e-9 relative).
  The integrator passes no u_s / rho_s, so form "b" is not reachable from the integrator; it is exercised here on balance.py directly.

Synthetic inputs: h_s(300 K) = -3.0e6 + 1800*(300 - 298.15) = -2996670 J/kg, rho_s = 1750 kg/m^3, A_b = 0.05 m^2, r = 0.01 m/s,
mdot = rho_s*A_b*r = 0.875 kg/s, so mdot*h_s = -2622086.25 W and p*A_b*r = p*5e-4 W.
"""
import inspect

import pytest

from gribs.energy import balance
from gribs.energy.balance import ABSOLUTE_ENTHALPY_BASIS, burn_surface_term, h_s_for_burn_surface
from gribs.energy.config_model import BurnSurface, SolidEnthalpy

RHO, AB, R = 1750.0, 0.05, 0.01
MDOT = RHO * AB * R
SURFACE = BurnSurface(form="a", grain_far_temperature_K=300.0,
                      solid_enthalpy=SolidEnthalpy(reference_J_kg=-3.0e6, reference_temperature_K=298.15, cp_J_kgK=1800.0))
H_S = -2996670.0
MDOT_HS = -2622086.25

# chamber pressure [Pa] -> (p*A_b*r [W], form "a" inflow [W])
RECORDED = {
    1.0e6: (500.0, -2622586.25),
    5.0e6: (2500.0, -2624586.25),
    1.0e7: (5000.0, -2627086.25),
}


def test_h_s_has_no_pressure_argument_and_is_the_recorded_value():
    for fn in (balance.h_s_at, h_s_for_burn_surface):
        assert not any("p" == n or "press" in n for n in inspect.signature(fn).parameters)
    assert h_s_for_burn_surface(SURFACE, products_enthalpy_basis=ABSOLUTE_ENTHALPY_BASIS) == pytest.approx(H_S, rel=1e-12)
    assert MDOT == pytest.approx(0.875, rel=1e-12)
    assert MDOT * H_S == pytest.approx(MDOT_HS, rel=1e-12)


@pytest.mark.parametrize("p", sorted(RECORDED))
def test_form_a_inflow_at_each_pressure(p):
    h_s = h_s_for_burn_surface(SURFACE, products_enthalpy_basis=ABSOLUTE_ENTHALPY_BASIS)
    pwork, inflow = RECORDED[p]
    assert h_s == pytest.approx(H_S, rel=1e-12)            # same h_s at every p
    assert p * AB * R == pytest.approx(pwork, rel=1e-12)
    assert burn_surface_term(MDOT, h_s, p, AB, R, form="a") == pytest.approx(inflow, rel=1e-12)
    assert burn_surface_term(MDOT, h_s, p, AB, R, form="a") == pytest.approx(MDOT * h_s - pwork, rel=1e-12)


@pytest.mark.parametrize("p", sorted(RECORDED))
def test_form_b_mdot_u_s_equals_form_a_when_identities_hold(p):
    h_s = H_S
    u_s = h_s - p / RHO                                    # h_s = u_s + p_s/rho_s
    a = burn_surface_term(MDOT, h_s, p, AB, R, form="a")
    b = burn_surface_term(MDOT, h_s, p, AB, R, form="b", u_s=u_s, rho_s=RHO)
    assert b == pytest.approx(MDOT * u_s, rel=1e-12)
    assert b == pytest.approx(RECORDED[p][1], rel=1e-12)
    assert abs(a - b) < 1.0e-6                             # recorded difference [W]: 0 to rounding


def test_form_b_with_u_s_not_following_p_is_rejected():
    """A u_s fixed at the 1e6 Pa value, used at 1e7 Pa, violates h_s = u_s + p/rho_s: ValueError (balance.py:114-115)."""
    u_s_1e6 = H_S - 1.0e6 / RHO
    with pytest.raises(ValueError, match="h_s = u_s"):
        burn_surface_term(MDOT, H_S, 1.0e7, AB, R, form="b", u_s=u_s_1e6, rho_s=RHO)
    # the gap between the two forms for that u_s: mdot*(u_s_1e6) vs the form a value at 1e7 Pa
    gap = burn_surface_term(MDOT, H_S, 1.0e7, AB, R, form="a") - MDOT * u_s_1e6
    assert gap == pytest.approx(-(1.0e7 - 1.0e6) * AB * R, rel=1e-9)   # = -4500 W
