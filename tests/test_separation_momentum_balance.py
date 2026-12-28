"""The closed form's separated branch against the momentum balance (ROADMAP items 9, 3; K-H25-41 (a)).  No CEA.

Earlier measurements: report 383 (run r630) and report 932 (AUTO-20261228-07, run r1047, derivation in its
PRE_REGISTRATION and Q1/Q2).  For the same chamber state, F(use_separation true) - F(use_separation false) equals
I + X with I = integral[A_sep -> A_e] (p_a - p) dA and X = (1 - eta_F Cd) mdot_i (v_e - v_sep), mdot_i the flow at Cd = 1.
X = 0 for eta_F = Cd = 1; X appears because eta_F and Cd multiply the momentum flux only, not the pressure term.

Premises: quasi-one-dimensional steady flow, no wall friction or heat loss, isentropic up to the separation point, and
the wall pressure downstream of it equal to p_a.  sep_ratio is an empirical closure for p_sep = sep_ratio p_a; the
balance does not determine it and this test does not check its value.

The expected value is computed here from the isentropic relations in the pressure variable (mass flux G(p) = rho u),
with A(p) = mdot_i / G(p) and p(A) by root finding on the supersonic branch.  It does not use the area-Mach relation or
the product's separated branch.

Tolerance rel 1e-9 on the thrust difference: report 932 Q1 records at most 1.5e-14 relative difference between the
product's terms and the independent formulas; the roots here use rtol 8.9e-16 and the quadrature epsrel 1e-12; the
difference of the two thrusts loses about two digits to cancellation.  1e-9 is above these and below X / I of the
second point, which is asserted.
"""
import math

import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from test_energy_numerical_path import R_GAS, At0, closed, make_config

T0, P0, EPS, GAM, P_A, SEP = 3500.0, 5.0e6, 1.7, 1.4, 2.0e6, 0.4
REL = 1.0e-9


def _velocity(p):
    return math.sqrt(2.0 * GAM / (GAM - 1.0) * R_GAS * T0 * (1.0 - (p / P0) ** ((GAM - 1.0) / GAM)))


def _mass_flux(p):
    return P0 / (R_GAS * T0) * (p / P0) ** (1.0 / GAM) * _velocity(p)


def _integral_and_extra(eta_F, Cd):
    p_star = P0 * (2.0 / (GAM + 1.0)) ** (GAM / (GAM - 1.0))
    mdot_i = _mass_flux(p_star) * At0
    A_e, p_sep = EPS * At0, SEP * P_A
    A_sep = mdot_i / _mass_flux(p_sep)

    def pressure(A):   # supersonic branch: G rises with p below p_star
        return brentq(lambda p: _mass_flux(p) - mdot_i / A, 1.0, p_star, xtol=1.0e-9, rtol=8.9e-16)

    assert At0 < A_sep < A_e
    integral, _ = quad(lambda A: P_A - pressure(A), A_sep, A_e, epsabs=0.0, epsrel=1.0e-12)
    extra = (1.0 - eta_F * Cd) * mdot_i * (_velocity(pressure(A_e)) - _velocity(p_sep))
    return integral, extra


@pytest.mark.fast
@pytest.mark.parametrize("eta_F, Cd", [(1.0, 1.0), (0.95, 0.98)])
def test_separated_minus_attached_thrust_is_the_pressure_integral(eta_F, Cd):
    out = {}
    for use_separation in (True, False):
        c = make_config(p_a=P_A, use_separation=use_separation, sep_ratio=SEP, eta_thrust=eta_F, Cd=Cd)
        out[use_separation] = closed(c, T0, P0, EPS, gamma=GAM)
    assert out[True]["regime"] == "separated" and out[False]["regime"] == "choked"
    integral, extra = _integral_and_extra(eta_F, Cd)
    assert integral > 0.0
    if eta_F * Cd != 1.0:
        assert abs(extra) > 100.0 * REL * integral        # the tolerance resolves the additional term
    assert out[True]["F"] - out[False]["F"] == pytest.approx(integral + extra, rel=REL, abs=0.0)
