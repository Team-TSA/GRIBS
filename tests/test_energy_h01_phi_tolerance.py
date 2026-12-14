"""H-01 (ROADMAP item 10): record of the product's phase-fraction tolerance read in report 740 Q3 (AUTO-20261214-08).

Report 740 Q3 found one place where the product compares phi with a tolerance: src/gribs/energy/recovery.py, _Solver.on_plateau,
`tol = self.rec.plateau_edge_tolerance; if frac < -tol or frac > 1.0 + tol: raise StateRecoveryError` (the second row of the Q3
table, the dphi comparison against phase_fraction_tolerance in the multi-start agreement check, compares starting points with
each other, not phi with the exact phi).  The value 1e-6 is a config INPUT (RecoverySettings), not a product default; it is set
here exactly as in the report's LOAD config.  The tests below only record the behaviour at the edge of that tolerance with a
SYNTHETIC provider (no CEA): frac = (E_cv - E-)/(E+ - E-) at -0.5e-6 / 1 + 0.5e-6 (inside, accepted and clipped to 0 / 1) and
at -2e-6 / 1 + 2e-6 (outside, StateRecoveryError).  The product code is not changed.
"""
import pytest

from gribs.energy import recovery
from gribs.energy.exceptions import StateRecoveryError
from gribs.energy.recovery import plateau_phase_fraction

from test_energy_recovery_plateau import B_E, CONDENSED, RECOVERY, TRANSITION, V_FREE, Melting, bounds

TOL = 1.0e-6


def solver_with_E(E):
    return recovery._Solver(E, V_FREE, B_E, Melting(), CONDENSED, RECOVERY)


def E_at_fraction(frac):
    b = bounds()
    return b.E_minus + frac * (b.E_plus - b.E_minus)


@pytest.mark.fast
def test_recorded_tolerance_value_is_the_report_740_config_input():
    assert RECOVERY.plateau_edge_tolerance == TOL
    assert RECOVERY.phase_fraction_tolerance == TOL


@pytest.mark.fast
@pytest.mark.parametrize("frac, phi_expected", [(-0.5 * TOL, 0.0), (1.0 + 0.5 * TOL, 1.0), (0.0, 0.0), (1.0, 1.0), (0.5, 0.5)])
def test_phi_inside_the_edge_tolerance_is_accepted(frac, phi_expected):
    b = bounds()
    E = E_at_fraction(frac)
    assert plateau_phase_fraction(E, b.E_minus, b.E_plus) == pytest.approx(frac, abs=1.0e-9)
    st = solver_with_E(E).on_plateau(TRANSITION)
    assert st.on_plateau is True
    assert st.phi == pytest.approx(phi_expected, abs=1.0e-9)


@pytest.mark.fast
@pytest.mark.parametrize("frac", [-2.0 * TOL, 1.0 + 2.0 * TOL])
def test_phi_outside_the_edge_tolerance_raises(frac):
    with pytest.raises(StateRecoveryError):
        solver_with_E(E_at_fraction(frac)).on_plateau(TRANSITION)
