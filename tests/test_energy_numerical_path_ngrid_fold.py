"""H-25 (ROADMAP items 1, 4): n_grid 200/300/400 of the w_Al 0.064 state (report 847 Q2, run r980).
RECORDED values of what the code returned (real CEA); the test pins them and does not judge whether they are correct.
No behaviour is changed.  State: p_c 1 MPa, k 1.5, w_Al 0.064, eps 4, p_a 1000 Pa (built by run() of
test_energy_h25_exit_range_ngrid.py).  Recorded: n_grid 200 -> exit_state choked_supersonic, p_e 38630.54 Pa;
n_grid 300 -> ExitOutOfRangeError, "G stops decreasing at p = 566012.350 Pa" (supersonic scan folds at i_fold 5);
n_grid 400 -> 569099.29 Pa (same message).  i_root / i_fold are not in the public return value and are not pinned.
Without the official cea package the module is skipped.
"""
import re

import pytest

pytest.importorskip("cea")

from gribs.energy.exceptions import ExitOutOfRangeError  # noqa: E402
import test_energy_h25_exit_range_ngrid as ng  # noqa: E402


def _fold_p(n_grid):
    with pytest.raises(ExitOutOfRangeError) as caught:
        ng.run(0.064, n_grid)
    assert caught.value.code == "E_ENERGY_EXIT_OUT_OF_RANGE"
    m = re.search(r"G stops decreasing at p = ([0-9.eE+-]+) Pa", str(caught.value))
    assert m is not None
    return float(m.group(1))


def test_w064_ngrid200_exit_is_choked_supersonic_with_recorded_pe():
    res = ng.run(0.064, 200)
    assert res.exit_class == "choked_supersonic"
    assert res.p_e == pytest.approx(38630.54, rel=1.0e-6)


def test_w064_ngrid300_folds_at_recorded_pressure():
    assert _fold_p(300) == pytest.approx(566012.350, rel=1.0e-6)


def test_w064_ngrid400_folds_at_recorded_pressure_above_ngrid300():
    p400 = _fold_p(400)
    assert p400 == pytest.approx(569099.29, rel=1.0e-6)
    assert p400 > 566012.350
