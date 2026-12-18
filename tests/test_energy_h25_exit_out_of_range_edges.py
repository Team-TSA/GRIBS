"""H-25 remainder (2) (ROADMAP item 1): edges of the w_Al interval where the numerical path raises ExitOutOfRangeError.

Source: report 825 (run r963, tools/q1_state.py), contract 164 section 11 H-25.  p_c = 1 MPa, k = 1.5, eps = 4, A_t = 1e-3 m^2.
RECORDED values of what the code returned in that run (real CEA); the test pins them and does not judge whether they are correct.
No behaviour is changed.  The input is built by run() of test_energy_h25_exit_out_of_range_w064.py.
Recorded: w_Al 0.060 and 0.066 go through without an exception; 0.061 and 0.065 raise ExitOutOfRangeError
(code E_ENERGY_EXIT_OUT_OF_RANGE) with "G stops decreasing at p = 605236 Pa" (0.061) and "560565 Pa" (0.065).
Without the official cea package the module is skipped.
"""
import re

import pytest

pytest.importorskip("cea")

from gribs.energy.exceptions import ExitOutOfRangeError  # noqa: E402
from test_energy_h25_exit_out_of_range_w064 import run  # noqa: E402

FOLD = {0.061: 605236.0, 0.065: 560565.0}


@pytest.mark.parametrize("w_al", [0.061, 0.065])
def test_h25_edge_raises_exit_out_of_range(w_al):
    with pytest.raises(ExitOutOfRangeError) as caught:
        run(w_al)
    assert type(caught.value) is ExitOutOfRangeError
    assert caught.value.code == "E_ENERGY_EXIT_OUT_OF_RANGE"
    m = re.search(r"G stops decreasing at p = ([0-9.eE+-]+) Pa", str(caught.value))
    assert m is not None and float(m.group(1)) == pytest.approx(FOLD[w_al], rel=1.0e-3)


@pytest.mark.parametrize("w_al", [0.060, 0.066])
def test_h25_edge_goes_through(w_al):
    run(w_al)
