"""Scale and zero-reference regressions for the integrated curvature error."""

from math import isnan, sqrt

import pytest

from examples.verify_cantilever import benchmark_beam
from structura_fea import CantileverSolution, solve_cantilever
from structura_fea._postprocessing import energy_error


@pytest.mark.parametrize("load", [0.0, 1e-175, -1e175])
def test_energy_norm_load_range(load: float) -> None:
    """Use the quartic interpolation remainder for a two-element uniform mesh."""
    beam = benchmark_beam()
    fem = solve_cantilever(beam, 2, distributed_load=load)
    exact = CantileverSolution(beam, distributed_load=load)
    absolute, relative = energy_error(fem, exact)
    if load == 0:
        assert absolute == 0 and isnan(relative)
    else:
        # Both norms scale linearly with load. A zero absolute floor detects
        # underflow and the relative bound allows coarse-mesh solve roundoff.
        expected = abs(load) * 0.75**2 * sqrt(1.5 / (720 * 62500))
        assert absolute == pytest.approx(expected, rel=2e-12, abs=0)
        assert relative == pytest.approx(1 / 24, rel=2e-12, abs=0)
