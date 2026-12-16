"""Field sampling and energy errors shared by the dashboard and benchmarks."""

from math import hypot, nan, sqrt

import numpy as np
from numpy.typing import NDArray

from .analytical import CantileverSolution
from .fem_result import FEMSolution

ELEMENT_COUNTS = (1, 2, 4, 8, 16, 32, 64)
Columns = dict[str, NDArray[np.float64]]


def energy_error(fem: FEMSolution, exact: CantileverSolution) -> tuple[float, float]:
    """Return curvature error in √J and its ratio to the exact norm (NaN if zero)."""
    rigidity = fem.beam.flexural_rigidity
    points, weights = np.polynomial.legendre.leggauss(3)
    error_norm = exact_norm = 0.0
    for left, right in zip(fem.mesh.nodes[:-1], fem.mesh.nodes[1:]):
        half = (right - left) / 2
        for point, weight in zip(points, weights):
            x = left + half * (1 + point)
            curvature = exact.bending_moment(x) / rigidity
            # Accumulate weighted magnitudes without squaring tiny or large loads.
            scale = sqrt(half * weight) * sqrt(rigidity)
            error_norm = hypot(error_norm, scale * (curvature - fem.curvature(x)))
            exact_norm = hypot(exact_norm, scale * curvature)
    return error_norm, error_norm / exact_norm if exact_norm else nan


def sample_fields(fem: FEMSolution, exact: CantileverSolution) -> Columns:
    """Sample 129 equally spaced span stations, including the clamp and tip."""
    x = np.linspace(0.0, fem.beam.length, 129)
    fields = {
        "w_fem_m": fem.displacement,
        "w_exact_m": exact.displacement,
        "theta_fem_rad": fem.rotation,
        "theta_exact_rad": exact.rotation,
        "shear_fem_N": fem.equilibrium_shear_force,
        "shear_exact_N": exact.shear_force,
        "moment_equilibrium_Nm": fem.equilibrium_bending_moment,
        "moment_curvature_Nm": fem.bending_moment,
        "moment_exact_Nm": exact.bending_moment,
    }
    return {
        "x_m": x,
        **{key: np.array([field(s) for s in x]) for key, field in fields.items()},
    }
