"""Two-node Euler–Bernoulli bending element with local DOFs [w₁, θ₁, w₂, θ₂]."""

from numbers import Integral

import numpy as np
from numpy.typing import NDArray

from ._validation import finite_real, positive_real


def hermite_shape(xi: float, length: float, derivative: int = 0) -> NDArray[np.float64]:
    """Evaluate the cubic Hermite row at local fraction xi in [0, 1].

    length is the element length in metres. Multiplying the returned row by
    the nodal DOFs gives displacement (m), rotation (rad), or curvature (1/m)
    for physical x-derivative orders 0, 1, or 2, respectively.
    """
    xi = finite_real(xi, "xi")
    length = positive_real(length, "length")
    if not 0.0 <= xi <= 1.0:
        raise ValueError("xi must be between 0 and 1")
    if isinstance(derivative, bool) or not isinstance(derivative, Integral):
        raise TypeError("derivative must be an integer")
    left = 1.0 - xi
    if derivative == 0:
        return np.array(
            [
                left**2 * (1 + 2 * xi),
                length * (xi * left**2),
                xi**2 * (3 - 2 * xi),
                -length * (xi**2 * left),
            ]
        )
    if derivative == 1:
        slope = 6 * xi * left / length
        return np.array([-slope, left * (1 - 3 * xi), slope, xi * (3 * xi - 2)])
    if derivative == 2:
        curvature = (12 * xi - 6) / length / length
        return np.array(
            [curvature, (6 * xi - 4) / length, -curvature, (6 * xi - 2) / length]
        )
    raise ValueError("derivative must be 0, 1 or 2")


def element_stiffness(flexural_rigidity: float, length: float) -> NDArray[np.float64]:
    """Integrate EI N''ᵀN'' for constant EI (N·m²) and element length (m).

    The matrix maps [m, rad, m, rad] to end forces and couples [N, N·m, N, N·m].
    """
    rigidity = positive_real(flexural_rigidity, "flexural_rigidity")
    length = positive_real(length, "length")
    base = rigidity / length
    coupling = (base / length) * 6
    translation = (base / length / length) * 12
    rotation = base * 4
    cross_rotation = base * 2
    stiffness = np.array(
        [
            [translation, coupling, -translation, coupling],
            [coupling, rotation, -coupling, cross_rotation],
            [-translation, -coupling, translation, -coupling],
            [coupling, cross_rotation, -coupling, rotation],
        ]
    )
    if not np.all(np.isfinite(stiffness)) or np.any(np.diag(stiffness) == 0.0):
        raise ValueError("element stiffness exceeds the usable float64 range")
    return stiffness


def element_load(distributed_load: float, length: float) -> NDArray[np.float64]:
    """Integrate Nᵀq for signed, uniform q (N/m) on an element of length (m).

    Nodal forces (N) are positive upward and couples (N·m) counterclockwise.
    """
    load = finite_real(distributed_load, "distributed_load")
    length = positive_real(length, "length")
    force = load * (length / 2.0)
    couple = force * (length / 6.0)
    vector = np.array([force, couple, force, -couple])
    if not np.all(np.isfinite(vector)):
        raise ValueError("element load exceeds the finite float64 range")
    return vector
