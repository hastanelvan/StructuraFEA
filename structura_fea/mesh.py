"""Uniform one-dimensional mesh for two-node bending elements."""

from dataclasses import dataclass, field
from numbers import Integral

import numpy as np
from numpy.typing import NDArray

from ._validation import finite_real, positive_real


@dataclass(frozen=True)
class UniformMesh:
    """Partition a span of length (m) into consecutive, equally spaced elements.

    Node i carries transverse displacement at DOF 2*i and rotation at 2*i+1.
    Each row of element_dofs follows the local order [w_left, θ_left, w_right, θ_right].
    """

    length: float
    n_elements: int
    nodes: NDArray[np.float64] = field(init=False, repr=False, compare=False)
    connectivity: NDArray[np.intp] = field(init=False, repr=False, compare=False)
    element_dofs: NDArray[np.intp] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        """Generate the nodal coordinates (m), node pairs and global DOF indices."""
        length = positive_real(self.length, "length")
        if isinstance(self.n_elements, bool) or not isinstance(
            self.n_elements, Integral
        ):
            raise TypeError("n_elements must be an integer")
        count = int(self.n_elements)
        if count < 1:
            raise ValueError("n_elements must be positive")

        nodes = np.linspace(0.0, length, count + 1)
        if not np.all(np.diff(nodes) > 0.0):
            raise ValueError("element lengths must be positive at float64 precision")
        indices = np.arange(count + 1, dtype=np.intp)
        connectivity = np.column_stack((indices[:-1], indices[1:]))
        element_dofs = np.empty((count, 4), dtype=np.intp)
        element_dofs[:, ::2] = 2 * connectivity
        element_dofs[:, 1::2] = 2 * connectivity + 1

        for array in (nodes, connectivity, element_dofs):
            array.setflags(write=False)
        object.__setattr__(self, "length", length)
        object.__setattr__(self, "n_elements", count)
        object.__setattr__(self, "nodes", nodes)
        object.__setattr__(self, "connectivity", connectivity)
        object.__setattr__(self, "element_dofs", element_dofs)

    def locate(self, x: float) -> tuple[int, float]:
        """Return element and local fraction at x (m), taking the right limit at shared nodes."""
        x = finite_real(x, "x")
        if not 0.0 <= x <= self.length:
            raise ValueError("x must lie between the clamp (0) and the tip (length)")
        if x == self.length:
            return self.n_elements - 1, 1.0
        element = int(np.searchsorted(self.nodes, x, side="right")) - 1
        left, right = self.nodes[element : element + 2]
        return element, float((x - left) / (right - left))
