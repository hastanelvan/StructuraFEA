"""Fields and section forces recovered from a solved Euler–Bernoulli mesh."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import csr_matrix

from ._validation import finite_real
from .analytical import SupportReactions
from .element import element_load, element_stiffness, hermite_shape
from .geometry import BeamGeometry
from .mesh import UniformMesh


@dataclass(frozen=True, eq=False)
class FEMSolution:
    """A cantilever solution and the assembled system before clamp elimination.

    The nodal vector `dofs` alternates displacement (m) and rotation (rad).
    The vectors `loads` and `residual = stiffness @ dofs - loads` alternate
    upward force (N) and counterclockwise moment (N·m). The distributed load
    is in N/m. Field queries take a distance from the clamp in metres.
    """

    beam: BeamGeometry
    mesh: UniformMesh
    distributed_load: float
    stiffness: csr_matrix
    loads: NDArray[np.float64]
    dofs: NDArray[np.float64]
    residual: NDArray[np.float64]

    def __post_init__(self) -> None:
        """Protect the solved data used by field and reaction recovery."""
        for array in (
            self.dofs,
            self.loads,
            self.residual,
            self.stiffness.data,
            self.stiffness.indices,
            self.stiffness.indptr,
        ):
            array.setflags(write=False)

    @property
    def support_reactions(self) -> SupportReactions:
        """Return the clamp's upward force (N) and counterclockwise moment (N·m)."""
        return SupportReactions(
            force=float(self.residual[0]), moment=float(self.residual[1])
        )

    def _local_state(self, x: float) -> tuple[float, float, NDArray[np.float64]]:
        """Return the local coordinate, element length (m) and four nodal DOFs."""
        element, xi = self.mesh.locate(x)
        left, right = self.mesh.connectivity[element]
        length = float(self.mesh.nodes[right] - self.mesh.nodes[left])
        return xi, length, self.dofs[self.mesh.element_dofs[element]]

    def _interpolate(self, x: float, derivative: int) -> float:
        """Evaluate a physical derivative of the cubic displacement at x (m)."""
        xi, length, local_dofs = self._local_state(x)
        return float(hermite_shape(xi, length, derivative) @ local_dofs)

    def displacement(self, x: float) -> float:
        """Return upward transverse displacement (m) at x (m)."""
        return self._interpolate(x, 0)

    def rotation(self, x: float) -> float:
        """Return counterclockwise rotation dw/dx (rad) at x (m)."""
        return self._interpolate(x, 1)

    def curvature(self, x: float) -> float:
        """Return d²w/dx² (1/m), using the right element at an interior node."""
        return self._interpolate(x, 2)

    def bending_moment(self, x: float) -> float:
        """Return the curvature-based bending moment EI d²w/dx² (N·m)."""
        return self.beam.flexural_rigidity * self.curvature(x)

    def bending_stress(self, x: float, y: float) -> float:
        """Return curvature-based longitudinal stress (Pa) with tension positive.

        The transverse coordinate y (m) increases upward from the neutral axis.
        """
        y = finite_real(y, "y")
        if abs(y) > self.beam.section.height / 2:
            raise ValueError(
                "y must lie within the section, from -height/2 to height/2"
            )
        strain = -y * self.curvature(x)
        return self.beam.material.young_modulus * strain

    def _equilibrium_forces(self, x: float) -> tuple[float, float]:
        """Balance the loaded segment between a cut and its element's right end."""
        xi, length, local_dofs = self._local_state(x)
        stiffness = element_stiffness(self.beam.flexural_rigidity, length)
        end_actions = stiffness @ local_dofs - element_load(
            self.distributed_load, length
        )
        right_force, right_moment = end_actions[2:]
        arm = (1.0 - xi) * length
        distributed_force = self.distributed_load * arm
        shear = right_force + distributed_force
        moment = right_moment + arm * (right_force + distributed_force / 2)
        return float(shear), float(moment)

    def equilibrium_shear_force(self, x: float) -> float:
        """Return upward shear (N) on the right face of the inboard segment."""
        return self._equilibrium_forces(x)[0]

    def equilibrium_bending_moment(self, x: float) -> float:
        """Return counterclockwise section moment (N·m) from element equilibrium."""
        return self._equilibrium_forces(x)[1]
