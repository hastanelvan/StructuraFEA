"""Sparse assembly and static solution for a prismatic Euler–Bernoulli cantilever."""

from warnings import catch_warnings, simplefilter

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import coo_matrix, csr_matrix, diags
from scipy.sparse.linalg import MatrixRankWarning, spsolve

from ._validation import finite_real
from .element import element_load, element_stiffness
from .fem_result import FEMSolution
from .geometry import BeamGeometry
from .mesh import UniformMesh


def assemble_system(
    beam: BeamGeometry,
    mesh: UniformMesh,
    tip_load: float = 0.0,
    distributed_load: float = 0.0,
) -> tuple[csr_matrix, NDArray[np.float64]]:
    """Return the unconstrained stiffness and load vector in global DOF order.

    Each node has a displacement (m) and a slope (rad). Their conjugate loads
    are a force (N) and a couple (N·m). Positive tip force (N) and uniform
    full-span load (N/m) act upward.
    """
    if not isinstance(beam, BeamGeometry):
        raise TypeError("beam must be a BeamGeometry")
    if not isinstance(mesh, UniformMesh):
        raise TypeError("mesh must be a UniformMesh")
    if mesh.length != beam.length:
        raise ValueError("mesh and beam lengths must agree")
    tip_load = finite_real(tip_load, "tip_load")
    distributed_load = finite_real(distributed_load, "distributed_load")

    dof_map = mesh.element_dofs
    n_dofs = 2 * mesh.nodes.size
    blocks = np.empty((mesh.n_elements, 4, 4))
    loads = np.zeros(n_dofs)
    for element, (left, right) in enumerate(mesh.connectivity):
        length = float(mesh.nodes[right] - mesh.nodes[left])
        blocks[element] = element_stiffness(beam.flexural_rigidity, length)
        loads[dof_map[element]] += element_load(distributed_load, length)
    loads[-2] += tip_load

    # COO-to-CSR conversion sums the contributions from adjacent elements.
    rows = np.repeat(dof_map, 4, axis=1).ravel()
    columns = np.tile(dof_map, (1, 4)).ravel()
    stiffness = coo_matrix(
        (blocks.ravel(), (rows, columns)), shape=(n_dofs, n_dofs)
    ).tocsr()
    if not np.isfinite(stiffness.data).all() or not np.isfinite(loads).all():
        raise ValueError("assembled stiffness and loads must be finite")
    if (stiffness != stiffness.T).nnz:
        raise ValueError("assembled stiffness must be symmetric")
    return stiffness, loads


def solve_cantilever(
    beam: BeamGeometry,
    n_elements: int,
    tip_load: float = 0.0,
    distributed_load: float = 0.0,
) -> FEMSolution:
    """Solve for nodal displacement (m), rotation (rad), and clamp reactions.

    The root at x=0 is fixed in both DOFs. The free tip carries a transverse
    force (N) and the entire span carries a constant load (N/m). Both are signed
    positive upward. The full residual Kd-f contains the reactions in rows 0,1.
    """
    if not isinstance(beam, BeamGeometry):
        raise TypeError("beam must be a BeamGeometry")
    mesh = UniformMesh(beam.length, n_elements)
    stiffness, loads = assemble_system(beam, mesh, tip_load, distributed_load)

    dofs = np.zeros_like(loads)
    free = slice(2, None)
    reduced = stiffness[free, free]
    # Normalize the diagonal so LU pivoting handles translations and rotations
    # on comparable scales as the mesh is refined.
    scaling = diags(1.0 / np.sqrt(reduced.diagonal()), format="csc")
    normalized = (scaling @ reduced @ scaling).tocsc()
    rhs = scaling @ loads[free]
    try:
        with catch_warnings():
            simplefilter("error", MatrixRankWarning)
            dofs[free] = scaling @ spsolve(normalized, rhs)
    except MatrixRankWarning as exc:
        raise np.linalg.LinAlgError(
            "reduced stiffness is numerically singular"
        ) from exc
    residual = stiffness @ dofs - loads
    if not np.isfinite(dofs).all() or not np.isfinite(residual).all():
        raise np.linalg.LinAlgError("cantilever solve produced non-finite results")

    # Scale each row by the magnitudes of the terms in its own equilibrium
    # equation. This keeps the test dimensionless for both force and moment.
    scale = abs(reduced) @ np.abs(dofs[free]) + np.abs(loads[free])
    tolerance = 100 * np.finfo(float).eps
    if not np.isfinite(scale).all() or np.any(
        np.abs(residual[free]) > tolerance * scale
    ):
        raise np.linalg.LinAlgError(
            "free-DOF residual exceeds the backward-error tolerance"
        )
    return FEMSolution(
        beam=beam,
        mesh=mesh,
        distributed_load=float(distributed_load),
        stiffness=stiffness,
        loads=loads,
        dofs=dofs,
        residual=residual,
    )
