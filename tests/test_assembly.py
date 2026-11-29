"""Checks of assembled beam equilibrium and the clamped linear solve."""

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from structura_fea.geometry import BeamGeometry
from structura_fea.material import Material
from structura_fea.mesh import UniformMesh
from structura_fea.sections import RectangularSection
from structura_fea.solver import assemble_system, solve_cantilever


@pytest.fixture
def beam() -> BeamGeometry:
    """Use two one-metre elements for the assembly check."""
    return BeamGeometry(2.0, Material(70e9), RectangularSection(0.03, 0.04))


def test_shared_node_assembly(beam: BeamGeometry) -> None:
    """Check the complete matrix and load vector, including interior overlap."""
    mesh = UniformMesh(beam.length, 2)
    stiffness, loads = assemble_system(beam, mesh, tip_load=-3.0, distributed_load=12.0)
    expected = np.array(
        [
            [12, 6, -12, 6, 0, 0],
            [6, 4, -6, 2, 0, 0],
            [-12, -6, 24, 0, -12, 6],
            [6, 2, 0, 8, -6, 2],
            [0, 0, -12, -6, 12, -6],
            [0, 0, 6, 2, -6, 4],
        ]
    )
    assert isinstance(stiffness, csr_matrix)
    np.testing.assert_allclose(stiffness.toarray(), beam.flexural_rigidity * expected)
    np.testing.assert_allclose(loads, [6, 1, 12, 0, 3, -1])
    assert (stiffness != stiffness.T).nnz == 0
    assert np.linalg.eigvalsh(stiffness[2:, 2:].toarray()).min() > 0


def test_clamp_and_free_equilibrium(beam: BeamGeometry) -> None:
    """Free rows balance applied loads and restrained rows return signed reactions."""
    force, load = -50.0, 12.0
    result = solve_cantilever(beam, 5, force, load)
    np.testing.assert_array_equal(result.dofs[:2], [0.0, 0.0])
    imbalance = result.stiffness @ result.dofs - result.loads
    np.testing.assert_allclose(imbalance[2:], 0.0, atol=1e-9)
    np.testing.assert_allclose(
        imbalance[:2],
        [
            -(force + load * beam.length),
            -(force * beam.length + load * beam.length**2 / 2),
        ],
    )
    np.testing.assert_allclose(result.residual, imbalance)


def test_rejects_inaccurate_linear_solution(
    beam: BeamGeometry, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A finite but unbalanced solution must fail the free-equation residual check."""
    monkeypatch.setattr(
        "structura_fea.solver.spsolve", lambda matrix, rhs: np.zeros_like(rhs)
    )
    with pytest.raises(np.linalg.LinAlgError, match="residual"):
        solve_cantilever(beam, 3, tip_load=20.0)


def test_residual_under_mesh_refinement() -> None:
    """Mixed force and moment equations stay balanced on a 32-element mesh."""
    beam = BeamGeometry(1.0, Material(200e9), RectangularSection(0.03, 0.05))
    result = solve_cantilever(beam, 32, 1000.0, 1000.0)
    assert result.dofs[-2] == pytest.approx(0.007333333333333333, rel=1e-8)
    scale = abs(result.stiffness) @ np.abs(result.dofs) + np.abs(result.loads)
    assert np.all(np.abs(result.residual[2:]) <= 100 * np.finfo(float).eps * scale[2:])


def test_incompatible_mesh(beam: BeamGeometry) -> None:
    """Assembly requires a mesh spanning the beam's physical length."""
    with pytest.raises(ValueError, match="length"):
        assemble_system(beam, UniformMesh(1.0, 2))


@pytest.mark.parametrize("force, load", [(True, 0), (0, np.nan), (np.inf, 0)])
def test_invalid_loads(beam: BeamGeometry, force: float, load: float) -> None:
    """Reject non-real or non-finite loads before the solve."""
    with pytest.raises((TypeError, ValueError)):
        solve_cantilever(beam, 2, force, load)
