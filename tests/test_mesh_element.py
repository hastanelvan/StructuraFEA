"""Unit checks for mesh numbering, Hermite interpolation, and element operators."""

import numpy as np
import pytest

from structura_fea.element import element_load, element_stiffness, hermite_shape
from structura_fea.mesh import UniformMesh


@pytest.mark.parametrize("count", [1, np.int64(3), 11])
def test_mesh_connectivity_and_dofs(count: int) -> None:
    """Each consecutive pair shares a node and both of its global unknowns."""
    mesh = UniformMesh(2.3, count)
    assert mesh.nodes[0] == 0.0
    assert mesh.nodes[-1] == mesh.length
    np.testing.assert_allclose(np.diff(mesh.nodes), mesh.length / count)
    for element in range(count):
        np.testing.assert_array_equal(
            mesh.connectivity[element], [element, element + 1]
        )
        np.testing.assert_array_equal(
            mesh.element_dofs[element], np.arange(2 * element, 2 * element + 4)
        )
        left, right = mesh.nodes[mesh.connectivity[element]]
        assert mesh.locate(left) == (element, 0.0)
        index, fraction = mesh.locate(left + 0.3 * (right - left))
        assert index == element
        assert fraction == pytest.approx(0.3)
    assert mesh.locate(mesh.length) == (count - 1, 1.0)


@pytest.mark.parametrize("count", [0, -2, 2.5, True])
def test_invalid_mesh_count(count: object) -> None:
    """An element count must be a strictly positive integer."""
    with pytest.raises((TypeError, ValueError)):
        UniformMesh(1.0, count)


@pytest.mark.parametrize("length", [0.0, -1.0, np.inf, np.nan])
def test_invalid_lengths(length: float) -> None:
    """Meshes and element operators require finite, positive physical lengths."""
    for call, args in [
        (UniformMesh, (length, 1)),
        (hermite_shape, (0.0, length)),
        (element_load, (1.0, length)),
        (element_stiffness, (1.0, length)),
    ]:
        with pytest.raises(ValueError):
            call(*args)


@pytest.mark.parametrize("xi", [0.0, 0.17, 0.5, 0.76, 1.0])
def test_hermite_reproduces_general_cubic(xi: float) -> None:
    """Reconstruct a cubic polynomial and its physical derivatives from its end data."""
    length = 2.75
    polynomial = np.polynomial.Polynomial([1.9, -2.3, 0.4, -0.1])
    slope = polynomial.deriv()
    dofs = [polynomial(0), slope(0), polynomial(length), slope(length)]
    for order in (0, 1, 2):
        expected = polynomial.deriv(order)(xi * length)
        assert hermite_shape(xi, length, derivative=order) @ dofs == pytest.approx(
            expected
        )


@pytest.mark.parametrize("coordinate", [-0.01, 1.01, np.inf, np.nan])
def test_invalid_coordinates(coordinate: float) -> None:
    """Reject sampling outside the physical beam or the reference element."""
    with pytest.raises(ValueError):
        UniformMesh(1.0, 3).locate(coordinate)
    with pytest.raises(ValueError):
        hermite_shape(coordinate, 4.0)


def test_element_stiffness_and_load_from_virtual_work() -> None:
    """Simpson integration is exact for both the curvature products and cubic load work."""
    length, rigidity, load = 1.7, 8050.0, -234.0
    integrated_stiffness = np.zeros((4, 4))
    integrated_load = np.zeros(4)
    for xi, weight in [(0.0, 1.0), (0.5, 4.0), (1.0, 1.0)]:
        curvature_row = hermite_shape(xi, length, derivative=2)
        integrated_stiffness += (
            weight * rigidity * np.outer(curvature_row, curvature_row)
        )
        integrated_load += weight * load * hermite_shape(xi, length)
    matrix = element_stiffness(rigidity, length)
    np.testing.assert_allclose(matrix, integrated_stiffness * (length / 6))
    np.testing.assert_array_equal(matrix, matrix.T)
    np.testing.assert_allclose(
        element_load(load, length), integrated_load * (length / 6)
    )


def test_rigid_body_modes_and_constant_curvature() -> None:
    """Rigid translation/rotation cost no energy and a parabola gives constant end couples."""
    length, rigidity = 2.0, 4.0
    matrix = element_stiffness(rigidity, length)
    np.testing.assert_allclose(matrix @ [1, 0, 1, 0], np.zeros(4))
    np.testing.assert_allclose(matrix @ [0, 1, length, 1], np.zeros(4))
    dofs = [0.0, 0.0, length**2 / 2, length]
    np.testing.assert_allclose(matrix @ dofs, [0, -rigidity, 0, rigidity])
    assert np.linalg.matrix_rank(matrix) == 2


def test_invalid_element_inputs() -> None:
    """The element stiffness, load, and shape functions validate scalar arguments."""
    with pytest.raises(ValueError):
        element_stiffness(0.0, 2.0)
    with pytest.raises(ValueError):
        element_load(np.nan, 2.0)
    with pytest.raises(ValueError):
        hermite_shape(0.5, 1.0, derivative=3)
    with pytest.raises(TypeError):
        hermite_shape(0.5, 1.0, derivative=True)
