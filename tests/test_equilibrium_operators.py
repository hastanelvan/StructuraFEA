"""Check element and assembled operators using cubic end tractions and load work."""

from fractions import Fraction

import numpy as np
import pytest

from examples.verify_cantilever import LENGTH, RIGIDITY, benchmark_beam
from structura_fea import UniformMesh, assemble_system, solve_cantilever
from structura_fea.element import element_stiffness


def reference_system(
    count: int,
    force: int,
    load: int,
) -> tuple[list[list[Fraction]], list[Fraction]]:
    """Evaluate each global unit DOF as a piecewise cubic virtual displacement.

    The coefficients come from prescribing endpoint values (m) and slopes (rad).
    Exact polynomial end tractions give a stiffness column. Integrating the
    virtual displacement gives the corresponding force (N) or moment (N m).
    """
    h = LENGTH / count
    size = 2 * (count + 1)
    matrix = [[Fraction(0) for _ in range(size)] for _ in range(size)]
    loads = [Fraction(0) for _ in range(size)]
    for col in range(size):
        for element in range(count):
            first = 2 * element
            a, b, end, slope = (int(row == col) for row in range(first, first + 4))
            # v(s) = a + b s + c s² + d s³ on 0 <= s <= h.
            rise = end - a - b * h
            d = ((slope - b) * h - 2 * rise) / h**3
            c = rise / h**2 - d * h
            shear = -6 * RIGIDITY * d
            left_moment = 2 * RIGIDITY * c
            right_moment = left_moment - shear * h
            for local, action in enumerate((-shear, -left_moment, shear, right_moment)):
                matrix[first + local][col] += action
            integral = a * h + b * h**2 / 2 + c * h**3 / 3 + d * h**4 / 4
            loads[col] += load * integral
    loads[-2] += force
    return matrix, loads


def test_element_symmetry_and_end_tractions() -> None:
    """Each stiffness column must give the statically required end tractions."""
    expected, _ = reference_system(1, 0, 0)
    local = element_stiffness(float(RIGIDITY), float(LENGTH))
    np.testing.assert_array_equal(local, local.T)
    np.testing.assert_allclose(
        local, np.array(expected, dtype=float), rtol=8 * np.finfo(float).eps, atol=0
    )


@pytest.mark.parametrize("count", [2, 4])
def test_global_virtual_work(count: int) -> None:
    """Check all overlap, tip-load and zero entries before applying the clamp."""
    model = benchmark_beam()
    matrix, loads = assemble_system(model, UniformMesh(model.length, count), -120, 160)
    expected_matrix, expected_load = reference_system(count, -120, 160)
    for actual, expected in (
        (matrix.toarray(), expected_matrix),
        (loads, expected_load),
    ):
        np.testing.assert_allclose(
            actual,
            np.array(expected, dtype=float),
            rtol=8 * np.finfo(float).eps,
            atol=0,
        )


@pytest.mark.parametrize("force,load", [(-120, 0), (0, 160), (-120, 160)])
def test_free_row_backward_error(force: int, load: int) -> None:
    """Recompute equilibrium on the returned DOFs using exact rational operators."""
    count = 4
    result = solve_cantilever(benchmark_beam(), count, force, load)
    matrix, loads = reference_system(count, force, load)
    dofs = [Fraction.from_float(float(value)) for value in result.dofs]
    for i in range(2, len(dofs)):
        terms = [entry * value for entry, value in zip(matrix[i], dofs)]
        residual = sum(terms) - loads[i]
        row_scale = sum(abs(term) for term in terms) + abs(loads[i])
        tolerance = 64 * np.finfo(float).eps * float(row_scale)
        assert abs(float(residual)) <= tolerance
        assert abs(result.residual[i] - float(residual)) <= tolerance
