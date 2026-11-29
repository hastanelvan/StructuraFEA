"""Independent static benchmarks for the signed cantilever response in SI units."""

from dataclasses import replace
from fractions import Fraction

import numpy as np
import pytest

from examples.verify_cantilever import (
    DEPTH,
    INERTIA,
    LENGTH,
    RIGIDITY,
    benchmark_beam,
    continuum_energy,
    reference_at,
)
from structura_fea import (
    CantileverSolution,
    Material,
    RectangularSection,
    solve_cantilever,
)

EPS = np.finfo(float).eps
# Allow for conditioning of the clamped coarse meshes (see docs/verification.md).
RESPONSE_RTOL = 2e-12


@pytest.mark.parametrize("count", [1, 4])
@pytest.mark.parametrize(
    "force,load",
    [(-120, 0), (0, 160), (120, 160), (-120, 160), (-240, 160)],
    ids=["tip", "uniform", "reinforcing", "zero-clamp-moment", "zero-clamp-force"],
)
def test_signed_fields_and_equilibrium(count: int, force: int, load: int) -> None:
    """Test clamp and tip data, every node and an asymmetric cut in each element."""
    model = benchmark_beam()
    result = solve_cantilever(model, count, force, load)
    analytical = CantileverSolution(model, force, load)
    h = LENGTH / count
    force_scale = float(abs(force) + abs(load) * LENGTH)
    moment_scale = force_scale * float(LENGTH)
    root = reference_at(Fraction(0), force, load)
    # Force and couple can cancel. Use separate absolute floors in N and N m.
    force_tol = 256 * EPS * force_scale
    moment_tol = 256 * EPS * moment_scale
    assert abs(result.support_reactions.force + float(root.shear)) <= force_tol
    assert abs(result.support_reactions.moment + float(root.moment)) <= moment_tol
    assert result.displacement(0) == result.rotation(0) == 0
    for i in range(count + 1):
        x = i * h
        exact = reference_at(x, force, load)
        for solution in (result, analytical):
            assert solution.displacement(float(x)) == pytest.approx(
                float(exact.displacement), rel=RESPONSE_RTOL, abs=0
            )
            assert solution.rotation(float(x)) == pytest.approx(
                float(exact.rotation), rel=RESPONSE_RTOL, abs=0
            )
        stations = [x, x + h / 3] if i < count else [x]
        for station in stations:
            cut = reference_at(station, force, load)
            shear = result.equilibrium_shear_force(float(station))
            moment = result.equilibrium_bending_moment(float(station))
            assert abs(shear - float(cut.shear)) <= force_tol
            assert abs(moment - float(cut.moment)) <= moment_tol


def test_entire_unloaded_solution_is_zero() -> None:
    """Zero RHS and homogeneous clamp give exact zeros, including recovered fields."""
    result = solve_cantilever(benchmark_beam(), 5)
    for values in (result.loads, result.dofs, result.residual):
        assert np.all(values == 0)
    assert result.support_reactions.force == result.support_reactions.moment == 0
    for x in (0, 0.127, 0.5, float(LENGTH)):
        assert result.displacement(x) == result.rotation(x) == result.curvature(x) == 0
        assert (
            result.equilibrium_shear_force(x)
            == result.equilibrium_bending_moment(x)
            == 0
        )
        assert (
            result.bending_moment(x) == result.bending_stress(x, float(DEPTH / 2)) == 0
        )


@pytest.mark.parametrize("force,load", [(-120, 0), (0, 160), (-120, 160)])
@pytest.mark.parametrize(
    "load_factor,e_factor,l_factor,d_factor",
    [(1, 1, 1, 1), (-3, 1, 1, 1), (1, 2, 1, 1), (1, 1, 2, 1), (1, 1, 1, 2)],
    ids=[
        "base",
        "reverse-and-triple-load",
        "double-modulus",
        "double-span",
        "double-depth",
    ],
)
def test_tip_compliance_scaling(
    force: int,
    load: int,
    load_factor: int,
    e_factor: int,
    l_factor: int,
    d_factor: int,
) -> None:
    """Scale the two closed-form tip compliances from the baseline dimensions."""
    beam = benchmark_beam()
    scaled = replace(
        beam,
        length=beam.length * l_factor,
        material=Material(beam.material.young_modulus * e_factor),
        section=RectangularSection(beam.section.width, beam.section.height * d_factor),
    )
    result = solve_cantilever(scaled, 3, load_factor * force, load_factor * load)
    tip_term = l_factor**3 * force * LENGTH**3 / 3
    uniform_term = l_factor**4 * load * LENGTH**4 / 8
    expected = (
        load_factor * (tip_term + uniform_term) / (e_factor * d_factor**3 * RIGIDITY)
    )
    assert result.displacement(scaled.length) == pytest.approx(
        float(expected), rel=RESPONSE_RTOL, abs=0
    )


@pytest.mark.parametrize("load", [0, 160])
def test_interpolated_fields_and_fiber_stress(load: int) -> None:
    """Differentiate the quartic interpolation remainder at asymmetric and end cuts."""
    count = 4
    force = -120
    result = solve_cantilever(benchmark_beam(), count, force, load)
    h = LENGTH / count
    for i in range(count):
        fractions = [Fraction(0), Fraction(1, 5), Fraction(1, 2)]
        if i == count - 1:
            fractions.append(Fraction(1))
        for xi in fractions:
            x = (i + xi) * h
            exact = reference_at(x, force, load)
            product = h**2 * xi * (xi - 1)
            derivative = h * (2 * xi - 1)
            coeff = load / (24 * RIGIDITY)
            w = exact.displacement - coeff * product**2
            theta = exact.rotation - 2 * coeff * product * derivative
            moment = exact.moment - RIGIDITY * 2 * coeff * (derivative**2 + 2 * product)
            assert result.displacement(float(x)) == pytest.approx(
                float(w), rel=RESPONSE_RTOL, abs=0
            )
            assert result.rotation(float(x)) == pytest.approx(
                float(theta), rel=RESPONSE_RTOL, abs=0
            )
            # Differentiating a cubic subtracts nearby nodal displacements.
            moment_floor = 256 * EPS * float((abs(force) + abs(load) * LENGTH) * LENGTH)
            assert result.bending_moment(float(x)) == pytest.approx(
                float(moment), abs=moment_floor, rel=RESPONSE_RTOL
            )
            for y in (-DEPTH / 2, -DEPTH / 4, 0, DEPTH / 2):
                stress = -moment * y / INERTIA
                floor = moment_floor * float(abs(y) / INERTIA)
                assert result.bending_stress(float(x), float(y)) == pytest.approx(
                    float(stress), abs=floor, rel=RESPONSE_RTOL
                )


@pytest.mark.parametrize("field", ["displacement", "rotation"])
def test_analytical_near_clamp_with_zero_root_moment(field: str) -> None:
    """The first nonzero terms survive cancellation of the root moment."""
    x = Fraction(1, 2**28)
    solution = CantileverSolution(benchmark_beam(), -120, 160)
    expected = getattr(reference_at(x, -120, 160), field)
    actual = getattr(solution, field)(float(x))
    assert actual == pytest.approx(float(expected), rel=32 * EPS, abs=0)


@pytest.mark.parametrize("count", [1, 4])
@pytest.mark.parametrize("force,load", [(-120, 0), (0, 160), (-120, 160)])
def test_bending_energy_and_external_work(count: int, force: int, load: int) -> None:
    """Compare stored energy and ramped load work (J) with the exact discrete energy."""
    result = solve_cantilever(benchmark_beam(), count, force, load)
    h = LENGTH / count
    # Squared curvature error integrated over all elements, multiplied by EI/2.
    projection_loss = load**2 * LENGTH * h**4 / (1440 * RIGIDITY)
    expected = continuum_energy(force, load) - projection_loss
    energy = 0.5 * (result.dofs @ (result.stiffness @ result.dofs))
    work = 0.5 * (result.loads @ result.dofs)
    for measured in (energy, work):
        assert measured == pytest.approx(float(expected), rel=RESPONSE_RTOL, abs=0)


@pytest.mark.parametrize("force,field", [(-240, "shear"), (-120, "moment")])
def test_section_balance_near_cancelled_root(force: int, field: str) -> None:
    """Retain the nonzero outboard force or moment one micrometre from the clamp."""
    x = 1e-6
    expected = reference_at(Fraction.from_float(x), force, 160)
    solution = CantileverSolution(benchmark_beam(), force, 160)
    if field == "shear":
        assert solution.shear_force(x) == pytest.approx(
            float(expected.shear), rel=32 * EPS, abs=0
        )
    else:
        assert solution.bending_moment(x) == pytest.approx(
            float(expected.moment), rel=32 * EPS, abs=0
        )


@pytest.mark.parametrize(
    "argument,value,error",
    [
        ("tip_load", 1 + 2j, TypeError),
        ("distributed_load", -np.inf, ValueError),
        ("n_elements", np.bool_(True), TypeError),
        ("n_elements", 0, ValueError),
    ],
)
def test_invalid_solver_inputs(
    argument: str, value: object, error: type[Exception]
) -> None:
    """Exercise validation through the public solve entry point."""
    arguments = {"n_elements": 2, argument: value}
    with pytest.raises(error, match=argument):
        solve_cantilever(benchmark_beam(), **arguments)
