"""End-to-end cantilever verification against the independent analytical model."""

import csv
from pathlib import Path

import numpy as np
import pytest

from structura_fea import (
    BeamGeometry,
    CantileverSolution,
    Material,
    RectangularSection,
    solve_cantilever,
)
from structura_fea._postprocessing import sample_fields


@pytest.fixture
def beam() -> BeamGeometry:
    """Use a non-unit length (m) so derivative scaling enters every comparison."""
    return BeamGeometry(2.4, Material(180e9), RectangularSection(0.04, 0.06))


def test_sampled_field_layout(beam: BeamGeometry) -> None:
    """Sampling a different span and mesh preserves the benchmark CSV layout."""
    fem = solve_cantilever(beam, 7, tip_load=-900.0, distributed_load=650.0)
    exact = CantileverSolution(beam, tip_load=-900.0, distributed_load=650.0)
    fields = sample_fields(fem, exact)

    archive = Path(__file__).resolve().parents[1] / "results/phase6/beam_fields.csv"
    with archive.open(newline="", encoding="utf-8") as stream:
        assert list(fields) == next(csv.reader(stream))
    for values in fields.values():
        assert values.shape == (129,)
        assert values.dtype == np.float64
    assert fields["x_m"][[0, 64, -1]].tolist() == [0.0, beam.length / 2, beam.length]


@pytest.mark.parametrize("count", [1, 7])
@pytest.mark.parametrize(
    "force, load",
    [(0.0, 0.0), (-900.0, 0.0), (0.0, 650.0), (900.0, 650.0), (-900.0, 650.0)],
)
def test_nodal_response_and_section_balance(
    beam: BeamGeometry, count: int, force: float, load: float
) -> None:
    """Consistent loads reproduce exact nodal motion and equilibrated cut forces."""
    solution = solve_cantilever(beam, count, tip_load=force, distributed_load=load)
    reference = CantileverSolution(beam, force, load)
    for x in solution.mesh.nodes:
        assert solution.displacement(x) == pytest.approx(
            reference.displacement(x), abs=1e-12
        )
        assert solution.rotation(x) == pytest.approx(reference.rotation(x), abs=1e-12)

    assert solution.support_reactions.force == pytest.approx(
        reference.support_reactions.force
    )
    assert solution.support_reactions.moment == pytest.approx(
        reference.support_reactions.moment
    )
    # Include both boundary tractions and cuts between the nodes.
    for x in np.linspace(0.0, beam.length, 19):
        assert solution.equilibrium_shear_force(x) == pytest.approx(
            reference.shear_force(x), abs=1e-8
        )
        assert solution.equilibrium_bending_moment(x) == pytest.approx(
            reference.bending_moment(x), abs=1e-8
        )


@pytest.mark.parametrize("load", [0.0, 650.0])
def test_interior_kinematics_and_fiber_stress(beam: BeamGeometry, load: float) -> None:
    """Check off-node fields against the exact quartic Hermite interpolation error."""
    force = -900.0
    solution = solve_cantilever(beam, 3, force, load)
    reference = CantileverSolution(beam, force, load)
    coefficient = load / (24.0 * beam.flexural_rigidity)
    for left, right in zip(solution.mesh.nodes[:-1], solution.mesh.nodes[1:]):
        x = left + 0.3 * (right - left)
        # The analytical minus FE displacement has double roots at both ends.
        product = (x - left) * (x - right)
        slope = 2.0 * x - left - right
        w_error = coefficient * product**2
        rotation_error = 2.0 * coefficient * product * slope
        curvature_error = 2.0 * coefficient * (slope**2 + 2.0 * product)
        curvature = (
            reference.bending_moment(x) / beam.flexural_rigidity - curvature_error
        )
        assert solution.displacement(x) == pytest.approx(
            reference.displacement(x) - w_error
        )
        assert solution.rotation(x) == pytest.approx(
            reference.rotation(x) - rotation_error
        )
        assert solution.curvature(x) == pytest.approx(curvature)
        assert solution.bending_moment(x) == pytest.approx(
            beam.flexural_rigidity * curvature
        )
        for y in [-beam.section.height / 2, 0.0, beam.section.height / 2]:
            assert solution.bending_stress(x, y) == pytest.approx(
                -beam.material.young_modulus * y * curvature
            )


def test_uniform_load_refinement(beam: BeamGeometry) -> None:
    """At element midpoints the quartic field gives fourth- and second-order errors."""
    reference = CantileverSolution(beam, distributed_load=-1200.0)
    displacement_errors = []
    moment_errors = []
    for count in (2, 4, 8):
        solution = solve_cantilever(beam, count, distributed_load=-1200.0)
        x = beam.length / (2 * count)
        displacement_errors.append(
            abs(solution.displacement(x) - reference.displacement(x))
        )
        moment_errors.append(
            abs(solution.bending_moment(x) - reference.bending_moment(x))
        )
    np.testing.assert_allclose(
        np.array(displacement_errors[:-1]) / displacement_errors[1:], 16
    )
    np.testing.assert_allclose(np.array(moment_errors[:-1]) / moment_errors[1:], 4)


def test_recovery_domain(beam: BeamGeometry) -> None:
    """Reject requests beyond the physical span or section."""
    solution = solve_cantilever(beam, 1)
    for x in (-0.1, beam.length + 0.1, float("nan")):
        for field in (
            solution.displacement,
            solution.curvature,
            solution.equilibrium_shear_force,
        ):
            with pytest.raises(ValueError):
                field(x)
    for y in (-0.04, 0.04, float("inf")):
        with pytest.raises(ValueError):
            solution.bending_stress(0.0, y)
