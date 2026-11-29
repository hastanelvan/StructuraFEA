"""Independent checks of Euler–Bernoulli fields, section properties, and reactions."""

import pytest

from structura_fea import BeamGeometry, CantileverSolution, Material, RectangularSection


@pytest.fixture
def beam() -> BeamGeometry:
    """Return the one-metre steel cantilever specified in the benchmarks."""
    return BeamGeometry(1.0, Material(200e9), RectangularSection(0.03, 0.05))


def test_section_properties_and_rigidity(beam: BeamGeometry) -> None:
    """Check area, centroidal inertia about the width axis, and bending stiffness."""
    assert beam.section.area == pytest.approx(0.0015)
    assert beam.section.second_moment_of_area == pytest.approx(
        3.125e-7, rel=1e-12, abs=0
    )
    assert beam.flexural_rigidity == pytest.approx(62500.0)


@pytest.mark.parametrize(
    "force, load, tip_displacement, tip_rotation, max_stress, root_moment",
    [
        (1000.0, 0.0, 0.005333333333, 0.008, 80e6, 1000.0),
        (0.0, 1000.0, 0.002, 1.0 / 375, 40e6, 500.0),
    ],
    ids=["tip-point-load", "full-span-uniform-load"],
)
def test_benchmarks(
    beam: BeamGeometry,
    force: float,
    load: float,
    tip_displacement: float,
    tip_rotation: float,
    max_stress: float,
    root_moment: float,
) -> None:
    """Check signed tip response, root fibers, reactions, and free-end tractions."""
    solution = CantileverSolution(beam, tip_load=force, distributed_load=load)
    assert solution.displacement(0.0) == 0.0
    assert solution.rotation(0.0) == 0.0
    assert solution.displacement(1.0) == pytest.approx(tip_displacement, rel=1e-9)
    assert solution.rotation(1.0) == pytest.approx(tip_rotation)
    assert solution.bending_stress(0.0, 0.025) == pytest.approx(-max_stress)
    assert solution.bending_stress(0.0, -0.025) == pytest.approx(max_stress)
    assert solution.bending_stress(0.0, 0.0) == 0.0
    assert solution.maximum_bending_stress == pytest.approx(max_stress)
    assert solution.bending_moment(0.0) == pytest.approx(root_moment)
    assert solution.bending_moment(1.0) == 0.0
    assert solution.shear_force(1.0) == pytest.approx(force)
    assert solution.support_reactions.force == pytest.approx(-1000.0)
    assert solution.support_reactions.moment == pytest.approx(-root_moment)


@pytest.mark.parametrize("x", [0.0, 0.7, 1.9, 2.4])
def test_mixed_load_fields_from_section_equilibrium(x: float) -> None:
    """Integrate curvature independently using Simpson's rule, exact through cubics."""
    length, width, height, modulus = 2.4, 0.04, 0.06, 180e9
    beam = BeamGeometry(length, Material(modulus), RectangularSection(width, height))
    force, load = -1800.0, 1600.0
    solution = CantileverSolution(beam, tip_load=force, distributed_load=load)
    inertia = width * height**3 / 12

    def moment_at(station: float) -> float:
        """Take moments of the outboard loads about a section at the given station."""
        arm = length - station
        resultant = load * arm
        return force * arm + resultant * arm / 2

    # theta(x) = integral k(s) ds and w(x) = integral (x-s) k(s) ds.
    scale = x / (6 * modulus * inertia)
    rotation = scale * (moment_at(0.0) + 4 * moment_at(x / 2) + moment_at(x))
    displacement = scale * (x * moment_at(0.0) + 4 * (x / 2) * moment_at(x / 2))
    assert solution.rotation(x) == pytest.approx(rotation)
    assert solution.displacement(x) == pytest.approx(displacement)
    assert solution.shear_force(x) == pytest.approx(force + load * (length - x))
    assert solution.bending_moment(x) == pytest.approx(moment_at(x))
    assert solution.bending_stress(x, 0.01) == pytest.approx(
        -moment_at(x) * 0.01 / inertia
    )
    support = solution.support_reactions
    assert support.force + force + load * length == pytest.approx(0.0)
    assert support.moment == pytest.approx(-moment_at(0.0))


def test_opposing_loads_move_maximum_stress_to_midspan(beam: BeamGeometry) -> None:
    """With zero end moments, the internal moment peaks in magnitude at zero shear."""
    solution = CantileverSolution(beam, tip_load=-500.0, distributed_load=1000.0)
    assert solution.bending_moment(0.0) == 0.0
    assert solution.bending_moment(1.0) == 0.0
    assert solution.shear_force(0.5) == 0.0
    assert solution.bending_stress(0.5, 0.025) == pytest.approx(10e6)
    assert solution.maximum_bending_stress == pytest.approx(10e6)


def test_combined_same_direction(beam: BeamGeometry) -> None:
    """Two downward benchmark loads add in deflection and stress magnitude."""
    solution = CantileverSolution(beam, tip_load=-1000.0, distributed_load=-1000.0)
    assert solution.displacement(1.0) == pytest.approx(-0.007333333333, rel=1e-9)
    assert solution.maximum_bending_stress == pytest.approx(120e6)


def test_zero_load(beam: BeamGeometry) -> None:
    """An unloaded beam is in equilibrium in its undeformed position."""
    solution = CantileverSolution(beam)
    x = beam.length / 2
    assert solution.displacement(x) == solution.rotation(x) == 0.0
    assert solution.shear_force(x) == solution.bending_moment(x) == 0.0
    assert solution.bending_stress(x, 0.025) == 0.0
    assert solution.maximum_bending_stress == 0.0
    assert solution.support_reactions.force == solution.support_reactions.moment == 0.0


@pytest.mark.parametrize("invalid", [0, -1, float("nan"), float("inf"), True, "0.1"])
def test_invalid_properties(invalid: object, beam: BeamGeometry) -> None:
    """Each physical dimension and modulus must be a finite, positive real number."""
    with pytest.raises((TypeError, ValueError)):
        Material(invalid)
    with pytest.raises((TypeError, ValueError)):
        RectangularSection(invalid, 0.05)
    with pytest.raises((TypeError, ValueError)):
        RectangularSection(0.03, invalid)
    with pytest.raises((TypeError, ValueError)):
        BeamGeometry(invalid, beam.material, beam.section)


def test_incompatible_components(beam: BeamGeometry) -> None:
    """Diagnose incorrect component types when constructing a beam or solution."""
    with pytest.raises((TypeError, ValueError)):
        BeamGeometry(1.0, None, beam.section)
    with pytest.raises((TypeError, ValueError)):
        BeamGeometry(1.0, beam.material, None)
    with pytest.raises((TypeError, ValueError)):
        CantileverSolution(None)


@pytest.mark.parametrize("invalid", [float("nan"), float("inf"), True, "1000"])
def test_invalid_loads(invalid: object, beam: BeamGeometry) -> None:
    """Each signed load must be a finite real scalar."""
    with pytest.raises((TypeError, ValueError)):
        CantileverSolution(beam, tip_load=invalid)
    with pytest.raises((TypeError, ValueError)):
        CantileverSolution(beam, distributed_load=invalid)


@pytest.mark.parametrize("x", [-0.01, 1.01, float("nan"), float("inf"), True, "0.5"])
def test_invalid_station(x: object, beam: BeamGeometry) -> None:
    """Every field rejects an invalid longitudinal coordinate."""
    solution = CantileverSolution(beam)
    for field in (
        solution.displacement,
        solution.rotation,
        solution.shear_force,
        solution.bending_moment,
    ):
        with pytest.raises((TypeError, ValueError)):
            field(x)
    with pytest.raises((TypeError, ValueError)):
        solution.bending_stress(x, 0.0)


@pytest.mark.parametrize("y", [-0.026, 0.026, float("nan"), float("inf"), True, "0.0"])
def test_invalid_fiber(y: object, beam: BeamGeometry) -> None:
    """Stress evaluation requires a real coordinate within the section depth."""
    with pytest.raises((TypeError, ValueError)):
        CantileverSolution(beam).bending_stress(0.5, y)
