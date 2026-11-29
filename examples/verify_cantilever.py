"""Print the continuum benchmarks in docs/verification.md with SI units."""

from collections.abc import Iterator
from fractions import Fraction
from typing import NamedTuple

from structura_fea import BeamGeometry, Material, RectangularSection, solve_cantilever

LENGTH = Fraction(3, 2)  # m
WIDTH = Fraction(3, 100)  # m
DEPTH = Fraction(1, 20)  # m
MODULUS = 200_000_000_000  # Pa
INERTIA = WIDTH * DEPTH**3 / 12  # m^4
RIGIDITY = MODULUS * INERTIA  # N m^2


class Reference(NamedTuple):
    """Exact displacement (m), slope (rad), shear (N) and moment (N m)."""

    displacement: Fraction
    rotation: Fraction
    shear: Fraction
    moment: Fraction


def reference_at(x: Fraction, force: int, load: int) -> Reference:
    """Integrate outboard section moments for tip force (N) and UDL (N/m)."""

    def moment(station: Fraction) -> Fraction:
        """Return the outboard loads' moment about the cut in N m."""
        arm = LENGTH - station
        return arm * (force + load * arm / 2)

    # Simpson's rule is exact for M(s) and (x-s) M(s), including x = 0.
    root, middle, end = moment(Fraction(0)), moment(x / 2), moment(x)
    factor = x / (6 * RIGIDITY)
    return Reference(
        factor * x * (root + 2 * middle),
        factor * (root + 4 * middle + end),
        force + load * (LENGTH - x),
        end,
    )


def benchmark_beam() -> BeamGeometry:
    """Construct the physical specimen from its SI inputs."""
    return BeamGeometry(
        float(LENGTH), Material(MODULUS), RectangularSection(float(WIDTH), float(DEPTH))
    )


def continuum_energy(force: int, load: int) -> Fraction:
    """Integrate M²/(2EI) along the span for P (N) and q (N/m), in joules."""
    return (
        force**2 * LENGTH**3 / 3
        + force * load * LENGTH**4 / 4
        + load**2 * LENGTH**5 / 20
    ) / (2 * RIGIDITY)


def measurements() -> Iterator[tuple[str, str, Fraction, float]]:
    """Yield analytical values and measured four-element FE outputs in SI units."""
    cases = [("Tip", -120, 0), ("Uniform", 0, 160), ("Combined", -120, 160)]
    for name, force, load in cases:
        result = solve_cantilever(benchmark_beam(), 4, force, load)
        tip = reference_at(LENGTH, force, load)
        root = reference_at(Fraction(0), force, load)
        yield (
            name,
            "Tip displacement (m)",
            tip.displacement,
            result.displacement(float(LENGTH)),
        )
        yield name, "Tip rotation (rad)", tip.rotation, result.rotation(float(LENGTH))
        yield name, "Clamp force (N)", -root.shear, result.support_reactions.force
        yield name, "Clamp moment (N·m)", -root.moment, result.support_reactions.moment
        strain_energy = 0.5 * (result.dofs @ (result.stiffness @ result.dofs))
        yield (
            name,
            "Strain energy (J)",
            continuum_energy(force, load),
            float(strain_energy),
        )
        if name == "Combined":
            x = LENGTH / 8  # midpoint of the first element
            cut = reference_at(x, force, load)
            station = float(x)
            yield (
                name,
                "Mid-element displacement (m)",
                cut.displacement,
                result.displacement(station),
            )
            yield (
                name,
                "Mid-element shear (N)",
                cut.shear,
                result.equilibrium_shear_force(station),
            )
            moment = result.equilibrium_bending_moment(station)
            yield name, "Mid-element equilibrium moment (N·m)", cut.moment, moment
            stress = -cut.moment * DEPTH / (2 * INERTIA)
            top_stress = result.bending_stress(station, float(DEPTH / 2))
            yield name, "Mid-element top stress (Pa)", stress, top_stress
            yield (
                name,
                "Max free force residual (N)",
                Fraction(0),
                max(abs(result.residual[2::2])),
            )
            yield (
                name,
                "Max free moment residual (N·m)",
                Fraction(0),
                max(abs(result.residual[3::2])),
            )


def main() -> None:
    """Print Markdown rows with errors computed before decimal formatting."""
    print("| Load | Quantity | Analytical | FE | Absolute error | Relative error |")
    print("| --- | --- | ---: | ---: | ---: | ---: |")
    for case, quantity, expected, actual in measurements():
        error = abs(Fraction.from_float(float(actual)) - expected)
        relative = f"{float(error / abs(expected)):.3e}" if expected else "n/a"
        print(
            f"| {case} | {quantity} | {float(expected):.12g} | {actual:.16g} "
            f"| {float(error):.3e} | {relative} |"
        )


if __name__ == "__main__":
    main()
