"""Uniform-load cantilever refinement benchmark. All physical quantities use SI."""

from dataclasses import dataclass
from math import log2

from examples.verify_cantilever import benchmark_beam
from structura_fea import CantileverSolution, solve_cantilever
from structura_fea._postprocessing import ELEMENT_COUNTS, energy_error

UNIFORM_LOAD = -160.0  # N/m, downward over the full span


@dataclass(frozen=True)
class ConvergencePoint:
    """Measured errors at x=L/3 and over the span. Orders start at the second mesh."""

    elements: int
    h_m: float
    x_m: float
    w_exact_m: float
    w_fem_m: float
    w_error_m: float
    w_relative: float
    energy_error_sqrt_J: float
    energy_relative: float
    w_order: float | None
    energy_order: float | None


def convergence_study() -> list[ConvergencePoint]:
    """Solve all seven uniform meshes with the same load, beam and interior probe."""
    beam = benchmark_beam()
    exact = CantileverSolution(beam, distributed_load=UNIFORM_LOAD)
    x = beam.length / 3
    reference = exact.displacement(x)
    rows: list[ConvergencePoint] = []
    for count in ELEMENT_COUNTS:
        fem = solve_cantilever(beam, count, distributed_load=UNIFORM_LOAD)
        displacement = fem.displacement(x)
        error = abs(displacement - reference)
        norm, relative_norm = energy_error(fem, exact)
        previous = rows[-1] if rows else None
        rows.append(
            ConvergencePoint(
                elements=count,
                h_m=beam.length / count,
                x_m=x,
                w_exact_m=reference,
                w_fem_m=displacement,
                w_error_m=error,
                w_relative=error / abs(reference),
                energy_error_sqrt_J=norm,
                energy_relative=relative_norm,
                w_order=log2(previous.w_error_m / error) if previous else None,
                energy_order=log2(previous.energy_error_sqrt_J / norm)
                if previous
                else None,
            )
        )
    return rows
