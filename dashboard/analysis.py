"""Engineering calculations for the Streamlit dashboard using the public solver API."""

import itertools
from dataclasses import dataclass

import numpy as np
import pandas as pd

from examples.mesh_convergence import ELEMENT_COUNTS, energy_error
from examples.scientific_visualization import sample_fields
from structura_fea import (
    BeamGeometry,
    CantileverSolution,
    FEMSolution,
    Material,
    RectangularSection,
    solve_cantilever,
)
from structura_fea._validation import positive_real

# Representative isotropic elastic moduli, in GPa. Alloy and condition matter.
MODULI = {"Steel": 200.0, "Aluminium": 69.0, "Titanium": 110.0}


def make_beam(
    length_m: float, width_mm: float, height_mm: float, modulus_gpa: float
) -> BeamGeometry:
    """Convert engineering inputs to SI and validate them through the beam classes."""
    return BeamGeometry(
        length_m,
        Material(positive_real(modulus_gpa, "modulus_gpa") * 1e9),
        RectangularSection(
            positive_real(width_mm, "width_mm") / 1000,
            positive_real(height_mm, "height_mm") / 1000,
        ),
    )


@dataclass(frozen=True)
class Response:
    """Numerical and reference solutions, peak magnitudes in SI, and sampled fields."""

    fem: FEMSolution
    exact: CantileverSolution
    fields: pd.DataFrame
    max_displacement: float
    displacement_station: float
    max_rotation: float
    max_stress: float


def analyze(beam: BeamGeometry, count: int, force: float, load: float) -> Response:
    """Solve the active case and search each cubic element for its extrema."""
    fem = solve_cantilever(beam, count, tip_load=force, distributed_load=load)
    exact = CantileverSolution(beam, force, load)
    fields = pd.DataFrame(sample_fields(fem, exact))
    top = beam.section.height / 2
    fields["stress_top_fem_Pa"] = [fem.bending_stress(x, top) for x in fields.x_m]
    fields["stress_top_exact_Pa"] = [exact.bending_stress(x, top) for x in fields.x_m]
    fields["w_error_m"] = fields.w_fem_m - fields.w_exact_m
    nodes = fem.mesh.nodes
    candidates = list(nodes)
    rotations = list(abs(fem.dofs[1::2]))
    stresses = []
    for left, right in itertools.pairwise(nodes):
        # The slope is quadratic in the local fraction t. Its zeros locate
        # displacement extrema, including interior peaks under opposing loads.
        start, middle, end = (
            fem.rotation(x) for x in (left, (left + right) / 2, right)
        )
        a = 2 * (start + end - 2 * middle)
        b = end - start - a
        for root in np.roots([a, b, start]):
            if np.isreal(root) and 0 < root.real < 1:
                candidates.append(left + root.real * (right - left))
        if a and 0 < (vertex := -b / (2 * a)) < 1:
            rotations.append(abs(fem.rotation(left + vertex * (right - left))))
        # Curvature is linear in each element. Sample both one-sided limits
        # because the evaluator selects the right element at a shared node.
        stresses.extend(
            abs(fem.bending_stress(x, top)) for x in (left, np.nextafter(right, left))
        )
    station = max(candidates, key=lambda x: abs(fem.displacement(x)))
    return Response(
        fem,
        exact,
        fields,
        abs(fem.displacement(station)),
        station,
        max(rotations),
        max(stresses),
    )


def assumption_warnings(result: Response) -> list[str]:
    """Return screening heuristics for slenderness, deflection, and small slope."""
    beam = result.fem.beam
    warnings = []
    if beam.length / beam.section.height < 10:
        warnings.append("Span/depth is below 10. Shear deformation may be significant.")
    if result.max_displacement / beam.length > 0.05 or result.max_rotation > 0.1:
        warnings.append(
            "Deflection exceeds 5% of span or slope exceeds 0.1 rad. Geometric nonlinearity may matter."
        )
    return warnings


def refinement(beam: BeamGeometry, force: float, load: float) -> pd.DataFrame:
    """Evaluate absolute interior displacement (m) and energy errors (√J) for this case."""
    exact = CantileverSolution(beam, force, load)
    x = beam.length / 3
    rows = []
    for count in ELEMENT_COUNTS:
        fem = solve_cantilever(beam, count, force, load)
        norm, _ = energy_error(fem, exact)
        rows.append(
            (
                count,
                beam.length / count,
                abs(fem.displacement(x) - exact.displacement(x)),
                norm,
            )
        )
    return pd.DataFrame(
        rows, columns=["elements", "h_m", "displacement_error_m", "energy_error_sqrt_J"]
    )
