"""Closed-form static bending of a prismatic Euler–Bernoulli cantilever."""

from dataclasses import dataclass

from ._validation import finite_real
from .geometry import BeamGeometry


@dataclass(frozen=True)
class SupportReactions:
    """Force (N, upward positive) and moment (N·m, CCW positive) on the beam."""

    force: float
    moment: float


@dataclass(frozen=True)
class CantileverSolution:
    """Superpose a transverse tip force (N) and a constant full-span load (N/m).

    The clamp is at x=0 and the tip at x=L, with x increasing to the right.
    Loads, displacement and section coordinate y are positive upward. Rotation
    is positive counterclockwise. On the right face of the left segment,
    positive shear acts upward and positive moment acts counterclockwise.
    """

    beam: BeamGeometry
    tip_load: float = 0.0
    distributed_load: float = 0.0

    def __post_init__(self) -> None:
        """Validate the beam and normalize both signed loads."""
        if not isinstance(self.beam, BeamGeometry):
            raise TypeError("beam must be a BeamGeometry")
        object.__setattr__(self, "tip_load", finite_real(self.tip_load, "tip_load"))
        object.__setattr__(
            self,
            "distributed_load",
            finite_real(self.distributed_load, "distributed_load"),
        )

    def _span_coordinate(self, x: float) -> float:
        """Return the validated distance from the clamp in metres."""
        x = finite_real(x, "x")
        if not 0.0 <= x <= self.beam.length:
            raise ValueError("x must lie between the clamp (0) and the tip (length)")
        return x

    def displacement(self, x: float) -> float:
        """Return transverse displacement (m) at span coordinate x (m)."""
        x = self._span_coordinate(x)
        # Integrate M(x) = M(0) - V(0)x + q x²/2. Combining the root
        # actions first preserves the higher-order terms when M(0) vanishes.
        root_moment = self.bending_moment(0.0)
        root_shear = self.shear_force(0.0)
        integral = root_moment / 2 - x * (
            root_shear / 6 - x * self.distributed_load / 24
        )
        return x**2 * integral / self.beam.flexural_rigidity

    def rotation(self, x: float) -> float:
        """Return the small rotation dw/dx (rad) at span coordinate x (m)."""
        x = self._span_coordinate(x)
        root_moment = self.bending_moment(0.0)
        root_shear = self.shear_force(0.0)
        integral = root_moment - x * (root_shear / 2 - x * self.distributed_load / 6)
        return x * integral / self.beam.flexural_rigidity

    def _section_force_term(self, x: float, fraction: float) -> float:
        """Evaluate P + q (L-x) fraction in N for shear or moment recovery."""
        length = self.beam.length
        if x < length / 2:
            root = self.tip_load + self.distributed_load * (fraction * length)
            if abs(root) < abs(self.tip_load):
                # Opposing root loads cancel. Retain the short inboard distance
                # before its digits can be lost in the subtraction L-x.
                return root - self.distributed_load * (fraction * x)
        return self.tip_load + self.distributed_load * (fraction * (length - x))

    def shear_force(self, x: float) -> float:
        """Return internal shear (N) at x (m), using the span-side limit at the tip."""
        return self._section_force_term(self._span_coordinate(x), 1.0)

    def bending_moment(self, x: float) -> float:
        """Return internal bending moment (N·m) at span coordinate x (m)."""
        x = self._span_coordinate(x)
        return (self.beam.length - x) * self._section_force_term(x, 0.5)

    def bending_stress(self, x: float, y: float) -> float:
        """Return longitudinal stress (Pa, tension positive) at (x, y) in metres.

        The centroidal neutral axis is y=0. Positive moment compresses the top
        fiber of the rectangle.
        """
        section = self.beam.section
        y = finite_real(y, "y")
        if abs(y) > section.height / 2:
            raise ValueError(
                "y must lie within the section, from -height/2 to height/2"
            )
        return -self.bending_moment(x) * y / section.second_moment_of_area

    @property
    def maximum_bending_stress(self) -> float:
        """Return the largest absolute longitudinal fiber stress (Pa) over the beam."""
        # The free-tip moment is zero. An interior extremum requires zero shear.
        peak_moment = abs(self.bending_moment(0.0))
        if self.distributed_load != 0:
            distance_from_tip = -self.tip_load / self.distributed_load
            if 0 < distance_from_tip < self.beam.length:
                stationary_moment = self.tip_load * distance_from_tip / 2
                peak_moment = max(peak_moment, abs(stationary_moment))
        section = self.beam.section
        return peak_moment * (section.height / 2) / section.second_moment_of_area

    @property
    def support_reactions(self) -> SupportReactions:
        """Return the external clamp reactions on the beam in N and N·m."""
        return SupportReactions(
            force=-self.shear_force(0.0), moment=-self.bending_moment(0.0)
        )
