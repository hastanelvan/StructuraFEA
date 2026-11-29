"""Prismatic beam geometry and bending stiffness."""

from dataclasses import dataclass, field

from ._validation import positive_real
from .material import Material
from .sections import RectangularSection


@dataclass(frozen=True)
class BeamGeometry:
    """Beam of length L in metres and constant flexural rigidity EI in N·m²."""

    length: float
    material: Material
    section: RectangularSection
    flexural_rigidity: float = field(init=False)

    def __post_init__(self) -> None:
        """Validate the beam and compute EI about the section's width axis."""
        length = positive_real(self.length, "length")
        if not isinstance(self.material, Material):
            raise TypeError("material must be a Material")
        if not isinstance(self.section, RectangularSection):
            raise TypeError("section must be a RectangularSection")
        rigidity = self.material.young_modulus * self.section.second_moment_of_area
        object.__setattr__(self, "length", length)
        object.__setattr__(
            self, "flexural_rigidity", positive_real(rigidity, "flexural_rigidity")
        )
