"""Material properties for linear elastic beam bending."""

from dataclasses import dataclass

from ._validation import positive_real


@dataclass(frozen=True)
class Material:
    """Homogeneous linear elastic material with Young's modulus in pascals."""

    young_modulus: float

    def __post_init__(self) -> None:
        """Validate and normalize Young's modulus."""
        modulus = positive_real(self.young_modulus, "young_modulus")
        object.__setattr__(self, "young_modulus", modulus)
