"""Section properties for bending about the centroidal width axis."""

from dataclasses import dataclass, field

from ._validation import positive_real


@dataclass(frozen=True)
class RectangularSection:
    """Solid rectangle with width and bending depth (height) in metres.

    The area is in m². The second moment of area is in m⁴ and is taken
    about the centroidal axis parallel to the width.
    """

    width: float
    height: float
    area: float = field(init=False)
    second_moment_of_area: float = field(init=False)

    def __post_init__(self) -> None:
        """Compute A = b h and I = b h³ / 12 from positive dimensions."""
        width = positive_real(self.width, "width")
        height = positive_real(self.height, "height")
        area = positive_real(width * height, "area")
        inertia = positive_real(
            area * (height / 12.0) * height, "second_moment_of_area"
        )
        object.__setattr__(self, "width", width)
        object.__setattr__(self, "height", height)
        object.__setattr__(self, "area", area)
        object.__setattr__(self, "second_moment_of_area", inertia)
