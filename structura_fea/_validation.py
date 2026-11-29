"""Scalar input validation for SI quantities."""

from math import isfinite
from numbers import Real


def finite_real(value: float, name: str) -> float:
    """Return a real scalar as a finite float, using name in error messages."""
    if isinstance(value, bool) or not isinstance(value, Real):
        raise TypeError(f"{name} must be a real number")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(f"{name} exceeds the finite float range") from exc
    if not isfinite(number):
        raise ValueError(f"{name} must be finite")
    return number


def positive_real(value: float, name: str) -> float:
    """Return a finite, strictly positive real scalar."""
    number = finite_real(value, name)
    if number <= 0.0:
        raise ValueError(f"{name} must be positive")
    return number
