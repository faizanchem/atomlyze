"""Interatomic distance, bond angle and dihedral (torsion) angle; pure.

Reference implementation for the viewer's measurements (the browser mirrors
these formulas for interactivity and is tested against the same values).
Coordinates in Å, angles in degrees.

Dihedral: phi = atan2(|b2| b1 . (b2 x b3), (b1 x b2) . (b2 x b3)) with
b1 = p1 - p0, b2 = p2 - p1, b3 = p3 - p2 (IUPAC sign: positive when the front bond must turn
clockwise, viewed along b2, to eclipse the rear bond). The value does not depend on the length
of the central bond. Angles are clamped against rounding and degenerate geometries fail.
"""

from collections.abc import Sequence
from math import atan2, degrees, isfinite, sqrt

Vector = tuple[float, float, float]
_MIN_LENGTH = 1e-8


def _point(p: Sequence[float]) -> Vector:
    if len(p) != 3 or not all(isinstance(v, int | float) and isfinite(v) for v in p):
        raise ValueError("Each point needs three finite coordinates")
    return (float(p[0]), float(p[1]), float(p[2]))


def _sub(a: Vector, b: Vector) -> Vector:
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a: Vector, b: Vector) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: Vector, b: Vector) -> Vector:
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _norm(a: Vector) -> float:
    return sqrt(_dot(a, a))


def distance(p0: Sequence[float], p1: Sequence[float]) -> float:
    return _norm(_sub(_point(p1), _point(p0)))


def angle(p0: Sequence[float], p1: Sequence[float], p2: Sequence[float]) -> float:
    """Angle p0-p1-p2 at p1, in [0, 180] degrees."""
    a, b = _sub(_point(p0), _point(p1)), _sub(_point(p2), _point(p1))
    na, nb = _norm(a), _norm(b)
    if na < _MIN_LENGTH or nb < _MIN_LENGTH:
        raise ValueError("Angle needs three distinct points")
    return degrees(atan2(_norm(_cross(a, b)), _dot(a, b)))


def dihedral(p0: Sequence[float], p1: Sequence[float], p2: Sequence[float],
             p3: Sequence[float]) -> float:
    """IUPAC torsion angle p0-p1-p2-p3 in (-180, 180] degrees."""
    q0, q1, q2, q3 = map(_point, (p0, p1, p2, p3))
    b1, b2, b3 = _sub(q1, q0), _sub(q2, q1), _sub(q3, q2)
    n1, n2 = _cross(b1, b2), _cross(b2, b3)
    if _norm(b2) < _MIN_LENGTH or _norm(n1) < _MIN_LENGTH or _norm(n2) < _MIN_LENGTH:
        raise ValueError("Dihedral undefined: points are coincident or collinear")
    value = degrees(atan2(_norm(b2) * _dot(b1, n2), _dot(n1, n2)))
    return 180.0 if value == -180.0 else value
