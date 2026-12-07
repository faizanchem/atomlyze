"""Equal-weight fitted RMSD in angstrom.

Equal atom weights, fixed correspondence, first-frame reference, angstrom input.
Proper rotations only: reflected structures are not superimposed by reflection.
No files, network, mass guessing, periodic unwrapping or atom reordering.
"""
import math
import re
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray


def aligned_rmsd(reference: ArrayLike, mobile: ArrayLike) -> float:
    reference_array = np.asarray(reference, dtype=np.float64)
    mobile_array = np.asarray(mobile, dtype=np.float64)
    if (reference_array.ndim != 2 or reference_array.shape[1:] != (3,)
            or len(reference_array) == 0 or reference_array.shape != mobile_array.shape):
        raise ValueError('Matching non-empty N×3 coordinates required')
    if not np.isfinite(reference_array).all() or not np.isfinite(mobile_array).all():
        raise ValueError('Coordinates must be finite')
    if np.max(np.abs(reference_array)) > 1e100 or np.max(np.abs(mobile_array)) > 1e100:
        raise ValueError('Numerically unsupported coordinates')
    try:
        with np.errstate(over='raise', invalid='raise'):
            ref = reference_array - reference_array.mean(axis=0)
            mob = mobile_array - mobile_array.mean(axis=0)
            u, _, vt = np.linalg.svd(mob.T @ ref)
            correction = np.eye(3)
            correction[2, 2] = -1 if np.linalg.det(u @ vt) < 0 else 1
            residual = mob @ (u @ correction @ vt) - ref
            return float(np.sqrt(np.sum(residual * residual) / len(ref)))
    except (FloatingPointError, np.linalg.LinAlgError):
        raise ValueError('Numerically unsupported coordinates') from None


# Deliberately matches the currently supported geometry-reader element range.
SYMBOLS = set((
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split())
MAX_ATOMS = 10_000
MAX_FRAMES = 100_000
MAX_LINE = 4096


_ORCA_TIME = re.compile(r"\bAIMD\b.*\bt=\s*(-?\d+(?:\.\d*)?(?:[eE][+-]?\d+)?)\s*fs\b")


@dataclass(frozen=True)
class RmsdPoint:
    frame: int
    time_fs: float
    rmsd_angstrom: float


class RmsdStream:
    """Incremental strict XYZ reader; returns points only for complete frames.

    Call finish() before publishing results. On any error discard the stream and
    all partial results. Only element x y z atom rows are accepted. LF/CRLF and a final
    line without newline are supported.

    When the first comment line carries a time the way ORCA's MD module writes it
    ("# ORCA AIMD Position Step 0, t=0.00 fs, …"), every frame's time is read from its
    comment (exact for any dump stride) and ``times_from_file`` is set; the time step is then
    unused. Other comments are ignored.
    """

    def __init__(self, timestep_fs: float = 0.5) -> None:
        if isinstance(timestep_fs, bool) or not math.isfinite(timestep_fs) or timestep_fs <= 0:
            raise ValueError('Positive finite timestep required')
        self.timestep_fs = timestep_fs
        self.frames = 0
        self._pending = ''
        self._count = 0
        self._comment = False
        self._labels: list[str] = []
        self._coordinates: list[list[float]] = []
        self._reference: NDArray[np.float64] | None = None
        self._reference_labels: tuple[str, ...] = ()
        self._closed = False
        self.times_from_file: bool | None = None   # decided by the first comment
        self._time: float | None = None

    def feed(self, text: str) -> list[RmsdPoint]:
        if self._closed:
            raise ValueError('Stream is closed')
        rows = (self._pending + text).split('\n')
        self._pending = rows.pop()
        if len(self._pending) > MAX_LINE:
            raise ValueError('XYZ line too long')
        points = []
        for row in rows:
            point = self._line(row)
            if point is not None:
                points.append(point)
        return points

    def finish(self) -> list[RmsdPoint]:
        if self._closed:
            raise ValueError('Stream is closed')
        self._closed = True
        point = self._line(self._pending) if self._pending else None
        self._pending = ''
        if self._count or not self.frames:
            raise ValueError('Empty or truncated XYZ trajectory')
        return [point] if point is not None else []

    def _line(self, row: str) -> RmsdPoint | None:
        if len(row) > MAX_LINE:
            raise ValueError('XYZ line too long')
        if not self._count:
            if not row.strip():
                return None
            try:
                count = int(row.strip())
            except ValueError:
                raise ValueError('Invalid XYZ count') from None
            if not 1 <= count <= MAX_ATOMS or self.frames >= MAX_FRAMES:
                raise ValueError('Trajectory exceeds atom or frame limit')
            if self._reference is not None and count != len(self._reference):
                raise ValueError('Atom count changed')
            self._count = count
            self._comment = True
            return None
        if self._comment:
            self._comment = False
            found = _ORCA_TIME.search(row)
            if self.times_from_file is None:
                self.times_from_file = found is not None
            if self.times_from_file:
                if found is None:
                    raise ValueError(f'Frame {self.frames + 1} has no time in its comment, '
                                     'unlike the first frame')
                self._time = float(found.group(1))
            return None
        fields = row.split()
        if len(fields) != 4 or fields[0] not in SYMBOLS:
            raise ValueError('Expected element H–Rn and three coordinates')
        try:
            values = [float(value) for value in fields[1:]]
        except ValueError:
            raise ValueError('Invalid coordinate') from None
        if not all(math.isfinite(value) and abs(value) <= 1e100 for value in values):
            raise ValueError('Non-finite or numerically unsupported coordinate')
        self._labels.append(fields[0])
        self._coordinates.append(values)
        if len(self._labels) < self._count:
            return None
        labels = tuple(self._labels)
        coordinates = np.asarray(self._coordinates, dtype=np.float64)
        if self._reference is None:
            self._reference = coordinates
            self._reference_labels = labels
        if labels != self._reference_labels:
            raise ValueError('Atom labels/order changed; no automatic remapping')
        value = aligned_rmsd(self._reference, coordinates)
        time_fs = self._time if self.times_from_file and self._time is not None \
            else self.frames * self.timestep_fs
        if not math.isfinite(time_fs):
            raise ValueError('Time exceeds numerical range')
        point = RmsdPoint(self.frames, time_fs, value)
        self.frames += 1
        self._count = 0
        self._labels = []
        self._coordinates = []
        return point
