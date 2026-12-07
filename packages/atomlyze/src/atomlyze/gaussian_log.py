"""Gaussian LOG/OUT geometries with explicit selection; pure text, no I/O.

Every printed orientation table is kept with its job number, source line and
frame. The caller must choose a geometry when more than one exists; the last
one is never taken silently. Termination and
"Optimization completed." lines are reported as printed observations, not as
proof of convergence (frequency jobs print the latter too). The declared
charge/multiplicity are metadata only.
"""

import re
from dataclasses import dataclass

from .state import SYMBOLS

# A real Gaussian banner line, not merely the word "Gaussian".
_BANNER = re.compile(r"^\s*(Entering Gaussian System|Gaussian \d+:)")

_ORIENTATION = re.compile(r"^\s*(Input|Standard|Z-Matrix) orientation:\s*$")
_STATE = re.compile(r"^\s*Charge\s*=\s*(-?\d+)\s+Multiplicity\s*=\s*(\d+)")
_FLOAT = re.compile(r"-?\d+\.\d+")


class GaussianSelectionRequired(ValueError):
    """Several geometries are present and none was chosen."""

    def __init__(self, count: int, reason: str = "") -> None:
        super().__init__(f"Choose one of {count} geometries explicitly"
                         + (f": {reason}" if reason else ""))
        self.count = count
        self.reason = reason


@dataclass(frozen=True)
class GaussianAtom:
    center: int
    atomic_number: int
    element: str
    xyz: tuple[float, float, float]


@dataclass(frozen=True)
class GaussianGeometry:
    index: int
    job: int
    line: int
    frame: str
    atoms: tuple[GaussianAtom, ...]


@dataclass(frozen=True)
class GaussianLog:
    program: str | None
    jobs: int
    declared_states: tuple[tuple[int, int], ...]
    geometries: tuple[GaussianGeometry, ...]
    frame: str
    other_frame_blocks: int
    normal_terminations: tuple[int, ...]
    error_terminations: tuple[int, ...]
    optimization_completed: tuple[int, ...]
    unit: str = "angstrom"


def _table(lines: list[str], start: int, number: int) -> tuple[list[GaussianAtom], int]:
    """Parse the atom rows of an orientation table starting after its title line."""
    position = start + 1
    dashes = 0
    while position < len(lines) and dashes < 2:
        if set(lines[position].strip()) == {"-"}:
            dashes += 1
        position += 1
    if dashes < 2:
        raise ValueError(f"Line {number}: truncated orientation table header")
    atoms: list[GaussianAtom] = []
    while position < len(lines):
        row = lines[position]
        if set(row.strip()) == {"-"}:
            break
        fields = row.split()
        if len(fields) != 6 or not all(f.lstrip("-").isdigit() for f in fields[:3]) \
                or not all(_FLOAT.fullmatch(f) for f in fields[3:]):
            raise ValueError(f"Line {position + 1}: malformed orientation row")
        z = int(fields[1])
        if not 1 <= z <= len(SYMBOLS):
            raise ValueError(f"Line {position + 1}: unsupported atomic number (H–Rn only)")
        center = int(fields[0])
        if center != len(atoms) + 1:
            raise ValueError(f"Line {position + 1}: centre numbers are not consecutive")
        atoms.append(GaussianAtom(center, z, SYMBOLS[z - 1],
                                  (float(fields[3]), float(fields[4]), float(fields[5]))))
        position += 1
    else:
        raise ValueError(f"Line {number}: truncated orientation table")
    if not atoms:
        raise ValueError(f"Line {number}: empty orientation table")
    return atoms, position


def gaussian_log(text: str) -> GaussianLog:
    """Read all orientation tables and job-level observations from a log."""
    lines = text.removeprefix("﻿").splitlines()
    if not any(_BANNER.match(line) for line in lines[:300]):
        raise ValueError("Not a Gaussian output (no Gaussian banner near the start)")
    program = next((line.strip() for line in lines if re.match(r"^\s*Gaussian \d+:", line)),
                   None)
    job = 0
    banner = False
    blocks: dict[str, list[GaussianGeometry]] = {"Input": [], "Standard": [], "Z-Matrix": []}
    states: list[tuple[int, int]] = []
    normal: list[int] = []
    errors: list[int] = []
    optimized: list[int] = []
    index = 0
    while index < len(lines):
        line = lines[index]
        number = index + 1
        # A job starts with "Entering Gaussian System" followed by "Entering Link 1"; in a
        # Link1 chain, later jobs print only "Entering Link 1" (Gaussian 16
        # C.01), so that line starts a job unless the banner just did.
        if line.startswith(" Entering Gaussian System"):
            job += 1
            banner = True
        elif line.startswith(" Entering Link 1 "):
            job += 0 if banner else 1
            banner = False
        elif (match := _ORIENTATION.match(line)) is not None:
            atoms, index = _table(lines, index, number)
            frame = match.group(1)
            blocks[frame].append(GaussianGeometry(0, max(job, 1), number, frame.lower(),
                                                  tuple(atoms)))
            continue
        elif (state := _STATE.match(line)) is not None:
            states.append((int(state.group(1)), int(state.group(2))))
        elif "Normal termination of Gaussian" in line:
            normal.append(number)
        elif "Error termination" in line:
            errors.append(number)
        elif "Optimization completed." in line:
            optimized.append(number)
        index += 1
    # Standard orientation is used when printed (as by cclib's atomcoords); with NoSymm it is
    # absent and Input orientation is used. The choice is made per job, so a NoSymm step after
    # a job with Standard orientation keeps its geometries.
    chosen: list[GaussianGeometry] = []
    used: list[str] = []
    for number in sorted({g.job for frames in blocks.values() for g in frames}):
        frame = next(k for k in ("Standard", "Input", "Z-Matrix")
                     if any(g.job == number for g in blocks[k]))
        chosen += [g for g in blocks[frame] if g.job == number]
        used.append(frame)
    if not chosen:
        raise ValueError("No orientation table (geometry) found")
    chosen.sort(key=lambda g: g.line)
    geometries = tuple(GaussianGeometry(i, g.job, g.line, g.frame, g.atoms)
                       for i, g in enumerate(chosen, 1))
    other = sum(len(v) for v in blocks.values()) - len(chosen)
    kinds = list(dict.fromkeys(used))
    frame = kinds[0].lower() if len(kinds) == 1 else " and ".join(k.lower() for k in kinds)
    return GaussianLog(program, max(job, 1), tuple(dict.fromkeys(states)), geometries,
                       frame, other, tuple(normal), tuple(errors), tuple(optimized))


def select_geometry(log: GaussianLog, index: int | None) -> GaussianGeometry:
    """Return geometry `index` (1-based); required when several exist."""
    if index is None:
        if len(log.geometries) > 1:
            raise GaussianSelectionRequired(len(log.geometries))
        return log.geometries[0]
    if type(index) is not int or not 1 <= index <= len(log.geometries):
        raise ValueError("Selected geometry does not exist")
    return log.geometries[index - 1]


def xyz_text(geometry: GaussianGeometry, comment: str) -> str:
    """Plain XYZ (Å) of one geometry; the comment is a single line."""
    comment = " ".join(comment.split())
    return (f"{len(geometry.atoms)}\n{comment}\n"
            + "".join(f"{a.element} {a.xyz[0]!r} {a.xyz[1]!r} {a.xyz[2]!r}\n"
                      for a in geometry.atoms))
