"""Geometries and declared state of a Gaussian or ORCA output; pure text, no I/O.

The program is recognised by its banner, not by the file extension (.log and .out are
used by both). Every printed geometry is listed. The optimized structure is chosen
without asking only when the output proves it:

- every converged-optimization marker (Gaussian "Optimization completed.", ORCA "THE
  OPTIMIZATION HAS CONVERGED") refers to the same structure, as in an Opt Freq run; relaxed
  scans print several different ones and need a choice;
- the chosen geometry is the last one printed before Gaussian's marker, or the first one
  printed after ORCA's (its "FINAL ENERGY EVALUATION AT THE STATIONARY POINT");
- every later geometry has the same coordinates within 1e-4 Å (for example a frequency
  or excited-state job run on the optimized structure).

Otherwise a file with one geometry uses it and a file with several asks for a choice.
The declared charge/multiplicity is reported only when the file declares one state.
"""

import re
from dataclasses import dataclass

from .gaussian_log import GaussianSelectionRequired, gaussian_log
from .state import ATOMIC_NUMBERS

SAME_GEOMETRY_ANGSTROM = 1e-4

_ORCA_BANNER = re.compile(r"^\s*\*\s*O\s{3}R\s{3}C\s{3}A\s*\*\s*$")
_ORCA_COORDINATES = "CARTESIAN COORDINATES (ANGSTROEM)"
_ORCA_CONVERGED = "THE OPTIMIZATION HAS CONVERGED"
_ORCA_JOB = re.compile(r"JOB NUMBER\s+(\d+)")
_ORCA_CHARGE = re.compile(r"^\s*Total Charge\s+Charge\s+\.+\s+(-?\d+)\s*$")
_ORCA_MULTIPLICITY = re.compile(r"^\s*Multiplicity\s+Mult\s+\.+\s+(\d+)\s*$")
_ORCA_ROW = re.compile(r"^\s*([A-Z][a-z]?)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*$")

Coordinates = tuple[float, float, float]
_GAUSSIAN_ENERGY = re.compile(r"^\s*SCF Done:\s+E\([^)]+\)\s*=\s*(-?\d+\.\d+)")
_ORCA_ENERGY = re.compile(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)")


@dataclass(frozen=True)
class OutputGeometry:
    index: int                    # 1-based, in file order
    job: int
    line: int                     # 1-based line of the table heading
    frame: str                    # "standard", "input", "z-matrix" (Gaussian) or "cartesian"
    atoms: tuple[tuple[str, Coordinates], ...]   # element, xyz in Å
    energy: float | None = None   # first electronic energy printed after it (Eh)


@dataclass(frozen=True)
class OutputStructures:
    program: str                  # "Gaussian" or "ORCA"
    geometries: tuple[OutputGeometry, ...]
    declared_state: tuple[int, int] | None
    optimized: int | None         # index of the proven optimized geometry, if any
    reason: str                   # why it was chosen, or why a choice is needed
    converged_structures: int = 0  # Optimizations converged to distinct structures


def read_output(text: str) -> OutputStructures:
    """Geometries, declared state and the proven optimized geometry of an output."""
    head = text.removeprefix("﻿").splitlines()[:300]
    if any(_ORCA_BANNER.match(line) for line in head):
        return _orca(text)
    try:
        log = gaussian_log(text)
    except ValueError as error:
        if "banner" in str(error):
            raise ValueError("Not a Gaussian or ORCA output (no program banner near the "
                             "start)") from None
        raise
    geometries = tuple(OutputGeometry(g.index, g.job, g.line, g.frame,
                                      tuple((a.element, a.xyz) for a in g.atoms))
                       for g in log.geometries)
    state = log.declared_states[0] if len(log.declared_states) == 1 else None
    optimized, reason = _optimized(geometries, log.optimization_completed, after=False)
    return OutputStructures("Gaussian", _with_energies(geometries, text, _GAUSSIAN_ENERGY),
                            state, optimized, reason,
                            _distinct(geometries, log.optimization_completed, after=False))


def choose_geometry(output: OutputStructures, index: int | None) -> OutputGeometry:
    """Geometry `index` (1-based), or the proven/only one; otherwise a choice is needed."""
    if index is None:
        if len(output.geometries) == 1:
            return output.geometries[0]
        if output.optimized is not None:
            return output.geometries[output.optimized - 1]
        raise GaussianSelectionRequired(len(output.geometries), output.reason)
    if type(index) is not int or not 1 <= index <= len(output.geometries):
        raise ValueError("Selected geometry does not exist")
    return output.geometries[index - 1]


def _orca(text: str) -> OutputStructures:
    lines = text.removeprefix("﻿").splitlines()
    geometries: list[OutputGeometry] = []
    converged: list[int] = []
    charges: list[int] = []
    multiplicities: list[int] = []
    job = 1
    index = 0
    while index < len(lines):
        line = lines[index]
        if line.strip() == _ORCA_COORDINATES:
            heading = index + 1
            atoms, index = _orca_table(lines, index)
            geometries.append(OutputGeometry(len(geometries) + 1, job, heading, "cartesian", atoms))
            continue
        if _ORCA_CONVERGED in line:
            converged.append(index + 1)
        elif (match := _ORCA_JOB.search(line)) is not None:
            job = int(match.group(1))
        elif (match := _ORCA_CHARGE.match(line)) is not None:
            charges.append(int(match.group(1)))
        elif (match := _ORCA_MULTIPLICITY.match(line)) is not None:
            multiplicities.append(int(match.group(1)))
        index += 1
    if not geometries:
        raise ValueError("No CARTESIAN COORDINATES (ANGSTROEM) block (geometry) found")
    states = set(zip(charges, multiplicities, strict=False))
    state = next(iter(states)) if len(states) == 1 else None
    optimized, reason = _optimized(tuple(geometries), tuple(converged), after=True)
    return OutputStructures("ORCA", _with_energies(tuple(geometries), text, _ORCA_ENERGY),
                            state, optimized, reason,
                            _distinct(tuple(geometries), tuple(converged), after=True))


def _orca_table(lines: list[str], start: int) -> tuple[tuple[tuple[str, Coordinates], ...], int]:
    position = start + 2                       # heading, dashes, then rows
    atoms: list[tuple[str, Coordinates]] = []
    while position < len(lines) and lines[position].strip():
        match = _ORCA_ROW.match(lines[position])
        if match is None or match.group(1) not in ATOMIC_NUMBERS:
            raise ValueError(f"Line {position + 1}: malformed or unsupported coordinate row "
                             "(H–Rn only)")
        atoms.append((match.group(1), (float(match.group(2)), float(match.group(3)),
                                       float(match.group(4)))))
        position += 1
    if not atoms:
        raise ValueError(f"Line {start + 1}: empty coordinate block")
    return tuple(atoms), position


def _same(a: OutputGeometry, b: OutputGeometry) -> bool:
    return (len(a.atoms) == len(b.atoms)
            and all(x[0] == y[0] and max(abs(p - q) for p, q in zip(x[1], y[1], strict=True))
                    <= SAME_GEOMETRY_ANGSTROM for x, y in zip(a.atoms, b.atoms, strict=True)))


def _distinct(geometries: tuple[OutputGeometry, ...], converged: tuple[int, ...],
              after: bool) -> int:
    """Converged-optimization markers that refer to a new structure: an Opt Freq run repeats
    the marker for the same geometry; a relaxed scan converges once per point."""
    count, previous = 0, None
    for line in converged:
        following = [g for g in geometries if g.line > line]
        preceding = [g for g in geometries if g.line < line]
        found = following[0] if after and following else preceding[-1] if preceding else None
        if found is None or previous is None or not _same(previous, found):
            count += 1
        previous = found if found is not None else previous
    return count


def _optimized(geometries: tuple[OutputGeometry, ...], converged: tuple[int, ...],
               after: bool) -> tuple[int | None, str]:
    """The proven optimized geometry; `after` marks ORCA (final structure after the marker)."""
    if not converged:
        return None, "the output reports no converged optimization"
    # Each marker's own geometry (Gaussian: printed before it; ORCA: after it). An Opt Freq
    # run repeats the marker for the same structure; a relaxed scan prints different ones.
    marked = []
    for line in converged:
        following = [g for g in geometries if g.line > line]
        preceding = [g for g in geometries if g.line < line]
        found = following[0] if after and following else preceding[-1] if preceding else None
        if found is not None:
            marked.append(found)
    if marked and not all(_same(marked[0], g) for g in marked[1:]):
        return None, ("the output reports several converged optimizations with different "
                      "geometries (a scan?)")
    last = converged[-1]
    following = [g for g in geometries if g.line > last]
    preceding = [g for g in geometries if g.line < last]
    candidate = (following[0] if after and following
                 else preceding[-1] if preceding else None)
    if candidate is None:
        return None, "no geometry is printed with the converged optimization"
    if not all(_same(candidate, g) for g in geometries if g.line > candidate.line):
        return None, "later geometries differ from the optimized one"
    return candidate.index, f"optimized geometry (line {candidate.line})"


def _with_energies(geometries: tuple[OutputGeometry, ...], text: str,
                   pattern: re.Pattern[str]) -> tuple[OutputGeometry, ...]:
    """Attach to each geometry the first energy printed after it and before the next one."""
    energies = [(number, float(match.group(1)))
                for number, line in enumerate(text.removeprefix("\ufeff").splitlines(), 1)
                if (match := pattern.match(line)) is not None]
    result = []
    for i, g in enumerate(geometries):
        end = geometries[i + 1].line if i + 1 < len(geometries) else float("inf")
        energy = next((e for line, e in energies if g.line < line < end), None)
        result.append(OutputGeometry(g.index, g.job, g.line, g.frame, g.atoms, energy))
    return tuple(result)
