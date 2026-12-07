"""Cartesian geometry from real Gaussian 16 input files (.gjf, .com); pure text.

Reading follows the Gaussian 16 input rules (gaussian.com/input, gaussian.com/molspec):

- Link 0 lines (``%chk=…``), a route of one or more lines starting with ``#``, a title, then
  the charge and multiplicity and the atoms; each section ends at a blank line. Any route is
  accepted and kept as metadata; ``!`` starts a comment; commas separate fields like spaces.
- Several jobs (``--Link1--``): the first job that carries its own geometry is read and the
  number of jobs is reported. A first job whose geometry comes from the checkpoint
  (``Geom=Check``, ``AllCheck``…) is refused, since the file holds no coordinates for it.
- Atoms: an element symbol, optionally with a label (``C1``, ``C_a``), bracketed parameters
  (``C(Iso=13,Fragment=1)``) or an MM type (``C-CA--0.25``), or an atomic number; an optional
  freeze code (0 or −1) before x, y, z; ONIOM layer fields after them are ignored.
- ``Units=Bohr`` or ``Units=AU`` in the route converts the coordinates from bohr (CODATA 2018);
  coordinates are returned in ångström.
- The first charge/multiplicity pair is the whole system; fragment pairs that follow are kept.
- Refused with the reason: Z-matrix or variable coordinates, ghost (Bq) and dummy (X) atoms,
  translation vectors (Tv), and ``@`` file includes in the route or geometry.

Nothing after the geometry (basis sets, NBO keylists, ModRedundant input…) is interpreted.
Source text is metadata, never an instruction to read paths or execute code.
"""

import re
from dataclasses import dataclass
from math import isfinite

_ELEMENTS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split()
_SYMBOLS = {e.lower(): e for e in _ELEMENTS}
BOHR_ANGSTROM = 0.529177210903       # CODATA 2018
_NUMBER = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eEdD][+-]?[0-9]+)?")
_INTEGER = re.compile(r"[+-]?[0-9]+")
# Symbol, optional label (digits or underscore first), optional (parameters), optional -MM type.
_LABEL = re.compile(r"([A-Za-z]{1,2})([0-9_][A-Za-z0-9_]*)?(\([^)]*\))?(-\S*)?")
_GEOMETRY_ELSEWHERE = re.compile(r"\bgeom(?:etry)?\s*[=(]\s*\(?[^)\s]*\b(all)?check(?:point)?\b"
                                 r"|\bgeom(?:etry)?\s*[=(]\s*\(?[^)\s]*\bstep\b", re.I)
_UNITS = re.compile(r"\bunits\s*(?:=\s*\(?|\()\s*([a-z]+(?:\s*,\s*[a-z]+)*)", re.I)
_ONIOM_LAYERS = {"H", "M", "L"}


@dataclass(frozen=True)
class GjfAtom:
    element: str
    xyz: tuple[float, float, float]      # Å
    line: int


@dataclass(frozen=True)
class GjfGeometry:
    atoms: tuple[GjfAtom, ...]
    charge: int
    multiplicity: int
    route: str
    title: str
    link0: tuple[str, ...]
    unit: str = "angstrom"               # of ``atoms``; see input_unit for the file's own
    state_status: str = "declared/unverified"
    input_unit: str = "angstrom"
    jobs: int = 1
    job: int = 1                          # the job whose geometry was read
    fragments: tuple[tuple[int, int], ...] = ()


def _fields(line: str) -> list[str]:
    """Split on blanks and on commas outside brackets."""
    fields, current, depth = [], "", 0
    for char in line:
        depth += (char == "(") - (char == ")")
        if (char.isspace() or char == ",") and depth == 0:
            if current:
                fields.append(current)
            current = ""
        else:
            current += char
    return fields + ([current] if current else [])


def _element(token: str, number: int) -> str:
    if _INTEGER.fullmatch(token):
        z = int(token)
        if not 1 <= z <= len(_ELEMENTS):
            raise ValueError(f"Line {number}: atomic number {z} is outside H–Rn")
        return _ELEMENTS[z - 1]
    match = _LABEL.fullmatch(token)
    symbol = match and match.group(1).lower()
    if symbol in {"bq", "x"} or token.lower().startswith(("bq", "x(")):
        raise ValueError(f"Line {number}: ghost (Bq) and dummy (X) atoms are not supported")
    if symbol == "tv":
        raise ValueError(f"Line {number}: translation vectors (periodic systems) are not "
                         "supported")
    if not match or symbol not in _SYMBOLS:
        raise ValueError(f"Line {number}: unsupported element label {token!r}")
    return _SYMBOLS[str(symbol)]


def _coordinates(fields: list[str], number: int) -> tuple[float, float, float]:
    rest = fields[1:]
    # An optional freeze code (0 or -1) precedes x, y, z.
    if len(rest) >= 4 and rest[0] in {"0", "-1"} and all(_NUMBER.fullmatch(v) for v in rest[1:4]):
        rest = rest[1:]
    values = rest[:3]
    if len(values) < 3 or not all(_NUMBER.fullmatch(v) for v in values):
        raise ValueError(f"Line {number}: Z-matrix or variable coordinates are not supported; "
                         "save the geometry as Cartesian coordinates")
    if rest[3:] and rest[3].upper() not in _ONIOM_LAYERS:
        raise ValueError(f"Line {number}: unexpected fields after the coordinates")
    xyz = tuple(float(v.replace("d", "e").replace("D", "E")) for v in values)
    if not all(isfinite(v) for v in xyz):
        raise ValueError(f"Line {number}: non-finite coordinate")
    return xyz[0], xyz[1], xyz[2]


def _input_unit(route: str) -> str:
    found = {u.strip().lower() for match in _UNITS.finditer(route)
             for u in match.group(1).split(",") if u.strip()}
    lengths = found & {"ang", "angstrom", "angstroms", "bohr", "au"}
    if not lengths:
        return "angstrom"
    if len({"bohr" if u in {"bohr", "au"} else "angstrom" for u in lengths}) > 1:
        raise ValueError("The route gives conflicting length units")
    return "bohr" if lengths & {"bohr", "au"} else "angstrom"


def gjf_geometry(text: str) -> GjfGeometry:
    """The Cartesian geometry of the first job that has one, in ångström."""
    lines = [line.split("!", 1)[0].rstrip() for line in
             text.removeprefix("﻿").splitlines()]
    starts = [0] + [i + 1 for i, line in enumerate(lines) if line.strip().lower() == "--link1--"]
    ends = [i for i, line in enumerate(lines) if line.strip().lower() == "--link1--"] + [len(lines)]
    jobs = list(zip(starts, ends, strict=True))
    last_error: ValueError | None = None
    for number, (start, end) in enumerate(jobs, 1):
        try:
            geometry = _job(lines, start, end)
        except _NoGeometry as reason:
            last_error = last_error or ValueError(str(reason))
            continue
        return GjfGeometry(**{**geometry.__dict__, "jobs": len(jobs), "job": number})
    raise last_error or ValueError("Empty input")


class _NoGeometry(ValueError):
    """This job reads its geometry from elsewhere (the checkpoint)."""


def _job(lines: list[str], start: int, end: int) -> GjfGeometry:
    index = start
    while index < end and not lines[index].strip():
        index += 1
    link0: list[str] = []
    while index < end and lines[index].lstrip().startswith("%"):
        link0.append(lines[index].strip())
        index += 1

    def section(begin: int, name: str) -> tuple[list[str], int]:
        stop = begin
        while stop < end and lines[stop].strip():
            stop += 1
        if stop == begin:
            raise ValueError(f"Missing {name} section")
        return lines[begin:stop], stop + 1

    if index >= end or not lines[index].lstrip().startswith("#"):
        raise ValueError("Missing route section (a line starting with #)")
    route_lines, index = section(index, "route")
    route = " ".join(part.strip() for part in route_lines)
    if "@" in route:
        raise ValueError("File includes (@) in the route are not supported")
    if _GEOMETRY_ELSEWHERE.search(route):
        raise _NoGeometry("The geometry is read from the checkpoint file (Geom=Check or "
                          "AllCheck), so this input has no coordinates")
    unit = _input_unit(route)
    title, index = section(index, "title")
    molecule_start = index
    if index >= end or not lines[index].strip():
        raise ValueError("Missing charge and multiplicity")
    molecule, index = section(index, "molecule")
    state = _fields(molecule[0])
    if len(state) < 2 or len(state) % 2 or not all(_INTEGER.fullmatch(v) for v in state):
        raise ValueError(f"Line {molecule_start + 1}: expected integer charge and "
                         "multiplicity pairs")
    pairs = [(int(state[i]), int(state[i + 1])) for i in range(0, len(state), 2)]
    if any(m < 1 for _, m in pairs):
        raise ValueError("Multiplicity must be positive")
    scale = BOHR_ANGSTROM if unit == "bohr" else 1.0
    atoms: list[GjfAtom] = []
    for offset, line in enumerate(molecule[1:], 1):
        number = molecule_start + offset + 1
        if "@" in line:
            raise ValueError(f"Line {number}: file includes (@) are not supported")
        fields = _fields(line)
        element = _element(fields[0], number)
        x, y, z = _coordinates(fields, number)
        atoms.append(GjfAtom(element, (round(x * scale, 10), round(y * scale, 10),
                                       round(z * scale, 10)), number))
    if not atoms:
        raise ValueError("Empty geometry")
    return GjfGeometry(tuple(atoms), pairs[0][0], pairs[0][1], "\n".join(route_lines),
                       "\n".join(t.strip() for t in title), tuple(link0), input_unit=unit,
                       fragments=tuple(pairs[1:]))
