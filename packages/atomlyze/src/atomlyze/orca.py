"""ORCA B97-3c single-point input from an XYZ file.

Coordinates are in angstroms. `generate_orca_xyz` uses charge zero and a multiplicity of 1
for an even and 2 for an odd electron count; this is NOT a general spin assignment method.
`generate_orca_input` requires an explicit, validated charge/multiplicity.
"""

from collections.abc import Sequence
from dataclasses import dataclass
from math import isfinite

from .state import electronic_state

SYMBOLS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split()
ATOMIC_NUMBERS = {symbol: number for number, symbol in enumerate(SYMBOLS, 1)}


@dataclass(frozen=True)
class Atom:
    symbol: str
    # The numbers are kept as written in the file.
    coordinates: tuple[str, str, str]


def parse_xyz(text: str) -> tuple[Atom, ...]:
    """Parse exactly one XYZ frame, rejecting ambiguous/malformed input."""
    lines = text.splitlines()
    if len(lines) < 3:
        raise ValueError("XYZ requires an atom count, comment line and coordinates.")
    try:
        count = int(lines[0].strip())
    except ValueError:
        raise ValueError("XYZ atom count must be an integer.") from None
    if not 1 <= count <= 10000:
        raise ValueError("An XYZ structure may hold 1 to 10,000 atoms.")
    rows = [line.split() for line in lines[2:] if line.strip()]
    if len(rows) != count:
        # A trajectory (ORCA _trj.xyz or MD dump) repeats the count line every frame.
        if len(rows) > count and rows[count] == [lines[0].strip()]:
            frames = sum(1 for row in rows if row == [lines[0].strip()]) + 1
            raise ValueError(f"This XYZ file holds {frames} frames; an input needs one "
                             "structure. Open it in the 3D viewer, choose the frame and use "
                             "Download XYZ.")
        raise ValueError("XYZ atom count does not match one coordinate frame.")
    atoms: list[Atom] = []
    for row in rows:
        if len(row) != 4 or row[0] not in ATOMIC_NUMBERS:
            raise ValueError("Each row needs a supported element and three coordinates.")
        try:
            valid = all(isfinite(float(value)) for value in row[1:])
        except ValueError:
            valid = False
        if not valid:
            raise ValueError("Coordinates must be finite numbers in angstroms.")
        atoms.append(Atom(row[0], (row[1], row[2], row[3])))
    return tuple(atoms)


def generate_orca_xyz(text: str, cores: int = 6, memory_mb: int = 4000) -> str:
    """Input with charge 0 and the multiplicity from the electron count; memory is MB per
    process, not total."""
    if type(cores) is not int or not 1 <= cores <= 1024:
        raise ValueError("Processes must be an integer from 1 to 1024.")
    if type(memory_mb) is not int or not 1 <= memory_mb <= 1_000_000:
        raise ValueError("Memory per process must be an integer from 1 to 1,000,000 MB.")
    atoms = parse_xyz(text)
    multiplicity = 1 if sum(ATOMIC_NUMBERS[a.symbol] for a in atoms) % 2 == 0 else 2
    header = (
        "! B97-3c noautostart miniprint nopop\n"
        f"%maxcore {memory_mb}\n%pal nprocs {cores} end\n* xyz 0 {multiplicity}\n"
    )
    return header + "".join("  ".join((a.symbol, *a.coordinates)) + "\n" for a in atoms) + "*"


def generate_orca_input(atoms: Sequence[tuple[str, tuple[str, str, str]]], charge: object,
                        multiplicity: object, cores: int = 6, memory_mb: int = 4000) -> str:
    """B97-3c single point with an explicit, validated charge/multiplicity.

    `atoms` are (element, (x, y, z)) with coordinates as decimal strings in Å,
    copied verbatim. The state is never inferred; see `atomlyze.state`.
    """
    if type(cores) is not int or not 1 <= cores <= 1024:
        raise ValueError("Processes must be an integer from 1 to 1024.")
    if type(memory_mb) is not int or not 1 <= memory_mb <= 1_000_000:
        raise ValueError("Memory per process must be an integer from 1 to 1,000,000 MB.")
    if not 1 <= len(atoms) <= 10000:
        raise ValueError("ORCA input supports 1 to 10,000 atoms.")
    for _, coordinates in atoms:
        if len(coordinates) != 3 or not all(isfinite(float(value)) for value in coordinates):
            raise ValueError("Coordinates must be three finite numbers in angstroms.")
    state = electronic_state([element for element, _ in atoms], charge, multiplicity)
    header = (
        "! B97-3c noautostart miniprint nopop\n"
        f"%maxcore {memory_mb}\n%pal nprocs {cores} end\n"
        f"* xyz {state.charge} {state.multiplicity}\n"
    )
    return header + "".join("  ".join((element, *xyz)) + "\n" for element, xyz in atoms) + "*"


def orca_input_from_xyz(text: str, charge: object, multiplicity: object, cores: int = 6,
                        memory_mb: int = 4000) -> str:
    """One-frame XYZ with explicit state; coordinate spelling preserved."""
    return generate_orca_input([(a.symbol, a.coordinates) for a in parse_xyz(text)], charge,
                               multiplicity, cores, memory_mb)
