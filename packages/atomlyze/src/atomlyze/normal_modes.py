"""Normal-mode displacement vectors for animation in the 3D viewer; pure text.

Gaussian 16: the last harmonic-frequency table, standard layout (three modes per block,
"Atom AN X Y Z" rows), with the geometry of the last orientation printed before it.
ORCA 6: the last "NORMAL MODES" block (3N rows by 3N columns in groups of six, or of ten
with a row of irreducible-representation labels when symmetry is used; ORCA notes
that the vectors are mass-weighted Cartesian displacements, normalised but not orthogonal),
with the frequencies of the last "VIBRATIONAL FREQUENCIES" block, the IR intensities of its
"IR SPECTRUM" table, and the last
"CARTESIAN COORDINATES (ANGSTROEM)" block before it. Translations and rotations (ORCA's
0.00 cm^-1 entries) are left out. Only directions and relative amplitudes are used for
display, so every mode is scaled to a largest atomic displacement of 1.
"""

import re
from dataclasses import dataclass
from math import sqrt

from .output_structures import read_output
from .spectra import gaussian_vibrations

Vector = tuple[float, float, float]


@dataclass(frozen=True)
class NormalMode:
    number: int                      # 1-based, in frequency order
    frequency_cm1: float             # negative for imaginary modes
    symmetry: str
    ir: float | None                 # km/mol, as printed
    displacements: tuple[Vector, ...]


@dataclass(frozen=True)
class NormalModes:
    program: str
    atoms: tuple[tuple[str, Vector], ...]     # geometry the modes refer to (Å)
    modes: tuple[NormalMode, ...]


def _normalised(vectors: list[Vector]) -> tuple[Vector, ...]:
    largest = max(sqrt(x * x + y * y + z * z) for x, y, z in vectors)
    if largest == 0:
        raise ValueError("A normal mode has no displacement")
    return tuple((x / largest, y / largest, z / largest) for x, y, z in vectors)


def normal_modes(text: str) -> NormalModes:
    if "O   R   C   A" in text[:200_000]:
        return _orca(text)
    return _gaussian(text)


def _gaussian(text: str) -> NormalModes:
    lines = text.removeprefix("﻿").splitlines()
    starts = [i for i, line in enumerate(lines) if "Harmonic frequencies (cm**-1)" in line]
    if not starts:
        raise ValueError("No Gaussian harmonic-frequency section found")
    start = starts[-1]
    output = read_output(text)
    before = [g for g in output.geometries if g.line < start + 1]
    if not before:
        raise ValueError("No geometry printed before the frequency section")
    atoms = before[-1].atoms
    modes = gaussian_vibrations(text)
    vectors: list[list[Vector]] = []
    block: list[list[Vector]] = []
    in_block = False
    for line in lines[start + 1:]:
        if "Harmonic frequencies (cm**-1)" in line or "- Thermochemistry -" in line:
            break
        stripped = line.split()
        if stripped[:5] == ["Atom", "AN", "X", "Y", "Z"]:
            in_block, block = True, []
            continue
        if in_block:
            if len(stripped) >= 5 and stripped[0].isdigit() and stripped[1].isdigit() \
                    and (len(stripped) - 2) % 3 == 0:
                values = [float(v) for v in stripped[2:]]
                count = len(values) // 3
                if not block:
                    block = [[] for _ in range(count)]
                for k in range(count):
                    block[k].append((values[3 * k], values[3 * k + 1], values[3 * k + 2]))
                continue
            in_block = False
            vectors.extend(block)
            block = []
    if in_block:
        vectors.extend(block)
    if len(vectors) != len(modes) or any(len(v) != len(atoms) for v in vectors):
        raise ValueError("The normal-mode displacements do not match the modes and atoms "
                         "(the standard frequency table is required, not HPModes)")
    return NormalModes("Gaussian", atoms, tuple(
        NormalMode(i + 1, m.frequency_cm1, m.symmetry, m.ir, _normalised(v))
        for i, (m, v) in enumerate(zip(modes, vectors, strict=True))))


_ORCA_FREQUENCY = re.compile(r"^\s*(\d+):\s+(-?\d+\.\d+)\s+cm\*\*-1")


def _orca(text: str) -> NormalModes:
    lines = text.removeprefix("﻿").splitlines()
    heads = [i for i, line in enumerate(lines) if line.strip() == "NORMAL MODES"]
    freq_heads = [i for i, line in enumerate(lines) if line.strip() == "VIBRATIONAL FREQUENCIES"]
    if not heads or not freq_heads:
        raise ValueError("No ORCA NORMAL MODES block found")
    frequencies: dict[int, float] = {}
    for line in lines[freq_heads[-1] + 1:heads[-1]]:
        match = _ORCA_FREQUENCY.match(line)
        if match:
            frequencies[int(match.group(1))] = float(match.group(2))
    output = read_output(text)
    before = [g for g in output.geometries if g.line < heads[-1] + 1]
    if not before:
        raise ValueError("No geometry printed before the normal modes")
    atoms = before[-1].atoms
    size = 3 * len(atoms)
    if len(frequencies) != size:
        raise ValueError(f"Expected {size} ORCA frequencies, found {len(frequencies)}")
    columns: dict[int, list[float]] = {}
    labels: dict[int, str] = {}
    current: list[int] = []
    for line in lines[heads[-1] + 1:]:
        fields = line.split()
        if not fields:
            if len(columns) == size and all(len(c) == size for c in columns.values()):
                break
            continue
        if all(f.isdigit() for f in fields):
            current = [int(f) for f in fields]
            for c in current:
                columns.setdefault(c, [])
            continue
        if current and len(fields) == len(current) and all(
                re.fullmatch(r"\d+-\S+", f) for f in fields):
            labels.update(zip(current, (f.split("-", 1)[1] for f in fields), strict=True))
            continue
        if current and fields[0].isdigit() and len(fields) == len(current) + 1:
            for c, value in zip(current, fields[1:], strict=True):
                columns[c].append(float(value))
            if len(columns) == size and all(len(c) == size for c in columns.values()):
                break
            continue
        if columns:
            break
    if len(columns) != size or any(len(c) != size for c in columns.values()):
        raise ValueError("Incomplete ORCA NORMAL MODES block")
    # IR intensities (km/mol) from ORCA's IR SPECTRUM table, by mode number.
    from .parsers import parse_orca_vibrations
    try:
        blocks = parse_orca_vibrations(text)
        intensities = {m.mode_id: m.ir for m in blocks[-1].modes} if blocks else {}
    except ValueError:
        intensities = {}
    modes: list[NormalMode] = []
    for index in sorted(columns):
        if frequencies[index] == 0:
            continue
        values = columns[index]
        vectors = [(values[3 * a], values[3 * a + 1], values[3 * a + 2]) for a in range(len(atoms))]
        modes.append(NormalMode(len(modes) + 1, frequencies[index], labels.get(index, ""),
                                intensities.get(index), _normalised(vectors)))
    return NormalModes("ORCA", atoms, tuple(modes))
