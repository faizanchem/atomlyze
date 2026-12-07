"""Molden-format wavefunctions (generic writers and ORCA ``orca_2mkl -molden``).

Reads atoms, the contracted Gaussian basis and molecular orbitals into the same
``Wavefunction`` as the .fchk reader, so every wavefunction analysis accepts both.
Format: G. Schaftenaar and J. H. Noordik,
J. Comput.-Aided Mol. Des. 14, 123 (2000), and the Molden format description
(https://www.theochem.ru.nl/molden/molden_format.html).

- ``[Atoms] AU`` or ``Angs``; Angstrom converted with CODATA 2018 a0.
- Basis functions are Cartesian unless ``[5D]``, ``[5D7F]``, ``[5D10F]``, ``[7F]`` or
  ``[9G]`` say otherwise. Cartesian d/f order (xx yy zz xy xz yz; xxx yyy zzz xyy xxy xxz
  xzz yzz yyz xyz) and pure order (m = 0, +1, -1, +2, -2, ...) equal the Gaussian order
  used by ``wavefunction``; Cartesian g and higher are refused.
- Contraction coefficients multiply normalised primitives, as in the .fchk reader.
- ORCA (title names ``orca``) multiplies each coefficient by the normalisation constant of
  the (l,0,0) Cartesian primitive and writes the pure f(+3,-3), g(+3,-3,+4,-4) and
  h(+3,-3,+4,-4) functions with the opposite sign. Both are undone here, as Multiwfn does
  (fileIO.f90 readmolden; T. Lu, F. Chen, J. Comput. Chem. 33, 580 (2012)). ORCA 6 writes
  ``[Pseudo]`` with the effective nuclear charges of ECP atoms.

Molden files hold no charge or multiplicity: both follow from the printed occupations,
which must be 0, 1 or 2 and fill the lowest orbitals of each spin set (natural orbitals
with fractional occupations are refused rather than guessed). As for .fchk input, the
orthonormality self-test decides whether the basis was read correctly.
"""

from __future__ import annotations

import re

import numpy as np

from .wavefunction import BOHR_ANGSTROM, Shell, Wavefunction, _primitive_norm

_LETTERS = {"s": 0, "p": 1, "sp": -1, "d": 2, "f": 3, "g": 4, "h": 5}
# Positions (0-based, within a pure shell) whose sign ORCA inverts, per angular momentum.
_ORCA_FLIPPED = {3: (5, 6), 4: (5, 6, 7, 8), 5: (5, 6, 7, 8)}
_NUMBER = re.compile(r"[-+]?(\d+\.?\d*|\.\d+)([eEdD][-+]?\d+)?")


def _float(text: str, line: int) -> float:
    if not _NUMBER.fullmatch(text):
        raise ValueError(f"Line {line}: expected a number, found {text!r}")
    return float(text.replace("D", "E").replace("d", "e"))


def _split_sections(lines: list[str]) -> dict[str, tuple[int, str, list[tuple[int, str]]]]:
    """Section name (upper case) -> (header line number, text after the bracket, body)."""
    sections: dict[str, tuple[int, str, list[tuple[int, str]]]] = {}
    current: list[tuple[int, str]] | None = None
    for number, line in enumerate(lines, start=1):
        stripped = line.strip()
        match = re.match(r"\[([^\]]+)\](.*)", stripped)
        if match:
            name = match.group(1).strip().upper()
            if name in sections:
                raise ValueError(f"Line {number}: repeated [{match.group(1)}] section")
            current = []
            sections[name] = (number, match.group(2).strip(), current)
        elif current is not None:
            current.append((number, line))
    return sections


def read_molden(text: str) -> Wavefunction:
    lines = text.removeprefix("﻿").splitlines()
    if not lines or lines[0].strip().upper() != "[MOLDEN FORMAT]":
        raise ValueError("Line 1: expected [Molden Format]")
    sections = _split_sections(lines)
    for label in ("Atoms", "GTO", "MO"):
        if label.upper() not in sections:
            raise ValueError(f"Missing [{label}] section")
    if "STO" in sections:
        raise ValueError("Slater-type [STO] basis sets are not supported")
    title = " ".join(line.strip() for _, line in sections.get("TITLE", (0, "", []))[2]).strip()
    orca = "orca" in title.lower()

    numbers, coordinates = _atoms(sections["ATOMS"])
    charges = [float(z) for z in numbers]
    pseudo_records = 0
    listed: set[int] = set()
    if "PSEUDO" in sections:
        for line_no, line in sections["PSEUDO"][2]:
            fields = line.split()
            if not fields:
                continue
            pseudo_records += 1
            valid = len(fields) == 3 and fields[1].isdigit() and 1 <= int(fields[1]) <= len(numbers)
            if not valid:
                raise ValueError(
                    f"Line {line_no}: expected element, atom number and core-reduced charge")
            charges[int(fields[1]) - 1] = _float(fields[2], line_no)
            listed.add(int(fields[1]) - 1)
    # The records are checked atom by atom. An atom without a
    # record whose element has one on another atom is inconsistent and refused; any other atom
    # heavier than neon without a record leaves the charge to be confirmed by the user.
    pseudo_elements = {numbers[i] for i in listed}
    for i, z in enumerate(numbers):
        if i not in listed and z in pseudo_elements:
            other = next(j for j in sorted(listed) if numbers[j] == z)
            raise ValueError(f"[Pseudo] gives a core-reduced charge for atom {other + 1} but "
                             f"none for atom {i + 1} of the same element; the file is "
                             "incomplete")
    unlisted_heavy = any(z > 10 and i not in listed for i, z in enumerate(numbers))

    pure = {2: False, 3: False, 4: False, 5: False}
    if "5D" in sections or "5D7F" in sections:
        pure[2] = pure[3] = True
    if "5D10F" in sections:
        pure[2] = True
    if "7F" in sections:
        pure[3] = True
    if "9G" in sections:
        pure[4] = True
    if "11H" in sections:
        pure[5] = True
    if orca:
        pure = dict.fromkeys(pure, True)   # ORCA writes spherical functions only
    shells = _shells(sections["GTO"][2], coordinates, pure, orca)
    n_basis = sum(shell.size for shell in shells)

    sets = _orbitals(sections["MO"][2], n_basis)
    if orca:
        _orca_signs(shells, sets)
    alpha = sets.get("alpha")
    beta = sets.get("beta")
    if alpha is None:
        raise ValueError("[MO] holds no alpha orbitals")
    electrons = _electrons(alpha, beta)
    total = sum(electrons)
    charge = sum(charges) - total
    if abs(charge - round(charge)) > 1e-6:
        raise ValueError("Nuclear charges and occupations give a non-integer molecular charge")
    # Molden files do not state the molecular charge. Without a
    # [Pseudo] section, an ECP calculation looks like a highly charged all-electron ion (for
    # example +28 for one iodine with a 28-electron core). Pseudopotential cores hold at least
    # ten electrons, so such a charge is refused rather than used.
    # An empty [Pseudo] section is no evidence either way, and
    # a ten-electron core on an anion gives +9, so the threshold alone is not enough: the
    # charge of such a file is confirmed by the user before charges are computed.
    if pseudo_records == 0 and round(charge) >= 10:
        raise ValueError(f"Nuclear charges and occupations give a molecular charge of "
                         f"{round(charge):+d} and the file has no [Pseudo] records; if the "
                         "calculation used pseudopotentials, write the Molden file with their "
                         "core-reduced charges")
    return Wavefunction(
        title=title or "Molden file", method="", basis_name="",   # not recorded in Molden files
        atomic_numbers=tuple(numbers), nuclear_charges=tuple(charges),
        coordinates_bohr=tuple(coordinates),
        charge=int(round(charge)), multiplicity=abs(electrons[0] - electrons[1]) + 1,
        electrons=electrons, shells=tuple(shells), n_basis=n_basis,
        alpha_energies=alpha[0], alpha_coefficients=alpha[2],
        beta_energies=None if beta is None else beta[0],
        beta_coefficients=None if beta is None else beta[2],
        source="ORCA Molden" if orca else "Molden",
        charge_unconfirmed=unlisted_heavy)


def _atoms(section: tuple[int, str, list[tuple[int, str]]]
           ) -> tuple[list[int], list[tuple[float, float, float]]]:
    header_line, unit, body = section
    unit = unit.strip().upper()
    if unit not in ("AU", "ANGS"):
        raise ValueError(f"Line {header_line}: [Atoms] needs the unit AU or Angs")
    scale = 1.0 if unit == "AU" else 1.0 / BOHR_ANGSTROM
    numbers: list[int] = []
    coordinates: list[tuple[float, float, float]] = []
    for line_no, line in body:
        fields = line.split()
        if not fields:
            continue
        if len(fields) != 6 or not fields[1].isdigit() or not fields[2].isdigit():
            raise ValueError(f"Line {line_no}: expected element, number, atomic number and x y z")
        if int(fields[1]) != len(numbers) + 1:
            raise ValueError(f"Line {line_no}: atoms must be numbered consecutively from 1")
        z = int(fields[2])
        if not 1 <= z <= 118:
            raise ValueError(f"Line {line_no}: atomic number out of range")
        numbers.append(z)
        x, y, w = (_float(v, line_no) * scale for v in fields[3:6])
        coordinates.append((x, y, w))
    if not numbers:
        raise ValueError(f"Line {header_line}: [Atoms] lists no atoms")
    return numbers, coordinates


def _shells(body: list[tuple[int, str]], coordinates: list[tuple[float, float, float]],
            pure: dict[int, bool], orca: bool) -> list[Shell]:
    shells: list[Shell] = []
    atom: int | None = None
    seen: set[int] = set()
    index = 0
    while index < len(body):
        line_no, line = body[index]
        fields = line.split()
        index += 1
        if not fields:
            atom = None
            continue
        if atom is None:
            if len(fields) not in (1, 2) or not fields[0].isdigit():
                raise ValueError(f"Line {line_no}: expected an atom number to start its basis")
            atom = int(fields[0]) - 1
            if not 0 <= atom < len(coordinates) or atom in seen:
                raise ValueError(f"Line {line_no}: basis for a missing or repeated atom")
            seen.add(atom)
            continue
        letter = fields[0].lower()
        if letter not in _LETTERS or len(fields) < 2 or not fields[1].isdigit():
            raise ValueError(
                f"Line {line_no}: expected a shell (s, p, sp, d, f, g, h) and its size")
        if len(fields) > 2 and abs(_float(fields[2], line_no) - 1.0) > 1e-12:
            raise ValueError(f"Line {line_no}: scaled shells are not supported")
        count = int(fields[1])
        rows = body[index:index + count]
        index += count
        if len(rows) != count or count == 0:
            raise ValueError(f"Line {line_no}: shell has fewer primitives than stated")
        lq = abs(_LETTERS[letter])
        width = 3 if letter == "sp" else 2
        exponents, coefficients, p_coefficients = [], [], []
        for row_no, row in rows:
            values = row.split()
            if len(values) != width:
                raise ValueError(f"Line {row_no}: expected {width} numbers")
            alpha = _float(values[0], row_no)
            if alpha <= 0:
                raise ValueError(f"Line {row_no}: exponents must be positive")
            exponents.append(alpha)
            coefficients.append(_float(values[1], row_no))
            if width == 3:
                p_coefficients.append(_float(values[2], row_no))
        if orca:
            if letter == "sp":
                raise ValueError(f"Line {line_no}: unexpected sp shell in an ORCA file")
            coefficients = [c / _primitive_norm(a, lq, 0, 0)
                            for a, c in zip(exponents, coefficients, strict=True)]
        if letter == "sp":
            kind = -1
        elif lq <= 1:
            kind = lq
        elif pure[lq]:
            kind = -lq
        elif lq <= 3:
            kind = lq
        else:
            raise ValueError(f"Line {line_no}: Cartesian {letter} functions are not supported")
        shells.append(Shell(coordinates[atom], atom, kind, tuple(exponents), tuple(coefficients),
                            tuple(p_coefficients) if width == 3 else None))
    if not shells:
        raise ValueError("[GTO] holds no shells")
    return shells


_Set = tuple[tuple[float, ...], tuple[float, ...], np.ndarray]


def _orbitals(body: list[tuple[int, str]], n_basis: int) -> dict[str, _Set]:
    raw: dict[str, list[tuple[float, float, np.ndarray]]] = {}
    index = 0
    while index < len(body):
        line_no, line = body[index]
        if not line.strip():
            index += 1
            continue
        fields: dict[str, str] = {}
        while index < len(body) and "=" in body[index][1]:
            key, _, value = body[index][1].partition("=")
            fields[key.strip().lower()] = value.strip()
            index += 1
        if "ene" not in fields or "occup" not in fields:
            raise ValueError(f"Line {line_no}: orbital without Ene= and Occup=")
        spin = fields.get("spin", "Alpha").lower()
        if spin not in ("alpha", "beta"):
            raise ValueError(f"Line {line_no}: Spin must be Alpha or Beta")
        vector = np.zeros(n_basis)
        while index < len(body) and body[index][1].strip() and "=" not in body[index][1]:
            row_no, row = body[index]
            values = row.split()
            if len(values) != 2 or not values[0].isdigit() or not 1 <= int(values[0]) <= n_basis:
                raise ValueError(f"Line {row_no}: expected a basis-function number "
                                 f"(1-{n_basis}) and a coefficient")
            vector[int(values[0]) - 1] = _float(values[1], row_no)
            index += 1
        raw.setdefault(spin, []).append((_float(fields["ene"], line_no),
                                         _float(fields["occup"], line_no), vector))
    sets: dict[str, _Set] = {}
    for spin, items in raw.items():
        sets[spin] = (tuple(e for e, _, _ in items), tuple(n for _, n, _ in items),
                      np.array([v for _, _, v in items]))
    return sets


def _orca_signs(shells: list[Shell], sets: dict[str, _Set]) -> None:
    offset = 0
    for shell in shells:
        if shell.kind < -1 and -shell.kind in _ORCA_FLIPPED:
            for position in _ORCA_FLIPPED[-shell.kind]:
                for _, _, coefficients in sets.values():
                    coefficients[:, offset + position] *= -1.0
        offset += shell.size


def _filled(occupations: tuple[float, ...], allowed: tuple[float, ...]) -> list[float]:
    values = []
    for n in occupations:
        match = [a for a in allowed if abs(n - a) < 1e-6]
        if not match:
            raise ValueError("Fractional occupations (natural orbitals) are not supported; "
                             "use canonical SCF orbitals")
        values.append(match[0])
    if any(b > a for a, b in zip(values, values[1:], strict=False)):
        raise ValueError("Occupied orbitals must come before empty ones in each spin set")
    return values


def _electrons(alpha: _Set, beta: _Set | None) -> tuple[int, int]:
    if beta is None:
        values = _filled(alpha[1], (0.0, 1.0, 2.0))
        return sum(1 for n in values if n > 0), sum(1 for n in values if n == 2.0)
    a = _filled(alpha[1], (0.0, 1.0))
    b = _filled(beta[1], (0.0, 1.0))
    return int(sum(a)), int(sum(b))
