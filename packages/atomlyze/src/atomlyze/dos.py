"""Total density of states (TDOS) from printed orbital energies; pure, no NumPy.

Orbital energies are read from the last orbital-energy printout of a Gaussian
(``Alpha/Beta occ./virt. eigenvalues --``, Hartree) or ORCA (``ORBITAL
ENERGIES`` / ``SPIN UP|DOWN ORBITALS`` tables, the E(Eh) column) output and
converted with CODATA 2018 (1 Eh = 27.211386245988 eV) for both programs.

TDOS(E) = sum_i g(E - e_i), each orbital broadened by the unit-area line shape g,
so the curve is in orbitals per eV and integrates to the
number of orbitals. Each spatial orbital of a restricted calculation counts
once, as in Multiwfn's DOS module (T. Lu, F. Chen, J. Comput. Chem. 33, 580
(2012)); spin degeneracy is not folded in. Unrestricted calculations give
separate alpha and beta curves. Occupations are those printed (ORCA) or implied
by the occ./virt. labels (Gaussian); nothing is inferred beyond them.
"""

import re
from collections.abc import Sequence
from dataclasses import dataclass
from typing import TYPE_CHECKING

from .gaussian_output import HARTREE_EV
from .spectra import LineShape

if TYPE_CHECKING:
    from .wavefunction import Wavefunction

_EIGEN = re.compile(r"-?\d+\.\d{5}")
_ORCA_MARKERS = {"ORBITAL ENERGIES": "restricted", "SPIN UP ORBITALS": "alpha",
                 "SPIN DOWN ORBITALS": "beta"}
# Multiwfn DOS defaults: energy window -0.8 to 0.2 Eh (DOS.f90 enelow/enehigh).
DEFAULT_WINDOW_EV = (-0.8 * HARTREE_EV, 0.2 * HARTREE_EV)


@dataclass(frozen=True)
class OrbitalLevels:
    """One spin channel: energies (eV, ascending as printed) and occupations."""
    program: str
    channel: str              # "restricted", "alpha" or "beta"
    line: int                 # first line of the source table
    energies_ev: tuple[float, ...]
    occupations: tuple[float, ...]

    @property
    def homo_ev(self) -> float | None:
        occupied = [e for e, n in zip(self.energies_ev, self.occupations, strict=True) if n > 0]
        return max(occupied) if occupied else None

    @property
    def lumo_ev(self) -> float | None:
        empty = [e for e, n in zip(self.energies_ev, self.occupations, strict=True) if n == 0]
        return min(empty) if empty else None

    @property
    def fractional(self) -> bool:
        # A restricted open shell has singly occupied orbitals (1), which are not fractional.
        allowed = (0.0, 1.0, 2.0) if self.channel == "restricted" else (0.0, 1.0)
        return any(n not in allowed for n in self.occupations)


_ELECTRONS = re.compile(r"^\s*(\d+) alpha electrons\s+(\d+) beta electrons")


def orbital_levels(text: str) -> tuple[OrbitalLevels, ...]:
    """Orbital levels from the last printout, one entry per spin channel."""
    lines = text.removeprefix("﻿").splitlines()
    if any("O   R   C   A" in line for line in lines[:200]):
        return _orca_levels(lines)
    if any("eigenvalues --" in line for line in lines):
        return _gaussian_levels(lines)
    raise ValueError("No Gaussian or ORCA orbital energies found (Gaussian prints them in the "
                     "population analysis; ORCA in its ORBITAL ENERGIES section)")


def _gaussian_levels(lines: list[str]) -> tuple[OrbitalLevels, ...]:
    starts = [i for i, line in enumerate(lines)
              if "eigenvalues --" in line and (i == 0 or "eigenvalues --" not in lines[i - 1])]
    start = starts[-1]
    channels: dict[str, tuple[list[float], list[float]]] = {}
    index = start
    while index < len(lines) and "eigenvalues --" in lines[index]:
        head, _, values = lines[index].partition("--")
        fields = head.split()
        if len(fields) < 2 or fields[0] not in {"Alpha", "Beta"} or "*" in values:
            raise ValueError(f"Line {index + 1}: unsupported eigenvalue row")
        energies, occupations = channels.setdefault(fields[0], ([], []))
        occupied = fields[1] == "occ."
        if occupied and occupations and occupations[-1] == 0:
            raise ValueError(f"Line {index + 1}: occupied orbitals listed after virtual ones")
        parsed = [float(v) * HARTREE_EV for v in _EIGEN.findall(values)]
        if not parsed:
            raise ValueError(f"Line {index + 1}: eigenvalue row without values")
        energies.extend(parsed)
        occupations.extend([1.0 if occupied else 0.0] * len(parsed))
        index += 1
    restricted = set(channels) == {"Alpha"}
    # A restricted open-shell log prints one table whose
    # "occ." rows include the singly occupied orbitals; the electron counts printed before it
    # give their number.
    counts = [m for line in lines[:start] if (m := _ELECTRONS.match(line))]
    alpha_n, beta_n = ((int(counts[-1].group(1)), int(counts[-1].group(2))) if counts
                       else (None, None))
    result = []
    for spin in ("Alpha", "Beta"):
        if spin not in channels:
            continue
        energies, occupations = channels[spin]
        if restricted:
            n_occupied = sum(1 for n in occupations if n > 0)
            if alpha_n is not None and beta_n is not None and alpha_n != beta_n:
                if n_occupied != alpha_n:
                    raise ValueError(f"Line {start + 1}: {n_occupied} occupied orbitals printed "
                                     f"for {alpha_n} alpha electrons")
                occupations = [2.0 if i < beta_n else 1.0 if i < alpha_n else 0.0
                               for i in range(len(occupations))]
            else:
                occupations = [2.0 * n for n in occupations]
        result.append(OrbitalLevels("Gaussian", "restricted" if restricted else spin.lower(),
                                    start + 1, tuple(energies), tuple(occupations)))
    return tuple(result)


def _orca_levels(lines: list[str]) -> tuple[OrbitalLevels, ...]:
    sections = [(i, _ORCA_MARKERS[line.strip()]) for i, line in enumerate(lines)
                if line.strip() in _ORCA_MARKERS]
    latest: dict[str, OrbitalLevels] = {}
    for start, channel in sections:
        rows = _orca_rows(lines, start)
        if rows is None:   # "ORBITAL ENERGIES" heading that only introduces spin tables
            continue
        energies, occupations = rows
        latest[channel] = OrbitalLevels("ORCA", channel, start + 1, energies, occupations)
    if not latest:
        raise ValueError("No complete ORCA orbital-energy table found")
    if "restricted" in latest and ("alpha" in latest or "beta" in latest):
        # Keep whichever kind was printed last; mixing jobs would be meaningless.
        spin_line = max(latest[c].line for c in ("alpha", "beta") if c in latest)
        if latest["restricted"].line > spin_line:
            return (latest["restricted"],)
        latest.pop("restricted")
    if ("alpha" in latest) != ("beta" in latest):
        raise ValueError("Only one spin channel of an unrestricted ORCA calculation was found")
    return tuple(latest[c] for c in ("restricted", "alpha", "beta") if c in latest)


def _orca_rows(lines: list[str], start: int) -> tuple[tuple[float, ...], tuple[float, ...]] | None:
    header = None
    for index in range(start + 1, min(start + 6, len(lines))):
        if lines[index].strip() in _ORCA_MARKERS:
            return None
        fields = lines[index].split()
        if fields[:2] == ["NO", "OCC"]:
            if fields[2:4] != ["E(Eh)", "E(eV)"]:
                raise ValueError(f"Line {index + 1}: unsupported ORCA orbital table header")
            header = index
            break
    if header is None:
        return None
    energies: list[float] = []
    occupations: list[float] = []
    expected = None
    for index in range(header + 1, len(lines)):
        fields = lines[index].split()
        if not fields or not fields[0].isdigit():
            break
        try:
            number, occupation, hartree = int(fields[0]), float(fields[1]), float(fields[2])
        except (ValueError, IndexError):
            raise ValueError(f"Line {index + 1}: malformed ORCA orbital row") from None
        if expected is not None and number != expected:
            raise ValueError(f"Line {index + 1}: ORCA orbital numbers are not consecutive")
        if not 0 <= occupation <= 2:
            raise ValueError(f"Line {index + 1}: occupation outside 0–2")
        expected = number + 1
        energies.append(hartree * HARTREE_EV)
        occupations.append(occupation)
    if not energies:
        raise ValueError(f"Line {start + 1}: ORCA orbital table without rows")
    return tuple(energies), tuple(occupations)


def dos_curve(levels: OrbitalLevels, profile: LineShape, window_ev: tuple[float, float],
              points: int = 2000, shift_ev: float = 0.0,
              weights: Sequence[float] | None = None) -> tuple[list[float], list[float]]:
    """Energies (eV, after subtracting ``shift_ev``) and DOS in orbitals per eV.

    ``weights`` (one per level, e.g. an atom group's composition) gives a partial DOS;
    without weights every orbital counts once (TDOS).
    """
    if weights is not None and len(weights) != len(levels.energies_ev):
        raise ValueError("One weight per orbital level is required")
    low, high = window_ev
    if not (low < high) or type(points) is not int or not 2 <= points <= 20000:
        raise ValueError("The energy window must be ascending with 2–20,000 points")
    step = (high - low) / (points - 1)
    x = [low + i * step for i in range(points)]
    # Orbitals far outside the window contribute < 1e-12 of their weight for the Gaussian;
    # Lorentzian tails are kept in full (no cut-off), as the profile has no finite support.
    energies = [e - shift_ev for e in levels.energies_ev]
    w = [1.0] * len(energies) if weights is None else list(weights)
    y = [sum(wi * profile.area(energy - e) for e, wi in zip(energies, w, strict=True))
         for energy in x]
    return x, y


def wavefunction_levels(wfn: Wavefunction) -> tuple[OrbitalLevels, ...]:
    """Orbital levels (eV) and occupations of a .fchk or Molden wavefunction."""
    from .wavefunction import orbital_entries
    entries = orbital_entries(wfn)
    result = []
    for channel in ("restricted", "alpha", "beta"):
        chosen = [e for e in entries if e.spin == channel]
        if chosen:
            result.append(OrbitalLevels(wfn.source, channel, 1,
                                        tuple(e.energy_ev for e in chosen),
                                        tuple(e.occupation for e in chosen)))
    return tuple(result)


def levels_in_window(levels: OrbitalLevels, window_ev: tuple[float, float],
                     shift_ev: float = 0.0) -> list[tuple[float, float]]:
    """(energy, occupation) of the orbitals inside the window, for stick markers."""
    return [(e - shift_ev, n) for e, n in zip(levels.energies_ev, levels.occupations, strict=True)
            if window_ev[0] <= e - shift_ev <= window_ev[1]]


def summarize(levels: Sequence[OrbitalLevels]) -> list[str]:
    """Plain-text notes for each channel: counts, HOMO, LUMO, gap and caveats."""
    notes = []
    for item in levels:
        homo, lumo = item.homo_ev, item.lumo_ev
        text = (f"{item.program} {item.channel} orbitals (table at line {item.line}): "
                f"{len(item.energies_ev)} levels")
        if homo is not None:
            single = item.channel == "restricted" and 1.0 in item.occupations
            text += f"; HOMO {homo:.4f} eV" + (" (singly occupied)" if single else "")
        if lumo is not None:
            text += f"; LUMO {lumo:.4f} eV"
        if homo is not None and lumo is not None and not item.fractional:
            text += f"; gap {lumo - homo:.4f} eV"
        if item.fractional:
            text += ("; fractional occupations printed (HOMO is the highest level with "
                     "occupation > 0)")
        notes.append(text)
    return notes
