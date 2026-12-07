"""Gaussian LOG/OUT properties as printed; pure text, no I/O, no cclib.

Values are taken from the lines Gaussian prints, in the printed units, with
their source lines. Where a property is printed several times (optimization
steps, Link1 jobs) the table summary uses the last printed value and says so;
every observation stays available. Orbital energies are also converted to eV
with the CODATA 2018 value 1 Eh = 27.211386245988 eV. Nothing is inferred:
missing properties are reported as unavailable, never zero.

The final SCF energy is the printed value in Eh, not converted from eV; the dipole moment
is the printed one; the formula is Gaussian's own Stoichiometry; entropy keeps Gaussian's
cal/(mol K).
"""

import re
from dataclasses import dataclass

# A real Gaussian banner line, not merely the word "Gaussian".
_BANNER = re.compile(r"^\s*(Entering Gaussian System|Gaussian \d+:)")

HARTREE_EV = 27.211386245988  # CODATA 2018
_NUMBER = r"-?\d+\.\d+"
_EIGEN = re.compile(r"-?\d+\.\d{5}")


@dataclass(frozen=True)
class Observation:
    name: str
    value: float | int | str
    unit: str
    line: int


@dataclass(frozen=True)
class OrbitalChannel:
    channel: str
    line: int
    homo_hartree: float | None
    lumo_hartree: float | None
    occupied: int

    @property
    def gap_ev(self) -> float | None:
        if self.homo_hartree is None or self.lumo_hartree is None:
            return None
        return (self.lumo_hartree - self.homo_hartree) * HARTREE_EV


@dataclass(frozen=True)
class GaussianProperties:
    observations: tuple[Observation, ...]
    orbitals: tuple[OrbitalChannel, ...]
    frequencies_cm1: tuple[float, ...]
    frequencies_line: int | None
    normal_terminations: tuple[int, ...]
    error_terminations: tuple[int, ...]
    converged_structures: int = 0     # Optimizations converged to distinct structures

    def last(self, name: str) -> Observation | None:
        found = [o for o in self.observations if o.name == name]
        return found[-1] if found else None


_PATTERNS: tuple[tuple[str, re.Pattern[str], str, type], ...] = (
    ("Program", re.compile(r"^\s*(Gaussian \d+:\s+\S+)"), "", str),
    ("Stoichiometry", re.compile(r"^\s*Stoichiometry\s+(\S+)"), "", str),
    ("Number of atoms", re.compile(r"^\s*NAtoms=\s*(\d+)"), "", int),
    ("Charge", re.compile(r"^\s*Charge\s*=\s*(-?\d+)\s+Multiplicity"), "", int),
    ("Multiplicity", re.compile(r"^\s*Charge\s*=\s*-?\d+\s+Multiplicity\s*=\s*(\d+)"), "", int),
    ("Alpha electrons", re.compile(r"^\s*(\d+) alpha electrons\s+\d+ beta electrons"), "", int),
    ("Beta electrons", re.compile(r"^\s*\d+ alpha electrons\s+(\d+) beta electrons"), "", int),
    ("SCF energy", re.compile(rf"^\s*SCF Done:\s+E\([^)]+\)\s*=\s*({_NUMBER})"), "Eh", float),
    ("Dipole moment", re.compile(rf"\bTot=\s*({_NUMBER})"), "Debye", float),
    ("Temperature", re.compile(rf"^\s*Temperature\s+({_NUMBER}) Kelvin"), "K", float),
    ("Pressure", re.compile(rf"Pressure\s+({_NUMBER}) Atm"), "atm", float),
    ("Zero-point correction", re.compile(rf"^\s*Zero-point correction=\s*({_NUMBER})"), "Eh",
     float),
    ("Thermal correction to Energy",
     re.compile(rf"^\s*Thermal correction to Energy=\s*({_NUMBER})"), "Eh", float),
    ("Thermal correction to Enthalpy",
     re.compile(rf"^\s*Thermal correction to Enthalpy=\s*({_NUMBER})"), "Eh", float),
    ("Thermal correction to Gibbs Free Energy",
     re.compile(rf"^\s*Thermal correction to Gibbs Free Energy=\s*({_NUMBER})"), "Eh", float),
    ("Electronic + zero-point energy",
     re.compile(rf"^\s*Sum of electronic and zero-point Energies=\s*({_NUMBER})"), "Eh", float),
    ("Electronic + thermal energy",
     re.compile(rf"^\s*Sum of electronic and thermal Energies=\s*({_NUMBER})"), "Eh", float),
    ("Enthalpy", re.compile(rf"^\s*Sum of electronic and thermal Enthalpies=\s*({_NUMBER})"),
     "Eh", float),
    ("Gibbs free energy",
     re.compile(rf"^\s*Sum of electronic and thermal Free Energies=\s*({_NUMBER})"), "Eh", float),
    # Excited state of interest, spin contamination, optimizations.
    ("Excited-state total energy",
     # TD prints E(TD-HF/TD-DFT); Gaussian 16 CIS and TDA print E(CIS/TDA), Gaussian 09 E(CIS).
     re.compile(rf"^\s*Total Energy, E\((?:TD-HF/TD-DFT|CIS/TDA|CIS)\)\s*=\s*({_NUMBER})"),
     "Eh", float),
    ("S**2", re.compile(rf"^\s*S\*\*2 before annihilation\s+({_NUMBER})"), "", float),
)
_D_NUMBER = r"-?\d+\.\d+D[+-]\d+"
# Correlated energies at Gaussian's full printed precision, with their method.
_CORRELATED: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("MP2", re.compile(rf"^\s*E2 =\s*{_D_NUMBER}\s+EUMP2 =\s*({_D_NUMBER})")),
    ("", re.compile(rf"^\s*E2\((\S+)\) =\s*{_D_NUMBER}\s+E\(\1\) =\s*({_D_NUMBER})")),
    ("MP3", re.compile(rf"EUMP3=\s*({_D_NUMBER})")),
    ("MP4(DQ)", re.compile(rf"UMP4\(DQ\)=\s*({_D_NUMBER})")),
    ("MP4(SDQ)", re.compile(rf"UMP4\(SDQ\)=\s*({_D_NUMBER})")),
    ("MP4(SDTQ)", re.compile(rf"UMP4\(SDTQ\)=\s*({_D_NUMBER})")),
    ("CCSD", re.compile(rf"^\s*Wavefunction amplitudes converged\. E\(Corr\)=\s*({_NUMBER})")),
    ("CCSD(T)", re.compile(rf"^\s*CCSD\(T\)=\s*({_D_NUMBER})")),
    ("QCISD(T)", re.compile(rf"^\s*QCISD\(T\)=\s*({_D_NUMBER})")),
)
_DIPOLE_HEADER = "Dipole moment (field-independent basis, Debye)"


def gaussian_properties(text: str) -> GaussianProperties:
    lines = text.removeprefix("﻿").splitlines()
    if not any(_BANNER.match(line) for line in lines[:300]):
        raise ValueError("Not a Gaussian output (no Gaussian banner near the start)")
    observations: list[Observation] = []
    orbitals: list[OrbitalChannel] = []
    sections: list[tuple[int, list[float], list[float]]] = []  # line, standard, high precision
    normal: list[int] = []
    errors: list[int] = []
    route: str | None = None
    index = 0
    while index < len(lines):
        line = lines[index]
        number = index + 1
        if "eigenvalues --" in line:
            block_start = number
            channels: dict[str, tuple[list[float], list[float]]] = {}
            while index < len(lines) and "eigenvalues --" in lines[index]:
                row = lines[index]
                head, _, values = row.partition("--")
                spin = head.split()[0]
                block_kind = "occ" if "occ." in head else "virt"
                if spin not in {"Alpha", "Beta"} or "*" in values:
                    raise ValueError(f"Line {index + 1}: unsupported eigenvalue row")
                parsed = [float(v) for v in _EIGEN.findall(values)]
                channels.setdefault(spin, ([], []))[0 if block_kind == "occ" else 1].extend(parsed)
                index += 1
            for spin, (occupied, virtual) in channels.items():
                orbitals.append(OrbitalChannel(spin.lower(), block_start,
                                               occupied[-1] if occupied else None,
                                               virtual[0] if virtual else None, len(occupied)))
            continue
        if "Harmonic frequencies" in line:
            sections.append((number, [], []))
        elif (hp := re.match(r"^\s*Frequencies ---(.*)$", line)) and sections:
            sections[-1][2].extend(float(v) for v in re.findall(_NUMBER, hp.group(1)))
        elif (std := re.match(r"^\s*Frequencies --(?!-)(.*)$", line)) and sections:
            sections[-1][1].extend(float(v) for v in re.findall(_NUMBER, std.group(1)))
        elif "Normal termination of Gaussian" in line:
            normal.append(number)
        elif "Error termination" in line:
            errors.append(number)
        for name, pattern, unit, kind in _PATTERNS:
            if name == "Dipole moment" and (index == 0 or _DIPOLE_HEADER not in lines[index - 1]):
                continue
            if (match := pattern.search(line)) is not None:
                observations.append(Observation(name, kind(match.group(1)), unit, number))
        for method, pattern in _CORRELATED:
            # Gaussian 09 CIS jobs also print an MP2 estimate (EUMP2) that the route did not
            # ask for; it is not the energy of the calculation.
            if method == "MP2" and route and re.search(r"\bCIS\b", route.upper()) \
                    and not re.search(r"\bMP\d", route.upper()):
                continue
            if (match := pattern.search(line)) is not None:
                name = match.group(1) if not method else method
                value = match.group(match.lastindex or 1)
                if method == "CCSD" and route and "QCISD" in route.upper():
                    name = "QCISD"
                observations.append(Observation("Correlated energy",
                                                float(value.replace("D", "E")), name, number))
        if route is None and re.match(r"^\s*#", line):
            route = line.strip()
        if re.match(r"^\s*Total\s+" + _NUMBER + r"\s+" + _NUMBER + r"\s+" + _NUMBER, line) \
                and index >= 2 and "E (Thermal)" in lines[index - 2]:
            observations.append(Observation("Entropy", float(line.split()[3]), "cal/(mol K)",
                                            number))
        index += 1
    frequencies: tuple[float, ...] = ()
    frequencies_line = None
    if sections:
        start, standard, precise = sections[-1]
        frequencies, frequencies_line = tuple(standard or precise), start
    from .output_structures import read_output
    try:
        converged = read_output(text).converged_structures
    except ValueError:
        converged = 0
    return GaussianProperties(tuple(observations), tuple(orbitals), frequencies,
                              frequencies_line, tuple(normal), tuple(errors), converged)


# Column set, aligned with the ORCA table.
COLUMNS: tuple[tuple[str, str], ...] = (
    ("File", ""), ("Final Single Point Energy", "Eh"), ("Energy Method", ""),
    ("SCF Energy", "Eh"), ("Excited-State Total Energy", "Eh"), ("Gibbs Free Energy", "Eh"),
    ("Enthalpy", "Eh"), ("Zero-Point Energy", "Eh"), ("Entropy", "cal/(mol K)"),
    ("Temperature", "K"), ("Dipole Moment", "Debye"), ("HOMO Energy", "eV"),
    ("LUMO Energy", "eV"), ("HOMO-LUMO Gap", "eV"), ("HOMO Energy Alpha", "eV"),
    ("LUMO Energy Alpha", "eV"), ("HOMO-LUMO Gap Alpha", "eV"), ("HOMO Energy Beta", "eV"),
    ("LUMO Energy Beta", "eV"), ("HOMO-LUMO Gap Beta", "eV"),
    ("Lowest Vibrational Frequency", "cm^-1"), ("Imaginary Frequencies", ""),
    ("Number of Atoms", ""), ("Molecular Charge", ""), ("Spin Multiplicity", ""),
    ("Number of Alpha Electrons", ""), ("Number of Beta Electrons", ""), ("<S**2>", ""),
    ("Molecular Formula", ""), ("Optimizations Converged", ""), ("Normal Terminations", ""),
    ("Error Terminations", ""),
)


def final_energy(properties: GaussianProperties) -> tuple[float | None, str | None]:
    """The method's own ground-state energy (Eh) and its method: a correlated energy printed
    after the last SCF Done (MP2, double hybrids, MP3, MP4, CCSD, CCSD(T), QCISD(T)), else
    the SCF energy."""
    scf = properties.last("SCF energy")
    correlated = properties.last("Correlated energy")
    if correlated is not None and (scf is None or correlated.line > scf.line):
        return float(correlated.value), correlated.unit
    return (None, None) if scf is None else (float(scf.value), "SCF")


def summary_row(properties: GaussianProperties, file: str,
                sources: dict[str, int] | None = None) -> dict[str, float | int | str | None]:
    """One spreadsheet row using the last printed value of each property. ``sources``, when
    given, receives the 1-based line each printed value was read from."""
    def last(name: str) -> float | int | str | None:
        found = properties.last(name)
        return None if found is None else found.value

    row: dict[str, float | int | str | None] = {name: None for name, _ in COLUMNS}
    final, method = final_energy(properties)
    optimizations = properties.converged_structures
    row.update({
        "File": file, "Final Single Point Energy": final, "Energy Method": method,
        "SCF Energy": last("SCF energy"),
        "Excited-State Total Energy": last("Excited-state total energy"),
        "Zero-Point Energy": last("Zero-point correction"), "Temperature": last("Temperature"),
        "<S**2>": last("S**2"), "Optimizations Converged": optimizations or None,
        "Gibbs Free Energy": last("Gibbs free energy"), "Dipole Moment": last("Dipole moment"),
        "Number of Atoms": last("Number of atoms"), "Molecular Charge": last("Charge"),
        "Spin Multiplicity": last("Multiplicity"),
        "Number of Alpha Electrons": last("Alpha electrons"),
        "Number of Beta Electrons": last("Beta electrons"),
        "Molecular Formula": last("Stoichiometry"), "Enthalpy": last("Enthalpy"),
        "Entropy": last("Entropy"),
        "Normal Terminations": len(properties.normal_terminations),
        "Error Terminations": len(properties.error_terminations),
    })
    if properties.frequencies_cm1:
        row["Lowest Vibrational Frequency"] = min(properties.frequencies_cm1)
        row["Imaginary Frequencies"] = sum(1 for f in properties.frequencies_cm1 if f < 0)
    latest = {o.channel: o for o in properties.orbitals}  # last block of each channel
    def ev(value: float | None) -> float | None:
        return None if value is None else value * HARTREE_EV
    if set(latest) == {"alpha"}:
        o = latest["alpha"]
        row.update({"HOMO Energy": ev(o.homo_hartree), "LUMO Energy": ev(o.lumo_hartree),
                    "HOMO-LUMO Gap": o.gap_ev})
    elif latest:
        for spin in ("alpha", "beta"):
            if spin in latest:
                o, label = latest[spin], spin.capitalize()
                row.update({f"HOMO Energy {label}": ev(o.homo_hartree),
                            f"LUMO Energy {label}": ev(o.lumo_hartree),
                            f"HOMO-LUMO Gap {label}": o.gap_ev})
    if sources is not None:
        sources.update(_summary_sources(properties, row))
    return row


_OBSERVED_COLUMNS = {
    "SCF Energy": "SCF energy", "Excited-State Total Energy": "Excited-state total energy",
    "Zero-Point Energy": "Zero-point correction", "Temperature": "Temperature", "<S**2>": "S**2",
    "Gibbs Free Energy": "Gibbs free energy", "Dipole Moment": "Dipole moment",
    "Number of Atoms": "Number of atoms", "Molecular Charge": "Charge",
    "Spin Multiplicity": "Multiplicity", "Number of Alpha Electrons": "Alpha electrons",
    "Number of Beta Electrons": "Beta electrons", "Molecular Formula": "Stoichiometry",
    "Enthalpy": "Enthalpy", "Entropy": "Entropy",
}


def _summary_sources(properties: GaussianProperties,
                     row: dict[str, float | int | str | None]) -> dict[str, int]:
    found: dict[str, int] = {}
    for column, name in _OBSERVED_COLUMNS.items():
        observation = properties.last(name)
        if observation is not None:
            found[column] = observation.line
    scf, correlated = properties.last("SCF energy"), properties.last("Correlated energy")
    final = correlated if correlated is not None and (
        scf is None or correlated.line > scf.line) else scf
    if final is not None:
        found["Final Single Point Energy"] = found["Energy Method"] = final.line
    if properties.frequencies_line is not None:
        found["Lowest Vibrational Frequency"] = properties.frequencies_line
    for o in properties.orbitals:      # the last block of each channel wins
        suffix = "" if row["HOMO Energy"] is not None else f" {o.channel.capitalize()}"
        found.update(dict.fromkeys((f"HOMO Energy{suffix}", f"LUMO Energy{suffix}",
                                    f"HOMO-LUMO Gap{suffix}"), o.line))
    return {k: v for k, v in found.items() if row.get(k) is not None}
