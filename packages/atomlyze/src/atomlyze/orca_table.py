"""ORCA property spreadsheet from the parsed observations and the printed summary blocks.

Uses the ORCA output parser for the energy, Gibbs energy, dipole and orbitals: each column
holds the last printed value in the file and orbital columns come from the last orbital
block of each channel; all observations stay in the JSON details, missing values stay empty
and parser diagnostics are counted per file.

It adds, from the text, what the Gaussian table reports and what ORCA users look for: the
ground-state SCF energy and root of excited-state runs (ORCA's FINAL SINGLE POINT ENERGY then
includes the excitation), thermochemistry (total enthalpy, zero-point energy, entropy from the
final entropy term T*S, temperature), the last frequency table (lowest real frequency, number
of imaginary modes), charge, multiplicity, electrons, <S**2>, atoms and formula, and the number
of converged optimizations.
"""

import re

from .output_structures import read_output
from .parsers import OrcaResult

# CODATA 2018: hartree in J, Avogadro constant; thermochemical calorie.
_CAL_PER_MOL_PER_EH = 4.3597447222071e-18 * 6.02214076e23 / 4.184
_FLOAT = r"(-?\d+\.\d+)"
_PATTERNS = {
    "ground_scf": rf"^E\(SCF\)\s+=\s+{_FLOAT}\s+Eh$",
    "root": r"^DE\(CIS\)\s+=\s+-?\d+\.\d+\s+Eh\s+\(Root\s+(\d+)\)$",
    "enthalpy": rf"^Total Enthalpy\s+\.\.\.\s+{_FLOAT}\s+Eh$",
    "zpe": rf"^Zero point energy\s+\.\.\.\s+{_FLOAT}\s+Eh\b.*$",
    "entropy_term": rf"^Final entropy term\s+\.\.\.\s+{_FLOAT}\s+Eh\b.*$",
    "temperature": rf"^Temperature\s+\.\.\.\s+{_FLOAT}\s+K$",
    "charge": r"^Total Charge\s+Charge\s+\.\.\.\.\s+(-?\d+)$",
    "multiplicity": r"^Multiplicity\s+Mult\s+\.\.\.\.\s+(\d+)$",
    "electrons": r"^Number of Electrons\s+NEL\s+\.\.\.\.\s+(\d+)$",
    "s2": rf"^Expectation value of <S\*\*2>\s+:\s+{_FLOAT}$",
}
_FREQUENCY = re.compile(r"^\s*\d+:\s+(-?\d+\.\d+)\s+cm\*\*-1")

COLUMNS: tuple[tuple[str, str], ...] = (
    ("File", ""), ("Final Single Point Energy", "Eh"), ("Ground-State SCF Energy", "Eh"),
    ("Excited-State Root", ""), ("Gibbs Free Energy", "Eh"), ("Enthalpy", "Eh"),
    ("Zero-Point Energy", "Eh"), ("Entropy", "cal/(mol K)"), ("Temperature", "K"),
    ("Dipole Moment", "Debye"), ("HOMO Energy", "eV"), ("LUMO Energy", "eV"),
    ("HOMO-LUMO Gap", "eV"), ("HOMO Energy Alpha", "eV"), ("LUMO Energy Alpha", "eV"),
    ("HOMO-LUMO Gap Alpha", "eV"), ("HOMO Energy Beta", "eV"), ("LUMO Energy Beta", "eV"),
    ("HOMO-LUMO Gap Beta", "eV"), ("Lowest Vibrational Frequency", "cm^-1"),
    ("Imaginary Frequencies", ""), ("Number of Atoms", ""), ("Molecular Charge", ""),
    ("Spin Multiplicity", ""), ("Number of Electrons", ""), ("<S**2>", ""),
    ("Molecular Formula", ""), ("Optimizations Converged", ""), ("Normal Terminations", ""),
    ("Diagnostics", ""),
)


def _hill(elements: list[str]) -> str:
    counts: dict[str, int] = {}
    for e in elements:
        counts[e] = counts.get(e, 0) + 1
    order = (["C", "H"] if "C" in counts else []) + sorted(
        e for e in counts if "C" not in counts or e not in ("C", "H"))
    return "".join(f"{e}{counts[e] if counts[e] > 1 else ''}" for e in order)


def _text_values(text: str, row: dict[str, float | int | str | None],
                 sources: dict[str, int]) -> None:
    """Columns from the printed blocks; the last printed value of each wins."""
    found: dict[str, str] = {}
    at: dict[str, int] = {}
    frequencies: list[float] | None = None
    frequencies_line = 0
    converged = 0
    lines = text.splitlines()
    for index, line in enumerate(lines):
        stripped = line.strip()
        for kind, pattern in _PATTERNS.items():
            match = re.fullmatch(pattern, stripped)
            if match:
                found[kind], at[kind] = match[1], index + 1
        if stripped == "VIBRATIONAL FREQUENCIES":
            frequencies, frequencies_line = [], index + 1
            for following in lines[index + 1:index + 4000]:
                hit = _FREQUENCY.match(following)
                if hit:
                    frequencies.append(float(hit[1]))
                elif frequencies and not following.strip():
                    break
        if "THE OPTIMIZATION HAS CONVERGED" in stripped:
            converged += 1
    if "root" in found and "ground_scf" in found:
        row.update({"Ground-State SCF Energy": float(found["ground_scf"]),
                    "Excited-State Root": int(found["root"])})
        sources.update({"Ground-State SCF Energy": at["ground_scf"],
                        "Excited-State Root": at["root"]})
    for kind, column in (("enthalpy", "Enthalpy"), ("zpe", "Zero-Point Energy"),
                         ("temperature", "Temperature"), ("s2", "<S**2>")):
        if kind in found:
            row[column], sources[column] = float(found[kind]), at[kind]
    if "entropy_term" in found and "temperature" in found:
        temperature = float(found["temperature"])
        if temperature > 0:
            row["Entropy"] = float(found["entropy_term"]) / temperature * _CAL_PER_MOL_PER_EH
            sources["Entropy"] = at["entropy_term"]
    for kind, column in (("charge", "Molecular Charge"), ("multiplicity", "Spin Multiplicity"),
                         ("electrons", "Number of Electrons")):
        if kind in found:
            row[column], sources[column] = int(found[kind]), at[kind]
    if frequencies:
        vibrations = [f for f in frequencies if f != 0.0]   # ORCA prints 0.00 for T/R
        if vibrations:
            row["Lowest Vibrational Frequency"] = min(vibrations)
            row["Imaginary Frequencies"] = sum(1 for f in vibrations if f < 0)
            sources["Lowest Vibrational Frequency"] = frequencies_line
    try:
        output = read_output(text)
        geometries, distinct = output.geometries, output.converged_structures
    except ValueError:
        geometries, distinct = (), converged
    if distinct:
        row["Optimizations Converged"] = distinct
    if geometries:
        atoms = geometries[-1].atoms
        row.update({"Number of Atoms": len(atoms),
                    "Molecular Formula": _hill([e for e, _ in atoms])})


def orca_summary_row(result: OrcaResult, file: str, text: str | None = None,
                     sources: dict[str, int] | None = None
                     ) -> dict[str, float | int | str | None]:
    """One row; ``text`` (the output) adds the columns read from the printed blocks.
    ``sources``, when given, receives the 1-based line each printed value was read from
    (computed counts have none)."""
    row: dict[str, float | int | str | None] = {name: None for name, _ in COLUMNS}
    found_at: dict[str, int] = {}
    if text is not None:
        _text_values(text, row, found_at)
    last = {o.kind: o.value for o in result.properties}  # later observations overwrite
    line = {o.kind: o.line for o in result.properties}
    for kind, column in (("energy", "Final Single Point Energy"), ("gibbs", "Gibbs Free Energy"),
                         ("dipole", "Dipole Moment")):
        if kind in line:
            found_at[column] = line[kind]
    row.update({"File": file, "Final Single Point Energy": last.get("energy"),
                "Gibbs Free Energy": last.get("gibbs"), "Dipole Moment": last.get("dipole"),
                "Normal Terminations": len(result.termination_lines),
                "Diagnostics": len(result.diagnostics)
                + sum(1 for o in result.orbitals if o.diagnostic)})
    latest = {o.channel: o for o in result.orbitals if o.diagnostic is None}
    if "restricted" in latest and max(o.line for o in latest.values()) == latest["restricted"].line:
        o = latest["restricted"]
        row.update({"HOMO Energy": o.homo_ev, "LUMO Energy": o.lumo_ev, "HOMO-LUMO Gap": o.gap_ev})
        found_at.update(dict.fromkeys(("HOMO Energy", "LUMO Energy", "HOMO-LUMO Gap"), o.line))
    else:
        for spin in ("alpha", "beta"):
            if spin in latest:
                o, label = latest[spin], spin.capitalize()
                row.update({f"HOMO Energy {label}": o.homo_ev, f"LUMO Energy {label}": o.lumo_ev,
                            f"HOMO-LUMO Gap {label}": o.gap_ev})
                found_at.update(dict.fromkeys((f"HOMO Energy {label}", f"LUMO Energy {label}",
                                               f"HOMO-LUMO Gap {label}"), o.line))
    if sources is not None:
        sources.update({k: v for k, v in found_at.items() if row.get(k) is not None})
    return row
