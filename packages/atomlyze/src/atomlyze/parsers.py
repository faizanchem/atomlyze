"""ORCA output observations, with explicit missing-data diagnostics.

Pure text adapters: no files, network, logging or UI. ORCA layouts are a tested
subset, not a claim of support for every program version. Observations retain
line/block identity so unrelated calculation steps are never silently combined.
"""

import re
from dataclasses import dataclass
from math import isfinite


def _number(text: str) -> float:
    value = float(text.replace("D", "E").replace("d", "e"))
    if not isfinite(value):
        raise ValueError("Non-finite scientific value")
    return value


@dataclass(frozen=True)
class Observation:
    line: int
    kind: str
    value: float
    unit: str


@dataclass(frozen=True)
class Orbitals:
    line: int
    channel: str
    homo_ev: float | None
    lumo_ev: float | None
    diagnostic: str | None

    @property
    def gap_ev(self) -> float | None:
        if self.homo_ev is None or self.lumo_ev is None:
            return None
        return round(self.lumo_ev - self.homo_ev, 4)


@dataclass(frozen=True)
class OrcaResult:
    properties: tuple[Observation, ...]
    orbitals: tuple[Orbitals, ...]
    termination_lines: tuple[int, ...]
    diagnostics: tuple[str, ...]
    # Normal termination does not establish scientific convergence.
    convergence: str = "unverified"


def _orbitals(lines: list[str], start: int, stop: int, channel: str) -> Orbitals:
    rows: list[tuple[int, float, float]] = []
    issue = "Incomplete or unsupported orbital section"
    header_seen = False
    symmetry_column = False
    for line in lines[start + 1:stop]:
        fields = line.split()
        if fields[:2] == ["NO", "OCC"]:
            if fields[:4] != ["NO", "OCC", "E(Eh)", "E(eV)"] or fields[4:] not in ([], ["Irrep"]):
                return Orbitals(start + 1, channel, None, None, issue)
            header_seen = True
            symmetry_column = fields[4:] == ["Irrep"]
            continue
        if not header_seen:
            continue
        if not fields or not fields[0].isdigit():
            if rows or (line.strip() and line.strip().strip("-")):
                break
            continue
        try:
            if len(fields) not in ((4, 5) if symmetry_column else (4,)):
                raise ValueError
            _number(fields[2])  # Validate Hartree column even though output uses printed eV.
            rows.append((int(fields[0]), _number(fields[1]), _number(fields[3])))
        except ValueError:
            return Orbitals(start + 1, channel, None, None, issue)
    full = 2.0 if channel == "restricted" else 1.0
    occupations = [row[1] for row in rows]
    if any(value not in (0.0, full) for value in occupations):
        issue = "Fractional or restricted-open occupations are unsupported"
    elif (rows and [r[0] for r in rows] == list(range(rows[0][0], rows[0][0] + len(rows)))
          and full in occupations and 0.0 in occupations):
        first_empty = occupations.index(0.0)
        if all(value == full for value in occupations[:first_empty]) and all(
            value == 0.0 for value in occupations[first_empty:]
        ) and first_empty > 0:
            homo, lumo = rows[first_empty - 1][2], rows[first_empty][2]
            if lumo >= homo:
                return Orbitals(start + 1, channel, homo, lumo, None)
    return Orbitals(start + 1, channel, None, None, issue)


def parse_orca_properties(text: str) -> OrcaResult:
    """Preserve independent observations, units and source lines; no job merging."""
    lines = text.splitlines()
    properties: list[Observation] = []
    diagnostics: list[str] = []
    termination: list[int] = []
    sections: list[tuple[int, str]] = []
    markers = {"ORBITAL ENERGIES": "restricted", "SPIN UP ORBITALS": "alpha",
               "SPIN DOWN ORBITALS": "beta"}
    patterns = (
        (r"^FINAL SINGLE POINT ENERGY\s+(\S+)\s*$", "energy", "hartree"),
        # ORCA 6 prints "Final Gibbs free energy         ...   -381.91114546 Eh".
        (r"^Final Gibbs free energy\s+(?:\.\.\.\s+)?(\S+)\s+Eh\s*$", "gibbs", "hartree"),
        (r"^Magnitude \(Debye\)\s*:?\s+(\S+)\s*$", "dipole", "Debye"),
    )
    for index, line in enumerate(lines):
        stripped = line.strip()
        if stripped in markers:
            sections.append((index, markers[stripped]))
        if stripped.strip("* ") == "ORCA TERMINATED NORMALLY":
            termination.append(index + 1)
        for pattern, kind, unit in patterns:
            match = re.fullmatch(pattern, stripped)
            if match:
                try:
                    properties.append(Observation(index + 1, kind, _number(match[1]), unit))
                except ValueError:
                    diagnostics.append(f"Invalid {kind} at line {index + 1}")
    orbitals = []
    for position, (start, channel) in enumerate(sections):
        stop = sections[position + 1][0] if position + 1 < len(sections) else len(lines)
        # ORBITAL ENERGIES may introduce two spin tables rather than its own rows.
        if channel == "restricted" and position + 1 < len(sections) and (
            sections[position + 1][1] == "alpha"
            and not any(re.match(r"^\s*\d+\s", row) for row in lines[start + 1:stop])
        ):
            continue
        item = _orbitals(lines, start, stop, channel)
        orbitals.append(item)
        if item.diagnostic:
            diagnostics.append(f"{item.diagnostic} at line {item.line}")
    if not orbitals:
        diagnostics.append("Orbital data unavailable")
    return OrcaResult(tuple(properties), tuple(orbitals), tuple(termination), tuple(diagnostics))


@dataclass(frozen=True)
class Mode:
    mode_id: int
    frequency_cm1: float
    ir: float | None
    raman: float | None
    vcd: float | None = None    # rotational strength, 1e-44 esu^2 cm^2 (ORCA %freq doVCD)


@dataclass(frozen=True)
class VibrationBlock:
    line: int
    modes: tuple[Mode, ...]
    diagnostics: tuple[str, ...]


def parse_orca_vibrations(text: str) -> tuple[VibrationBlock, ...]:
    """Join mode IDs within each frequency block; never filter negative modes.

    Supported table columns: frequency second, IR fourth, Raman third,
    VCD third ("VCD SPECTRUM CALCULATION", ORCA 6.1). Intensities retain
    printed units; no spectral normalization occurs.
    Duplicate/invalid records are rejected rather than silently overwritten.
    """
    blocks: list[VibrationBlock] = []
    tables: dict[str, dict[int, float]] = {"frequency": {}, "ir": {}, "raman": {}, "vcd": {}}
    section = ""
    start = 0

    def finish() -> None:
        if not start:
            return
        if not tables["frequency"]:
            raise ValueError("Frequency block has no supported mode rows")
        notes = []
        for name in ("ir", "raman"):
            if not tables[name]:
                notes.append(f"{name} unavailable")
            elif set(tables[name]) - set(tables["frequency"]):
                raise ValueError("Intensity refers to an unknown mode")
            # ORCA lists no intensity for its 0.00 cm**-1 translations and rotations.
            elif {m for m, f in tables["frequency"].items() if f != 0.0} - set(tables[name]):
                notes.append(f"{name} missing for some modes")
        if any(value < 0 for value in tables["frequency"].values()):
            notes.append("Negative frequencies retained")
        if set(tables["vcd"]) - set(tables["frequency"]):
            raise ValueError("VCD intensity refers to an unknown mode")
        modes = tuple(Mode(key, value, tables["ir"].get(key), tables["raman"].get(key),
                           tables["vcd"].get(key))
                      for key, value in tables["frequency"].items())
        blocks.append(VibrationBlock(start, modes, tuple(notes)))

    for index, line in enumerate(text.splitlines(), 1):
        stripped = line.strip()
        if stripped == "VIBRATIONAL FREQUENCIES":
            finish()
            tables = {"frequency": {}, "ir": {}, "raman": {}, "vcd": {}}
            start, section = index, "frequency"
            continue
        if stripped in ("IR SPECTRUM", "RAMAN SPECTRUM", "VCD SPECTRUM CALCULATION"):
            if not start:
                raise ValueError("Intensity table precedes a frequency block")
            section = {"IR SPECTRUM": "ir", "RAMAN SPECTRUM": "raman"}.get(stripped, "vcd")
            continue
        fields = stripped.split()
        if not section:
            continue
        if not fields:
            if tables[section]:
                section = ""
            continue
        key_text = fields[0].removesuffix(":")
        if not key_text.isdigit():
            # Once rows have started, non-row text closes this table.
            if tables[section] and stripped.strip("-"):
                section = ""
            continue
        column = {"frequency": 1, "ir": 3, "raman": 2, "vcd": 2}[section]
        try:
            key = int(key_text)
            value = _number(fields[column])
        except (ValueError, IndexError):
            raise ValueError("Invalid vibrational row") from None
        if key in tables[section]:
            raise ValueError("Duplicate vibrational mode row")
        tables[section][key] = value
    finish()
    if not blocks:
        raise ValueError("No supported vibration block")
    return tuple(blocks)


_SYMBOLS = frozenset((
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split())


def mol_geometry(text: str) -> tuple[str, ...]:
    """Single V2000 or V3000 MOL/SDF geometry in angstroms, element first.

    Geometry only: charge, isotopes, bonds and other properties are not inferred
    as Gaussian job parameters. Callers must retain explicit charge/spin inputs.
    V3000 is the extended connection table that Open Babel
    (-x3), RDKit and chemical drawing programs write; its atom block is read the same way.
    """
    records = _sdf_records(text)
    if len(records) > 1:
        raise ValueError(f"This SDF file holds {len(records)} molecules; open it in the 3D "
                         "viewer to pick one (Download XYZ), or give each molecule its own file")
    lines = records[0].splitlines()
    if len(lines) >= 5 and "V3000" in lines[3] and "V2000" not in lines[3]:
        return _v3000_geometry(lines)
    if len(lines) < 5 or "V2000" not in lines[3] or "V3000" in lines[3]:
        raise ValueError("A V2000 or V3000 counts line is required")
    try:
        count, bonds = int(lines[3][:3]), int(lines[3][3:6])
    except ValueError:
        raise ValueError("Invalid atom/bond counts") from None
    if not 1 <= count <= 999 or not 0 <= bonds <= 999 or len(lines) < 5 + count + bonds:
        raise ValueError("Invalid or truncated atom/bond block")
    end = 4 + count + bonds
    tail = [line.strip() for line in lines[end:]]
    if "M  END" not in tail:
        raise ValueError("Missing V2000 end marker")
    marker = tail.index("M  END")
    if any(not line.startswith("M  ") for line in tail[:marker]):
        raise ValueError("Unsupported or excess records after the bond block")
    # Prevent an unseparated second molecule from being treated as metadata.
    if any("V2000" in line or "V3000" in line for line in tail[marker + 1:]):
        raise ValueError("Multiple or ambiguous structures are unsupported")
    result = []
    for line in lines[4:4 + count]:
        coords = (line[:10].strip(), line[10:20].strip(), line[20:30].strip())
        symbol = line[31:34].strip()
        if symbol not in _SYMBOLS:
            raise ValueError("Unsupported atom symbol (supported: H–Rn)")
        for coordinate in coords:
            _number(coordinate)
        result.append(" ".join((symbol, *coords)))
    for line in lines[4 + count:end]:
        try:
            first, second = int(line[:3]), int(line[3:6])
        except ValueError:
            raise ValueError("Malformed bond block") from None
        if not 1 <= first <= count or not 1 <= second <= count:
            raise ValueError("Bond atom index out of range")
    return tuple(result)


_ATOM_BLOCK_CHARGE = {1: 3, 2: 2, 3: 1, 5: -1, 6: -2, 7: -3}   # V2000 ccc field (4: radical)


def mol_formal_charge(text: str) -> int | None:
    """Total formal charge declared by a single-record MOL/SDF file, or None if it declares
    none. V2000: the ``M  CHG`` records, which supersede the
    charge field of the atom block (columns 37-39), used when there are no such records;
    V3000: the ``CHG=`` properties of the atom lines. Only the charge is read: a file states
    no spin multiplicity."""
    lines = _sdf_records(text)[0].splitlines()
    if len(lines) >= 5 and "V3000" in lines[3] and "V2000" not in lines[3]:
        found = [int(m.group(1)) for line in lines
                 for m in re.finditer(r"\bCHG=(-?\d+)", line) if line.startswith("M  V30 ")]
        return sum(found) if found else None
    count = int(lines[3][:3])
    total, seen = 0, False
    for line in lines:
        if line.startswith("M  CHG"):
            fields = line.split()[2:]
            pairs = fields[1:1 + 2 * int(fields[0])]
            total += sum(int(v) for v in pairs[1::2])
            seen = True
    if seen:
        return total
    codes = [line[36:39].strip() for line in lines[4:4 + count]]
    charges = [_ATOM_BLOCK_CHARGE.get(int(c), 0) for c in codes if c.lstrip("-").isdigit()]
    return sum(charges) if any(charges) else None


MAX_SDF_RECORDS = 10_000


def _sdf_records(text: str) -> list[str]:
    """The records of an SDF file, split at ``$$$$`` lines; empty trailing text is ignored."""
    records = re.split(r"(?m)^\s*\$\$\$\$\s*$", text)
    if len(records) > 1 and not records[-1].strip():
        records = records[:-1]
    if any(not record.strip() for record in records):
        raise ValueError("Empty SDF record")
    if len(records) > MAX_SDF_RECORDS:
        raise ValueError(f"At most {MAX_SDF_RECORDS:,} SDF records are read")
    return [record.removeprefix("\n") for record in records]


def sdf_records(text: str) -> tuple[tuple[str, tuple[str, ...]], ...]:
    """Every record of a multi-record SDF (e.g. a conformer set) as (name, atom lines),
    each read by ``mol_geometry``; the name is the record's first line."""
    result = []
    for number, record in enumerate(_sdf_records(text), 1):
        try:
            atoms = mol_geometry(record)
        except ValueError as error:
            raise ValueError(f"SDF record {number}: {error}") from None
        result.append((record.splitlines()[0].strip(), atoms))
    return tuple(result)


def _v3000_geometry(lines: list[str]) -> tuple[str, ...]:
    """Atoms of a V3000 connection table: ``M  V30`` records, a trailing ``-`` continuing a
    record on the next line, one CTAB with COUNTS, an ATOM block of ``index type x y z aamap
    [properties]`` and an optional BOND block whose atom indices must exist."""
    records: list[str] = []
    end = None
    pending = ""
    for number, line in enumerate(lines[4:], 5):
        stripped = line.rstrip()
        if stripped == "M  END":
            end = number
            break
        if not stripped.startswith("M  V30 "):
            raise ValueError(f"Line {number}: unsupported record in a V3000 connection table")
        body = pending + stripped[7:]
        if body.endswith("-"):
            pending = body[:-1]
            continue
        pending = ""
        records.append(body.strip())
    if end is None or pending:
        raise ValueError("Missing V3000 end marker")
    if any("V2000" in line or "V3000" in line for line in lines[end:]):
        raise ValueError("Multiple or ambiguous structures are unsupported")
    upper = [record.upper() for record in records]
    if upper.count("BEGIN CTAB") != 1 or upper.count("END CTAB") != 1:
        raise ValueError("A V3000 file must hold exactly one connection table")
    if any(record.startswith(("BEGIN RGROUP", "BEGIN TEMPLATE")) for record in upper):
        raise ValueError("V3000 R-groups and templates are not supported")
    counts = [record.split() for record in records if record.upper().startswith("COUNTS ")]
    try:
        count, bonds = int(counts[0][1]), int(counts[0][2])
    except (IndexError, ValueError):
        raise ValueError("Invalid V3000 COUNTS line") from None

    def block(name: str) -> list[str]:
        if f"BEGIN {name}" not in upper:
            return []
        start = upper.index(f"BEGIN {name}")
        if f"END {name}" not in upper[start:]:
            raise ValueError(f"Unterminated V3000 {name} block")
        return records[start + 1:upper.index(f"END {name}", start)]

    atoms, bond_rows = block("ATOM"), block("BOND")
    if not 1 <= count == len(atoms) or bonds != len(bond_rows):
        raise ValueError("Invalid or truncated atom/bond block")
    result, indices = [], set()
    for record in atoms:
        fields = record.split()
        if len(fields) < 6:
            raise ValueError("Malformed V3000 atom line")
        if fields[1] not in _SYMBOLS:
            raise ValueError("Unsupported atom symbol (supported: H–Rn; no atom lists, "
                             "R-groups or query atoms)")
        for coordinate in fields[2:5]:
            _number(coordinate)
        indices.add(fields[0])
        result.append(" ".join(fields[1:5]))
    for record in bond_rows:
        fields = record.split()
        if len(fields) < 4 or not {fields[2], fields[3]} <= indices:
            raise ValueError("Bond atom index out of range")
    return tuple(result)
