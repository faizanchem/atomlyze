"""ORCA and Gaussian input from any supported structure file.

Format adapters stay in their own modules; this module only turns their typed geometry
into (element, (x, y, z)) rows in Å, reports the state a file declares and the lowest
multiplicity for its electron count (used to prefill the form),
and applies the validated charge/multiplicity the user confirms.
"""

from collections.abc import Sequence
from dataclasses import dataclass

from .gaussian_input import GaussianJob, gaussian_input
from .gjf import GjfGeometry, gjf_geometry
from .mol2 import mol2_geometry
from .orca import parse_xyz
from .orca_jobs import MdSettings, OrcaOptions, orca_job_input
from .output_structures import choose_geometry, read_output
from .parsers import mol_formal_charge, mol_geometry
from .pdb import pdb_geometry
from .state import ATOMIC_NUMBERS

Row = tuple[str, tuple[str, str, str]]
FORMATS = ("xyz", "mol", "sdf", "pdb", "gjf", "com", "mol2", "log", "out")


def _floats(xyz: Sequence[float]) -> tuple[str, str, str]:
    return (repr(float(xyz[0])), repr(float(xyz[1])), repr(float(xyz[2])))


@dataclass(frozen=True)
class StructureInfo:
    """What the form is prefilled from."""
    atoms: int
    nuclear_charge: int                       # sum of atomic numbers
    declared_state: tuple[int, int] | None    # (charge, multiplicity) from the file
    source: str                               # e.g. "GJF file", "ORCA output"
    geometry_note: str                        # which geometry of an output is used
    declared_charge: int | None = None        # charge alone (MOL/SDF formal charges)


def lowest_multiplicity(nuclear_charge: int, charge: int) -> int:
    """1 for an even electron count, 2 for an odd one: a default, not a spin assignment."""
    return 1 if (nuclear_charge - charge) % 2 == 0 else 2


def structure_info(text: str, fmt: str, geometry: int | None = None) -> StructureInfo:
    rows, declared, note = _rows(text, fmt, geometry)
    source = {"gjf": "GJF file", "com": "COM file"}.get(fmt.lower(), "")
    if fmt.lower() in {"log", "out"}:
        source = f"{read_output(text).program} output"
    charge_only = None
    if fmt.lower() in {"mol", "sdf"}:
        charge_only = mol_formal_charge(text)
        source = f"{fmt.upper()} file" if charge_only is not None else ""
    return StructureInfo(len(rows), sum(ATOMIC_NUMBERS[e] for e, _ in rows), declared,
                         source if declared or charge_only is not None else "", note,
                         charge_only)


def geometry_rows(text: str, fmt: str, geometry: int | None = None
                  ) -> tuple[list[Row], tuple[int, int] | None]:
    """Atoms as (element, coordinate strings) plus any state declared in the file."""
    rows, declared, _ = _rows(text, fmt, geometry)
    return rows, declared


def _rows(text: str, fmt: str, geometry: int | None
          ) -> tuple[list[Row], tuple[int, int] | None, str]:
    fmt = fmt.lower()
    if fmt in {"log", "out"}:
        output = read_output(text)
        selected = choose_geometry(output, geometry)
        if geometry is not None:
            note = f"geometry {selected.index} of {len(output.geometries)} (line {selected.line})"
        elif len(output.geometries) == 1:
            note = ""
        else:
            note = output.reason
        return ([(element, _floats(xyz)) for element, xyz in selected.atoms],
                output.declared_state, note)
    rows, declared = _structure_rows(text, fmt)
    return rows, declared, gjf_note(gjf_geometry(text)) if fmt in {"gjf", "com"} else ""


def gjf_note(parsed: GjfGeometry) -> str:
    """What the GJF reader chose or converted, for the user's notes."""
    notes = ([f"geometry of job {parsed.job} of {parsed.jobs}"] if parsed.jobs > 1 else []) + (
        ["coordinates converted from bohr (Units=Bohr)"] if parsed.input_unit == "bohr" else [])
    return "; ".join(notes)


def _structure_rows(text: str, fmt: str) -> tuple[list[Row], tuple[int, int] | None]:
    if fmt == "xyz":
        return [(a.symbol, a.coordinates) for a in parse_xyz(text)], None
    if fmt in {"mol", "sdf"}:
        rows = []
        for line in mol_geometry(text):
            element, x, y, z = line.split()
            rows.append((element, (x, y, z)))
        return rows, None
    if fmt == "pdb":
        return [(a.element, _floats(a.xyz)) for a in pdb_geometry(text).atoms], None
    if fmt in {"gjf", "com"}:
        parsed = gjf_geometry(text)
        return ([(a.element, _floats(a.xyz)) for a in parsed.atoms],
                (parsed.charge, parsed.multiplicity))
    if fmt == "mol2":
        return [(a.element, _floats(a.xyz)) for a in mol2_geometry(text).atoms], None
    raise ValueError("Unsupported geometry format")


def orca_single_point(text: str, fmt: str, charge: object, multiplicity: object,
                      cores: int = 6, memory_mb: int = 4000, method: str = "B97-3c",
                      job: str = "Single point", md: MdSettings | None = None,
                      stem: str = "", geometry: int | None = None,
                      options: OrcaOptions | None = None) -> str:
    """ORCA 6 input (validated state, method, job and options) from a structure file.

    The entered charge/multiplicity are used even when the file declares another state:
    the form is prefilled from the file, so a different value is the user's choice.
    """
    rows, _ = geometry_rows(text, fmt, geometry)
    return orca_job_input(rows, charge, multiplicity, method, job, cores, memory_mb, md, stem,
                          options)


def gaussian_job_input(text: str, fmt: str, charge: object, multiplicity: object,
                       job: GaussianJob, geometry: int | None = None) -> str:
    """Gaussian 16 input from any supported structure file, entered state."""
    rows, _ = geometry_rows(text, fmt, geometry)
    return gaussian_input(rows, charge, multiplicity, job)
