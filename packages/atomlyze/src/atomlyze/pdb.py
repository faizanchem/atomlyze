"""Pure-text PDB geometry extraction (angstrom coordinates).

A blank occupancy field, as Gaussian's newzmat writes, means no
partial occupancy was declared and counts as 1.0; an explicit occupancy other than 1.0 and
alternate locations are still refused.
"""

from dataclasses import dataclass
from math import isfinite

_ELEMENTS = frozenset((
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split())


@dataclass(frozen=True)
class PdbAtom:
    line: int
    record: str
    serial: str
    name: str
    residue: str
    chain: str
    residue_number: str
    insertion_code: str
    element: str
    xyz: tuple[float, float, float]
    alternate_location: str
    occupancy: float
    charge_text: str


@dataclass(frozen=True)
class PdbGeometry:
    atoms: tuple[PdbAtom, ...]
    model: int | None
    unit: str = "angstrom"
    # Electronic state cannot be inferred from geometry or atom-charge fields.
    charge: None = None
    multiplicity: None = None


def pdb_geometry(text: str) -> PdbGeometry:
    """Read one fully occupied model, with no alternate-location selection.

    Non-coordinate records are ignored; no bonds, hydrogens or periodic images
    are reconstructed. Unsupported selection policies fail before any result.
    Error messages contain line numbers but never input content.
    """
    atoms: list[PdbAtom] = []
    model: int | None = None
    model_open = False
    ended = False

    for number, line in enumerate(text.splitlines(), 1):
        record = line[:6].strip()
        if record not in {"ATOM", "HETATM", "MODEL", "ENDMDL", "END"}:
            continue
        if ended:
            raise ValueError(f"Line {number}: coordinate/model record after END")
        if record == "MODEL":
            if model is not None or atoms:
                raise ValueError(f"Line {number}: multiple or mixed models are unsupported")
            serial = line[10:14].strip()
            if not serial.isascii() or not serial.isdecimal() or int(serial) < 1:
                raise ValueError(f"Line {number}: invalid MODEL serial")
            model = int(serial)
            model_open = True
            continue
        if record == "ENDMDL":
            if not model_open or not atoms:
                raise ValueError(f"Line {number}: unmatched or empty MODEL")
            model_open = False
            continue
        if record == "END":
            if model_open:
                raise ValueError(f"Line {number}: MODEL requires ENDMDL")
            ended = True
            continue
        if model is not None and not model_open:
            raise ValueError(f"Line {number}: atom outside MODEL")
        if line[:6] not in {"ATOM  ", "HETATM"} or len(line) < 78:
            raise ValueError(f"Line {number}: truncated or malformed atom record")
        element = line[76:78].strip().capitalize()
        if element not in _ELEMENTS:
            raise ValueError(f"Line {number}: missing or unsupported explicit element")
        if line[16].strip():
            raise ValueError(f"Line {number}: alternate locations are unsupported")
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            occupancy = float(line[54:60]) if line[54:60].strip() else 1.0
        except ValueError:
            raise ValueError(f"Line {number}: invalid coordinate or occupancy") from None
        if not all(isfinite(value) for value in xyz):
            raise ValueError(f"Line {number}: non-finite coordinate")
        if not isfinite(occupancy) or occupancy != 1.0:
            raise ValueError(f"Line {number}: only explicit unit occupancy is supported")
        atoms.append(PdbAtom(
            number, record, line[6:11].strip(), line[12:16].strip(),
            line[17:20].strip(), line[21].strip(), line[22:26].strip(),
            line[26].strip(), element, xyz, "", occupancy, line[78:80].strip(),
        ))
    if model_open:
        raise ValueError("MODEL requires ENDMDL")
    if not atoms:
        raise ValueError("No supported PDB atoms found")
    return PdbGeometry(tuple(atoms), model)
