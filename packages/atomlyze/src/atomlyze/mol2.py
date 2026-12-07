"""Single-molecule MOL2 geometry as written by real programs; pure text, no I/O.

Reads the MOL2 files that Open Babel writes from Gaussian or ORCA outputs. Reading follows the
Tripos MOL2 format (Tripos Mol2 File Format, SYBYL 7.1): the MOLECULE record's optional
status-bits and comment lines, any molecule and charge type, the SYBYL atom types, optional
substructure and charge fields, and other record types (SUBSTRUCTURE, COMMENT, UNITY_ATOM_ATTR
…) skipped. One molecule only; dummy atoms and lone pairs are refused. Partial charges are
metadata: they never set the molecular charge.
"""

from dataclasses import dataclass
from math import isfinite

# SYBYL atom types with a suffix (Tripos); the element is the part before the dot. Unknown
# types are never guessed from atom names.
_TYPES = {
    'C': {'1', '2', '3', 'ar', 'cat'},
    'N': {'1', '2', '3', '4', 'ar', 'am', 'pl3'},
    'O': {'2', '3', 'co2', 'spc', 't3p'},
    'S': {'2', '3', 'O', 'O2'},
    'P': {'3'},
    'H': {'spc', 't3p'},
    'Cr': {'th', 'oh'},
    'Co': {'oh'},
}
_PLAIN = frozenset((
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split())
_MOLECULE_TYPES = {'SMALL', 'BIOPOLYMER', 'PROTEIN', 'NUCLEIC_ACID', 'SACCHARIDE'}
_CHARGE_TYPES = {'NO_CHARGES', 'DEL_RE', 'GASTEIGER', 'GAST_HUCK', 'HUCKEL', 'PULLMAN',
                 'GAUSS80_CHARGES', 'AMPAC_CHARGES', 'MULLIKEN_CHARGES', 'DICT_CHARGES',
                 'MMFF94_CHARGES', 'USER_CHARGES'}
_BOND_TYPES = {'1', '2', '3', 'ar', 'am', 'du', 'un', 'nc'}


@dataclass(frozen=True)
class Mol2Atom:
    line: int
    atom_id: str
    name: str
    atom_type: str
    element: str
    xyz: tuple[float, float, float]
    substructure_id: str | None
    substructure_name: str | None
    partial_charge: float | None


@dataclass(frozen=True)
class Mol2Bond:
    bond_id: str
    origin: str
    target: str
    bond_type: str


@dataclass(frozen=True)
class Mol2Geometry:
    name: str
    atoms: tuple[Mol2Atom, ...]
    bonds: tuple[Mol2Bond, ...]
    charge_type: str
    unit: str = 'angstrom'
    charge: None = None
    multiplicity: None = None


def _id(token: str) -> str:
    if not token.isascii() or not token.isdecimal() or int(token) < 1:
        raise ValueError('MOL2 identifiers must be positive integers')
    return str(int(token))


def _finite(token: str) -> float:
    value = float(token)
    if not isfinite(value):
        raise ValueError('Non-finite MOL2 value')
    return value


def mol2_geometry(text: str) -> Mol2Geometry:
    """One molecule's atoms and bonds; other record types are skipped."""
    sections: dict[str, list[tuple[int, str]]] = {}
    current = ''
    lines = text.removeprefix('\ufeff').splitlines()
    for number, raw in enumerate(lines, 1):
        line = raw.strip()
        if line.startswith('@<TRIPOS>'):
            current = line[9:].strip()
            if current in sections and current in {'MOLECULE', 'ATOM', 'BOND'}:
                raise ValueError('Only one molecule per MOL2 file is supported')
            sections[current] = []
        elif not current:
            if line and not line.startswith('#'):
                raise ValueError('Content before molecule section')
        else:
            sections[current].append((number, raw.rstrip()))
    if 'MOLECULE' not in sections or 'ATOM' not in sections:
        raise ValueError('A MOL2 file needs MOLECULE and ATOM records')
    # The MOLECULE record is line based: name, counts, type, charge type, then optional
    # status bits and comment; a blank name or comment line is allowed.
    header = [line.strip() for _, line in sections['MOLECULE']]
    while header and not header[-1]:
        header.pop()
    if len(header) < 4 or len(header) > 6:
        raise ValueError('The MOLECULE record needs a name, counts, molecule type and charge type')
    counts = header[1].split()
    if not 1 <= len(counts) <= 5 or not all(x.isascii() and x.isdecimal() for x in counts):
        raise ValueError('Invalid MOL2 counts')
    atom_count, bond_count = int(counts[0]), int(counts[1]) if len(counts) > 1 else 0
    if atom_count < 1:
        raise ValueError('Empty geometry')
    if header[2] not in _MOLECULE_TYPES:
        raise ValueError('Unsupported MOL2 molecule type')
    charge_type = header[3]
    if charge_type not in _CHARGE_TYPES:
        raise ValueError('Unsupported charge type')
    atoms: list[Mol2Atom] = []
    ids: set[str] = set()
    for number, raw in sections['ATOM']:
        fields = raw.split()
        if not fields:
            continue
        if not 6 <= len(fields) <= 10:
            raise ValueError(f'Line {number}: an atom needs id, name, x, y, z and type')
        atom_id = _id(fields[0])
        if atom_id in ids:
            raise ValueError('Duplicate atom identifier')
        ids.add(atom_id)
        atom_type = fields[5]
        element, separator, suffix = atom_type.partition('.')
        if element in {'Du', 'LP', 'Lp', 'Any', 'Hal', 'Het', 'Hev'}:
            raise ValueError(f'Line {number}: dummy atoms, lone pairs and generic types are '
                             'not supported')
        if (not separator and element not in _PLAIN) or (
            separator and suffix not in _TYPES.get(element, set())
        ):
            raise ValueError(f'Line {number}: unsupported atom type {atom_type!r}')
        try:
            xyz = (_finite(fields[2]), _finite(fields[3]), _finite(fields[4]))
            charge = (_finite(fields[8]) if len(fields) > 8 and charge_type != 'NO_CHARGES'
                      else None)
        except ValueError:
            raise ValueError(f'Line {number}: invalid coordinate or charge') from None
        atoms.append(Mol2Atom(number, atom_id, fields[1], atom_type, element, xyz,
                             _id(fields[6]) if len(fields) > 6 else None,
                             fields[7] if len(fields) > 7 else None, charge))
    bonds: list[Mol2Bond] = []
    bond_ids: set[str] = set()
    pairs: set[frozenset[str]] = set()
    for _, line in sections.get('BOND', []):
        fields = line.split()
        if not fields:
            continue
        if not 4 <= len(fields) <= 5 or fields[3] not in _BOND_TYPES:
            raise ValueError('Unsupported bond fields/type')
        bond_id, origin, target = map(_id, fields[:3])
        pair = frozenset((origin, target))
        if bond_id in bond_ids or pair in pairs or origin == target:
            raise ValueError('Duplicate or self bond')
        if origin not in ids or target not in ids:
            raise ValueError('Bond refers to missing atom')
        bond_ids.add(bond_id)
        pairs.add(pair)
        bonds.append(Mol2Bond(bond_id, origin, target, fields[3]))
    if len(atoms) != atom_count or len(bonds) != bond_count:
        raise ValueError('Declared atom/bond counts do not match records')
    return Mol2Geometry(header[0], tuple(atoms), tuple(bonds), charge_type)
