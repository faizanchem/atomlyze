"""Explicit molecular charge/multiplicity validation; pure, no I/O.

The electronic state is always supplied by the user. This module only checks
that it is internally consistent with the atoms (non-negative electron count,
enough electrons for the unpaired ones, and matching electron/spin parity).
Consistency does not make a state chemically correct: it cannot choose
between, for example, a singlet and a triplet.
"""

from collections.abc import Iterable
from dataclasses import dataclass

SYMBOLS = (
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn "
    "Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce "
    "Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn"
).split()
ATOMIC_NUMBERS = {symbol: number for number, symbol in enumerate(SYMBOLS, 1)}
MAX_ABS_CHARGE = 1000
MAX_MULTIPLICITY = 1001


@dataclass(frozen=True)
class ElectronicState:
    charge: int
    multiplicity: int
    electrons: int
    unpaired_electrons: int
    source: str = "user-declared"


def _integer(value: object, name: str) -> int:
    if type(value) is not int:
        raise ValueError(f"{name} must be an integer")
    return value


def electronic_state(elements: Iterable[str], charge: object,
                     multiplicity: object) -> ElectronicState:
    """Validate a user-declared state against the element list (H–Rn)."""
    charge = _integer(charge, "Charge")
    multiplicity = _integer(multiplicity, "Multiplicity")
    if abs(charge) > MAX_ABS_CHARGE:
        raise ValueError(f"Charge must be within ±{MAX_ABS_CHARGE}")
    if not 1 <= multiplicity <= MAX_MULTIPLICITY:
        raise ValueError(f"Multiplicity must be from 1 to {MAX_MULTIPLICITY}")
    numbers = []
    for element in elements:
        if element not in ATOMIC_NUMBERS:
            raise ValueError("Unsupported element for electron counting")
        numbers.append(ATOMIC_NUMBERS[element])
    if not numbers:
        raise ValueError("At least one atom is required")
    electrons = sum(numbers) - charge
    unpaired = multiplicity - 1
    if electrons < 0:
        raise ValueError("Charge leaves a negative number of electrons")
    if unpaired > electrons:
        raise ValueError(f"Multiplicity {multiplicity} needs {unpaired} unpaired electrons, "
                         f"but only {electrons} electrons are present")
    if (electrons - unpaired) % 2:
        parity = "even" if electrons % 2 == 0 else "odd"
        allowed = "odd (1, 3, 5, …)" if electrons % 2 == 0 else "even (2, 4, …)"
        raise ValueError(f"{electrons} electrons ({parity}) require an {allowed} multiplicity")
    return ElectronicState(charge, multiplicity, electrons, unpaired)
