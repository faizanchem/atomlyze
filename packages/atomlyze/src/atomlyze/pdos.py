"""Partial and overlap DOS groups and orbital compositions.

Groups of basis functions: by element, by atom, by angular momentum (s, p, d, ...), by
element and angular momentum, or user fragments of atoms ("1-3,7" or element symbols).
Orbital compositions on a group:

- Mulliken: Theta_iG = sum_{mu in G} C_mu,i (S C)_mu,i (Multiwfn's default);
- SCPA: Theta_iG = sum_{mu in G} C_mu,i^2 / sum_nu C_nu,i^2 (Ros and Schuit 1966);
- Hirshfeld: Theta_iA = integral of w_A |phi_i|^2 with Multiwfn's free atoms, atoms only
  (F. L. Hirshfeld 1977; robust for diffuse basis sets, as Multiwfn notes).

Overlap DOS between two groups uses the Mulliken overlap population of each orbital,
X_i,AB = 2 sum_{mu in A, nu in B} C_mu,i S_mu,nu C_nu,i, as Multiwfn's OPDOS does; positive
values are bonding, negative antibonding between the groups. A and B must not share basis
functions.
"""

import re
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .wavefunction import Wavefunction, basis_values, structure_angstrom

ANGULAR = "spdfghi"
GROUPINGS = ("element", "atom", "angular", "element-angular", "fragments")
METHODS = ("mulliken", "scpa", "hirshfeld")
MAX_FRAGMENTS = 10


@dataclass(frozen=True)
class Group:
    name: str
    atoms: tuple[int, ...]          # 0-based atoms with at least one function in the group
    functions: NDArray[np.bool_]    # mask over basis functions
    whole_atoms: bool               # every function of those atoms (Hirshfeld needs this)


def function_angular_momenta(wfn: Wavefunction) -> NDArray[np.int_]:
    """Angular momentum of every basis function (an sp shell gives s, p, p, p)."""
    values: list[int] = []
    for shell in wfn.shells:
        values.extend([0, 1, 1, 1] if shell.kind == -1 else [abs(shell.kind)] * shell.size)
    return np.array(values)


def parse_atoms(text: str, symbols: list[str]) -> tuple[int, ...]:
    """0-based atoms from "1-3,7" or element symbols ("C", "O,H"), in input order."""
    chosen: list[int] = []
    for part in (p.strip() for p in text.split(",")):
        if not part:
            continue
        span = re.fullmatch(r"(\d+)\s*(?:-\s*(\d+))?", part)
        if span:
            first, last = int(span.group(1)), int(span.group(2) or span.group(1))
            if not 1 <= first <= last <= len(symbols):
                raise ValueError(f'Atom range "{part}" is outside 1–{len(symbols)}')
            new = list(range(first - 1, last))
        elif part.capitalize() in symbols:
            new = [i for i, e in enumerate(symbols) if e == part.capitalize()]
        else:
            raise ValueError(f'"{part}" is neither an atom number, a range nor an element '
                             "in this molecule")
        chosen.extend(i for i in new if i not in chosen)
    if not chosen:
        raise ValueError("A fragment has no atoms")
    return tuple(chosen)


def parse_fragments(text: str, symbols: list[str]) -> list[tuple[str, tuple[int, ...]]]:
    """Fragments separated by ";", each optionally named: "ring: 1-6; O"."""
    fragments = []
    for k, item in enumerate((p.strip() for p in text.split(";") if p.strip()), start=1):
        name, _, atoms = item.rpartition(":")
        fragments.append((name.strip() or f"Fragment {k}", parse_atoms(atoms, symbols)))
    if not fragments:
        raise ValueError("Enter at least one fragment, e.g. 1-3; 4,5")
    if len(fragments) > MAX_FRAGMENTS:
        raise ValueError(f"At most {MAX_FRAGMENTS} fragments")
    return fragments


def groups(wfn: Wavefunction, grouping: str, fragments: str = "") -> list[Group]:
    if grouping not in GROUPINGS:
        raise ValueError("Unknown PDOS grouping")
    symbols = [e for e, _ in structure_angstrom(wfn)]
    atom_of = wfn.basis_atoms()
    l_of = function_angular_momenta(wfn)
    result: list[Group] = []

    def atoms_group(name: str, atoms: tuple[int, ...]) -> Group:
        return Group(name, atoms, np.isin(atom_of, atoms), True)

    if grouping in ("element", "atom"):
        named: dict[str, list[int]] = {}
        for i, e in enumerate(symbols):
            named.setdefault(f"{e}{i + 1}" if grouping == "atom" else e, []).append(i)
        result = [atoms_group(n, tuple(a)) for n, a in named.items()]
    elif grouping == "fragments":
        result = [atoms_group(n, a) for n, a in parse_fragments(fragments, symbols)]
    elif grouping == "angular":
        for value in sorted(set(l_of.tolist())):
            mask = l_of == value
            result.append(Group(ANGULAR[value], tuple(sorted(set(atom_of[mask].tolist()))),
                                mask, False))
    else:
        for e in dict.fromkeys(symbols):
            atoms = tuple(i for i, s in enumerate(symbols) if s == e)
            for value in sorted(set(l_of[np.isin(atom_of, atoms)].tolist())):
                mask = np.isin(atom_of, atoms) & (l_of == value)
                result.append(Group(f"{e} {ANGULAR[value]}", atoms, mask, False))
    return result


def function_compositions(coefficients: NDArray[np.float64], overlap: NDArray[np.float64],
                          method: str) -> NDArray[np.float64]:
    """Share of every basis function in every MO, shape (n_mo, n_basis); rows sum to 1."""
    if method == "mulliken":
        return np.asarray(coefficients * (coefficients @ overlap))
    if method == "scpa":
        squares = coefficients ** 2
        return np.asarray(squares / squares.sum(axis=1, keepdims=True))
    raise ValueError("Unknown composition method")


def hirshfeld_compositions(wfn: Wavefunction, coefficients: NDArray[np.float64],
                           grid: str = "standard"
                           ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Hirshfeld composition of each given MO on each atom, shape (n_mo, n_atoms), and the
    captured fraction of each MO. Rows are the integrals of w_A |phi_i|^2 divided by their
    sum, as Multiwfn normalises them; the sum before division (the captured fraction) falls
    below 1 for very diffuse orbitals that extend beyond the free-atom densities."""
    from .hirshfeld import hirshfeld_integrals
    if any(abs(q - z) > 1e-9 for q, z in zip(wfn.nuclear_charges, wfn.atomic_numbers,
                                              strict=True)):
        raise ValueError("Hirshfeld compositions need an all-electron wavefunction; this one "
                         "uses effective core potentials")

    def values(points: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.asarray((coefficients @ basis_values(wfn, points)) ** 2)

    shares, _ = hirshfeld_integrals(wfn.atomic_numbers, np.array(wfn.coordinates_bohr),
                                    values, grid)
    captured = shares.sum(axis=0)
    if np.any(captured <= 0):
        raise ValueError("An orbital has no density on the integration grid")
    return np.asarray(shares.T / captured[:, None]), np.asarray(captured)


def group_weights(compositions: NDArray[np.float64], group: Group,
                  by_atom: bool = False) -> NDArray[np.float64]:
    """Composition of every MO on a group: summed over its functions, or over its atoms
    when ``compositions`` is per atom (Hirshfeld)."""
    if by_atom:
        if not group.whole_atoms:
            raise ValueError("Hirshfeld compositions are per atom; group by element, atom or "
                             "fragment")
        return np.asarray(compositions[:, list(group.atoms)].sum(axis=1))
    return np.asarray(compositions[:, group.functions].sum(axis=1))


def overlap_populations(coefficients: NDArray[np.float64], overlap: NDArray[np.float64],
                        a: Group, b: Group) -> NDArray[np.float64]:
    """Mulliken overlap population of every MO between two groups (OPDOS weights)."""
    if np.any(a.functions & b.functions):
        raise ValueError(f"Overlap DOS needs two groups without common atoms; {a.name} and "
                         f"{b.name} share basis functions")
    ca, cb = coefficients[:, a.functions], coefficients[:, b.functions]
    return np.asarray(2.0 * np.einsum("im,mn,in->i", ca,
                                      overlap[np.ix_(a.functions, b.functions)], cb))
