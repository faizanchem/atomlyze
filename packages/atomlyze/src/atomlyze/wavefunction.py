"""Gaussian formatted checkpoint (.fchk) wavefunctions; basis functions and overlaps.

Reads geometry (bohr), the contracted Gaussian basis and molecular orbitals from a
Gaussian 16 ``formchk`` file. Conventions (Gaussian):

- Shell types: 0 s, 1 p, -1 sp, +l Cartesian (6d, 10f), -l pure (5d, 7f, 9g, ...).
- Cartesian order: d xx yy zz xy xz yz; f xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz.
- Pure order: m = 0, +1, -1, +2, -2, ...; real solid harmonics (cos-type for m > 0,
  sin-type for m < 0) in the form of T. Helgaker, P. Jorgensen, J. Olsen, Molecular
  Electronic-Structure Theory (Wiley, 2000), eq. 6.4.47.
- Each Cartesian primitive x^a y^b z^c exp(-a r^2) is normalised individually and every
  contracted function is renormalised to unit self-overlap, as the MO coefficients assume.

Correctness is checked, not assumed: the analytic overlap matrix S must make the MOs
orthonormal (C^T S C = I) and give the electron count from the density (Tr P S = N).
NumPy is used for matrices and grids (pinned optional dependency, loaded lazily).
"""

from __future__ import annotations

import re
from collections.abc import Iterator
from dataclasses import dataclass
from functools import cache
from math import comb, pi, sqrt

import numpy as np
from numpy.typing import NDArray

_MAX_PURE_L = 5        # through h functions
_MAX_CARTESIAN_L = 3   # Gaussian's Cartesian component order is documented through f here
_CARTESIAN_ORDER = {
    0: [(0, 0, 0)],
    1: [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
    2: [(2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 1, 0), (1, 0, 1), (0, 1, 1)],
    3: [(3, 0, 0), (0, 3, 0), (0, 0, 3), (1, 2, 0), (2, 1, 0), (2, 0, 1), (1, 0, 2), (0, 1, 2),
        (0, 2, 1), (1, 1, 1)],
}


def _double_factorial(n: int) -> int:
    return 1 if n <= 0 else n * _double_factorial(n - 2)


def _components(lq: int) -> list[tuple[int, int, int]]:
    """All Cartesian exponent triples of total degree lq (internal order)."""
    return [(a, b, lq - a - b) for a in range(lq, -1, -1) for b in range(lq - a, -1, -1)]


@cache
def _pure_matrix(lq: int) -> NDArray[np.float64]:
    """Rows: normalised real solid harmonics in Gaussian order (m = 0, 1, -1, 2, -2, ...);
    columns: individually normalised Cartesian components in ``_components(lq)`` order."""
    components = _components(lq)
    index = {c: i for i, c in enumerate(components)}
    # Overlap between normalised Cartesian components on one centre with one exponent.
    def overlap(p: tuple[int, int, int], q: tuple[int, int, int]) -> float:
        value = 1.0
        for a, b in zip(p, q, strict=True):
            if (a + b) % 2:
                return 0.0
            value *= _double_factorial(a + b - 1) / sqrt(
                _double_factorial(2 * a - 1) * _double_factorial(2 * b - 1))
        return value
    cart_overlap = np.array([[overlap(p, q) for q in components] for p in components])
    rows = []
    for m in [0] + [s * k for k in range(1, lq + 1) for s in (1, -1)]:
        coefficients = np.zeros(len(components))
        am = abs(m)
        vm = 0.0 if m >= 0 else 0.5
        for t in range((lq - am) // 2 + 1):
            for u in range(t + 1):
                v = vm
                while v <= (am - 2 * vm) // 2 + vm + 1e-9:
                    two_v = int(round(2 * v))
                    coefficient = ((-1) ** int(round(t + v - vm)) * 0.25 ** t * comb(lq, t)
                                   * comb(lq - t, am + t) * comb(t, u) * comb(am, two_v))
                    a = 2 * t + am - 2 * (u + v)
                    b = 2 * (u + v)
                    c = lq - 2 * t - am
                    key = (int(round(a)), int(round(b)), c)
                    # Monomial coefficient -> coefficient of the normalised component.
                    coefficients[index[key]] += coefficient * sqrt(
                        _double_factorial(2 * key[0] - 1) * _double_factorial(2 * key[1] - 1)
                        * _double_factorial(2 * key[2] - 1))
                    v += 1.0
        norm = sqrt(coefficients @ cart_overlap @ coefficients)
        rows.append(coefficients / norm)
    return np.array(rows)


@dataclass(frozen=True)
class Shell:
    """One contracted shell. ``coefficients`` multiply individually normalised primitives;
    for an sp shell ``p_coefficients`` holds the p contraction."""
    centre: tuple[float, float, float]   # bohr
    atom: int                            # 0-based atom index
    kind: int                            # Gaussian shell type
    exponents: tuple[float, ...]
    coefficients: tuple[float, ...]
    p_coefficients: tuple[float, ...] | None = None

    @property
    def size(self) -> int:
        if self.kind == -1:
            return 4
        lq = abs(self.kind)
        return 2 * lq + 1 if self.kind < -1 else (lq + 1) * (lq + 2) // 2


@dataclass(frozen=True)
class Wavefunction:
    title: str
    method: str
    basis_name: str
    atomic_numbers: tuple[int, ...]
    nuclear_charges: tuple[float, ...]    # effective (valence) charges when ECPs are used
    coordinates_bohr: tuple[tuple[float, float, float], ...]
    charge: int
    multiplicity: int
    electrons: tuple[int, int]            # alpha, beta
    shells: tuple[Shell, ...]
    n_basis: int
    alpha_energies: tuple[float, ...]     # hartree
    alpha_coefficients: NDArray[np.float64]   # (n_mo, n_basis)
    beta_energies: tuple[float, ...] | None
    beta_coefficients: NDArray[np.float64] | None
    source: str = "Gaussian .fchk"        # file format, for notes and labels
    # Density records of the file other than the SCF density (for
    # example "Total MP2 Density" or "Total CI Rho(1) Density"); Atomlyze never uses them.
    other_densities: tuple[str, ...] = ()
    # A Molden file in which an atom heavier
    # than neon has no [Pseudo] record may come from a pseudopotential calculation, and then its
    # charge is wrong by the core electrons. The user confirms the charge (confirm_charge).
    charge_unconfirmed: bool = False

    def __post_init__(self) -> None:
        # A non-finite number would pass the orthonormality check as
        # NaN and give NaN results, so it is refused when the file is read.
        numbers = [np.asarray(self.coordinates_bohr, dtype=float).ravel(),
                   np.asarray(self.nuclear_charges, dtype=float),
                   np.asarray(self.alpha_energies, dtype=float), self.alpha_coefficients.ravel()]
        if self.beta_coefficients is not None:
            numbers += [np.asarray(self.beta_energies or (), dtype=float),
                        self.beta_coefficients.ravel()]
        for shell in self.shells:
            numbers += [np.asarray(shell.centre + shell.exponents + shell.coefficients
                                   + (shell.p_coefficients or ()), dtype=float)]
        if not all(np.isfinite(values).all() for values in numbers):
            raise ValueError("The wavefunction contains a non-finite number (NaN or infinity)")

    def density_note(self) -> str:
        """What the densities and charges are computed from."""
        text = ("Densities and charges are computed from the SCF orbitals in the file (the "
                "Hartree–Fock or Kohn–Sham determinant)")
        correlated = re.search(r"MP\d|CC|QCI|CI|CAS|ADC|EOM", self.method.upper()) is not None
        if self.other_densities:
            text += ("; the file also stores " + ", ".join(self.other_densities)
                     + ", which is not used")
        elif correlated:
            text += f"; they are not the correlated density of {self.method}"
        return text + "."

    @property
    def restricted(self) -> bool:
        return self.beta_coefficients is None

    def spin_densities(self) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Alpha and beta SCF density matrices from the lowest Na and Nb orbitals."""
        na, nb = self.electrons
        ca = self.alpha_coefficients[:na]
        cb = (self.alpha_coefficients if self.beta_coefficients is None
              else self.beta_coefficients)[:nb]
        return np.asarray(ca.T @ ca), np.asarray(cb.T @ cb)

    def density(self) -> NDArray[np.float64]:
        """Total SCF density matrix P = P(alpha) + P(beta)."""
        alpha, beta = self.spin_densities()
        return alpha + beta

    def basis_atoms(self) -> NDArray[np.int_]:
        """0-based atom index of every basis function."""
        return np.concatenate([[shell.atom] * shell.size for shell in self.shells])


# --- .fchk parsing ---------------------------------------------------------------------

def _sections(text: str) -> tuple[list[str], dict[str, tuple[str, int | None, list[str]]]]:
    lines = text.removeprefix("﻿").splitlines()
    if len(lines) < 3:
        raise ValueError("Not a formatted checkpoint file (too short)")
    sections: dict[str, tuple[str, int | None, list[str]]] = {}
    index = 2
    while index < len(lines):
        line = lines[index]
        name, kind_and_value = line[:43].rstrip(), line[43:].split()
        if not name or not kind_and_value or kind_and_value[0] not in {"I", "R", "C", "L", "H"}:
            raise ValueError(f"Line {index + 1}: unrecognized formatted checkpoint record")
        if len(kind_and_value) >= 3 and kind_and_value[1] == "N=":
            count = int(kind_and_value[2])
            values: list[str] = []
            index += 1
            if kind_and_value[0] in {"I", "R"}:
                while len(values) < count:
                    if index >= len(lines):
                        raise ValueError(f"Record '{name}' is truncated")
                    values.extend(lines[index].split())
                    index += 1
            else:   # text/logical arrays (possibly blank): a fixed number of items per line
                per_line = {"C": 5, "H": 9, "L": 72}[kind_and_value[0]]
                index += -(-count // per_line)
            if kind_and_value[0] in {"I", "R"} and len(values) != count:
                raise ValueError(f"Record '{name}' has {len(values)} values, expected {count}")
            sections[name] = (kind_and_value[0], count, values)
        else:
            sections[name] = (kind_and_value[0], None, kind_and_value[1:])
            index += 1
    return lines, sections


def read_fchk(text: str) -> Wavefunction:
    lines, s = _sections(text)
    # Line 2 holds job type, method and basis in fixed columns (A10, A60, A20), as observed in
    # Gaussian 16 formchk output (e.g. "SP        RPBE1PBE TD-FC ... 6-311++G(d,p)").
    job, method, basis = lines[1][:10].strip(), lines[1][10:70].strip(), lines[1][70:].strip()
    if not (job and method and basis):
        raise ValueError("Line 2: expected job type, method and basis")

    def scalar(name: str) -> int:
        if name not in s:
            raise ValueError(f"Missing record: {name}")
        return int(s[name][2][0])

    def values(name: str) -> list[str]:
        if name not in s or s[name][1] is None:
            raise ValueError(f"Missing record: {name}")
        return s[name][2]

    def ints(name: str) -> list[int]:
        return [int(v) for v in values(name)]

    def floats(name: str) -> list[float]:
        return [float(v.replace("D", "E")) for v in values(name)]

    n_atoms = scalar("Number of atoms")
    n_basis = scalar("Number of basis functions")
    independent = "Number of independent functions"
    if independent in s and scalar(independent) != n_basis:
        raise ValueError("Linearly dependent basis (fewer independent functions) is not supported")
    numbers = ints("Atomic numbers")
    charges = floats("Nuclear charges") if "Nuclear charges" in s else [float(z) for z in numbers]
    # The nuclear charges, the electron count and the declared charge
    # must agree; a file without effective core charges for its ECP atoms fails here.
    implied = (sum(charges) - scalar("Number of alpha electrons")
               - scalar("Number of beta electrons"))
    if abs(implied - scalar("Charge")) > 1e-6:
        raise ValueError(f"Nuclear charges and electrons give a molecular charge of {implied:g}, "
                         f"but the file declares {scalar('Charge')}; effective core charges "
                         "of pseudopotential atoms may be missing")
    xyz = floats("Current cartesian coordinates")
    if len(numbers) != n_atoms or len(xyz) != 3 * n_atoms:
        raise ValueError("Atom records do not match the number of atoms")
    coordinates = tuple((xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]) for i in range(n_atoms))
    kinds = ints("Shell types")
    primitives = ints("Number of primitives per shell")
    atoms = ints("Shell to atom map")
    exponents = floats("Primitive exponents")
    contraction = floats("Contraction coefficients")
    sp_name = "P(S=P) Contraction coefficients"
    sp = floats(sp_name) if sp_name in s else None
    if not len(kinds) == len(primitives) == len(atoms) or sum(primitives) != len(exponents):
        raise ValueError("Shell records are inconsistent")
    shells = []
    start = 0
    for kind, count, atom in zip(kinds, primitives, atoms, strict=True):
        lq = abs(kind)
        if kind > _MAX_CARTESIAN_L or (kind < -1 and lq > _MAX_PURE_L):
            raise ValueError(f"Shell type {kind} is not supported")
        if not 1 <= atom <= n_atoms:
            raise ValueError("Shell to atom map refers to a missing atom")
        stop = start + count
        p = None
        if kind == -1:
            if sp is None:
                raise ValueError("SP shells without P(S=P) contraction coefficients")
            p = tuple(sp[start:stop])
        shells.append(Shell(coordinates[atom - 1], atom - 1, kind, tuple(exponents[start:stop]),
                            tuple(contraction[start:stop]), p))
        start = stop
    if sum(shell.size for shell in shells) != n_basis:
        raise ValueError("Shells do not add up to the number of basis functions")
    # Every shell is placed on its atom; shells away from the nuclei (ghost or
    # floating functions) would be misplaced, so they are refused.
    shell_xyz = "Coordinates of each shell"
    if shell_xyz in s:
        placed = floats(shell_xyz)
        if len(placed) != 3 * len(shells):
            raise ValueError("Shell coordinates do not match the number of shells")
        for k, shell in enumerate(shells):
            if max(abs(placed[3 * k + i] - shell.centre[i]) for i in range(3)) > 1e-5:
                raise ValueError(f"Shell {k + 1} is not centred on its atom (ghost or floating "
                                 "basis functions are not supported)")
    other = tuple(name for name in s if name.startswith("Total ") and name.endswith("Density")
                  and name != "Total SCF Density")

    def orbitals(prefix: str) -> tuple[tuple[float, ...], NDArray[np.float64]] | None:
        if f"{prefix} MO coefficients" not in s:
            return None
        energies = tuple(floats(f"{prefix} Orbital Energies"))
        coefficients = np.array(floats(f"{prefix} MO coefficients"))
        if coefficients.size != len(energies) * n_basis:
            raise ValueError(f"{prefix} MO coefficients do not match the basis")
        return energies, coefficients.reshape(len(energies), n_basis)

    alpha = orbitals("Alpha")
    if alpha is None:
        raise ValueError("Missing record: Alpha MO coefficients")
    beta = orbitals("Beta")
    return Wavefunction(
        title=lines[0].strip(), method=method, basis_name=basis,
        atomic_numbers=tuple(numbers), nuclear_charges=tuple(charges),
        coordinates_bohr=coordinates,
        charge=scalar("Charge"), multiplicity=scalar("Multiplicity"),
        electrons=(scalar("Number of alpha electrons"), scalar("Number of beta electrons")),
        shells=tuple(shells), n_basis=n_basis,
        alpha_energies=alpha[0], alpha_coefficients=alpha[1],
        beta_energies=None if beta is None else beta[0],
        beta_coefficients=None if beta is None else beta[1], other_densities=other)


# --- Basis functions --------------------------------------------------------------------

def _primitive_norm(alpha: float, a: int, b: int, c: int) -> float:
    lq = a + b + c
    return float((2 * alpha / pi) ** 0.75 * (4 * alpha) ** (lq / 2)
                 / sqrt(_double_factorial(2 * a - 1) * _double_factorial(2 * b - 1)
                        * _double_factorial(2 * c - 1)))


def _contracted(exponents: tuple[float, ...], coefficients: tuple[float, ...],
                lq: int) -> NDArray[np.float64]:
    """Coefficients multiplying normalised primitives of angular momentum lq, renormalised
    so the contracted function has unit self-overlap."""
    e = np.array(exponents)
    c = np.array(coefficients)
    pair = (2 * np.sqrt(np.outer(e, e)) / np.add.outer(e, e)) ** (lq + 1.5)
    norm = float(c @ pair @ c)
    if norm <= 0:
        raise ValueError("Contraction with non-positive norm")
    return np.asarray(c / sqrt(norm))


@dataclass(frozen=True)
class _Block:
    """Cartesian primitive expansion of one shell (or the s/p part of an sp shell)."""
    centre: NDArray[np.float64]
    exponents: NDArray[np.float64]
    weights: NDArray[np.float64]            # normalised-primitive contraction weights
    components: list[tuple[int, int, int]]  # Cartesian components (internal order)
    transform: NDArray[np.float64]          # basis functions x components


def _blocks(shells: tuple[Shell, ...]) -> list[_Block]:
    blocks = []
    for shell in shells:
        centre = np.array(shell.centre)
        e = np.array(shell.exponents)
        parts = ([(0, shell.coefficients), (1, shell.p_coefficients)] if shell.kind == -1
                 else [(abs(shell.kind), shell.coefficients)])
        for lq, coefficients in parts:
            assert coefficients is not None
            weights = _contracted(shell.exponents, coefficients, lq)
            components = _components(lq)
            if shell.kind < -1:
                transform = _pure_matrix(lq)
            else:
                order = _CARTESIAN_ORDER[lq]
                transform = np.zeros((len(order), len(components)))
                for row, triple in enumerate(order):
                    transform[row, components.index(triple)] = 1.0
            blocks.append(_Block(centre, e, weights, components, transform))
    return blocks


def _overlap_1d(a: int, b: int, pa: float, pb: float, p: float) -> float:
    """Hermite E^{ab}_0 coefficient (McMurchie-Davidson) for one Cartesian direction."""
    @cache
    def e(i: int, j: int, t: int) -> float:
        if t < 0 or t > i + j:
            return 0.0
        if i == j == t == 0:
            return 1.0
        if i > 0:
            return e(i - 1, j, t - 1) / (2 * p) + pa * e(i - 1, j, t) + (t + 1) * e(i - 1, j, t + 1)
        return e(i, j - 1, t - 1) / (2 * p) + pb * e(i, j - 1, t) + (t + 1) * e(i, j - 1, t + 1)
    return e(a, b, 0)


def overlap_matrix(wfn: Wavefunction) -> NDArray[np.float64]:
    blocks = _blocks(wfn.shells)
    sizes = [block.transform.shape[0] for block in blocks]
    offsets = np.concatenate([[0], np.cumsum(sizes)])
    result = np.zeros((wfn.n_basis, wfn.n_basis))
    for i, bi in enumerate(blocks):
        for j in range(i, len(blocks)):
            bj = blocks[j]
            cart = np.zeros((len(bi.components), len(bj.components)))
            d = bi.centre - bj.centre
            r2 = float(d @ d)
            for alpha, wa in zip(bi.exponents, bi.weights, strict=True):
                for beta, wb in zip(bj.exponents, bj.weights, strict=True):
                    p = alpha + beta
                    mu = alpha * beta / p
                    centre = (alpha * bi.centre + beta * bj.centre) / p
                    pa, pb = centre - bi.centre, centre - bj.centre
                    prefactor = wa * wb * np.exp(-mu * r2) * (pi / p) ** 1.5
                    for ci, (a1, a2, a3) in enumerate(bi.components):
                        na = _primitive_norm(alpha, a1, a2, a3)
                        for cj, (b1, b2, b3) in enumerate(bj.components):
                            nb = _primitive_norm(beta, b1, b2, b3)
                            cart[ci, cj] += prefactor * na * nb * (
                                _overlap_1d(a1, b1, pa[0], pb[0], p)
                                * _overlap_1d(a2, b2, pa[1], pb[1], p)
                                * _overlap_1d(a3, b3, pa[2], pb[2], p))
            block = bi.transform @ cart @ bj.transform.T
            result[offsets[i]:offsets[i + 1], offsets[j]:offsets[j + 1]] = block
            result[offsets[j]:offsets[j + 1], offsets[i]:offsets[i + 1]] = block.T
    return result


def _overlap_table(la: int, lb: int, pa: float, pb: float, p: float) -> NDArray[np.float64]:
    """All one-dimensional Hermite E^{ij}_0 for i <= la, j <= lb (McMurchie-Davidson)."""
    top = la + lb
    e = np.zeros((la + 1, lb + 1, top + 2))
    e[0, 0, 0] = 1.0
    for i in range(la + 1):
        for j in range(lb + 1):
            if i == j == 0:
                continue
            for t in range(i + j + 1):
                if i > 0:
                    prev = e[i - 1, j]
                    shift = pa
                else:
                    prev = e[i, j - 1]
                    shift = pb
                e[i, j, t] = ((prev[t - 1] / (2 * p) if t > 0 else 0.0) + shift * prev[t]
                              + (t + 1) * prev[t + 1])
    return e[:, :, 0]


def moment_matrices(wfn: Wavefunction) -> tuple[NDArray[np.float64], NDArray[np.float64],
                                                 NDArray[np.float64]]:
    """Overlap S, first moments M[k] = <mu|r_k|nu> and diagonal second moments
    Q[k] = <mu|r_k^2|nu> (k = x, y, z; origin at 0, bohr). Each power of r_k is moved onto
    the second centre B, r_k = (r_k - B_k) + B_k, so only overlaps with raised exponents
    occur: <a|r_k|b> = <a|b+1_k> + B_k <a|b>, <a|r_k^2|b> = <a|b+2_k> + 2 B_k <a|b+1_k>
    + B_k^2 <a|b>. All three matrices are symmetric, so only one triangle is computed."""
    blocks = _blocks(wfn.shells)
    sizes = [block.transform.shape[0] for block in blocks]
    offsets = np.concatenate([[0], np.cumsum(sizes)])
    n = wfn.n_basis
    s, m, q = np.zeros((n, n)), np.zeros((3, n, n)), np.zeros((3, n, n))
    exps = [np.array(block.components) for block in blocks]
    for i, bi in enumerate(blocks):
        a_exp = exps[i]
        la = int(a_exp.sum(axis=1).max())
        for j in range(i, len(blocks)):
            bj = blocks[j]
            b_exp = exps[j]
            lb = int(b_exp.sum(axis=1).max())
            cart = np.zeros((7, len(a_exp), len(b_exp)))
            d = bi.centre - bj.centre
            r2 = float(d @ d)
            for alpha, wa in zip(bi.exponents, bi.weights, strict=True):
                na = np.array([_primitive_norm(alpha, *c) for c in bi.components])
                for beta, wb in zip(bj.exponents, bj.weights, strict=True):
                    nb = np.array([_primitive_norm(beta, *c) for c in bj.components])
                    p = alpha + beta
                    centre = (alpha * bi.centre + beta * bj.centre) / p
                    pa, pb = centre - bi.centre, centre - bj.centre
                    factor = (wa * wb * np.exp(-alpha * beta / p * r2) * (pi / p) ** 1.5
                              * np.outer(na, nb))
                    # o[k][e]: one-dimensional overlaps with the second exponent raised by e.
                    o = []
                    for k in range(3):
                        table = _overlap_table(la, lb + 2, pa[k], pb[k], p)
                        rows = table[a_exp[:, k]]
                        o.append([rows[:, b_exp[:, k] + e] for e in range(3)])
                    cart[0] += factor * o[0][0] * o[1][0] * o[2][0]
                    for k in range(3):
                        rest = factor * o[(k + 1) % 3][0] * o[(k + 2) % 3][0]
                        bk = bj.centre[k]
                        cart[1 + k] += rest * (o[k][1] + bk * o[k][0])
                        cart[4 + k] += rest * (o[k][2] + 2 * bk * o[k][1] + bk * bk * o[k][0])
            rows_i, cols_j = slice(offsets[i], offsets[i + 1]), slice(offsets[j], offsets[j + 1])
            for target, block in ((s, cart[0]), *((m[k], cart[1 + k]) for k in range(3)),
                                  *((q[k], cart[4 + k]) for k in range(3))):
                value = bi.transform @ block @ bj.transform.T
                target[rows_i, cols_j] = value
                target[cols_j, rows_i] = value.T
    return s, m, q


def basis_values(wfn: Wavefunction, points: NDArray[np.float64]) -> NDArray[np.float64]:
    """Values of every basis function at ``points`` (bohr), shape (n_basis, n_points)."""
    blocks = _blocks(wfn.shells)
    rows = []
    for block in blocks:
        d = points - block.centre
        r2 = np.einsum("ij,ij->i", d, d)
        radial = np.zeros((len(block.components), len(points)))
        for alpha, weight in zip(block.exponents, block.weights, strict=True):
            g = weight * np.exp(-alpha * r2)
            for ci, (a, b, c) in enumerate(block.components):
                radial[ci] += _primitive_norm(alpha, a, b, c) * g
        angular = np.array([d[:, 0] ** a * d[:, 1] ** b * d[:, 2] ** c
                            for a, b, c in block.components])
        rows.append(block.transform @ (radial * angular))
    return np.vstack(rows)


def check_orthonormality(wfn: Wavefunction) -> dict[str, float]:
    """Largest |C S C^T - I| per spin and |Tr(P S) - N|: the convention self-test."""
    s = overlap_matrix(wfn)
    result = {}
    for name, c in (("alpha", wfn.alpha_coefficients), ("beta", wfn.beta_coefficients)):
        if c is None:
            continue
        result[name] = float(np.abs(c @ s @ c.T - np.eye(len(c))).max())
    result["electrons"] = float(abs(np.trace(wfn.density() @ s) - sum(wfn.electrons)))
    return result


ORTHONORMALITY_TOLERANCE = 1e-5


def verified_overlap(wfn: Wavefunction) -> tuple[NDArray[np.float64], float]:
    """Overlap matrix and orthonormality error; refuses a basis that was misread."""
    s = overlap_matrix(wfn)
    error = max(float(np.abs(c @ s @ c.T - np.eye(len(c))).max())
                for c in (wfn.alpha_coefficients, wfn.beta_coefficients) if c is not None)
    if not np.isfinite(error) or error > ORTHONORMALITY_TOLERANCE:   # NaN fails
        raise ValueError(f"basis check failed (orbital orthonormality error {error:.1e})")
    return s, error


def confirm_charge(wfn: Wavefunction, stated: int | None) -> None:
    """Refuse a Molden wavefunction whose charge cannot be established from the file unless the
    user's stated molecular charge equals the one its electrons and nuclear charges give."""
    if not wfn.charge_unconfirmed:
        return
    if stated is None:
        raise ValueError(
            f"Molden files do not record the molecular charge, and this one has no [Pseudo] "
            f"record for at least one atom heavier than neon. Its electrons and nuclear charges "
            f"give a charge of {wfn.charge:+d}, which is wrong if the calculation used "
            "pseudopotentials. Enter the molecular charge of the calculation to continue")
    if stated != wfn.charge:
        raise ValueError(
            f"You entered a charge of {stated:+d}, but the file's electrons and full nuclear "
            f"charges give {wfn.charge:+d}: the calculation probably used pseudopotentials "
            "whose core charges the file does not give. Write the Molden file with its "
            "[Pseudo] section (for example orca_2mkl, or a .fchk file from Gaussian)")


def read_wavefunction(text: str) -> Wavefunction:
    """A .fchk or Molden wavefunction, recognised by its content."""
    if text.removeprefix("﻿").lstrip()[:15].upper() == "[MOLDEN FORMAT]":
        from .molden import read_molden
        return read_molden(text)
    return read_fchk(text)


# --- Grids and cube files ---------------------------------------------------------

BOHR_ANGSTROM = 0.529177210903   # CODATA 2018
# Multiwfn defaults: cube spacings 0.4/0.25/0.15 bohr (grid.f90) and a 6 bohr extension
# beyond the atoms (define.f90, aug3D); orbital isovalue 0.05 a.u. (define.f90).
GRID_SPACINGS = {"coarse": 0.4, "medium": 0.25, "fine": 0.15}
DEFAULT_MARGIN_BOHR = 6.0
DEFAULT_ISOVALUE = 0.05
MAX_GRID_POINTS = 4_000_000


@dataclass(frozen=True)
class Grid:
    origin: tuple[float, float, float]   # bohr
    spacing: float                       # bohr, equal along x, y, z
    shape: tuple[int, int, int]

    @property
    def size(self) -> int:
        return self.shape[0] * self.shape[1] * self.shape[2]


def molecular_grid(wfn: Wavefunction, spacing: float, margin: float = DEFAULT_MARGIN_BOHR) -> Grid:
    if not (0.05 <= spacing <= 1.0) or not (0.0 <= margin <= 20.0):
        raise ValueError("Grid spacing must be 0.05–1 bohr and the margin 0–20 bohr")
    xyz = np.array(wfn.coordinates_bohr)
    low, high = xyz.min(axis=0) - margin, xyz.max(axis=0) + margin
    shape = tuple(int(np.ceil((h - lq) / spacing)) + 1 for lq, h in zip(low, high, strict=True))
    grid = Grid(tuple(float(v) for v in low), spacing, shape)  # type: ignore[arg-type]
    if grid.size > MAX_GRID_POINTS:
        raise ValueError(f"The grid would have {grid.size:,} points (limit {MAX_GRID_POINTS:,}); "
                         "choose a coarser grid or a smaller margin")
    return grid


def grid_chunks(grid: Grid, chunk: int = 20_000
                ) -> Iterator[tuple[slice, NDArray[np.float64]]]:
    """Consecutive blocks of grid points (bohr) in cube order: z fastest, then y, then x."""
    _, ny, nz = grid.shape
    axes = [grid.origin[i] + grid.spacing * np.arange(n) for i, n in enumerate(grid.shape)]
    for start in range(0, grid.size, chunk):
        index = np.arange(start, min(start + chunk, grid.size))
        ix, rest = np.divmod(index, ny * nz)
        iy, iz = np.divmod(rest, nz)
        yield (slice(start, start + len(index)),
               np.column_stack([axes[0][ix], axes[1][iy], axes[2][iz]]))


def orbital_on_grid(wfn: Wavefunction, coefficients: NDArray[np.float64], grid: Grid,
                    chunk: int = 20_000) -> NDArray[np.float64]:
    """MO values (a.u.) on the grid, in cube order."""
    values = np.empty(grid.size)
    for block, points in grid_chunks(grid, chunk):
        values[block] = coefficients @ basis_values(wfn, points)
    return values


DENSITY_KINDS = ("density", "spin")


def density_on_grid(wfn: Wavefunction, kind: str, grid: Grid,
                    chunk: int = 20_000) -> NDArray[np.float64]:
    """SCF electron density (or spin density, alpha minus beta) in e/bohr^3 on the grid, in
    cube order, from the same density matrices as the populations."""
    if kind not in DENSITY_KINDS:
        raise ValueError("Unknown density kind")
    alpha, beta = wfn.spin_densities()
    matrix = alpha + beta if kind == "density" else alpha - beta
    values = np.empty(grid.size)
    for block, points in grid_chunks(grid, chunk):
        phi = basis_values(wfn, points)
        values[block] = np.sum(phi * (matrix @ phi), axis=0)
    return values


def cube_text(wfn: Wavefunction, grid: Grid, values: NDArray[np.float64], comment: str,
              title: str = "Atomlyze molecular orbital") -> str:
    """Gaussian cube file (bohr), positive atom count: a plain volumetric data set."""
    if values.size != grid.size:
        raise ValueError("Values do not match the grid")
    lines = [title, comment.replace("\n", " ")[:200],
             f"{len(wfn.atomic_numbers):5d}{grid.origin[0]:12.6f}{grid.origin[1]:12.6f}"
             f"{grid.origin[2]:12.6f}"]
    for axis, n in enumerate(grid.shape):
        step = [0.0, 0.0, 0.0]
        step[axis] = grid.spacing
        lines.append(f"{n:5d}{step[0]:12.6f}{step[1]:12.6f}{step[2]:12.6f}")
    for z, charge, (x, y, w) in zip(wfn.atomic_numbers, wfn.nuclear_charges,
                                    wfn.coordinates_bohr, strict=True):
        lines.append(f"{z:5d}{charge:12.6f}{x:12.6f}{y:12.6f}{w:12.6f}")
    body = values.reshape(-1, grid.shape[2])
    for row in body:
        for start in range(0, len(row), 6):
            lines.append("".join(f"{v:13.5E}" for v in row[start:start + 6]))
    return "\n".join(lines) + "\n"


# --- Orbital list and structure for presentation ----------------------------------------

@dataclass(frozen=True)
class OrbitalEntry:
    spin: str                 # "alpha", "beta" or "restricted"
    number: int               # 1-based within its spin set
    energy_ev: float
    occupation: float
    label: str                # e.g. "HOMO", "HOMO-1", "LUMO+2" or ""


def orbital_entries(wfn: Wavefunction) -> list[OrbitalEntry]:
    """Every MO with its occupation from the electron counts and frontier labels."""
    from .gaussian_output import HARTREE_EV
    sets = [("restricted" if wfn.restricted else "alpha", wfn.alpha_energies, wfn.electrons[0])]
    if wfn.beta_energies is not None:
        sets.append(("beta", wfn.beta_energies, wfn.electrons[1]))
    entries = []
    for spin, energies, occupied in sets:
        # Restricted open shell: orbitals below Nb hold two electrons and those
        # from Nb to Na one; for a closed shell Na = Nb and every occupied orbital holds two.
        doubly = wfn.electrons[1] if spin == "restricted" else 0
        for i, energy in enumerate(energies):
            offset = i - (occupied - 1)
            label = ("HOMO" if offset == 0 else f"HOMO{offset}" if -5 <= offset < 0
                     else "LUMO" if offset == 1 else f"LUMO+{offset - 1}" if 1 < offset <= 6
                     else "")
            occupation = 2.0 if i < doubly else 1.0 if i < occupied else 0.0
            entries.append(OrbitalEntry(spin, i + 1, energy * HARTREE_EV, occupation, label))
    return entries


def structure_angstrom(wfn: Wavefunction) -> list[tuple[str, tuple[float, float, float]]]:
    from .state import SYMBOLS
    if any(not 1 <= z <= len(SYMBOLS) for z in wfn.atomic_numbers):
        raise ValueError("Unsupported atomic number")
    return [(SYMBOLS[z - 1], (x * BOHR_ANGSTROM, y * BOHR_ANGSTROM, w * BOHR_ANGSTROM))
            for z, (x, y, w) in zip(wfn.atomic_numbers, wfn.coordinates_bohr, strict=True)]
