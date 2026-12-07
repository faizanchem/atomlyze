"""Hirshfeld atomic charges and CM5 charges from a wavefunction.

Hirshfeld (Theor. Chim. Acta 44, 129 (1977)): atom A receives the share
w_A(r) = rho_A0(|r - R_A|) / sum_B rho_B0(|r - R_B|) of the molecular density, where rho_X0
are spherically averaged free, neutral, ground-state atoms. q_A = Z_A - integral(w_A rho).

Free-atom densities (default and only built-in source): Multiwfn's tabulated radial
densities (atomlyze.free_atom_densities; T. Lu, F. Chen, J. Comput. Chem. 33, 580 (2012)),
read at r by four-point Lagrange interpolation on the 200-point radial grid used to
tabulate them, zero beyond the last tabulated point, as Multiwfn does (lagintpol).
All-electron densities are not consistent with a molecule whose cores are replaced by
effective core potentials, so such wavefunctions are refused.

Integration: multicentre quadrature (A. D. Becke, J. Chem. Phys. 88, 2547 (1988)) with the
compact cell function of R. E. Stratmann, G. E. Scuseria and M. J. Frisch, Chem. Phys. Lett.
257, 213 (1996) (a = 0.64). Because that function is exactly 0 or 1 beyond |mu| = a, a point
needs only its nearest atoms (24 here) and points close to their own nucleus have weight
1. Each atom carries a radial grid from Gauss-Chebyshev quadrature of the second kind mapped
by r = R (1 + x)/(1 - x), R = the CM5 covalent radius (half of it for atoms heavier than H,
as Becke suggests for Bragg radii), and an angular product grid: Gauss-Legendre nodes in
cos(theta) times equally spaced phi, exact for spherical harmonics through degree
2 n_theta - 1. Points where every free atom has zero density are skipped. The integrated
electron count is reported as the accuracy check.

CM5 (A. V. Marenich, S. V. Jerome, C. J. Cramer, D. G. Truhlar, J. Chem. Theory Comput. 8,
527 (2012)): q_k = q_k(Hirshfeld) + sum_{k' != k} T_{kk'} exp[-alpha (r_kk' - R_k - R_k')],
alpha = 2.474 per angstrom, T = D_Z(k) - D_Z(k') except for the six pair values of the
paper, radii from the CRC Handbook (91st edition, Mantina et al.), both as tabulated in the
authors' CM5PAC program for H to Pu.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from math import exp, pi

import numpy as np
from numpy.typing import NDArray

from .state import SYMBOLS
from .wavefunction import BOHR_ANGSTROM, Wavefunction, basis_values

# Grid presets: radial points per atom and n_theta (angular points = 2 n_theta^2). Chosen by
# convergence against (200, 35) on the test molecules.
GRIDS = {"standard": (60, 18), "fine": (100, 25)}
_TABLE_POINTS = 200


@cache
def _table_radii() -> NDArray[np.float64]:
    """Radial positions (bohr) of the tabulated free-atom densities, ascending."""
    x = np.cos(np.arange(_TABLE_POINTS, 0, -1) * pi / (_TABLE_POINTS + 1))
    return np.asarray((1 + x) / (1 - x))


@cache
def _table(z: int) -> NDArray[np.float64]:
    from .free_atom_densities import DENSITIES
    if z not in DENSITIES:
        raise ValueError(f"No built-in free-atom density for atomic number {z}")
    return np.array([float(v) for v in DENSITIES[z][1].split()])


FreeAtoms = Mapping[int, NDArray[np.float64]]     # Z -> density at the table radii


def free_atom_density(z: int, r: NDArray[np.float64],
                      tables: FreeAtoms | None = None) -> NDArray[np.float64]:
    """Spherically averaged free-atom density (e/bohr^3) at distances r (bohr): the built-in
    table, or the user's own atom when ``tables`` holds this element."""
    values = tables[z] if tables is not None and z in tables else _table(z)
    nodes = _table_radii()[:len(values)]
    n = len(values)
    i = np.searchsorted(nodes, r, side="right")          # first node beyond r
    start = np.clip(i - 2, 0, n - 4)
    result = np.zeros_like(r)
    for m in range(4):
        term = values[start + m]
        for j in range(4):
            if j != m:
                term = term * (r - nodes[start + j]) / (nodes[start + m] - nodes[start + j])
        result += term
    # Below the first node Multiwfn extrapolates linearly; beyond the last node it is zero.
    low = r <= nodes[0]
    slope = (values[1] - values[0]) / (nodes[1] - nodes[0])
    result[low] = values[0] - (nodes[0] - r[low]) * slope
    result[r >= nodes[-1]] = 0.0
    return np.maximum(result, 0.0)


@cache
def _sphere(n_theta: int) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Unit directions and weights (summing to 4 pi) of the angular product grid."""
    t, w_t = np.polynomial.legendre.leggauss(n_theta)
    phi = np.arange(2 * n_theta) * pi / n_theta
    sin_t = np.sqrt(1 - t ** 2)
    directions = np.stack([np.outer(sin_t, np.cos(phi)).ravel(),
                           np.outer(sin_t, np.sin(phi)).ravel(),
                           np.repeat(t, 2 * n_theta)], axis=1)
    return directions, np.repeat(w_t, 2 * n_theta) * (pi / n_theta)


# Angular pruning near the nucleus, where the density is nearly spherical (as in standard
# pruned grids, e.g. P. M. W. Gill, B. G. Johnson, J. A. Pople, Chem. Phys. Lett. 209, 506
# (1993)): (r/R limit, fraction of n_theta).
_PRUNING = ((0.25, 1 / 3), (0.8, 2 / 3))


@cache
def _atomic_grid(radial: int, n_theta: int) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Grid points and weights for integrating over all space, centred at the origin, for
    the radial scale R = 1 bohr (scale points by R and weights by R^3)."""
    i = np.arange(1, radial + 1)
    angle = i * pi / (radial + 1)
    x = np.cos(angle)
    r = (1 + x) / (1 - x)
    w_r = pi / (radial + 1) * np.sin(angle) * 2 / (1 - x) ** 2 * r ** 2
    points, weights = [], []
    for radius, weight in zip(r, w_r, strict=True):
        n = next((max(3, round(n_theta * f)) for limit, f in _PRUNING if radius < limit), n_theta)
        directions, w_angle = _sphere(n)
        points.append(radius * directions)
        weights.append(weight * w_angle)
    return np.concatenate(points), np.concatenate(weights)


_SSF_A = 0.64
# The cell function of each point uses its 24 nearest centres.
# Exact for molecules of up to 24 atoms. Against all centres, the largest Hirshfeld charge
# difference was 1.3e-6 e for n-dotriacontane (98 atoms), and the time 1.5 times that of 8
# centres; 8 centres gave 1.1e-4 e there and 6.5e-5 e for divinylbenzene.
_NEAREST = 24


def _cell_weights(points: NDArray[np.float64], centres: NDArray[np.float64],
                  owner: int, chunk: int = 8192) -> NDArray[np.float64]:
    """Stratmann-Scuseria-Frisch partition weight of ``owner`` at each point."""
    n = len(centres)
    result = np.ones(len(points))
    if n == 1:
        return result
    separation = np.linalg.norm(centres[:, None] - centres[None], axis=2)
    nearest_neighbour = float(np.min(np.delete(separation[owner], owner)))
    radius = np.linalg.norm(points - centres[owner], axis=1)
    todo = np.nonzero(radius >= 0.5 * (1 - _SSF_A) * nearest_neighbour)[0]
    k = min(_NEAREST, n)
    eye = np.eye(k, dtype=bool)
    for start in range(0, len(todo), chunk):
        index = todo[start:start + chunk]
        distance = np.linalg.norm(points[index, None, :] - centres[None], axis=2)
        near = (np.argpartition(distance, k - 1, axis=1)[:, :k] if k < n
                else np.broadcast_to(np.arange(n), distance.shape))
        d = np.take_along_axis(distance, near, axis=1)
        pair = np.where(eye, 1.0, separation[near[:, :, None], near[:, None, :]])
        mu = (d[:, :, None] - d[:, None, :]) / pair
        z2 = (mu / _SSF_A) ** 2
        g = mu / _SSF_A * (35 - z2 * (35 - z2 * (21 - 5 * z2))) / 16
        g = np.where(mu <= -_SSF_A, -1.0, np.where(mu >= _SSF_A, 1.0, g))
        cells = np.where(eye, 1.0, 0.5 * (1 - g)).prod(axis=2)
        mine = near == owner
        result[index] = (cells * mine).sum(axis=1) / cells.sum(axis=1)
    return result


def _radial_scale(z: int) -> float:
    radius = _CM5_RADII[min(z, len(_CM5_RADII)) - 1] / BOHR_ANGSTROM
    return radius if z == 1 else 0.5 * radius


@dataclass(frozen=True)
class Hirshfeld:
    charges: tuple[float, ...]
    spin: tuple[float, ...] | None       # Hirshfeld spin populations (open shell)
    electrons: float                     # integrated electron count (accuracy check)
    grid: str
    points: int


# Densities at points: total density and, for open shells, the spin density.
DensityFunction = Callable[[NDArray[np.float64]], tuple[NDArray[np.float64],
                                                         NDArray[np.float64] | None]]


# Values of k functions at points: shape (k, n_points).
ValuesFunction = Callable[[NDArray[np.float64]], NDArray[np.float64]]


def hirshfeld_integrals(atomic_numbers: tuple[int, ...], centres: NDArray[np.float64],
                        values: ValuesFunction, grid: str = "standard", chunk: int = 20_000,
                        tables: FreeAtoms | None = None) -> tuple[NDArray[np.float64], int]:
    """Hirshfeld-shared integrals of k functions, shape (n_atoms, k); their sum over atoms is
    the integral over all space. Also the number of grid points used."""
    if grid not in GRIDS:
        raise ValueError("Unknown Hirshfeld grid")
    unit_points, unit_weights = _atomic_grid(*GRIDS[grid])
    shares: NDArray[np.float64] | None = None
    used = 0
    for owner, (z_owner, centre) in enumerate(zip(atomic_numbers, centres, strict=True)):
        scale = _radial_scale(z_owner)
        points = unit_points * scale + centre
        weights = unit_weights * scale ** 3 * _cell_weights(points, centres, owner)
        keep = weights > 1e-15
        points, weights = points[keep], weights[keep]
        for start in range(0, len(points), chunk):
            p, w = points[start:start + chunk], weights[start:start + chunk]
            free = np.array([free_atom_density(z, np.linalg.norm(p - c, axis=1), tables)
                             for z, c in zip(atomic_numbers, centres, strict=True)])
            promolecule = free.sum(axis=0)
            inside = promolecule > 0
            if not inside.any():
                continue
            p, w, share = p[inside], w[inside], free[:, inside] / promolecule[inside]
            used += len(p)
            part = share @ (w * values(p)).T
            shares = part if shares is None else shares + part
    if shares is None:
        raise ValueError("No grid points inside the promolecule")
    return shares, used


def partition(atomic_numbers: tuple[int, ...], centres: NDArray[np.float64],
              density: DensityFunction, grid: str = "standard", chunk: int = 20_000,
              tables: FreeAtoms | None = None
              ) -> tuple[NDArray[np.float64], NDArray[np.float64] | None, float, int]:
    """Hirshfeld populations (and spin populations) of any density; also the integrated
    electron count and the number of grid points used."""
    open_shell = False

    def values(points: NDArray[np.float64]) -> NDArray[np.float64]:
        nonlocal open_shell
        rho, spin = density(points)
        open_shell = spin is not None
        return np.vstack([rho, rho if spin is None else spin])

    shares, used = hirshfeld_integrals(atomic_numbers, centres, values, grid, chunk, tables)
    return (shares[:, 0], shares[:, 1] if open_shell else None, float(shares[:, 0].sum()),
            used)


def hirshfeld(wfn: Wavefunction, grid: str = "standard",
              free_atoms: FreeAtoms | None = None) -> Hirshfeld:
    if any(abs(q - z) > 1e-9 for q, z in zip(wfn.nuclear_charges, wfn.atomic_numbers,
                                              strict=True)):
        raise ValueError("Hirshfeld charges need an all-electron wavefunction; this one uses "
                         "effective core potentials")
    alpha, beta = wfn.spin_densities()
    total, spin_matrix = alpha + beta, alpha - beta
    open_shell = wfn.electrons[0] != wfn.electrons[1] or not wfn.restricted

    def density(points: NDArray[np.float64]) -> tuple[NDArray[np.float64],
                                                       NDArray[np.float64] | None]:
        phi = basis_values(wfn, points)
        rho = np.sum(phi * (total @ phi), axis=0)
        return rho, np.sum(phi * (spin_matrix @ phi), axis=0) if open_shell else None

    if free_atoms is not None:
        missing = sorted(set(wfn.atomic_numbers) - set(free_atoms))
        if missing:
            raise ValueError("No atomic file for " + ", ".join(_name(z) for z in missing))
    populations, spins, counted, used = partition(
        wfn.atomic_numbers, np.array(wfn.coordinates_bohr), density, grid, tables=free_atoms)
    charges = tuple(float(z - p) for z, p in zip(wfn.nuclear_charges, populations, strict=True))
    return Hirshfeld(charges, None if spins is None else tuple(float(s) for s in spins),
                     counted, grid, used)


# --- Free atoms from the user's own atomic calculations ---------------------------


def _name(z: int) -> str:
    return SYMBOLS[z - 1] if 1 <= z <= len(SYMBOLS) else f"element {z}"


def _table_weights() -> NDArray[np.float64]:
    """Quadrature weights of the table radii for integrals over r (Gauss-Chebyshev of the
    second kind on x, with r = (1 + x) / (1 - x))."""
    n = _TABLE_POINTS
    theta = np.arange(n, 0, -1) * pi / (n + 1)
    x = np.cos(theta)
    return np.asarray(pi / (n + 1) * np.sin(theta) ** 2 / np.sqrt(1 - x ** 2) * 2 / (1 - x) ** 2)


def free_atom_table(atom: Wavefunction) -> tuple[int, NDArray[np.float64]]:
    """The spherically averaged density of one neutral, all-electron atom on the table radii,
    as Multiwfn uses an atom's own wavefunction for its promolecule (Multiwfn manual 3.7.3).
    The angular average uses a 20 x 40 Gauss-Legendre product grid, exact for the angular
    polynomials of basis functions up to l = 9."""
    if len(atom.atomic_numbers) != 1:
        raise ValueError(f"An atomic file must hold one atom; this one has "
                         f"{len(atom.atomic_numbers)}")
    z = atom.atomic_numbers[0]
    if abs(atom.nuclear_charges[0] - z) > 1e-9:
        raise ValueError(f"The {_name(z)} atom uses an effective core potential; free "
                         "atoms must be all-electron")
    if sum(atom.electrons) != z:
        raise ValueError(f"The {_name(z)} atom has charge {z - sum(atom.electrons)}; "
                         "Hirshfeld free atoms are neutral")
    directions, weights = _sphere(20)
    alpha, beta = atom.spin_densities()
    total = alpha + beta
    centre = np.array(atom.coordinates_bohr[0])
    radii = _table_radii()
    values = np.empty(len(radii))
    for k, r in enumerate(radii):
        phi = basis_values(atom, directions * r + centre)
        values[k] = float(weights @ np.sum(phi * (total @ phi), axis=0)) / (4 * pi)
    values = np.maximum(values, 0.0)
    electrons = float(np.sum(_table_weights() * 4 * pi * radii ** 2 * values))
    if abs(electrons - z) > 1e-3 * z:
        raise ValueError(f"The {_name(z)} atom’s density integrates to {electrons:.4f} "
                         f"electrons instead of {z}")
    return z, values


def free_atom_tables(atoms: Sequence[Wavefunction]) -> dict[int, NDArray[np.float64]]:
    """One table per element; two files for the same element are refused."""
    tables: dict[int, NDArray[np.float64]] = {}
    for atom in atoms:
        z, values = free_atom_table(atom)
        if z in tables:
            raise ValueError(f"Two atomic files for {_name(z)}")
        tables[z] = values
    return tables


def molecule_and_free_atoms(files: Sequence[tuple[str, Wavefunction]]
                            ) -> tuple[str, Wavefunction, dict[int, NDArray[np.float64]] | None,
                                       list[str]]:
    """Of several wavefunction files, the one with more than one atom is the molecule and
    every single-atom file is a free atom; returns the molecule's name, its wavefunction, the
    free-atom tables (None for one file) and a note per atom file."""
    if len(files) == 1:
        return files[0][0], files[0][1], None, []
    molecules = [(name, wfn) for name, wfn in files if len(wfn.atomic_numbers) > 1]
    if len(molecules) != 1:
        raise ValueError("Give one molecular wavefunction file and, for your own free atoms, "
                         f"one single-atom file per element (found {len(molecules)} files "
                         "with more than one atom)")
    atoms = [(name, wfn) for name, wfn in files if len(wfn.atomic_numbers) == 1]
    tables: dict[int, NDArray[np.float64]] = {}
    notes = []
    for name, atom in atoms:
        try:
            z, values = free_atom_table(atom)
        except ValueError as error:
            raise ValueError(f"{name}: {error}") from None
        if z in tables:
            raise ValueError(f"Two atomic files for {_name(z)}")
        tables[z] = values
        label = f"{atom.method}/{atom.basis_name}" if atom.method else atom.source
        notes.append(f"{_name(z)} from {name} ({label}, multiplicity {atom.multiplicity})")
    return molecules[0][0], molecules[0][1], tables, notes


# --- CM5 --------------------------------------------------------------------------------

CM5_ALPHA = 2.474   # per angstrom
# D_Z parameters (e), CM5PAC extended set; elements not listed have D_Z = 0.
_CM5_D = {
    1: 0.0056, 2: -0.1543, 4: 0.0333, 5: -0.1030, 6: -0.0446, 7: -0.1072, 8: -0.0802,
    9: -0.0629, 10: -0.1088, 11: 0.0184, 13: -0.0726, 14: -0.0790, 15: -0.0756,
    16: -0.0565, 17: -0.0444, 18: -0.0767, 19: 0.0130, 31: -0.0512, 32: -0.0557,
    33: -0.0533, 34: -0.0399, 35: -0.0313, 36: -0.0541, 37: 0.0092, 49: -0.0361,
    50: -0.0393, 51: -0.0376, 52: -0.0281, 53: -0.0220, 54: -0.0381, 55: 0.0065,
    81: -0.0255, 82: -0.0277, 83: -0.0265, 84: -0.0198, 85: -0.0155, 86: -0.0269,
    87: 0.0046,
}
# Pair parameters T(Z, Z') of the paper; T(Z', Z) = -T(Z, Z').
_CM5_PAIRS = {(1, 6): 0.0502, (1, 7): 0.1747, (1, 8): 0.1671, (6, 7): 0.0556,
              (6, 8): 0.0234, (7, 8): -0.0346}
# Covalent radii (angstrom), H to Pu, CRC Handbook 91st edition as used by CM5PAC.
_CM5_RADII = (
    0.32, 0.37, 1.30, 0.99, 0.84, 0.75, 0.71, 0.64, 0.60, 0.62, 1.60, 1.40, 1.24, 1.14,
    1.09, 1.04, 1.00, 1.01, 2.00, 1.74, 1.59, 1.48, 1.44, 1.30, 1.29, 1.24, 1.18, 1.17,
    1.22, 1.20, 1.23, 1.20, 1.20, 1.18, 1.17, 1.24, 2.15, 1.90, 1.78, 1.64, 1.56, 1.46,
    1.38, 1.36, 1.34, 1.30, 1.36, 1.40, 1.42, 1.40, 1.40, 1.37, 1.32, 1.36, 2.38, 2.06,
    1.94, 1.84, 1.90, 1.73, 1.86, 1.85, 1.83, 1.82, 1.81, 1.80, 1.79, 1.77, 1.77, 1.78,
    1.74, 1.64, 1.58, 1.50, 1.41, 1.36, 1.32, 1.30, 1.64, 1.88, 1.48, 1.45, 1.50, 1.42,
    1.47, 1.46, 2.42, 2.11, 2.01, 1.90, 1.84, 1.83, 1.80, 1.80,
)


def _cm5_t(a: int, b: int) -> float:
    if (a, b) in _CM5_PAIRS:
        return _CM5_PAIRS[(a, b)]
    if (b, a) in _CM5_PAIRS:
        return -_CM5_PAIRS[(b, a)]
    return _CM5_D.get(a, 0.0) - _CM5_D.get(b, 0.0)


def cm5(atomic_numbers: tuple[int, ...], coordinates_bohr: tuple[tuple[float, float, float], ...],
        hirshfeld_charges: tuple[float, ...], scale: float = 1.0) -> tuple[float, ...]:
    """CM5 charges from Hirshfeld charges; ``scale`` 1.2 gives the 1.2*CM5 charges."""
    if any(not 1 <= z <= len(_CM5_RADII) for z in atomic_numbers):
        raise ValueError("CM5 radii are tabulated for H to Pu only")
    xyz = np.array(coordinates_bohr) * BOHR_ANGSTROM
    result = []
    for k, (zk, qk) in enumerate(zip(atomic_numbers, hirshfeld_charges, strict=True)):
        correction = 0.0
        for j, zj in enumerate(atomic_numbers):
            if j == k:
                continue
            r = float(np.linalg.norm(xyz[k] - xyz[j]))
            correction += _cm5_t(zk, zj) * exp(
                -CM5_ALPHA * (r - _CM5_RADII[zk - 1] - _CM5_RADII[zj - 1]))
        result.append(float(scale * (qk + correction)))
    return tuple(result)
