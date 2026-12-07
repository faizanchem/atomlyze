"""Mulliken populations and Mayer bond orders from an SCF wavefunction.

- Mulliken: q_A = Z_A - sum_{mu in A} (P S)_mumu, with Z_A the effective nuclear charge
  (valence charge when an ECP is used); spin population sum_{mu in A} ((Pa - Pb) S)_mumu.
  R. S. Mulliken, J. Chem. Phys. 23, 1833 (1955).
- Mayer bond order: B_AB = 2 sum_{mu in A, nu in B} [(Pa S)_munu (Pa S)_numu
  + (Pb S)_munu (Pb S)_numu], which reduces to sum (P S)_munu (P S)_numu for closed shells.
  I. Mayer, Chem. Phys. Lett. 97, 270 (1983); I. Mayer, Int. J. Quantum Chem. 29, 73 (1986).
Identity used as a self-check: sum over all A, B (including A = B) equals 2N for an
idempotent SCF density.
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .wavefunction import Wavefunction, overlap_matrix


@dataclass(frozen=True)
class Populations:
    charges: tuple[float, ...]
    spin: tuple[float, ...] | None
    bond_orders: NDArray[np.float64]        # atoms x atoms, diagonal = 0
    identity_error: float                   # |sum_AB B_AB (incl. A = B) - 2N|
    lowdin: tuple[float, ...] = ()          # Löwdin charges
    lowdin_spin: tuple[float, ...] | None = None


def populations(wfn: Wavefunction, overlap: NDArray[np.float64] | None = None) -> Populations:
    s = overlap_matrix(wfn) if overlap is None else overlap
    pa, pb = wfn.spin_densities()
    atoms = wfn.basis_atoms()
    n_atoms = len(wfn.atomic_numbers)
    pas, pbs = pa @ s, pb @ s
    gross = np.bincount(atoms, weights=np.diag(pas + pbs), minlength=n_atoms)
    charges = tuple(float(z - g) for z, g in zip(wfn.nuclear_charges, gross, strict=True))
    spin = None
    # Restricted open-shell (ROHF/ROKS) files have one orbital set but
    # Na != Nb, so they carry a spin density as well.
    if not wfn.restricted or wfn.electrons[0] != wfn.electrons[1]:
        spin = tuple(float(v) for v in np.bincount(atoms, weights=np.diag(pas - pbs),
                                                   minlength=n_atoms))
    # Elementwise products (PS)_munu (PS)_numu summed over atom blocks.
    products = 2 * (pas * pas.T + pbs * pbs.T)
    projector = np.zeros((n_atoms, len(atoms)))
    projector[atoms, np.arange(len(atoms))] = 1.0
    full = projector @ products @ projector.T
    identity_error = float(abs(full.sum() - 2 * sum(wfn.electrons)))
    bonds = full.copy()
    np.fill_diagonal(bonds, 0.0)
    lowdin, lowdin_spin = _lowdin(wfn, s, pa, pb, atoms, n_atoms)
    return Populations(charges, spin, bonds, identity_error, lowdin, lowdin_spin)


def _lowdin(wfn: Wavefunction, s: NDArray[np.float64], pa: NDArray[np.float64],
            pb: NDArray[np.float64], atoms: NDArray[np.int_], n_atoms: int
            ) -> tuple[tuple[float, ...], tuple[float, ...] | None]:
    """Löwdin populations: the diagonal of S^1/2 P S^1/2 summed per atom
    (P.-O. Löwdin, J. Chem. Phys. 18, 365 (1950); A. Szabo, N. S. Ostlund, eq. 3.200)."""
    values, vectors = np.linalg.eigh(s)
    root = (vectors * np.sqrt(values)) @ vectors.T
    alpha = np.einsum("ij,jk,ki->i", root, pa, root)
    beta = np.einsum("ij,jk,ki->i", root, pb, root)
    gross = np.bincount(atoms, weights=alpha + beta, minlength=n_atoms)
    charges = tuple(float(z - g) for z, g in zip(wfn.nuclear_charges, gross, strict=True))
    closed = wfn.restricted and wfn.electrons[0] == wfn.electrons[1]
    spin = None if closed else tuple(
        float(v) for v in np.bincount(atoms, weights=alpha - beta, minlength=n_atoms))
    return charges, spin


def mulliken_compositions(wfn: Wavefunction, coefficients: NDArray[np.float64],
                          overlap: NDArray[np.float64] | None = None) -> NDArray[np.float64]:
    """Mulliken composition of each MO on each atom, shape (n_mo, n_atoms).

    Theta_iA = sum_{mu in A} C_mu,i (S C)_mu,i; each row sums to 1 for orthonormal MOs, so
    partial DOS over all atoms adds up to the total DOS (Multiwfn DOS module, Mulliken method).
    """
    s = overlap_matrix(wfn) if overlap is None else overlap
    per_function = coefficients * (coefficients @ s)          # (n_mo, n_basis)
    atoms = wfn.basis_atoms()
    projector = np.zeros((len(atoms), len(wfn.atomic_numbers)))
    projector[np.arange(len(atoms)), atoms] = 1.0
    return np.asarray(per_function @ projector)


def scpa_compositions(wfn: Wavefunction, coefficients: NDArray[np.float64]) -> NDArray[np.float64]:
    """SCPA composition (C. Ros, G. C. A. Schuit, Theor. Chim. Acta 4, 1 (1966)):
    Theta_iA = sum_{mu in A} C_mu,i^2 / sum_nu C_nu,i^2; never negative, rows sum to 1."""
    squares = coefficients ** 2
    atoms = wfn.basis_atoms()
    projector = np.zeros((len(atoms), len(wfn.atomic_numbers)))
    projector[np.arange(len(atoms)), atoms] = 1.0
    return np.asarray((squares @ projector) / squares.sum(axis=1, keepdims=True))
