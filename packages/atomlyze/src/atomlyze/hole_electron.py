"""Hole-electron analysis of excited states.

Hole and electron densities (Multiwfn manual, "Analyze and visualize hole-electron
distribution"; generalised local and cross terms with de-excitations subtracted):
rho_hole = sum_ij H_ij phi_i phi_j, H = x x^T - y y^T over occupied orbitals, and
rho_ele = sum_ab E_ab phi_a phi_b, E = x^T x - y^T y over virtual orbitals. Both integrate to
N = sum(x^2 - y^2), the captured norm of the printed amplitudes. For an unrestricted reference
the alpha and beta matrices are built from their own orbitals and added.

Centroids and root-mean-square extents come from analytic moment integrals divided by N.
D = |R_ele - R_hole|; H = (sigma_hole + sigma_ele)/2; H_CT = |H_vec . D/|D||; t = D - H_CT;
Delta sigma = sigma_ele - sigma_hole (Z. Liu, T. Lu, Q. Chen, Carbon 165, 461 (2020)).
Sr = integral sqrt(rho_hole+ rho_ele+) / sqrt(N_hole N_ele) and the atom contributions
(Hirshfeld weights) are integrated on the molecular grid of the atomic-charges tool.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .excitation_amplitudes import ExcitationAmplitudes, ExcitedState
from .gaussian_output import HARTREE_EV
from .hirshfeld import hirshfeld_integrals
from .wavefunction import (
    BOHR_ANGSTROM,
    ORTHONORMALITY_TOLERANCE,
    Grid,
    Wavefunction,
    basis_values,
    grid_chunks,
    moment_matrices,
)

# Printed orbital energies have five (Gaussian, hartree) or six (ORCA) decimals.
ENERGY_MATCH_EH = 5e-5
LOW_NORM = 0.95
NORM_RANGE = (0.5, 1.05)
CT_DIRECTION_MIN_ANGSTROM = 1e-4
DEFAULT_ISOVALUE = 0.002


@dataclass(frozen=True)
class Pair:
    occupied: int        # 0-based within its spin set
    virtual: int         # 0-based within its spin set
    weight: float        # x^2 (excitation) or -y^2 (de-excitation)
    spin: str = "restricted"


@dataclass(frozen=True)
class StateAnalysis:
    number: int
    multiplicity: int | None
    label: str
    energy_ev: float
    oscillator_strength: float | None
    norm: float
    hole_centroid: tuple[float, float, float]        # angstrom
    electron_centroid: tuple[float, float, float]
    d_vector: tuple[float, float, float]
    d_index: float
    sigma_hole: tuple[float, float, float]
    sigma_electron: tuple[float, float, float]
    sigma_hole_total: float
    sigma_electron_total: float
    h_index: float
    h_ct: float | None
    t_index: float | None
    delta_sigma: float
    sr: float
    hole_integral: float          # grid integral, accuracy check against norm
    electron_integral: float
    negative_hole: float          # grid integral of the negative part of rho_hole
    negative_electron: float
    hole_contributions: tuple[float, ...]       # percent per atom
    electron_contributions: tuple[float, ...]
    recomputed_strength: float | None           # f from the printed amplitudes
    pairs: tuple[Pair, ...]                     # largest first
    spin_squared: float | None = None


@dataclass(frozen=True)
class HoleElectron:
    states: tuple[StateAnalysis, ...]
    orthonormality: float
    energy_check: str             # how the files were matched, for notes
    grid: str
    points: int


@dataclass(frozen=True)
class _Channel:
    spin: str                         # "restricted", "alpha" or "beta"
    coefficients: NDArray[np.float64]  # (n_mo, n_basis)
    occupied: int
    energies: tuple[float, ...]       # hartree


def _channels(wfn: Wavefunction, amplitudes: ExcitationAmplitudes) -> list[_Channel]:
    """The orbital sets the amplitudes refer to; refuse a reference of the wrong kind."""
    na, nb = wfn.electrons
    if not amplitudes.unrestricted:
        if not wfn.restricted or na != nb:
            raise ValueError("These amplitudes are for a closed-shell reference; the "
                             "wavefunction is open-shell or unrestricted")
        return [_Channel("restricted", wfn.alpha_coefficients, na, wfn.alpha_energies)]
    if wfn.beta_coefficients is None or wfn.beta_energies is None:
        raise ValueError("These amplitudes are for an unrestricted reference; the wavefunction "
                         "has no separate beta orbitals")
    return [_Channel("alpha", wfn.alpha_coefficients, na, wfn.alpha_energies),
            _Channel("beta", wfn.beta_coefficients, nb, wfn.beta_energies)]


def _spin_word(spin: str) -> str:
    return {"alpha": "α ", "beta": "β "}.get(spin, "")


def check_pair(wfn: Wavefunction, amplitudes: ExcitationAmplitudes,
               printed_energies_ev: Mapping[str, list[float]] | None,
               printed_occupied: Mapping[str, int] | None) -> str:
    """Refuse an output that does not belong to the wavefunction; describe the check made.
    Printed energies and occupied counts are keyed by channel ("restricted", "alpha", "beta")."""
    channels = {c.spin: c for c in _channels(wfn, amplitudes)}
    for state in amplitudes.states:
        for a in (*state.excitations, *state.deexcitations):
            channel = channels.get(a.spin)
            n_mo = len(channel.energies) if channel else 0
            if channel is None or not (a.occupied < channel.occupied <= a.virtual < n_mo):
                occupied = channel.occupied if channel else 0
                raise ValueError(
                    f"State {state.number} (line {state.line}) uses {_spin_word(a.spin)}orbitals "
                    f"{a.occupied + 1} → {a.virtual + 1}, outside this wavefunction’s {occupied} "
                    f"occupied and {n_mo - occupied} virtual orbitals; the files do not match")
    for spin, channel in channels.items():
        count = (printed_occupied or {}).get(spin)
        if count is not None and count != channel.occupied:
            raise ValueError(f"The output has {count} occupied {_spin_word(spin)}orbitals and the "
                             f"wavefunction {channel.occupied}; the files do not match")
    counted = all((printed_occupied or {}).get(spin) is not None for spin in channels)
    compared, worst = 0, 0.0
    for spin, channel in channels.items():
        energies = (printed_energies_ev or {}).get(spin)
        if not energies:
            continue
        if len(energies) > len(channel.energies):
            raise ValueError("The output lists more orbitals than the wavefunction; the files "
                             "do not match")
        printed = np.array(energies) / HARTREE_EV
        deviation = float(np.abs(printed - np.array(channel.energies[:len(printed)])).max())
        if deviation > ENERGY_MATCH_EH:
            what = ("Orbital energies" if spin == "restricted"
                    else f"{_spin_word(spin)}orbital energies")
            raise ValueError(f"{what} differ by up to "
                             f"{deviation:.2e} Eh between the output and the wavefunction; the "
                             "files are not from the same calculation")
        compared, worst = compared + len(energies), max(worst, deviation)
    if not compared:
        # Say only what was compared.
        if counted:
            return ("orbital numbers and the occupied count checked; the output prints no "
                    "orbital energies to compare")
        return ("only the orbital numbers were checked against this wavefunction; without the "
                "output of the same run, occupied counts and orbital energies were not compared. "
                "Use the wavefunction and amplitudes from the same calculation")
    if len(channels) > 1 and not all((printed_energies_ev or {}).get(s) for s in channels):
        raise ValueError("The output prints orbital energies for only one spin; the files "
                         "cannot be matched")
    return (f"{compared} printed orbital energies agree with the wavefunction within "
            f"{worst:.1e} Eh")


def _matrices(state: ExcitedState, channel: _Channel
              ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64],
                         NDArray[np.float64]]:
    """x and y (occupied x virtual) of one channel and its hole and electron MO matrices."""
    occupied, n_mo = channel.occupied, len(channel.coefficients)
    x = np.zeros((occupied, n_mo - occupied))
    y = np.zeros_like(x)
    for target, amplitudes in ((x, state.excitations), (y, state.deexcitations)):
        for a in amplitudes:
            if a.spin == channel.spin:
                target[a.occupied, a.virtual - occupied] += a.value
    return x, y, x @ x.T - y @ y.T, x.T @ x - y.T @ y


def _active(matrix: NDArray[np.float64]) -> NDArray[np.int_]:
    return np.nonzero(np.abs(matrix).sum(axis=0) > 0)[0]


def _rho(psi: NDArray[np.float64], matrix: NDArray[np.float64]) -> NDArray[np.float64]:
    """sum_ij matrix_ij psi_i(r) psi_j(r) at every point (psi: orbitals x points)."""
    return np.asarray(np.sum(psi * (matrix @ psi), axis=0))


@dataclass(frozen=True)
class _Densities:
    """Active-orbital form of one state's hole and electron in every channel, for grids."""
    parts: tuple[tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64],
                       NDArray[np.float64]], ...]   # (c_hole, H, c_ele, E) per channel

    @classmethod
    def build(cls, matrices: list[tuple[_Channel, NDArray[np.float64], NDArray[np.float64]]]
              ) -> _Densities:
        parts = []
        for channel, hole, electron in matrices:
            occ, vir = _active(hole), _active(electron)
            c_occ = channel.coefficients[:channel.occupied]
            c_vir = channel.coefficients[channel.occupied:]
            parts.append((c_occ[occ], hole[np.ix_(occ, occ)], c_vir[vir],
                          electron[np.ix_(vir, vir)]))
        return cls(tuple(parts))

    def at(self, phi: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """rho_hole and rho_ele from basis-function values phi (n_basis x points)."""
        rho_h = np.zeros(phi.shape[1])
        rho_e = np.zeros(phi.shape[1])
        for c_hole, h, c_ele, e in self.parts:
            rho_h += _rho(c_hole @ phi, h)
            rho_e += _rho(c_ele @ phi, e)
        return rho_h, rho_e


def analyse(wfn: Wavefunction, amplitudes: ExcitationAmplitudes, energy_check: str,
            grid: str = "standard") -> HoleElectron:
    channels = _channels(wfn, amplitudes)
    s, m, q = moment_matrices(wfn)
    orthonormality = max(float(np.abs(c.coefficients @ s @ c.coefficients.T
                                      - np.eye(len(c.coefficients))).max()) for c in channels)
    if orthonormality > ORTHONORMALITY_TOLERANCE:
        raise ValueError(f"basis check failed (orbital orthonormality error {orthonormality:.1e})")
    dipoles = [np.array([c.coefficients[:c.occupied] @ m[k] @ c.coefficients[c.occupied:].T
                         for k in range(3)]) for c in channels]
    # Closed shell: spatial amplitudes of a spin-adapted state carry sqrt(2) in the dipole.
    dipole_factor = 1.0 if amplitudes.unrestricted else np.sqrt(2)
    prepared = []
    for state in amplitudes.states:
        norm = state.norm
        if not NORM_RANGE[0] < norm < NORM_RANGE[1]:
            raise ValueError(f"State {state.number} (line {state.line}): the printed amplitudes "
                             f"have norm {norm:.3f}, not the expected normalization")
        per_channel = [(c, *_matrices(state, c)) for c in channels]
        p_hole = sum(c.coefficients[:c.occupied].T @ h @ c.coefficients[:c.occupied]
                     for c, _, _, h, _ in per_channel)
        p_ele = sum(c.coefficients[c.occupied:].T @ e @ c.coefficients[c.occupied:]
                    for c, _, _, _, e in per_channel)
        mu = dipole_factor * sum(np.einsum("kia,ia->k", d, x + y)
                                 for d, (_, x, y, _, _) in zip(dipoles, per_channel, strict=True))
        densities = _Densities.build([(c, h, e) for c, _, _, h, e in per_channel])
        prepared.append((state, np.asarray(p_hole), np.asarray(p_ele), np.asarray(mu), densities))

    # One pass over the grid for every state: rho_hole, rho_ele, sqrt(rho+ rho+), negatives.
    def values(points: NDArray[np.float64]) -> NDArray[np.float64]:
        phi = basis_values(wfn, points)
        rows = []
        for *_, densities in prepared:
            rho_h, rho_e = densities.at(phi)
            rows += [rho_h, rho_e, np.sqrt(np.maximum(rho_h, 0) * np.maximum(rho_e, 0)),
                     np.minimum(rho_h, 0), np.minimum(rho_e, 0)]
        return np.vstack(rows)

    centres = np.array(wfn.coordinates_bohr)
    shares, used = hirshfeld_integrals(wfn.atomic_numbers, centres, values, grid)
    totals = shares.sum(axis=0)
    results = []
    for k, (state, p_hole, p_ele, mu, _) in enumerate(prepared):
        moments = []
        for density in (p_hole, p_ele):
            n = float(np.sum(density * s))
            first = np.array([np.sum(density * m[i]) for i in range(3)]) / n
            second = np.array([np.sum(density * q[i]) for i in range(3)]) / n
            moments.append((first, np.sqrt(np.maximum(second - first ** 2, 0.0))))
        (r_h, sig_h), (r_e, sig_e) = moments
        d_vec = (r_e - r_h) * BOHR_ANGSTROM
        sig_h, sig_e = sig_h * BOHR_ANGSTROM, sig_e * BOHR_ANGSTROM
        d = float(np.linalg.norm(d_vec))
        h_vec = (sig_h + sig_e) / 2
        h_ct = float(abs(h_vec @ d_vec) / d) if d >= CT_DIRECTION_MIN_ANGSTROM else None
        integrals = totals[5 * k:5 * k + 5]
        norm = state.norm
        # A closed-shell triplet has no transition dipole; unrestricted states are spin-mixed.
        strength = (None if state.multiplicity == 3
                    else float(2 / 3 * state.energy_ev / HARTREE_EV * mu @ mu))
        pairs = sorted([Pair(a.occupied, a.virtual, a.value ** 2, a.spin)
                        for a in state.excitations]
                       + [Pair(a.occupied, a.virtual, -a.value ** 2, a.spin)
                          for a in state.deexcitations], key=lambda pair: -abs(pair.weight))
        results.append(StateAnalysis(
            state.number, state.multiplicity, state.label, state.energy_ev,
            state.oscillator_strength, norm,
            _triple(r_h * BOHR_ANGSTROM), _triple(r_e * BOHR_ANGSTROM), _triple(d_vec), d,
            _triple(sig_h), _triple(sig_e), float(np.linalg.norm(sig_h)),
            float(np.linalg.norm(sig_e)),
            float((np.linalg.norm(sig_h) + np.linalg.norm(sig_e)) / 2), h_ct,
            None if h_ct is None else d - h_ct,
            float(np.linalg.norm(sig_e) - np.linalg.norm(sig_h)),
            float(integrals[2] / norm), float(integrals[0]), float(integrals[1]),
            float(integrals[3]), float(integrals[4]),
            tuple(float(v) for v in 100 * shares[:, 5 * k] / norm),
            tuple(float(v) for v in 100 * shares[:, 5 * k + 1] / norm), strength, tuple(pairs),
            state.spin_squared))
    return HoleElectron(tuple(results), orthonormality, energy_check, grid, used)


def _triple(v: NDArray[np.float64]) -> tuple[float, float, float]:
    return float(v[0]), float(v[1]), float(v[2])


def densities_on_grid(wfn: Wavefunction, amplitudes: ExcitationAmplitudes, state: ExcitedState,
                      grid: Grid, chunk: int = 20_000
                      ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """rho_hole and rho_ele (a.u.) on a cube grid, z fastest then y then x (cube order)."""
    densities = _Densities.build([(c, h, e) for c in _channels(wfn, amplitudes)
                                  for _, _, h, e in [_matrices(state, c)]])
    rho_h, rho_e = np.empty(grid.size), np.empty(grid.size)
    for block, points in grid_chunks(grid, chunk):
        rho_h[block], rho_e[block] = densities.at(basis_values(wfn, points))
    return rho_h, rho_e


# --- Natural transition orbitals ---------------------------------------------------------

@dataclass(frozen=True)
class NTOPair:
    weight: float                       # sigma^2 of the excitation amplitudes X
    spin: str                           # "restricted", "alpha" or "beta"
    hole: NDArray[np.float64]           # AO coefficients of the occupied (hole) NTO
    particle: NDArray[np.float64]       # AO coefficients of the virtual (particle) NTO


def natural_transition_orbitals(wfn: Wavefunction, amplitudes: ExcitationAmplitudes,
                                state: ExcitedState) -> list[NTOPair]:
    """NTO pairs of one state, most important first (R. L. Martin, J. Chem. Phys. 118, 4775
    (2003)): the singular value decomposition X = U diag(s) V^T of the excitation amplitudes
    in each spin channel; the weights are s^2, the hole NTOs U^T C_occ and the particle NTOs
    V^T C_vir. Like Multiwfn, only X enters (for TDDFT the de-excitations Y are small);
    the weights sum to sum(x^2), which is 1 for normalised TDA amplitudes."""
    pairs = []
    for channel in _channels(wfn, amplitudes):
        x, _, _, _ = _matrices(state, channel)
        u, s, vt = np.linalg.svd(x, full_matrices=False)
        occupied = channel.coefficients[:channel.occupied]
        virtual = channel.coefficients[channel.occupied:]
        for k in range(len(s)):
            if s[k] ** 2 > 1e-8:
                pairs.append(NTOPair(float(s[k] ** 2), channel.spin, u[:, k] @ occupied,
                                     vt[k] @ virtual))
    return sorted(pairs, key=lambda p: -p.weight)
