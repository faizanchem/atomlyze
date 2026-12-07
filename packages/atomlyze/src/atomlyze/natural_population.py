"""Natural population analysis (natural atomic orbitals) and Wiberg bond indices.

Method of A. E. Reed, R. B. Weinstock and F. Weinhold, J. Chem. Phys. 83, 735 (1985),
reimplemented from the publication; NBO 7 output is used only as the reference to compare
against:

1. Pre-NAOs: for each atom and angular momentum l, the block of the density operator
   Gamma = S P S and of S over its functions is averaged over the 2l + 1 m-components, and
   Gamma c = w S c is solved; the eigenvectors (one set per m) are the pre-NAOs, the
   eigenvalues w their occupancies.
2. The natural minimal basis (NMB): in each block, as many of the most occupied pre-NAOs as
   the free atom's ground-state configuration has shells of that l; the rest are Rydberg.
3. Interatomic orthogonalization: Rydberg pre-NAOs are Gram-Schmidt orthogonalized to the
   NMB space and their natural character restored by re-diagonalizing each block; then the
   whole set is orthogonalized by occupancy-weighted symmetric orthogonalization,
   T = W (W S W)^(-1/2).
4. Restoration of natural character: in that orthonormal basis each atom/l block of the
   density is averaged over m and diagonalized again; the eigenvectors are the NAOs.

Natural populations are the NAO occupancies summed per atom (core, valence and Rydberg as
in NBO's summary); open shells use NAOs of the total density and give alpha and beta
populations in that basis. Wiberg bond indices are sums of squared NAO density-matrix
elements between atoms (per spin set for open shells, as NBO prints them).

Scope: all-electron wavefunctions with spherical (pure) d and f functions, elements H-Ar.
"""

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .wavefunction import Wavefunction

RYDBERG_WEIGHT_FLOOR = 1e-6     # keeps the weighted orthogonalization well defined


def _minimal(z: int) -> tuple[dict[int, int], dict[int, int]]:
    """(core, valence) shell counts per l for the natural minimal basis, H-Ar."""
    if z <= 2:
        return {}, {0: 1}
    if z <= 10:
        return {0: 1}, {0: 1, 1: 1}
    if z <= 18:
        return {0: 2, 1: 1}, {0: 1, 1: 1}
    raise ValueError("Natural population analysis is available for H to Ar")


@dataclass(frozen=True)
class NaturalPopulations:
    charges: tuple[float, ...]
    core: tuple[float, ...]
    valence: tuple[float, ...]
    rydberg: tuple[float, ...]
    spin: tuple[float, ...] | None          # alpha - beta natural populations
    wiberg: NDArray[np.float64]             # atoms x atoms (total, closed shell; alpha+beta
                                            # sum of per-spin indices for open shells)
    wiberg_alpha: NDArray[np.float64] | None
    wiberg_beta: NDArray[np.float64] | None


def _function_labels(wfn: Wavefunction) -> list[tuple[int, int, int, int]]:
    """(atom, l, shell number within atom and l, m index) of every basis function."""
    labels: list[tuple[int, int, int, int]] = []
    counter: dict[tuple[int, int], int] = {}
    for shell in wfn.shells:
        if shell.kind in (2, 3) or shell.kind > 3:
            raise ValueError("Natural population analysis needs spherical (pure) d and f "
                             "functions; this basis uses Cartesian ones")
        parts = [(0, 1), (1, 3)] if shell.kind == -1 else [(abs(shell.kind),
                                                               2 * abs(shell.kind) + 1)]
        for l_value, size in parts:
            k = counter.get((shell.atom, l_value), 0)
            counter[(shell.atom, l_value)] = k + 1
            labels.extend((shell.atom, l_value, k, m) for m in range(size))
    return labels


def _blocks(labels: list[tuple[int, int, int, int]]
            ) -> dict[tuple[int, int], dict[int, list[int]]]:
    """For each (atom, l): m -> function indices ordered by shell number."""
    blocks: dict[tuple[int, int], dict[int, list[tuple[int, int]]]] = {}
    for index, (atom, l_value, k, m) in enumerate(labels):
        blocks.setdefault((atom, l_value), {}).setdefault(m, []).append((k, index))
    return {key: {m: [i for _, i in sorted(v)] for m, v in ms.items()}
            for key, ms in blocks.items()}


def _symmetric_inverse_root(matrix: NDArray[np.float64]) -> NDArray[np.float64]:
    values, vectors = np.linalg.eigh(matrix)
    if values.min() <= 0:
        raise ValueError("Linearly dependent orbitals in the natural orbital construction")
    return np.asarray((vectors / np.sqrt(values)) @ vectors.T)


def _check_independent(vectors: NDArray[np.float64], s: NDArray[np.float64]) -> None:
    """Refuse a set whose overlap is (numerically) singular; occupancy weights may be tiny
    for nearly empty Rydberg orbitals, so the check is on the unweighted overlap."""
    values = np.linalg.eigvalsh(vectors.T @ s @ vectors)
    if values.min() <= 1e-10 * values.max():
        raise ValueError("Linearly dependent orbitals in the natural orbital construction "
                         "(near-linear dependence in the basis set)")


def _averaged_eigen(gamma: NDArray[np.float64], overlap: NDArray[np.float64] | None,
                    ms: dict[int, list[int]], columns: NDArray[np.float64]
                    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Block eigenvectors (as columns over the full basis, one per m and solution) and their
    occupancies, from m-averaged Gamma (and S) blocks over the given column vectors."""
    count = len(next(iter(ms.values())))
    g = np.zeros((count, count))
    s = np.zeros((count, count))
    for indices in ms.values():
        c = columns[:, indices]
        g += c.T @ gamma @ c
        s += c.T @ (np.eye(len(gamma)) if overlap is None else overlap) @ c
    g /= len(ms)
    s /= len(ms)
    root = _symmetric_inverse_root(s)
    w, v = np.linalg.eigh(root @ g @ root)
    order = np.argsort(-w)
    w, v = w[order], root @ v[:, order]
    vectors = []
    occupancies = []
    for j in range(count):
        for indices in ms.values():
            vectors.append(columns[:, indices] @ v[:, j])
            occupancies.append(w[j])
    return np.array(vectors).T, np.array(occupancies)


def natural_populations(wfn: Wavefunction, overlap: NDArray[np.float64]) -> NaturalPopulations:
    if any(abs(q - z) > 1e-9 for q, z in zip(wfn.nuclear_charges, wfn.atomic_numbers,
                                              strict=True)):
        raise ValueError("Natural population analysis here needs an all-electron "
                         "wavefunction; this one uses effective core potentials")
    minimal = [_minimal(z) for z in wfn.atomic_numbers]
    labels = _function_labels(wfn)
    blocks = _blocks(labels)
    n = len(labels)
    pa, pb = wfn.spin_densities()
    s = overlap
    gamma = s @ (pa + pb) @ s

    # 1-2. Pre-NAOs per (atom, l), split into core, valence (together the NMB) and Rydberg.
    sets: dict[str, list[NDArray[np.float64]]] = {"core": [], "valence": [], "rydberg": []}
    weights: dict[str, list[NDArray[np.float64]]] = {"core": [], "valence": [], "rydberg": []}
    owners: dict[str, list[tuple[int, int]]] = {"core": [], "valence": [], "rydberg": []}
    rydberg_blocks = []
    for (atom, l_value), ms in sorted(blocks.items()):
        vectors, occupancies = _averaged_eigen(gamma, s, ms, np.eye(n))
        core, valence = minimal[atom]
        nc = core.get(l_value, 0) * len(ms)
        nv = valence.get(l_value, 0) * len(ms)
        for kind, part in (("core", slice(0, nc)), ("valence", slice(nc, nc + nv)),
                           ("rydberg", slice(nc + nv, None))):
            if vectors[:, part].shape[1]:
                sets[kind].append(vectors[:, part])
                weights[kind].append(occupancies[part])
                owners[kind].extend([(atom, l_value)] * vectors[:, part].shape[1])
        if vectors.shape[1] > nc + nv:
            rydberg_blocks.append(((atom, l_value), vectors[:, nc + nv:]))

    def owso(vectors: NDArray[np.float64], w: NDArray[np.float64]) -> NDArray[np.float64]:
        _check_independent(vectors, s)
        weight = np.diag(w)
        return np.asarray(vectors @ weight
                          @ _symmetric_inverse_root(weight @ vectors.T @ s @ vectors @ weight))

    def project_out(vectors: NDArray[np.float64],
                    orthonormal: NDArray[np.float64]) -> NDArray[np.float64]:
        return vectors if not orthonormal.size else np.asarray(
            vectors - orthonormal @ (orthonormal.T @ s @ vectors))

    # 3. Interatomic orthogonalization, each step occupancy-weighted and symmetric (OWSO):
    #    cores; valence after projecting out the cores; Rydbergs after projecting out the
    #    NMB, with their natural character first restored block by block.
    core_o = (owso(np.hstack(sets["core"]), np.concatenate(weights["core"]))
              if sets["core"] else np.zeros((n, 0)))
    valence_o = owso(project_out(np.hstack(sets["valence"]), core_o),
                     np.concatenate(weights["valence"]))
    nmb_o = np.hstack([core_o, valence_o])
    if nmb_o.shape[1] > n:
        raise ValueError("The basis set is smaller than the natural minimal basis")
    restored, restored_weights, restored_owner = [], [], []
    for (atom, l_value), vectors in rydberg_blocks:
        projected = project_out(vectors, nmb_o)
        m_count = len(blocks[(atom, l_value)])
        groups = {m: list(range(m, projected.shape[1], m_count)) for m in range(m_count)}
        v, w = _averaged_eigen(gamma, s, groups, projected)
        restored.append(v)
        restored_weights.append(np.clip(w, RYDBERG_WEIGHT_FLOOR, None))
        restored_owner.extend([(atom, l_value)] * v.shape[1])
    rydberg_o = (owso(np.hstack(restored), np.concatenate(restored_weights))
                 if restored else np.zeros((n, 0)))
    orthonormal = np.hstack([nmb_o, rydberg_o])
    owner = owners["core"] + owners["valence"] + restored_owner
    kind_of = (["core"] * core_o.shape[1] + ["valence"] * valence_o.shape[1]
               + ["rydberg"] * rydberg_o.shape[1])

    # 4. Restoration of natural character: per (atom, l), m-averaged diagonalization of the
    #    density over all the block's orthonormal functions gives the NAOs; the most occupied
    #    are core, then valence (the NMB counts), the rest Rydberg, as in NBO's summary.
    gamma_o = orthonormal.T @ gamma @ orthonormal
    naos, nao_atom, nao_kind = [], [], []
    for key in sorted(blocks):
        m_count = len(blocks[key])
        columns = [i for i, o in enumerate(owner) if o == key]
        # Columns of one block keep the m order of their sources: core, valence, Rydberg
        # sets each list m fastest, so position j within each set has m = j % m_count.
        by_m: dict[int, list[int]] = {m: [] for m in range(m_count)}
        seen: dict[str, int] = {}
        for j, c in enumerate(columns):
            k = kind_of[c]
            by_m[seen.get(k, 0) % m_count].append(j)
            seen[k] = seen.get(k, 0) + 1
        v, _ = _averaged_eigen(gamma_o[np.ix_(columns, columns)], None, by_m,
                               np.eye(len(columns)))
        naos.append(orthonormal[:, columns] @ v)
        core, valence = minimal[key[0]]
        nc = core.get(key[1], 0) * m_count
        nv = valence.get(key[1], 0) * m_count
        nao_atom.extend([key[0]] * len(columns))
        nao_kind.extend(["core"] * nc + ["valence"] * nv
                        + ["rydberg"] * (len(columns) - nc - nv))
    c_nao = np.hstack(naos)                         # AO -> NAO coefficients
    atoms = np.array(nao_atom)
    kinds_array = np.array(nao_kind)
    n_atoms = len(wfn.atomic_numbers)

    def nao_density(density: NDArray[np.float64]) -> NDArray[np.float64]:
        return np.asarray(c_nao.T @ s @ density @ s @ c_nao)

    d_total = nao_density(pa + pb)
    occ = np.diag(d_total)
    split = {kind: np.bincount(atoms, weights=np.where(kinds_array == kind, occ, 0.0),
                               minlength=n_atoms) for kind in ("core", "valence", "rydberg")}
    total = split["core"] + split["valence"] + split["rydberg"]
    charges = tuple(float(z - p) for z, p in zip(wfn.atomic_numbers, total, strict=True))
    core_p, valence_p, rydberg_p = (tuple(float(v) for v in split[k])
                                    for k in ("core", "valence", "rydberg"))

    def wiberg(density: NDArray[np.float64]) -> NDArray[np.float64]:
        result = np.zeros((n_atoms, n_atoms))
        np.add.at(result, (atoms[:, None], atoms[None, :]), density ** 2)
        np.fill_diagonal(result, 0.0)
        return result

    if not wfn.restricted or wfn.electrons[0] != wfn.electrons[1]:
        da, db = nao_density(pa), nao_density(pb)
        spin = tuple(float(v) for v in np.bincount(atoms, weights=np.diag(da) - np.diag(db),
                                                   minlength=n_atoms))
        # Per spin set as NBO prints it, 2 sum (D^sigma_ab)^2; the total is their sum, which
        # equals the closed-shell sum (D_ab)^2 when alpha and beta densities coincide.
        wa, wb = 2 * wiberg(da), 2 * wiberg(db)
        return NaturalPopulations(charges, core_p, valence_p, rydberg_p, spin, wa + wb, wa, wb)
    return NaturalPopulations(charges, core_p, valence_p, rydberg_p, None, wiberg(d_total),
                              None, None)
