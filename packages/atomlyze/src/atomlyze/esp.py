"""Electrostatic potential of a wavefunction and ESP-fitted atomic charges (CHELPG, MK).

The potential at a point C is V(C) = sum_A Z_A/|C - R_A| - sum_{mu nu} P_{mu nu} <mu|1/|r-C||nu>,
with the electronic integrals by the McMurchie-Davidson Hermite expansion (Helgaker, Jorgensen,
Olsen, Molecular Electronic-Structure Theory, 9.9): for primitives a, b with p = a + b and
centre P, <a|1/r_C|b> = 2 pi/p K_AB sum_tuv E^x_t E^y_u E^z_v R_tuv(p, P - C), where R comes
from the Boys function F_n(p |PC|^2). The density is contracted into Hermite coefficients
first, so each primitive pair costs one R evaluation over all points.

Charges q minimise sum_i [V(r_i) - sum_A q_A/|r_i - R_A|]^2 with sum_A q_A equal to the
molecular charge (Lagrange multiplier). Fitting points:

- CHELPG (Breneman and Wiberg, J. Comput. Chem. 11, 361 (1990)): a cubic grid of 0.3 A spacing
  in a box 2.8 A beyond the nuclei; points inside any atom's radius, or farther than 2.8 A from
  every nucleus, are dropped. Radii: H, He 1.45; Li-C 1.5; N-Ne 1.7; Na-Ar 2.0 A.
- MK (Singh and Kollman, J. Comput. Chem. 5, 129 (1984); Besler, Merz and Kollman, J. Comput.
  Chem. 11, 431 (1990)): points on spheres of 1.4, 1.6, 1.8 and 2.0 times each atom's radius,
  6 per A^2, placed on latitude circles; points within 1.4 radii of another atom are dropped.
  Radii as Gaussian's MK code for H-Ne and P-Cl, with Na-Si 1.57, 1.65, 1.65, 1.80 A.

Both are the definitions Multiwfn uses by default. Elements without a scheme radius (beyond Ar
for CHELPG, beyond Cl for MK; typically atoms with effective core potentials) take the UFF van
der Waals radius divided by 1.2, the fallback Multiwfn recommends; the notes name them.
"""

from dataclasses import dataclass
from math import pi

import numpy as np
from numpy.typing import NDArray

from .wavefunction import Wavefunction, _blocks, _primitive_norm

BOHR_ANGSTROM = 0.529177210903   # CODATA 2018
CHELPG_RADII = {**dict.fromkeys(range(1, 3), 1.45), **dict.fromkeys(range(3, 7), 1.5),
                **dict.fromkeys(range(7, 11), 1.7), **dict.fromkeys(range(11, 19), 2.0)}
MK_RADII = dict(zip(range(1, 18), (1.20, 1.20, 1.37, 1.45, 1.45, 1.50, 1.50, 1.40, 1.35, 1.30,
                                   1.57, 1.65, 1.65, 1.80, 1.80, 1.75, 1.70), strict=True))
# UFF van der Waals radii x_i/2 (A), H-Rn: Rappe, Casewit, Colwell, Goddard and Skiff,
# J. Am. Chem. Soc. 114, 10024 (1992), Table 1.
UFF_RADII = dict(enumerate((
    1.443, 1.181, 1.2255, 1.3725, 2.0415, 1.9255, 1.83, 1.75, 1.682, 1.6215,
    1.4915, 1.5105, 2.2495, 2.1475, 2.0735, 2.0175, 1.9735, 1.934,
    1.906, 1.6995, 1.6475, 1.5875, 1.572, 1.5115, 1.4805, 1.456, 1.436,
    1.417, 1.7475, 1.3815, 2.1915, 2.14, 2.115, 2.1025, 2.0945, 2.0705,
    2.057, 1.8205, 1.6725, 1.562, 1.5825, 1.526, 1.499, 1.4815, 1.4645,
    1.4495, 1.574, 1.424, 2.2315, 2.196, 2.21, 2.235, 2.25, 2.202,
    2.2585, 1.8515, 1.761, 1.778, 1.803, 1.7875, 1.7735, 1.76, 1.7465, 1.684, 1.7255, 1.714,
    1.7045, 1.6955, 1.687, 1.6775, 1.82,
    1.5705, 1.585, 1.5345, 1.477, 1.56, 1.42, 1.377, 1.6465, 1.3525, 2.1735, 2.1485, 2.185,
    2.3545, 2.375, 2.3825), start=1))
UFF_SCALE = 1.2
CHELPG_SPACING, CHELPG_EXTENSION = 0.3, 2.8              # A
MK_LAYERS, MK_DENSITY = (1.4, 1.6, 1.8, 2.0), 6.0         # radii multiples; points per A^2
_SCREEN = 1e-12


def boys(nmax: int, t: NDArray[np.float64]) -> NDArray[np.float64]:
    """F_n(t) for n = 0..nmax, shape (nmax + 1, len(t)).

    For t <= 35: the series F_n(t) = exp(-t) sum_k (2t)^k / ((2n+1)(2n+3)...(2n+2k+1)) for the
    highest order, then the downward recursion F_n = (2t F_{n+1} + exp(-t))/(2n+1). For t > 35:
    F_0 = sqrt(pi/t)/2 (erf(sqrt t) = 1 to below 1e-16) and the upward recursion
    F_{n+1} = ((2n+1) F_n - exp(-t))/(2t), which is stable for t > n. The
    upward recursion keeps every order exact to rounding, whereas the asymptotic form for
    F_nmax has a relative error that grows with n (about 3e-7 for n = 10 at t = 35)."""
    t = np.asarray(t, dtype=np.float64)
    if nmax > 16:     # the upward recursion is tested to n = 16 (h functions need 10)
        raise ValueError("Boys function orders above 16 are not supported")
    result = np.empty((nmax + 1, t.size))
    small = t <= 35.0
    ts = t[small]
    term = np.full(ts.size, 1.0 / (2 * nmax + 1))
    total = term.copy()
    for k in range(1, 300):
        term = term * 2 * ts / (2 * nmax + 2 * k + 1)
        total += term
        if np.all(term <= 1e-17 * total):
            break
    decay = np.exp(-ts)
    result[nmax, small] = decay * total
    for n in range(nmax - 1, -1, -1):
        result[n, small] = (2 * ts * result[n + 1, small] + decay) / (2 * n + 1)
    tl = t[~small]
    decay_l = np.exp(-tl)
    result[0, ~small] = 0.5 * np.sqrt(pi / tl)
    for n in range(nmax):
        result[n + 1, ~small] = ((2 * n + 1) * result[n, ~small] - decay_l) / (2 * tl)
    return result


def _hermite_table(la: int, lb: int, pa: float, pb: float, p: float) -> NDArray[np.float64]:
    """E^{ij}_t for i <= la, j <= lb, t <= i + j (one direction; K_AB factored out)."""
    top = la + lb
    e = np.zeros((la + 1, lb + 1, top + 2))
    e[0, 0, 0] = 1.0
    for i in range(la + 1):
        for j in range(lb + 1):
            if i == j == 0:
                continue
            prev, shift = (e[i - 1, j], pa) if i > 0 else (e[i, j - 1], pb)
            for t in range(i + j + 1):
                e[i, j, t] = ((prev[t - 1] / (2 * p) if t > 0 else 0.0) + shift * prev[t]
                              + (t + 1) * prev[t + 1])
    return e[:, :, :top + 1]


def _r_integrals(top: int, p: float, pc: NDArray[np.float64]
                 ) -> dict[tuple[int, int, int], NDArray[np.float64]]:
    """Hermite Coulomb integrals R_tuv (n = 0) for t + u + v <= top at every point."""
    t2 = p * np.einsum("ij,ij->j", pc, pc)
    f = boys(top, t2)
    level: dict[tuple[int, int, int], NDArray[np.float64]] = {}
    # R^n_000 = (-2p)^n F_n; build the higher Hermite orders from n = top down to 0.
    previous: dict[tuple[int, int, int], NDArray[np.float64]] = {
        (0, 0, 0): (-2 * p) ** top * f[top]}
    for n in range(top - 1, -1, -1):
        level = {(0, 0, 0): (-2 * p) ** n * f[n]}
        order = top - n
        for total in range(1, order + 1):
            for t in range(total, -1, -1):
                for u in range(total - t, -1, -1):
                    v = total - t - u
                    if t > 0:
                        value = pc[0] * previous[(t - 1, u, v)]
                        if t > 1:
                            value = value + (t - 1) * previous[(t - 2, u, v)]
                    elif u > 0:
                        value = pc[1] * previous[(t, u - 1, v)]
                        if u > 1:
                            value = value + (u - 1) * previous[(t, u - 2, v)]
                    else:
                        value = pc[2] * previous[(t, u, v - 1)]
                        if v > 1:
                            value = value + (v - 1) * previous[(t, u, v - 2)]
                    level[(t, u, v)] = value
        previous = level
    return previous


def electrostatic_potential(wfn: Wavefunction, points: NDArray[np.float64],
                            density: NDArray[np.float64] | None = None
                            ) -> NDArray[np.float64]:
    """Total (nuclear + electronic) potential in a.u. at ``points`` (bohr, shape (n, 3))."""
    pts = np.asarray(points, dtype=np.float64)
    if density is None:
        density = wfn.density()
    nuclei = np.array(wfn.coordinates_bohr)
    charges = np.array(wfn.nuclear_charges, dtype=np.float64)
    distances = np.linalg.norm(pts[:, None, :] - nuclei[None, :, :], axis=2)
    potential = (charges[None, :] / distances).sum(axis=1)
    blocks = _blocks(wfn.shells)
    sizes = [block.transform.shape[0] for block in blocks]
    offsets = np.concatenate([[0], np.cumsum(sizes)])
    exps = [np.array(block.components) for block in blocks]
    electronic = np.zeros(len(pts))
    for i, bi in enumerate(blocks):
        a_exp = exps[i]
        la = int(a_exp.sum(axis=1).max())
        for j in range(i, len(blocks)):
            bj = blocks[j]
            b_exp = exps[j]
            lb = int(b_exp.sum(axis=1).max())
            block_density = (bi.transform.T @ density[offsets[i]:offsets[i + 1],
                                                       offsets[j]:offsets[j + 1]]
                             @ bj.transform) * (1.0 if i == j else 2.0)
            if not np.any(block_density):
                continue
            d = bi.centre - bj.centre
            r2 = float(d @ d)
            top = la + lb
            for alpha, wa in zip(bi.exponents, bi.weights, strict=True):
                na = np.array([_primitive_norm(alpha, *c) for c in bi.components])
                for beta, wb in zip(bj.exponents, bj.weights, strict=True):
                    p = alpha + beta
                    k = wa * wb * np.exp(-alpha * beta / p * r2) * 2 * pi / p
                    if abs(k) * np.abs(block_density).max() < _SCREEN:
                        continue
                    nb = np.array([_primitive_norm(beta, *c) for c in bj.components])
                    centre = (alpha * bi.centre + beta * bj.centre) / p
                    pa, pb = centre - bi.centre, centre - bj.centre
                    tables = [_hermite_table(la, lb, pa[x], pb[x], p) for x in range(3)]
                    weights = block_density * np.outer(na, nb)
                    ex = tables[0][a_exp[:, 0][:, None], b_exp[:, 0][None, :]]
                    ey = tables[1][a_exp[:, 1][:, None], b_exp[:, 1][None, :]]
                    ez = tables[2][a_exp[:, 2][:, None], b_exp[:, 2][None, :]]
                    hermite = np.einsum("ab,abt,abu,abv->tuv", weights, ex, ey, ez)
                    r = _r_integrals(top, p, (centre[:, None] - pts.T))
                    for (t, u, v), values in r.items():
                        coefficient = hermite[t, u, v]
                        if coefficient != 0.0:
                            electronic += k * coefficient * values
    return np.asarray(potential - electronic)


def fallback_elements(numbers: tuple[int, ...], scheme: str) -> list[int]:
    """Atomic numbers that take the UFF/1.2 radius in this scheme."""
    table = CHELPG_RADII if scheme == "CHELPG" else MK_RADII
    return sorted({z for z in numbers if z not in table})


def _radii(numbers: tuple[int, ...], table: dict[int, float], scheme: str) -> NDArray[np.float64]:
    beyond = sorted({z for z in numbers if z not in table and z not in UFF_RADII})
    if beyond:
        raise ValueError(f"No {scheme} or UFF radius for atomic numbers {beyond}")
    return np.array([table.get(z, UFF_RADII[z] / UFF_SCALE) for z in numbers]) / BOHR_ANGSTROM


def chelpg_points(wfn: Wavefunction) -> NDArray[np.float64]:
    """CHELPG fitting points (bohr)."""
    nuclei = np.array(wfn.coordinates_bohr)
    radii = _radii(wfn.atomic_numbers, CHELPG_RADII, "CHELPG")
    spacing, extension = CHELPG_SPACING / BOHR_ANGSTROM, CHELPG_EXTENSION / BOHR_ANGSTROM
    low = nuclei.min(axis=0) - extension
    counts = ((nuclei.max(axis=0) + extension - low) / spacing).astype(int) + 2
    axes = [low[k] + spacing * np.arange(counts[k]) for k in range(3)]
    grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    distance = np.linalg.norm(grid[:, None, :] - nuclei[None, :, :], axis=2)
    keep = np.all(distance > radii[None, :], axis=1) & np.any(distance <= extension, axis=1)
    return np.asarray(grid[keep])


def sphere_points(count: int) -> NDArray[np.float64]:
    """About ``count`` points on the unit sphere on latitude circles (Singh-Kollman scheme):
    sqrt(count pi) points on the equator, half as many circles, each circle holding points
    in proportion to its circumference; the list is cut at ``count``."""
    equator = int(np.sqrt(count * pi))
    circles = equator // 2
    points = []
    for level in range(circles + 1):
        polar = level / circles * pi
        ring = max(int(equator * np.sin(polar)), 1)
        for step in range(1, ring + 1):
            azimuth = 2 * pi * step / ring
            points.append((np.cos(azimuth) * np.sin(polar), np.sin(azimuth) * np.sin(polar),
                           np.cos(polar)))
            if len(points) == count:
                return np.array(points)
    return np.array(points)


def mk_points(wfn: Wavefunction) -> NDArray[np.float64]:
    """Merz-Kollman fitting points (bohr)."""
    nuclei = np.array(wfn.coordinates_bohr)
    radii = _radii(wfn.atomic_numbers, MK_RADII, "MK")
    inner = min(MK_LAYERS)
    density = MK_DENSITY * BOHR_ANGSTROM ** 2                 # points per bohr^2
    kept = []
    for atom, (centre, radius) in enumerate(zip(nuclei, radii, strict=True)):
        others = np.arange(len(nuclei)) != atom
        for layer in MK_LAYERS:
            shell = radius * layer
            count = int(np.floor(4 * pi * shell ** 2 * density + 0.5))
            points = centre + shell * sphere_points(count)
            distance = np.linalg.norm(points[:, None, :] - nuclei[None, others, :], axis=2)
            kept.append(points[np.all(distance >= inner * radii[None, others], axis=1)])
    return np.concatenate(kept)


@dataclass(frozen=True)
class EspCharges:
    scheme: str
    charges: NDArray[np.float64]
    points: int
    rmse: float           # a.u.
    rrmse: float          # RMSE relative to the root-mean-square potential
    # 2-norm condition number of the fit within the total-charge
    # constraint. Large values mean some charges (often of buried atoms) are poorly
    # determined by the potential, even when the RMSE is small.
    condition: float = 1.0


def fit_charges(wfn: Wavefunction, scheme: str,
                density: NDArray[np.float64] | None = None) -> EspCharges:
    """CHELPG or MK charges constrained to the molecular charge."""
    if scheme not in ("CHELPG", "MK"):
        raise ValueError("Unknown ESP fitting scheme")
    points = chelpg_points(wfn) if scheme == "CHELPG" else mk_points(wfn)
    return _fit(wfn, scheme, points, electrostatic_potential(wfn, points, density))


def esp_charges(wfn: Wavefunction) -> tuple[EspCharges, EspCharges]:
    """CHELPG and MK charges from one evaluation of the potential over both point sets."""
    chelpg, mk = chelpg_points(wfn), mk_points(wfn)
    potential = electrostatic_potential(wfn, np.concatenate([chelpg, mk]))
    return (_fit(wfn, "CHELPG", chelpg, potential[:len(chelpg)]),
            _fit(wfn, "MK", mk, potential[len(chelpg):]))


def _fit(wfn: Wavefunction, scheme: str, points: NDArray[np.float64],
         potential: NDArray[np.float64]) -> EspCharges:
    nuclei = np.array(wfn.coordinates_bohr)
    inverse = 1.0 / np.linalg.norm(points[:, None, :] - nuclei[None, :, :], axis=2)
    n = len(nuclei)
    system = np.zeros((n + 1, n + 1))
    system[:n, :n] = inverse.T @ inverse
    system[:n, n] = system[n, :n] = 1.0
    rhs = np.append(inverse.T @ potential, float(wfn.charge))
    charges = np.linalg.solve(system, rhs)[:n]
    residual = inverse @ charges - potential
    rmse = float(np.sqrt(np.mean(residual ** 2)))
    condition = 1.0
    if n > 1:
        basis, _ = np.linalg.qr(np.column_stack([np.ones(n), np.eye(n)[:, :n - 1]]))
        singular = np.linalg.svd(inverse @ basis[:, 1:], compute_uv=False)
        condition = float(singular[0] / singular[-1]) if singular[-1] > 0 else float("inf")
    return EspCharges(scheme, charges, len(points), rmse,
                      rmse / float(np.sqrt(np.mean(potential ** 2))), condition)
