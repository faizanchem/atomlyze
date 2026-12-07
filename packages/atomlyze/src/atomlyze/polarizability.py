"""Polarizability and first hyperpolarizability from printed tensors; pure, no NumPy.

Inputs:
- Gaussian ``Polar`` output: the input-orientation ``Electric dipole moment``,
  ``Alpha(...)`` and static ``Beta(0;0,0)`` blocks (atomic units column).
- ORCA: the ``STATIC POLARIZABILITY TENSOR`` raw cartesian tensor (atomic units).

Derived quantities, all from the printed tensor components:
- alpha_iso = (a_xx + a_yy + a_zz) / 3
- delta_alpha = sqrt(((a_xx-a_yy)^2 + (a_yy-a_zz)^2 + (a_zz-a_xx)^2
                     + 6 (a_xy^2 + a_yz^2 + a_xz^2)) / 2)
- beta_i = sum_j (b_ijj + b_jij + b_jji) / 3   (= b_iii + b_ijj + b_ikk for static beta)
- beta_tot = |(beta_x, beta_y, beta_z)|
- beta_par = (3/5) sum_i beta_i mu_i / |mu|    (EFISH parallel component)
- beta_vec = sum_i beta_i mu_i / |mu|           (projection on the dipole)
(J. L. Oudar, D. S. Chemla, J. Chem. Phys. 66, 2664 (1977); D. R. Kanis,
M. A. Ratner, T. J. Marks, Chem. Rev. 94, 195 (1994).) Values keep the
convention of the program: Gaussian states that its beta "do not include the
1/n! factor of 1/2" (Taylor-series derivatives); no convention change is applied.

Every derived value Gaussian also prints (iso, aniso, beta vector, beta || (z))
is recomputed and compared; a disagreement is reported, never hidden.

Frequency-dependent Gaussian blocks (CPHF=RdFreq):
alpha(-w;w), the electro-optic Pockels beta(-w;w,0) and second-harmonic beta(-2w;w,w), each
rebuilt as a full 3x3x3 tensor from its labelled components; hyper-Rayleigh scattering
beta_HRS = sqrt(<beta_ZZZ^2> + <beta_XZZ^2>) and the depolarisation ratio
DR = <beta_ZZZ^2> / <beta_XZZ^2> as exact orientational averages (no Kleinman symmetry
assumed; first tensor index = scattered field); and the printed second hyperpolarizability
gamma (|| and _|_ isotropic averages), with the static gamma_|| recomputed.
Unit factors derive from CODATA 2018 constants (atomic units to esu and SI).
"""

import re
from dataclasses import dataclass, field
from math import isfinite, sqrt

# CODATA 2018 (e and c exact).
_E = 1.602176634e-19            # C
_A0 = 5.29177210903e-11         # m
_EH = 4.3597447222071e-18       # J
_C = 299792458.0                # m/s
_E_ESU = _E * _C * 10           # statC
ALPHA_SI = _E ** 2 * _A0 ** 2 / _EH                          # C^2 m^2 J^-1 per a.u.
ALPHA_ESU = (_A0 * 100) ** 3                                 # cm^3 per a.u.
BETA_SI = _E ** 3 * _A0 ** 3 / _EH ** 2                      # C^3 m^3 J^-2 per a.u.
BETA_ESU = _E_ESU ** 3 * (_A0 * 100) ** 3 / (_EH * 1e7) ** 2  # statvolt^-1 cm^4 per a.u.
GAMMA_ESU = _E_ESU ** 4 * (_A0 * 100) ** 4 / (_EH * 1e7) ** 3  # statvolt^-2 cm^5 per a.u.
_H = 6.62607015e-34            # J s
DEBYE_AU = _E * _A0 * _C / 1e-21    # debye per atomic unit of dipole (1 D = 1e-21/c C m)
RELATIVE_TOLERANCE = 1e-4   # printed values carry six significant figures


def wavelength_to_au(nm: float) -> float:
    """Photon energy (hartree) of a wavelength in nm; Gaussian labels frequencies by nm."""
    return _H * _C / (nm * 1e-9) / _EH

_D = r"-?\d+\.\d+D[+-]\d+"
_ALPHA_ROWS = ("xx", "yx", "yy", "zx", "zy", "zz")
_BETA_ROWS = ("xxx", "xxy", "yxy", "yyy", "xxz", "yxz", "yyz", "zxz", "zyz", "zzz")
_AXES = "xyz"


@dataclass(frozen=True)
class Check:
    quantity: str
    printed: float
    recomputed: float
    magnitude: float = 0.0     # size of the tensor the value belongs to (printed precision)

    @property
    def agrees(self) -> bool:
        scale = max(abs(self.printed), abs(self.recomputed), 1e-8)
        # Components far below the tensor's own size are printed as rounded zeros, so a
        # vector component built from them is compared at the tensor's precision.
        return (abs(self.printed - self.recomputed)
                <= RELATIVE_TOLERANCE * max(scale, 1e-3 * self.magnitude) + 1e-6)


@dataclass(frozen=True)
class Alpha:
    """Symmetric polarizability tensor (a.u.) and its source."""
    label: str
    line: int
    tensor: tuple[tuple[float, float, float], ...]
    frequency_au: float
    wavelength_nm: float | None = None      # as labelled by the program; None when static

    @property
    def iso(self) -> float:
        return sum(self.tensor[i][i] for i in range(3)) / 3

    @property
    def aniso(self) -> float:
        a = self.tensor
        diagonal = (a[0][0] - a[1][1]) ** 2 + (a[1][1] - a[2][2]) ** 2 + (a[2][2] - a[0][0]) ** 2
        off = a[0][1] ** 2 + a[1][2] ** 2 + a[0][2] ** 2
        return sqrt((diagonal + 6 * off) / 2)


@dataclass(frozen=True)
class Beta:
    """First hyperpolarizability (a.u.). Static: fully index-symmetric ``components`` keyed
    by sorted axes. Dynamic: the full tensor ``full`` (27 values, index 9i + 3j + k)."""
    label: str
    line: int
    components: dict[str, float]
    kind: str = "static"                     # "static", "eope" (-w;w,0) or "shg" (-2w;w,w)
    wavelength_nm: float | None = None
    full: tuple[float, ...] | None = None

    def element(self, i: int, j: int, k: int) -> float:
        if self.full is not None:
            return self.full[9 * i + 3 * j + k]
        return self.components["".join(sorted(_AXES[n] for n in (i, j, k)))]

    def hrs_averages(self) -> tuple[float, float]:
        """Orientational averages <beta_ZZZ^2> and <beta_XZZ^2> (a.u.^2): exact quadrature
        over orientations (the integrands are polynomials of degree 6 in the direction
        cosines), with the first tensor index along the scattered polarisation X."""
        return _hrs_averages(self)

    @property
    def hrs(self) -> float:
        zzz, xzz = self.hrs_averages()
        return sqrt(zzz + xzz)

    @property
    def depolarization_ratio(self) -> float | None:
        zzz, xzz = self.hrs_averages()
        return None if xzz < 1e-12 * max(zzz, 1e-300) else zzz / xzz

    @property
    def vector(self) -> tuple[float, float, float]:
        return tuple(sum(self.element(i, j, j) + self.element(j, i, j) + self.element(j, j, i)
                         for j in range(3)) / 3 for i in range(3))  # type: ignore[return-value]

    @property
    def total(self) -> float:
        return sqrt(sum(v * v for v in self.vector))

    def along(self, dipole: tuple[float, float, float]) -> float | None:
        """Projection of the beta vector on the dipole direction, or None without a dipole."""
        norm = sqrt(sum(m * m for m in dipole))
        if norm < 1e-8:
            return None
        return sum(b * m for b, m in zip(self.vector, dipole, strict=True)) / norm


def _legendre(n: int) -> list[tuple[float, float]]:
    """Gauss-Legendre nodes and weights on [-1, 1] (Newton iteration, pure Python)."""
    from math import cos, pi
    nodes = []
    for i in range(1, n + 1):
        x = cos(pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            derivative = n * (x * p1 - p0) / (x * x - 1)
            step = p1 / derivative
            x -= step
            if abs(step) < 1e-15:
                break
        nodes.append((x, 2 / ((1 - x * x) * derivative * derivative)))
    return nodes


def _hrs_averages(beta: Beta) -> tuple[float, float]:
    from math import cos, pi, sin
    b = [[[beta.element(i, j, k) for k in range(3)] for j in range(3)] for i in range(3)]
    # Z on the sphere: 6 Gauss-Legendre nodes in cos(theta) x 14 azimuths (exact through
    # degree 11); X perpendicular to Z at 6 angles (exact for its degree-2 dependence).
    zzz = xzz = 0.0
    total = 0.0
    for ct, w_t in _legendre(6):
        st = sqrt(max(0.0, 1 - ct * ct))
        for m in range(14):
            phi = 2 * pi * m / 14
            z = (st * cos(phi), st * sin(phi), ct)
            e1 = (ct * cos(phi), ct * sin(phi), -st)
            e2 = (-sin(phi), cos(phi), 0.0)
            # contracted with Z on the last two indices
            v = [sum(b[i][j][k] * z[j] * z[k] for j in range(3) for k in range(3))
                 for i in range(3)]
            zzz += w_t * sum(v[i] * z[i] for i in range(3)) ** 2
            for n in range(6):
                psi = pi * n / 6
                x = [cos(psi) * e1[i] + sin(psi) * e2[i] for i in range(3)]
                xzz += w_t * sum(v[i] * x[i] for i in range(3)) ** 2 / 6
            total += w_t
    return zzz / total, xzz / total


@dataclass(frozen=True)
class Gamma:
    """Second hyperpolarizability: the program's printed isotropic averages (a.u.)."""
    label: str
    line: int
    parallel: float                          # gamma_|| = <gamma>
    perpendicular: float
    kind: str = "static"                     # "static", "dc-kerr" (-w;w,0,0), "esh" (-2w;w,w,0)
    wavelength_nm: float | None = None


@dataclass(frozen=True)
class Polarizabilities:
    program: str
    dipole_au: tuple[float, float, float] | None
    alphas: tuple[Alpha, ...]
    betas: tuple[Beta, ...]
    checks: tuple[Check, ...] = field(default=())
    notes: tuple[str, ...] = field(default=())
    gammas: tuple[Gamma, ...] = field(default=())


def polarizabilities(text: str) -> Polarizabilities:
    lines = text.removeprefix("﻿").splitlines()
    if any("O   R   C   A" in line for line in lines[:200]):
        return _orca(lines)
    if any(line.strip().startswith("Dipole polarizability, Alpha") for line in lines):
        return _gaussian(lines)
    if any(line.startswith((" SCF Polarizability for W=", "  Exact polarizability:"))
           for line in lines):
        return _gaussian09(lines)
    raise ValueError("No polarizability found (Gaussian prints it with the Polar keyword or in "
                     "frequency jobs; ORCA in its STATIC POLARIZABILITY TENSOR section)")


def _number(text: str, line: int) -> float:
    value = float(text.replace("D", "E"))
    if not isfinite(value):
        raise ValueError(f"Line {line}: non-finite value")
    return value


def _rows(lines: list[str], start: int, names: tuple[str, ...]) -> dict[str, float]:
    """Atomic-units column of the named rows that follow ``start`` (a column-header line)."""
    values: dict[str, float] = {}
    for offset, name in enumerate(names):
        index = start + 1 + offset
        fields = lines[index].split() if index < len(lines) else []
        if len(fields) != 4 or fields[0] != name or not re.fullmatch(_D, fields[1]):
            raise ValueError(f"Line {index + 1}: expected the {name} component")
        values[name] = _number(fields[1], index + 1)
    return values


def _beta_rows(lines: list[str], start: int) -> tuple[dict[str, float], float]:
    """Static beta block after its column header at ``start``: the ten unique components and
    Gaussian's printed ``|| (z)`` value."""
    layout = [("|| (z)", 2), ("_|_(z)", 1), ("x", 1), ("y", 1), ("z", 1), ("||", 1)]
    layout += [(name, 1) for name in _BETA_ROWS]
    values: dict[str, float] = {}
    for offset, (name, width) in enumerate(layout):
        index = start + 1 + offset
        fields = lines[index].split() if index < len(lines) else []
        if len(fields) != width + 3 or " ".join(fields[:width]) != name or not re.fullmatch(
                _D, fields[width]):
            raise ValueError(f"Line {index + 1}: expected the beta {name} row")
        values[name] = _number(fields[width], index + 1)
    return {k: values[k] for k in _BETA_ROWS}, values["|| (z)"]


def _gaussian(lines: list[str]) -> Polarizabilities:
    dipole = None
    alphas: list[Alpha] = []
    betas: list[Beta] = []
    gammas: list[Gamma] = []
    checks: list[Check] = []
    notes: list[str] = []
    seen: set[str] = set()
    orientation = None
    for index, line in enumerate(lines):
        stripped = line.strip()
        if "(input orientation)" in stripped:
            orientation = "input"
        elif "orientation)" in stripped:
            orientation = "other"   # e.g. "(dipole orientation)": same values, rotated frame
        if orientation != "input":
            continue
        if stripped.endswith(":") and stripped.rstrip(":") in seen:
            continue        # Gaussian repeats static blocks before the frequency-dependent ones
        if stripped.startswith(("Alpha(", "Beta(", "Gamma(")) and stripped.endswith(":"):
            seen.add(stripped.rstrip(":"))
        if stripped == "Electric dipole moment (input orientation):":
            rows = _rows(lines, index + 2, ("Tot", "x", "y", "z"))
            dipole = (rows["x"], rows["y"], rows["z"])
        elif stripped.startswith("Alpha(") and stripped.endswith(":"):
            label = stripped.rstrip(":")
            nm = _wavelength(label)
            t = _rows(lines, index + 1, ("iso", "aniso") + _ALPHA_ROWS)
            tensor = ((t["xx"], t["yx"], t["zx"]), (t["yx"], t["yy"], t["zy"]),
                      (t["zx"], t["zy"], t["zz"]))
            alpha = Alpha(label, index + 1, tensor,
                          0.0 if nm is None else wavelength_to_au(nm), nm)
            alphas.append(alpha)
            checks += [Check(f"{label} iso", t["iso"], alpha.iso),
                       Check(f"{label} aniso", t["aniso"], alpha.aniso)]
        elif stripped.startswith("Gamma(") and stripped.endswith(":"):
            gammas.append(_gamma(lines, index, checks))
        elif stripped.startswith("Beta(") and stripped.endswith(":"):
            label = stripped.rstrip(":")
            if label.startswith("Beta(-w;w,0)") or label.startswith("Beta(-2w;w,w)"):
                beta, parallel_z = _dynamic_beta(lines, index, label)
            elif label == "Beta(0;0,0)":
                components, parallel_z = _beta_rows(lines, index + 1)
                # Gaussian labels (e.g. "yxy") name one member of each permutation class.
                beta = Beta(label, index + 1,
                            {"".join(sorted(k)): v for k, v in components.items()})
            else:
                notes.append(f"Line {index + 1}: {label} not recognized; skipped")
                continue
            betas.append(beta)
            printed = _rows(lines, index + 3, ("x", "y", "z"))
            # Gaussian prints x, y, z = sum_j (b_ijj + b_jij + b_jji) = 3 beta_i and
            # "|| (z)" = 3 beta_z / 5.
            size = 3 * beta.total
            checks += [Check(f"{label} {axis} (= 3 β_{axis})", printed[axis], 3 * value, size)
                       for axis, value in zip(_AXES, beta.vector, strict=True)]
            checks.append(Check(f"{label} || (z)", parallel_z, 3 * beta.vector[2] / 5, size))
    if not alphas:
        raise ValueError("No input-orientation Gaussian polarizability block found")
    return Polarizabilities("Gaussian", dipole, tuple(alphas), tuple(betas), tuple(checks),
                            tuple(notes), tuple(gammas))


_G09_ALPHA = re.compile(r"^ SCF Polarizability for W=\s+(\d+\.\d+):$")
_G09_ISO = re.compile(r"^ Isotropic polarizability for W=\s+(\d+\.\d+)\s+(-?\d+\.\d+) Bohr\*\*3\.$")
HARTREE_NM = 45.56335252767    # wavelength (nm) of a photon of 1 Eh: 1e9 h c / Eh (CODATA 2018)


def _lower_triangle(lines: list[str], header: int, size: int) -> list[list[float]]:
    """A Gaussian lower-triangular matrix printed after its column-number line at ``header``."""
    rows: list[list[float]] = []
    for offset in range(size):
        index = header + 1 + offset
        fields = lines[index].split() if index < len(lines) else []
        if len(fields) != offset + 2 or fields[0] != str(offset + 1):
            raise ValueError(f"Line {index + 1}: malformed Gaussian 09 tensor row")
        rows.append([_number(v, index + 1) for v in fields[1:]])
    return rows


def _gaussian09(lines: list[str]) -> Polarizabilities:
    """Gaussian 09, which has no labelled Alpha/Beta blocks. The last "SCF Polarizability
    for W=" block of each frequency (lower triangle, a.u.), otherwise the "Exact
    polarizability:" line of a frequency job (6F8.3: xx, yx, yy, zx, zy, zz); the last "SCF
    Static Hyperpolarizability:" K=1..3 blocks give the ten beta components in Gaussian 16's
    order (xxx; xxy, yxy, yyy; xxz, yxz, yyz, zxz, zyz, zzz)."""
    alphas: dict[float, Alpha] = {}
    checks: list[Check] = []
    betas: list[Beta] = []
    for index, line in enumerate(lines):
        if match := _G09_ALPHA.match(line):
            w = float(match[1])
            m = _lower_triangle(lines, index + 1, 3)
            tensor = ((m[0][0], m[1][0], m[2][0]), (m[1][0], m[1][1], m[2][1]),
                      (m[2][0], m[2][1], m[2][2]))
            label = "Alpha(0;0)" if w == 0 else f"Alpha(-w;w) w= {HARTREE_NM / w:.1f}nm"
            alphas[w] = Alpha(label, index + 1, tensor, w, None if w == 0 else HARTREE_NM / w)
        elif (match := _G09_ISO.match(line)) and float(match[1]) in alphas:
            alpha = alphas[float(match[1])]
            checks = [c for c in checks if c.quantity != f"{alpha.label} iso (2 decimals)"]
            checks.append(Check(f"{alpha.label} iso (2 decimals)", float(match[2]),
                                round(alpha.iso, 2)))
        elif line.strip() == "SCF Static Hyperpolarizability:":
            values: list[float] = []
            for k in range(3):
                head = index + 1 + sum(j + 3 for j in range(k))
                if lines[head].strip() != f"K=  {k + 1} block:":
                    raise ValueError(f"Line {head + 1}: expected the K= {k + 1} block")
                values += [v for row in _lower_triangle(lines, head + 1, k + 1) for v in row]
            betas = [Beta("Beta(0;0,0)", index + 1,
                          {"".join(sorted(name)): v for name, v in zip(_BETA_ROWS, values,
                                                                       strict=True)})]
    if not alphas:
        exact = [i for i, line in enumerate(lines) if line.startswith("  Exact polarizability:")]
        if exact:
            index = exact[-1]
            text = lines[index][len("  Exact polarizability:"):]
            try:
                v = [_number(text[8 * n:8 * n + 8], index + 1) for n in range(6)]
            except ValueError:
                raise ValueError(f"Line {index + 1}: malformed Exact polarizability") from None
            tensor = ((v[0], v[1], v[3]), (v[1], v[2], v[4]), (v[3], v[4], v[5]))
            alphas[0.0] = Alpha("Alpha(0;0)", index + 1, tensor, 0.0)
            iso = [float(found[2]) for line in lines
                   if (found := _G09_ISO.match(line)) and float(found[1]) == 0]
            if iso:
                checks.append(Check("Alpha(0;0) iso (2 decimals)", iso[-1],
                                    round(alphas[0.0].iso, 2)))
    if not alphas:
        raise ValueError("No Gaussian 09 polarizability block found")
    # The dipole and the tensors share a frame only when Gaussian did not reorient the
    # molecule (Symmetry=None or NoSymm: no "Standard orientation:" block).
    dipole = None
    notes = ["Gaussian 09 layout: invariants (α_iso, Δα, β_tot, β_HRS, DR) do not depend on "
             "the frame of the printed tensors"]
    if betas and any("Standard orientation:" in line for line in lines):
        notes.append("Gaussian 09 printed the tensors after reorienting the molecule, so β∥ and "
                     "β along the dipole are not given; run with Symmetry=None to obtain them")
    elif betas:
        debye = [i for i, line in enumerate(lines)
                 if line.startswith(" Dipole moment (field-independent basis, Debye):")]
        if debye:
            fields = lines[debye[-1] + 1].split()
            if len(fields) == 8 and fields[0] == "X=":
                d = DEBYE_AU
                dipole = (float(fields[1]) / d, float(fields[3]) / d, float(fields[5]) / d)
    return Polarizabilities("Gaussian", dipole, tuple(alphas[w] for w in sorted(alphas)),
                            tuple(betas), tuple(checks), tuple(notes))


def _wavelength(label: str) -> float | None:
    match = re.search(r"w=\s*(\d+(?:\.\d+)?)\s*nm", label)
    return float(match[1]) if match else None


def _labelled_rows(lines: list[str], start: int, names: list[str]) -> dict[str, float]:
    """Rows ``name value (esu) (SI)`` after the column header at ``start``, in order."""
    values: dict[str, float] = {}
    for offset, name in enumerate(names):
        index = start + 1 + offset
        fields = lines[index].split() if index < len(lines) else []
        width = len(name.split())
        if (len(fields) != width + 3 or " ".join(fields[:width]) != name
                or not re.fullmatch(_D, fields[width])):
            raise ValueError(f"Line {index + 1}: expected the {name} row")
        values[name] = _number(fields[width], index + 1)
    return values


_PAIRS = ("xx", "yx", "yy", "zx", "zy", "zz")


def _dynamic_beta(lines: list[str], index: int, label: str) -> tuple[Beta, float]:
    """Gaussian's 18 labelled components of beta(-w;w,0) (pair = first two indices, the
    third is the static field) or beta(-2w;w,w) (first index = 2w, pair = last two)."""
    shg = label.startswith("Beta(-2w;w,w)")
    if shg:
        names = [a + pair for pair in _PAIRS for a in _AXES]
    else:
        names = [pair + c for c in _AXES for pair in _PAIRS]
    head = ["|| (z)", "_|_(z)", "x", "y", "z", "||"]
    values = _labelled_rows(lines, index + 1, head + names)
    full = [0.0] * 27
    for name in names:
        i, j, k = (_AXES.index(c) for c in name)
        for a, b, c in ((i, j, k), (i, k, j)) if shg else ((i, j, k), (j, i, k)):
            full[9 * a + 3 * b + c] = values[name]
    beta = Beta(label, index + 1, {}, "shg" if shg else "eope", _wavelength(label),
                tuple(full))
    return beta, values["|| (z)"]


def _gamma(lines: list[str], index: int, checks: list[Check]) -> Gamma:
    label = lines[index].strip().rstrip(":")
    kind = ("static" if label.startswith("Gamma(0;") else
            "esh" if label.startswith("Gamma(-2w;") else "dc-kerr")
    values = _labelled_rows(lines, index + 1, ["||", "_|_"])
    if kind == "static":
        # 15 fully symmetric components; gamma_|| = (1/5) sum_ij gamma_iijj.
        rows: dict[str, float] = {}
        for offset in range(15):
            fields = lines[index + 4 + offset].split()
            if len(fields) != 4 or not re.fullmatch(_D, fields[1]):
                raise ValueError(f"Line {index + 5 + offset}: expected a gamma component")
            rows["".join(sorted(fields[0]))] = _number(fields[1], index + 5 + offset)
        parallel = sum(rows["".join(sorted(_AXES[i] * 2 + _AXES[j] * 2))]
                       for i in range(3) for j in range(3)) / 5
        checks.append(Check(f"{label} ||", values["||"], parallel))
    return Gamma(label, index + 1, values["||"], values["_|_"], kind, _wavelength(label))


def _orca(lines: list[str]) -> Polarizabilities:
    # ORCA 6 heads the section "STATIC POLARIZABILITY TENSOR (Dipole/Dipole)"; ORCA 5 "THE
    # POLARIZABILITY TENSOR", with the same raw cartesian tensor below it.
    starts = [i for i, line in enumerate(lines)
              if line.strip() in ("STATIC POLARIZABILITY TENSOR (Dipole/Dipole)",
                                  "THE POLARIZABILITY TENSOR")]
    if not starts:
        raise ValueError("No ORCA STATIC POLARIZABILITY TENSOR (Dipole/Dipole) section found")
    start = starts[-1]
    header = next((i for i in range(start, min(start + 20, len(lines)))
                   if lines[i].strip() == "The raw cartesian tensor (atomic units):"), None)
    if header is None:
        raise ValueError(f"Line {start + 1}: raw cartesian tensor not found")
    rows = []
    for index in range(header + 1, header + 4):
        fields = lines[index].split() if index < len(lines) else []
        try:
            if len(fields) != 3:
                raise ValueError
            rows.append(tuple(_number(v, index + 1) for v in fields))
        except ValueError:
            raise ValueError(f"Line {index + 1}: malformed polarizability tensor row") from None
    tensor = tuple(tuple((rows[i][j] + rows[j][i]) / 2 for j in range(3)) for i in range(3))
    asymmetry = max(abs(rows[i][j] - rows[j][i]) for i in range(3) for j in range(3))
    alpha = Alpha("Static polarizability (Dipole/Dipole)", header + 2, tensor, 0.0)  # type: ignore[arg-type]
    checks = []
    for index in range(header + 4, min(header + 20, len(lines))):
        match = re.match(r"^Isotropic polarizability :\s+(-?\d+\.\d+)\s*$", lines[index].strip())
        if match:
            checks.append(Check("Isotropic polarizability", float(match[1]), alpha.iso))
            break
    notes = []
    if asymmetry > 1e-6:
        notes.append(f"Tensor symmetrized (largest asymmetry {asymmetry:.2e} a.u.)")
    betas = _orca_beta(lines)
    if betas:
        notes.append("ORCA prints β as the third energy derivative (Multiwfn’s sign); Gaussian’s "
                     "values have the opposite sign. ORCA computes no γ")
    return Polarizabilities("ORCA", _orca_dipole(lines, start), (alpha,), betas,
                            tuple(checks), tuple(notes))


_ORCA_BETA_ROW = re.compile(r"^\(\s*([xyz])\s+([xyz])\s+([xyz])\s*\):\s+(\S+)$")


def _orca_beta(lines: list[str]) -> tuple[Beta, ...]:
    """ORCA's static hyperpolarizability (``%elprop Hyperpol 1``), all 27 components."""
    starts = [i for i, line in enumerate(lines)
              if line.strip() == "STATIC HYPERPOLARIZABILITY TENSOR"]
    if not starts:
        return ()
    start = starts[-1]
    header = next((i for i in range(start, min(start + 20, len(lines)))
                   if lines[i].strip() == "The raw Cartesian tensor (atomic units):"), None)
    if header is None:
        raise ValueError(f"Line {start + 1}: raw Cartesian hyperpolarizability tensor not found")
    values: dict[tuple[int, int, int], float] = {}
    for index in range(header + 1, min(header + 40, len(lines))):
        match = _ORCA_BETA_ROW.match(lines[index].strip())
        if match:
            key = tuple(_AXES.index(a) for a in match.group(1, 2, 3))
            values[key] = _number(match[4], index + 1)  # type: ignore[index]
        elif values and lines[index].strip():
            break
    if len(values) != 27:
        raise ValueError(f"Line {header + 1}: expected 27 hyperpolarizability components, "
                         f"found {len(values)}")
    full = tuple(values[(i, j, k)] for i in range(3) for j in range(3) for k in range(3))
    return (Beta("Static hyperpolarizability", header + 2, {}, "static", None, full),)


def _orca_dipole(lines: list[str], before: int) -> tuple[float, float, float] | None:
    """The last total dipole (a.u.) printed before the polarizability block."""
    for index in range(before, -1, -1):
        match = re.match(r"^Total Dipole Moment\s*:\s+(\S+)\s+(\S+)\s+(\S+)\s*$",
                         lines[index].strip())
        if match:
            return (_number(match[1], index + 1), _number(match[2], index + 1),
                    _number(match[3], index + 1))
    return None


COLUMNS: tuple[tuple[str, str], ...] = (
    ("File", ""), ("Program", ""), ("Wavelength (nm)", ""), ("Dipole moment", "a.u."),
    ("α iso", "a.u."), ("α iso, esu", "10⁻²⁴ cm³"), ("α iso, SI", "10⁻⁴⁰ C² m² J⁻¹"),
    ("Δα", "a.u."), ("Δα, esu", "10⁻²⁴ cm³"),
    ("β tot", "a.u."), ("β tot, esu", "10⁻³⁰ esu"), ("β tot, SI", "10⁻⁵⁰ C³ m³ J⁻²"),
    ("β∥ (EFISH)", "a.u."), ("β∥ (EFISH), esu", "10⁻³⁰ esu"), ("β vec", "a.u."),
    ("β HRS", "a.u."), ("β HRS, esu", "10⁻³⁰ esu"), ("DR", ""),
    ("β tot (EOPE)", "a.u."),
    ("γ∥", "a.u."), ("γ∥, esu", "10⁻³⁶ esu"), ("γ∥ (DC-Kerr)", "a.u."),
    ("Printed-value checks", ""),
)


def summary_row(result: Polarizabilities, file: str) -> dict[str, float | str | None]:
    """The static row: alpha, beta (with HRS) and gamma with esu/SI conversions."""
    return summary_rows(result, file)[0]


def summary_rows(result: Polarizabilities, file: str) -> list[dict[str, float | str | None]]:
    """One row for the static values, then one per wavelength of the frequency-dependent
    blocks: alpha(-w;w); beta(-2w;w,w) (SHG) in the beta columns with its HRS values and
    beta(-w;w,0) as EOPE; gamma(-2w;w,w,0) as gamma_|| and gamma(-w;w,0,0) as DC-Kerr.
    Columns without a value are None."""
    failing = [c.quantity for c in result.checks if not c.agrees]
    checks = (f"DISAGREE: {'; '.join(failing)}" if failing
              else f"all {len(result.checks)} agree" if result.checks else "none printed")
    labelled = ([a.wavelength_nm for a in result.alphas] + [b.wavelength_nm for b in result.betas]
                + [g.wavelength_nm for g in result.gammas])
    wavelengths = sorted({nm for nm in labelled if nm is not None}, reverse=True)
    rows = []
    for nm in [None, *wavelengths]:
        row: dict[str, float | str | None] = {name: None for name, _ in COLUMNS}
        row.update({"File": file, "Program": result.program,
                    "Wavelength (nm)": "static" if nm is None else nm,
                    "Printed-value checks": checks})
        if result.dipole_au is not None:
            row["Dipole moment"] = sqrt(sum(m * m for m in result.dipole_au))
        alphas = [a for a in result.alphas if a.wavelength_nm == nm
                  and (nm is not None or a.frequency_au == 0.0)]
        if alphas:
            alpha = alphas[-1]
            row.update({"α iso": alpha.iso, "α iso, esu": alpha.iso * ALPHA_ESU / 1e-24,
                        "α iso, SI": alpha.iso * ALPHA_SI / 1e-40, "Δα": alpha.aniso,
                        "Δα, esu": alpha.aniso * ALPHA_ESU / 1e-24})
        main = [b for b in result.betas if b.wavelength_nm == nm
                and b.kind == ("static" if nm is None else "shg")]
        if main:
            beta = main[-1]
            row.update({"β tot": beta.total, "β tot, esu": beta.total * BETA_ESU / 1e-30,
                        "β tot, SI": beta.total * BETA_SI / 1e-50, "β HRS": beta.hrs,
                        "β HRS, esu": beta.hrs * BETA_ESU / 1e-30,
                        "DR": beta.depolarization_ratio})
            projection = None if result.dipole_au is None else beta.along(result.dipole_au)
            if projection is not None:
                row.update({"β∥ (EFISH)": 3 * projection / 5,
                            "β∥ (EFISH), esu": 3 * projection / 5 * BETA_ESU / 1e-30,
                            "β vec": projection})
        eope = [b for b in result.betas if b.wavelength_nm == nm and b.kind == "eope"]
        if eope:
            row["β tot (EOPE)"] = eope[-1].total
        gamma = [g for g in result.gammas if g.wavelength_nm == nm
                 and g.kind == ("static" if nm is None else "esh")]
        if gamma:
            row.update({"γ∥": gamma[-1].parallel,
                        "γ∥, esu": gamma[-1].parallel * GAMMA_ESU / 1e-36})
        kerr = [g for g in result.gammas if g.wavelength_nm == nm and g.kind == "dc-kerr"]
        if kerr:
            row["γ∥ (DC-Kerr)"] = kerr[-1].parallel
        rows.append(row)
    return rows
