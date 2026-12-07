"""UV–Vis and IR/Raman spectra from printed transitions; pure, no NumPy.

Constants (CODATA 2018): hc = 1239.841984 eV nm; 1 eV = 8065.543937 cm^-1.

UV–Vis uses the Gaussian-published band shape (Gaussian white paper
"UV/Visible Spectra"):
    eps(E) = 1.3062974e8 * f / sigma_cm1 * exp(-((E - E_i) / sigma)^2)
with sigma the half-width at 1/e of the maximum, in eV (default 0.4 eV), in
L mol^-1 cm^-1. The height uses the chosen sigma, so the band area does not depend on
the width. The wavelength grid stays positive.

IR/Raman sums Gaussians whose peak height is the printed intensity and whose parameter is the
true full width at half maximum: I * exp(-4 ln2 ((x - v_i) / FWHM)^2). Imaginary (negative)
modes are excluded and counted; 0.00 cm^-1 entries (ORCA's translations/rotations) are not
vibrations and are skipped.

Line shapes. Lorentzian and pseudo-Voigt
profiles are available besides the Gaussian, as in Multiwfn's spectrum module
(T. Lu, F. Chen, J. Comput. Chem. 33, 580 (2012)); the pseudo-Voigt profile is
w G + (1 - w) L with one common FWHM and Gaussian weight w. For UV–Vis every
shape keeps the band area of the UV–Vis Gaussian, K f with
K = 1.3062974e8 sqrt(pi) / 8065.543937 L mol^-1 cm^-1 eV, so changing the shape
never changes the integrated absorption. IR/Raman bands keep the
peak-height convention for every shape. An optional user-supplied frequency
scaling factor multiplies every wavenumber before broadening; none is assumed.

Also: electronic spectra on a wavelength, energy or wavenumber axis with
an optional energy shift, ECD (Delta epsilon from rotatory strengths), IR molar absorption
coefficients, Raman intensities from activities, power-law frequency scaling, VCD and peak
lists. Broadening of electronic spectra is always done in energy (eV), as in Multiwfn.
"""

import re
from collections.abc import Sequence
from dataclasses import dataclass
from math import exp, expm1, isfinite, log, pi, sqrt

HC_EV_NM = 1239.841984
EV_TO_CM1 = 8065.543937
UV_CONSTANT = 1.3062974e8
# Band area per unit oscillator strength on an energy axis (L mol^-1 cm^-1 eV).
UV_AREA_EV = UV_CONSTANT * sqrt(pi) / EV_TO_CM1
SHAPES = ("gaussian", "lorentzian", "pseudo-voigt")
_FWHM_PER_SIGMA = 2 * sqrt(log(2))   # Gaussian FWHM / half-width at 1/e
_FLOAT = r"-?\d+\.\d+"


@dataclass(frozen=True)
class Transition:
    label: str
    energy_ev: float
    wavelength_nm: float
    oscillator_strength: float
    line: int


@dataclass(frozen=True)
class ExcitedStates:
    program: str
    line: int
    transitions: tuple[Transition, ...]


@dataclass(frozen=True)
class VibrationalMode:
    mode: int
    frequency_cm1: float
    ir: float | None
    raman: float | None
    vcd: float | None = None          # rotational strength, 1e-44 esu^2 cm^2
    symmetry: str = ""


def excited_states(text: str) -> ExcitedStates:
    """The last printed absorption block of a Gaussian or ORCA output."""
    lines = text.removeprefix("﻿").splitlines()
    gaussian = [i for i, line in enumerate(lines)
                if "Excitation energies and oscillator strengths:" in line]
    orca = [i for i, line in enumerate(lines)
            if line.strip() == "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"]
    if gaussian and orca:
        raise ValueError("Both Gaussian and ORCA absorption sections found")
    if gaussian:
        return _gaussian_states(lines, gaussian[-1])
    if orca:
        return _orca_states(lines, orca[-1])
    raise ValueError("No Gaussian or ORCA electric-dipole absorption section found")


_G_STATE = re.compile(rf"^\s*Excited State\s+(\d+):\s+(\S+)\s+({_FLOAT}) eV\s+({_FLOAT}) nm"
                      rf"\s+f=({_FLOAT})")


def _gaussian_states(lines: list[str], start: int) -> ExcitedStates:
    rows = []
    for index in range(start + 1, len(lines)):
        line = lines[index]
        if "Excitation energies and oscillator strengths:" in line:
            break
        if line.lstrip().startswith("Excited State"):
            match = _G_STATE.match(line)
            if match is None:
                raise ValueError(f"Line {index + 1}: unsupported excited-state row")
            rows.append(Transition(f"{match.group(1)} {match.group(2)}", float(match.group(3)),
                                   float(match.group(4)), float(match.group(5)), index + 1))
    return _checked(ExcitedStates("Gaussian", start + 1, tuple(rows)))


def _orca_states(lines: list[str], start: int) -> ExcitedStates:
    header = next((lines[i] for i in range(start + 1, min(start + 6, len(lines)))
                   if "Wavelength" in lines[i]), "")
    fields = header.split()
    if fields[:1] == ["Transition"]:          # ORCA 6: "0-1Ag -> 1-3Bu  eV  cm-1  nm  fosc"
        def parse(row: list[str]) -> tuple[str, float, float, float]:
            if len(row) < 7 or row[1] != "->":
                raise ValueError
            return f"{row[0]} -> {row[2]}", float(row[3]), float(row[5]), float(row[6])
    elif fields[:1] == ["State"]:             # ORCA 5: "1  cm-1  nm  fosc"
        def parse(row: list[str]) -> tuple[str, float, float, float]:
            if len(row) < 4 or not row[0].isdigit():
                raise ValueError
            # ORCA 5 lists triplets of a closed-shell TD run as "6  25241.0  396.2  spin
            # forbidden (mult=3)": no oscillator strength, as ORCA 6 prints 0 for them.
            if row[3:5] == ["spin", "forbidden"]:
                multiplicity = (row[5].removeprefix("(mult=").removesuffix(")")
                                if len(row) > 5 else "")
                return (f"{row[0]} (mult {multiplicity})" if multiplicity.isdigit() else row[0],
                        float(row[1]) / EV_TO_CM1, float(row[2]), 0.0)
            return row[0], float(row[1]) / EV_TO_CM1, float(row[2]), float(row[3])
    else:
        raise ValueError(f"Line {start + 1}: unsupported absorption table header")
    rows, dashes = [], 0
    for index in range(start + 1, len(lines)):
        stripped = lines[index].strip()
        if set(stripped) == {"-"}:
            dashes += 1
            if dashes == 3:
                break
            continue
        if dashes == 2 and stripped:
            try:
                label, energy, wavelength, strength = parse(stripped.split())
            except ValueError:
                raise ValueError(f"Line {index + 1}: malformed absorption row") from None
            rows.append(Transition(label, energy, wavelength, strength, index + 1))
        elif dashes == 2 and not stripped and rows:
            break
    return _checked(ExcitedStates("ORCA", start + 1, tuple(rows)))


def _checked(states: ExcitedStates) -> ExcitedStates:
    if not states.transitions:
        raise ValueError("The absorption section has no transitions")
    for t in states.transitions:
        if not (isfinite(t.energy_ev) and t.energy_ev > 0 and t.wavelength_nm > 0
                and isfinite(t.oscillator_strength) and t.oscillator_strength >= 0):
            raise ValueError(f"Line {t.line}: nonphysical transition values")
    return states


def _grid(start: float, stop: float, points: int) -> list[float]:
    if type(points) is not int or not 2 <= points <= 20000:
        raise ValueError("Points must be an integer from 2 to 20,000")
    if not (isfinite(start) and isfinite(stop) and start < stop):
        raise ValueError("The range must be two finite values in ascending order")
    step = (stop - start) / (points - 1)
    return [start + i * step for i in range(points)]


@dataclass(frozen=True)
class LineShape:
    """A broadening function with its full width at half maximum (x-axis units).

    ``area`` gives unit-area profiles; ``peak`` gives unit-height profiles.
    """
    shape: str = "gaussian"
    fwhm: float = 1.0
    gaussian_weight: float = 0.5

    def __post_init__(self) -> None:
        if self.shape not in SHAPES:
            raise ValueError("Line shape must be Gaussian, Lorentzian or pseudo-Voigt")
        if not (isinstance(self.fwhm, int | float) and isfinite(self.fwhm) and self.fwhm > 0):
            raise ValueError("The width must be a positive number")
        if not (isinstance(self.gaussian_weight, int | float) and 0 <= self.gaussian_weight <= 1):
            raise ValueError("The Gaussian weight must be between 0 and 1")

    @property
    def _weights(self) -> tuple[float, float]:
        if self.shape == "gaussian":
            return 1.0, 0.0
        if self.shape == "lorentzian":
            return 0.0, 1.0
        return self.gaussian_weight, 1.0 - self.gaussian_weight

    def peak(self, delta: float) -> float:
        """Profile with value 1 at the band centre."""
        g, lorentz = self._weights
        half = self.fwhm / 2
        value = 0.0
        if g:
            value += g * exp(-log(2) * (delta / half) ** 2)
        if lorentz:
            value += lorentz * half ** 2 / (delta ** 2 + half ** 2)
        return value

    def peak_value_of_area_profile(self) -> float:
        """Height of the unit-area profile at its centre."""
        g, lorentz = self._weights
        return (g * 2 * sqrt(log(2) / pi) + lorentz * 2 / pi) / self.fwhm

    def area(self, delta: float) -> float:
        """Profile with unit integral."""
        g, lorentz = self._weights
        half = self.fwhm / 2
        value = 0.0
        if g:
            value += g * sqrt(log(2) / pi) / half * exp(-log(2) * (delta / half) ** 2)
        if lorentz:
            value += lorentz * half / pi / (delta ** 2 + half ** 2)
        return value


def uv_line_shape(shape: str = "gaussian", width_ev: float = 0.4,
                  gaussian_weight: float = 0.5) -> LineShape:
    """UV–Vis profile: ``width_ev`` is sigma (1/e half-width) for the Gaussian, and the FWHM
    for the Lorentzian and pseudo-Voigt shapes."""
    if not (isinstance(width_ev, int | float) and isfinite(width_ev) and 0.01 <= width_ev <= 5):
        raise ValueError("The width σ must be between 0.01 and 5 eV" if shape == "gaussian"
                         else "FWHM must be between 0.01 and 5 eV")
    fwhm = width_ev * _FWHM_PER_SIGMA if shape == "gaussian" else width_ev
    return LineShape(shape, fwhm, gaussian_weight)


def uv_vis_curve(transitions: Sequence[Transition], sigma_ev: float = 0.4,
                 range_nm: tuple[float, float] | None = None,
                 points: int = 1000, shape: str = "gaussian",
                 gaussian_weight: float = 0.5) -> tuple[list[float], list[float]]:
    """Wavelengths (nm, ascending) and molar absorption coefficients (L/(mol cm)).

    ``sigma_ev`` is the width as defined by :func:`uv_line_shape`.
    """
    profile = uv_line_shape(shape, sigma_ev, gaussian_weight)
    if not transitions:
        raise ValueError("No transitions")
    if range_nm is None:
        wavelengths = [t.wavelength_nm for t in transitions]
        range_nm = (max(10.0, min(wavelengths) - 200), max(wavelengths) + 200)
    if range_nm[0] <= 0:
        raise ValueError("Wavelengths must be positive")
    x = _grid(range_nm[0], range_nm[1], points)
    if shape == "gaussian":   # expression kept exactly, so the curves are reproducible bit for bit
        height = UV_CONSTANT / (sigma_ev * EV_TO_CM1)
        y = [sum(height * t.oscillator_strength
                 * exp(-(((HC_EV_NM / wavelength) - t.energy_ev) / sigma_ev) ** 2)
                 for t in transitions) for wavelength in x]
    else:
        y = [sum(UV_AREA_EV * t.oscillator_strength
                 * profile.area(HC_EV_NM / wavelength - t.energy_ev)
                 for t in transitions) for wavelength in x]
    return x, y


def uv_stick_heights(transitions: Sequence[Transition], sigma_ev: float,
                     shape: str = "gaussian", gaussian_weight: float = 0.5) -> list[float]:
    """Peak molar absorption coefficient of each isolated band."""
    if shape == "gaussian":
        return [UV_CONSTANT * t.oscillator_strength / (sigma_ev * EV_TO_CM1) for t in transitions]
    peak = UV_AREA_EV * uv_line_shape(shape, sigma_ev, gaussian_weight).peak_value_of_area_profile()
    return [peak * t.oscillator_strength for t in transitions]


def gaussian_vibrations(text: str) -> tuple[VibrationalMode, ...]:
    """Modes of the last Gaussian harmonic-frequency section (standard table)."""
    lines = text.removeprefix("﻿").splitlines()
    starts = [i for i, line in enumerate(lines) if "Harmonic frequencies (cm**-1)" in line]
    if not starts:
        raise ValueError("No Gaussian harmonic-frequency section found")
    frequencies: list[float] = []
    ir: list[float] = []
    raman: list[float] = []
    rotational: list[float] = []
    symmetries: list[str] = []
    ids: list[int] = []
    expect_symmetry = False
    for line in lines[starts[-1] + 1:]:
        if "Harmonic frequencies (cm**-1)" in line or "- Thermochemistry -" in line:
            break
        fields = line.split()
        if expect_symmetry:
            expect_symmetry = False
            if fields and not any(c.isdigit() for c in fields[0]) and "--" not in line:
                symmetries.extend(fields)
                continue
        if re.match(r"^\s*\d+(\s+\d+)*\s*$", line) and len(frequencies) == len(ids):
            ids.extend(int(f) for f in fields)
            expect_symmetry = True
        elif line.lstrip().startswith("Frequencies --") and not line.lstrip().startswith(
                "Frequencies ---"):
            frequencies.extend(float(v) for v in line.split("--", 1)[1].split())
        elif line.lstrip().startswith("IR Inten    --"):
            ir.extend(float(v) for v in line.split("--", 1)[1].split())
        elif line.lstrip().startswith("Raman Activ --"):
            raman.extend(float(v) for v in line.split("--", 1)[1].split())
        elif line.lstrip().startswith("Rot. str.   --"):
            rotational.extend(float(v) for v in line.split("--", 1)[1].split())
    if not frequencies or len(ids) != len(frequencies):
        raise ValueError("Incomplete Gaussian frequency table")
    for name, values in (("IR intensities", ir), ("Raman activities", raman),
                         ("VCD rotational strengths", rotational)):
        if values and len(values) != len(frequencies):
            raise ValueError(f"{name} do not match the modes")
    if len(symmetries) != len(frequencies):
        symmetries = [""] * len(frequencies)
    return tuple(VibrationalMode(ids[i], frequencies[i], ir[i] if ir else None,
                                 raman[i] if raman else None,
                                 rotational[i] if rotational else None, symmetries[i])
                 for i in range(len(frequencies)))


def vibrational_curve(modes: Sequence[VibrationalMode], kind: str, fwhm_cm1: float = 15.0,
                      range_cm1: tuple[float, float] | None = None, points: int = 1000,
                      shape: str = "gaussian", gaussian_weight: float = 0.5,
                      scale: float = 1.0) -> tuple[list[float], list[float], int]:
    """Wavenumbers, summed intensities and the number of excluded imaginary modes.

    ``scale`` multiplies every frequency (a user-chosen scaling factor; 1 = none).
    """
    if kind not in {"ir", "raman"}:
        raise ValueError("Spectrum type must be IR or Raman")
    if not (isinstance(fwhm_cm1, int | float) and isfinite(fwhm_cm1) and 0.1 <= fwhm_cm1 <= 1000):
        raise ValueError("FWHM must be between 0.1 and 1000 cm⁻¹")
    if not (isinstance(scale, int | float) and isfinite(scale) and 0.5 <= scale <= 1.5):
        raise ValueError("The frequency scaling factor must be between 0.5 and 1.5")
    profile = LineShape(shape, fwhm_cm1, gaussian_weight)
    peaks, imaginary = scaled_peaks(modes, kind, scale)
    if range_cm1 is None:
        range_cm1 = (max(0.0, min(f for f, _ in peaks) - 200), max(f for f, _ in peaks) + 200)
    x = _grid(range_cm1[0], range_cm1[1], points)
    if shape == "gaussian":   # expression kept exactly, so the curves are reproducible bit for bit
        factor = 4 * log(2) / fwhm_cm1 ** 2
        y = [sum(value * exp(-factor * (wavenumber - frequency) ** 2)
                 for frequency, value in peaks) for wavenumber in x]
    else:
        y = [sum(value * profile.peak(wavenumber - frequency) for frequency, value in peaks)
             for wavenumber in x]
    return x, y, imaginary


def scaled_peaks(modes: Sequence[VibrationalMode], kind: str,
                 scale: float = 1.0) -> tuple[list[tuple[float, float]], int]:
    """(scaled wavenumber, intensity) of each real mode and the imaginary-mode count."""
    # ORCA lists translations/rotations as 0.00 cm^-1 entries without intensities.
    values = [(m.frequency_cm1, getattr(m, kind)) for m in modes if m.frequency_cm1 != 0]
    if any(value is None for _, value in values):
        raise ValueError(f"{'IR' if kind == 'ir' else 'Raman'} intensities are not available "
                         "for every mode")
    imaginary = sum(1 for frequency, _ in values if frequency < 0)
    peaks = [(frequency * scale, float(value)) for frequency, value in values if frequency > 0]
    if not peaks:
        raise ValueError("No real vibrational modes to plot")
    return peaks, imaginary


# --- E2 -------------------------------------------------------------------------------

# Stephens & Harada, Chirality 22, 229 (2010): R = 2.296e-39 * integral(Delta eps / E) dE with
# R in cgs (esu^2 cm^2 = erg esu cm / G) and Delta eps in L mol^-1 cm^-1, for any energy unit.
ROTATORY_CONSTANT = 2.296e-39
# Planck/Boltzmann ratio hc/k in cm K (CODATA 2018), for Raman intensities.
HC_OVER_K_CM_K = 1.438776877
# IR band area of the decadic molar absorption coefficient per km/mol of printed intensity, on a
# cm^-1 axis (L mol^-1 cm^-2). Gaussian and ORCA print the napierian integrated absorption
# coefficient A = integral of kappa d(nu) (IUPAC Green Book, 3rd ed., pp. 36-39), and
# 1 km/mol = 100 L mol^-1 cm^-2; epsilon = kappa / ln 10 gives 100 / ln 10 = 43.43. Multiwfn
# uses 100, which plots kappa.
IR_AREA_PER_KM_MOL = 100.0 / log(10)
# Multiwfn's common Raman normalisation constant (only the shape matters).
RAMAN_C = 1e-12
UNITS = ("nm", "ev", "cm-1")


def energy_to_unit(energy_ev: float, unit: str) -> float:
    if unit == "nm":
        return HC_EV_NM / energy_ev
    if unit == "ev":
        return energy_ev
    if unit == "cm-1":
        return energy_ev * EV_TO_CM1
    raise ValueError("Unit must be nm, eV or cm⁻¹")


def unit_to_energy(value: float, unit: str) -> float:
    if unit == "nm":
        return HC_EV_NM / value
    return value if unit == "ev" else value / EV_TO_CM1


def electronic_curve(energies_ev: Sequence[float], strengths: Sequence[float], kind: str = "uv",
                     unit: str = "nm", width_ev: float = 0.4, shape: str = "gaussian",
                     gaussian_weight: float = 0.5, shift_ev: float = 0.0,
                     value_range: tuple[float, float] | None = None, points: int = 1000
                     ) -> tuple[list[float], list[float], list[tuple[float, float]]]:
    """UV–Vis (epsilon from oscillator strengths) or ECD (Delta epsilon from rotatory
    strengths in 1e-40 cgs) on an nm, eV or cm^-1 axis, with sticks (position, peak height).

    Bands are broadened in energy with the chosen widths; ``shift_ev`` moves every
    transition before broadening. UV–Vis: area K f per band. ECD:
    Delta eps(E) = sum_i E_i R_i 1e-40 / 2.296e-39 g(E - E_i), g of unit area in eV.
    """
    if kind not in ("uv", "ecd"):
        raise ValueError("Spectrum kind must be UV–Vis or ECD")
    if unit not in UNITS:
        raise ValueError("Unit must be nm, eV or cm⁻¹")
    if len(energies_ev) != len(strengths) or not energies_ev:
        raise ValueError("No transitions")
    if not (isfinite(shift_ev) and abs(shift_ev) <= 5):
        raise ValueError("The energy shift must be between −5 and 5 eV")
    profile = uv_line_shape(shape, width_ev, gaussian_weight)
    centres = [e + shift_ev for e in energies_ev]
    if any(e <= 0 for e in centres):
        raise ValueError("The shift makes a transition energy zero or negative")
    if kind == "uv":
        areas = [UV_AREA_EV * s for s in strengths]
    else:
        areas = [e * r * 1e-40 / ROTATORY_CONSTANT for e, r in zip(centres, strengths, strict=True)]
    positions = [energy_to_unit(e, unit) for e in centres]
    if value_range is None:
        if unit == "nm":
            value_range = (max(10.0, min(positions) - 200), max(positions) + 200)
        elif unit == "ev":
            value_range = (max(0.05, min(positions) - 2), max(positions) + 2)
        else:
            value_range = (max(400.0, min(positions) - 16000), max(positions) + 16000)
    if value_range[0] <= 0:
        raise ValueError("The plot range must be positive")
    x = _grid(value_range[0], value_range[1], points)
    y = [sum(a * profile.area(unit_to_energy(v, unit) - c) for a, c in zip(areas, centres,
                                                                         strict=True))
         for v in x]
    peak = profile.peak_value_of_area_profile()
    sticks = [(p, a * peak) for p, a in zip(positions, areas, strict=True)]
    return x, y, sticks


def power_law_scaled(frequency_cm1: float, coefficient: float, exponent: float) -> float:
    """Power-law frequency scaling lambda1 * omega^lambda2 (Multiwfn manual 2026.10.1 §3.13.3,
    J. Chem. Theory Comput. 2026, DOI 10.1021/acs.jctc.6c01138); parameters from the user."""
    return float(coefficient * frequency_cm1 ** exponent)


def raman_intensity(frequency_cm1: float, activity: float, incident_cm1: float,
                    temperature_k: float) -> float:
    """Raman intensity from activity: C (nu0 - nu)^4 S / (nu (1 - exp(-hc nu / kT))), with C =
    1e-12 as in Multiwfn (manual §3.13.1; the same formula as the ORCA 6.1.1 manual §5.18.4)."""
    if not (isfinite(incident_cm1) and incident_cm1 > frequency_cm1 > 0):
        raise ValueError("The excitation line must lie above every vibrational frequency")
    if not (isfinite(temperature_k) and temperature_k > 0):
        raise ValueError("The temperature must be positive")
    boltzmann = -expm1(-HC_OVER_K_CM_K * frequency_cm1 / temperature_k)
    return RAMAN_C * (incident_cm1 - frequency_cm1) ** 4 * activity / (frequency_cm1 * boltzmann)


def area_curve(peaks: Sequence[tuple[float, float]], fwhm: float, shape: str = "gaussian",
               gaussian_weight: float = 0.5, value_range: tuple[float, float] | None = None,
               points: int = 1000, factor: float = 1.0
               ) -> tuple[list[float], list[float], list[tuple[float, float]]]:
    """Bands of area factor * value on a wavenumber axis (IR epsilon, VCD), with sticks at
    each band's isolated peak height."""
    if not peaks:
        raise ValueError("No bands to plot")
    profile = LineShape(shape, fwhm, gaussian_weight)
    if value_range is None:
        value_range = (max(0.0, min(f for f, _ in peaks) - 200), max(f for f, _ in peaks) + 200)
    x = _grid(value_range[0], value_range[1], points)
    y = [sum(factor * v * profile.area(w - f) for f, v in peaks) for w in x]
    top = profile.peak_value_of_area_profile()
    return x, y, [(f, factor * v * top) for f, v in peaks]


def extrema(x: Sequence[float], y: Sequence[float], relative: float = 0.05,
            signed: bool = False) -> list[tuple[float, float]]:
    """Local maxima (and minima when ``signed``) whose magnitude is at least ``relative`` of
    the largest |y|, as (position, value), strongest first."""
    if len(x) != len(y) or len(x) < 3:
        return []
    largest = max(abs(v) for v in y)
    if largest == 0:
        return []
    found = []
    for i in range(1, len(y) - 1):
        if y[i] > y[i - 1] and y[i] >= y[i + 1] and y[i] >= relative * largest:
            found.append((x[i], y[i]))
        elif signed and y[i] < y[i - 1] and y[i] <= y[i + 1] and -y[i] >= relative * largest:
            found.append((x[i], y[i]))
    return sorted(found, key=lambda p: -abs(p[1]))


def rotatory_strengths(text: str, gauge: str = "velocity") -> tuple[float, ...]:
    """ECD rotatory strengths (1e-40 cgs) of the last excited-state block, in state order.

    Gaussian prints a velocity and a length table before its last "Excitation energies and
    oscillator strengths:" block (R in column 5); ORCA prints "CD SPECTRUM VIA TRANSITION
    ELECTRIC DIPOLE MOMENTS" (length) and "... VELOCITY DIPOLE MOMENTS" tables.
    """
    if gauge not in ("velocity", "length"):
        raise ValueError("The gauge must be velocity or length")
    lines = text.removeprefix("\ufeff").splitlines()
    if any("Excitation energies and oscillator strengths:" in line for line in lines):
        return _gaussian_rotatory(lines, gauge)
    return _orca_rotatory(lines, gauge)


def _gaussian_rotatory(lines: list[str], gauge: str) -> tuple[float, ...]:
    blocks = [i for i, line in enumerate(lines)
              if "Excitation energies and oscillator strengths:" in line]
    end = blocks[-1]
    # Only a table printed after the previous excitation block belongs
    # to the same job step; an earlier step's table must not be paired with these energies.
    start = blocks[-2] + 1 if len(blocks) > 1 else 0
    column = "R(velocity)" if gauge == "velocity" else "R(length)"
    heads = [i for i in range(start, end) if "Rotatory Strengths (R) in cgs" in lines[i]
             and i + 1 < end and column in lines[i + 1]]
    if not heads:
        raise ValueError("No rotatory strengths printed with the last excited-state block "
                         "(Gaussian prints them for TD/CIS excited states)")
    values: list[float] = []
    for index in range(heads[-1] + 2, end):
        fields = lines[index].split()
        if len(fields) < 5 or not fields[0].isdigit():
            break
        if int(fields[0]) != len(values) + 1:
            raise ValueError(f"Line {index + 1}: rotatory-strength states are not consecutive")
        values.append(float(fields[4]))
    if not values:
        raise ValueError(f"Line {heads[-1] + 1}: empty rotatory-strength table")
    return tuple(values)


def _orca_rotatory(lines: list[str], gauge: str) -> tuple[float, ...]:
    # ORCA 5 titles the length-gauge table plain "CD SPECTRUM" (ORCA 6: "... VIA TRANSITION
    # ELECTRIC DIPOLE MOMENTS"), numbers rows by state ("1  cm-1  nm  R  MX MY MZ") and
    # writes "spin forbidden" for triplets, which have no rotatory strength.
    titles = (("CD SPECTRUM VIA TRANSITION VELOCITY DIPOLE MOMENTS",) if gauge == "velocity"
              else ("CD SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS", "CD SPECTRUM"))
    absorption = [i for i, line in enumerate(lines) if line.strip()
                  == "ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS"]
    after = absorption[-1] if absorption else -1
    # The CD table must follow the absorption block the energies come from.
    heads = [i for i, line in enumerate(lines) if line.strip() in titles and i > after]
    if not heads:
        raise ValueError("No ORCA CD spectrum printed with the last absorption spectrum "
                         "(full TD-DFT or TDA prints it)")
    values: list[float] = []
    dashes = 0
    for index in range(heads[-1] + 1, len(lines)):
        stripped = lines[index].strip()
        if set(stripped) == {"-"}:
            dashes += 1
            if dashes == 3:
                break
            continue
        if dashes == 2 and stripped:
            fields = stripped.split()
            if len(fields) >= 7 and fields[1] == "->":
                values.append(float(fields[6]))
            elif fields[0].isdigit() and fields[3:5] == ["spin", "forbidden"]:
                values.append(0.0)
            elif fields[0].isdigit() and len(fields) >= 7:
                values.append(float(fields[3]))
            else:
                raise ValueError(f"Line {index + 1}: malformed CD row")
        elif dashes == 2 and not stripped and values:
            break
    if not values:
        raise ValueError(f"Line {heads[-1] + 1}: empty CD table")
    return tuple(values)

