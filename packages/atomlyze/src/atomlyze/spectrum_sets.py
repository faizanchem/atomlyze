"""Several spectra together — conformer weights and experimental spectra; pure text.

Boltzmann weights use each file's last electronic energy or its Gibbs free energy, read
with the existing Gaussian and ORCA property readers. An experimental spectrum
is a two-column numeric text file; its x values must be in the plot's unit
.
"""

import re
from collections.abc import Sequence
from dataclasses import dataclass
from math import exp, isfinite, log10

from .dos import orbital_levels
from .excitation_amplitudes import frontier_label, read_amplitudes
from .gaussian_output import final_energy, gaussian_properties
from .parsers import parse_orca_properties, parse_orca_vibrations
from .spectra import (
    HC_EV_NM,
    IR_AREA_PER_KM_MOL,
    ROTATORY_CONSTANT,
    VibrationalMode,
    area_curve,
    electronic_curve,
    excited_states,
    extrema,
    gaussian_vibrations,
    power_law_scaled,
    raman_intensity,
    rotatory_strengths,
    vibrational_curve,
)

# CODATA 2018: hartree in J, Boltzmann constant in J/K.
HARTREE_J = 4.3597447222071e-18
BOLTZMANN_J_K = 1.380649e-23
MAX_EXPERIMENT_POINTS = 200_000
_NUMBER = re.compile(r"[+-]?(\d+(\.\d*)?|\.\d+)([eEdD][+-]?\d+)?")


@dataclass(frozen=True)
class FileEnergy:
    electronic: float | None     # hartree
    gibbs: float | None          # hartree
    temperature: float | None = None   # K, of the last thermochemistry block
    gibbs_job: int | None = None       # earlier job of the same geometry that gave the Gibbs
                                       # energy, when the spectrum's own job has none


def is_program_output(text: str) -> bool:
    head = text[:200_000]
    return ("O   R   C   A" in head or "Entering Gaussian System" in head
            or re.search(r"^\s*Gaussian \d+:", head, re.M) is not None)


_ORCA_FINAL = re.compile(r"^FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)\s*$", re.M)
_ORCA_ROOT = re.compile(r"^\s*DE\(CIS\)\s+=\s+(-?\d+\.\d+)\s+Eh", re.M)


def _orca_ground_energy(text: str) -> float | None:
    """The last FINAL SINGLE POINT ENERGY, which includes dispersion, gCP and other
    corrections of composite methods such as r2SCAN-3c. In excited-state runs it also
    includes the excitation energy DE(CIS) of the chosen root, printed just before it in the
    same step; that excitation energy is subtracted to give the ground state."""
    finals = list(_ORCA_FINAL.finditer(text))
    if not finals:
        return None
    start = finals[-2].end() if len(finals) > 1 else 0
    roots = list(_ORCA_ROOT.finditer(text, start, finals[-1].start()))
    energy = float(finals[-1].group(1))
    return energy - float(roots[-1].group(1)) if roots else energy


_THERMO_T = re.compile(r"^\s*Temperature\s+(?:\.\.\.\s+)?(\d+\.\d+)\s+(?:K\b|Kelvin)", re.M)


def _thermo_temperature(text: str) -> float | None:
    """Temperature of the last thermochemistry block: Gaussian "Temperature 298.150 Kelvin.",
    ORCA "Temperature ... 298.15 K"."""
    found = _THERMO_T.findall(text)
    return float(found[-1]) if found else None


_ORCA_JOB_MARK = re.compile(r"JOB NUMBER\s+\d+")


def _job_starts(lines: list[str], orca: bool) -> list[int]:
    """0-based first lines of the jobs of an output: a Gaussian Link1 step starts with
    "Entering Link 1" (after the file's "Entering Gaussian System" banner for the first), an
    ORCA compound-job step with "JOB NUMBER n"."""
    starts = {0}
    banner = False
    for i, row in enumerate(lines):
        if orca:
            if _ORCA_JOB_MARK.search(row):
                starts.add(i)
        elif row.startswith(" Entering Gaussian System"):
            starts.add(i)
            banner = True
        elif row.startswith(" Entering Link 1 "):
            if not banner:
                starts.add(i)
            banner = False
    return sorted(starts)


def _species(text: str) -> tuple[tuple[str, ...], tuple[int, int], list[float]] | None:
    """Elements in atom order, declared (charge, multiplicity) and the interatomic distances of
    the last geometry of one job, or None when any of them is missing. A Gibbs energy is
    transferred only between jobs that agree in all three; sorted distances alone would let
    H2 and HeH+ match."""
    from .output_structures import read_output
    try:
        output = read_output(text)
        atoms = output.geometries[-1].atoms
    except (ValueError, IndexError):
        return None
    if output.declared_state is None:
        return None
    points = [xyz for _, xyz in atoms]
    distances = [sum((a - b) ** 2 for a, b in zip(p, q, strict=True)) ** 0.5
                 for i, p in enumerate(points) for q in points[i + 1:]]
    return tuple(e for e, _ in atoms), output.declared_state, distances


def _spectrum_energy(text: str, line: int) -> FileEnergy:
    """Energies for weighting the spectrum printed at 1-based ``line``. They come from the job
    that printed the spectrum, never from a later job. The one exception is the common Opt
    Freq then TD chain: the Gibbs free energy of the latest earlier job is used when that
    job has the same atoms in the same order, the same charge and multiplicity, and ended at
    the same geometry (every interatomic distance within 1e-4 A)."""
    orca = "O   R   C   A" in text[:200_000]
    lines = text.splitlines(keepends=True)
    starts = _job_starts(lines, orca)
    k = max(i for i, s in enumerate(starts) if s <= line - 1)

    def segment(j: int) -> str:
        body = "".join(lines[starts[j]:starts[j + 1] if j + 1 < len(starts) else len(lines)])
        # Later ORCA steps print no banner; the first job's banner lets the readers know it.
        return body if j == 0 or not orca else "".join(lines[:starts[1]]) + body

    own = file_energy(segment(k), orca)
    if own.gibbs is not None or k == 0:
        return own
    for j in range(k - 1, -1, -1):
        earlier = file_energy(segment(j), orca)
        if earlier.gibbs is None:
            continue
        mine, theirs = _species(segment(k)), _species(segment(j))
        if (mine is None or theirs is None or mine[:2] != theirs[:2]
                or any(abs(a - b) > 1e-4 for a, b in zip(mine[2], theirs[2], strict=True))):
            return own
        return FileEnergy(own.electronic, earlier.gibbs, earlier.temperature, j + 1)
    return own


def file_energy(text: str, orca: bool | None = None) -> FileEnergy:
    """Last electronic energy and Gibbs free energy printed in a Gaussian or ORCA output (or
    in one job of it, see _spectrum_energy; ``orca`` then names the program)."""
    if orca if orca is not None else "O   R   C   A" in text[:200_000]:
        observations = parse_orca_properties(text).properties

        def last(kind: str) -> float | None:
            values = [o.value for o in observations if o.kind == kind]
            return values[-1] if values else None

        return FileEnergy(_orca_ground_energy(text), last("gibbs"), _thermo_temperature(text))
    try:
        properties = gaussian_properties(text)
    except ValueError:            # no energies to read; they matter only for conformer weights
        return FileEnergy(None, None)

    def printed(name: str) -> float | None:
        found = properties.last(name)
        return None if found is None or not isinstance(found.value, int | float) \
            else float(found.value)

    # The method's own energy (e.g. MP2 or a double hybrid), not only its SCF part.
    return FileEnergy(final_energy(properties)[0], printed("Gibbs free energy"),
                      _thermo_temperature(text))


def boltzmann_weights(energies_hartree: Sequence[float], temperature_k: float = 298.15
                      ) -> list[float]:
    """Normalised Boltzmann weights relative to the lowest energy."""
    if not energies_hartree:
        raise ValueError("No energies to weight")
    if not (isfinite(temperature_k) and 1 <= temperature_k <= 5000):
        raise ValueError("The temperature must be between 1 and 5000 K")
    if not all(isfinite(e) for e in energies_hartree):
        raise ValueError("Every energy must be a finite number")
    lowest = min(energies_hartree)
    kt = BOLTZMANN_J_K * temperature_k / HARTREE_J
    factors = [exp(-(e - lowest) / kt) for e in energies_hartree]
    total = sum(factors)
    return [f / total for f in factors]


def read_experimental(text: str) -> tuple[list[float], list[float]]:
    """Two numeric columns (x, y) separated by spaces, tabs, commas or semicolons.

    Lines starting with # are comments; one leading header line is allowed. Points are
    returned sorted by x.
    """
    points: list[tuple[float, float]] = []
    header_seen = False
    for number, line in enumerate(text.removeprefix("﻿").splitlines(), 1):
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        fields = [f for f in re.split(r"[\s,;]+", stripped) if f]
        if len(fields) < 2 or not (_NUMBER.fullmatch(fields[0]) and _NUMBER.fullmatch(fields[1])):
            if not points and not header_seen:
                header_seen = True
                continue
            raise ValueError(f"Line {number}: expected two numbers (x and y)")
        x, y = (float(f.replace("d", "e").replace("D", "e")) for f in fields[:2])
        if not (isfinite(x) and isfinite(y)):
            raise ValueError(f"Line {number}: values must be finite")
        points.append((x, y))
        if len(points) > MAX_EXPERIMENT_POINTS:
            raise ValueError(f"At most {MAX_EXPERIMENT_POINTS:,} points are read")
    if len(points) < 5:
        raise ValueError("An experimental spectrum needs at least five points")
    points.sort()
    return [p[0] for p in points], [p[1] for p in points]


# --- Assembling the plotted set -------------------------------------------------

@dataclass(frozen=True)
class ElectronicData:
    name: str
    program: str
    line: int
    labels: tuple[str, ...]
    energies_ev: tuple[float, ...]
    oscillator: tuple[float, ...]
    rotatory: dict[str, tuple[float, ...]]      # gauge -> R (1e-40 cgs), when printed
    pairs: tuple[str, ...]                      # main orbital pairs per state ("" if unknown)
    energy: FileEnergy


@dataclass(frozen=True)
class VibrationalData:
    name: str
    source: str
    modes: tuple[VibrationalMode, ...]
    energy: FileEnergy


@dataclass(frozen=True)
class Experiment:
    name: str
    x: tuple[float, ...]
    y: tuple[float, ...]


@dataclass(frozen=True)
class SpectrumSet:
    series: list[dict[str, object]]
    notes: list[str]
    table: list[list[object]]          # header row first
    csv_rows: list[list[object]]       # header row first
    peaks: list[list[object]]          # header row first
    failures: list[tuple[str, str]]    # (file, reason) left out of the plot


@dataclass(frozen=True)
class SetOptions:
    """Choices shared by both spectrum families."""
    kind: str                          # "uv", "ecd", "ir", "raman", "vcd"
    width: float                       # UV/ECD: as uv_line_shape; vibrational: FWHM (cm^-1)
    shape: str = "gaussian"
    gaussian_weight: float = 0.5
    value_range: tuple[float, float] | None = None
    unit: str = "nm"                   # electronic x axis
    shift_ev: float = 0.0
    gauge: str = "velocity"
    ir_unit: str = "epsilon"           # "epsilon" or "height"
    partial_ensemble: bool = False     # weight the remaining conformers if a file fails
    experiment_ordinate: str = "absorbance"   # IR experiment: or "transmittance", "percent"
    raman: str = "activity"            # "activity" or "intensity"
    incident_nm: float | None = None
    raman_temperature: float = 298.15
    scaling: str = "none"              # "none", "uniform", "power"
    scale: float = 1.0
    power: tuple[float, float] = (1.0, 1.0)
    conformers: str = "off"            # "off", "electronic", "gibbs"
    temperature: float = 298.15
    scale_experiment: bool = True
    points: int = 2000


def read_electronic(name: str, text: str) -> ElectronicData:
    states = excited_states(text)
    rotatory: dict[str, tuple[float, ...]] = {}
    for gauge in ("velocity", "length"):
        try:
            values = rotatory_strengths(text, gauge)
        except ValueError:
            continue
        if len(values) == len(states.transitions):
            rotatory[gauge] = values
    return ElectronicData(name, states.program, states.line,
                          tuple(t.label for t in states.transitions),
                          tuple(t.energy_ev for t in states.transitions),
                          tuple(t.oscillator_strength for t in states.transitions),
                          rotatory, _main_pairs(text, len(states.transitions)),
                          _spectrum_energy(text, states.line))


def _main_pairs(text: str, count: int) -> tuple[str, ...]:
    """The two largest orbital pairs of each state, when amplitudes and orbitals are printed."""
    try:
        amplitudes = read_amplitudes(text)
        levels = {level.channel: sum(1 for n in level.occupations if n > 0)
                  for level in orbital_levels(text)}
    except ValueError:
        return ("",) * count
    by_number = {s.number: s for s in amplitudes.states}
    result = []
    for number in range(1, count + 1):
        state = by_number.get(number)
        if state is None:
            result.append("")
            continue
        norm = sum(a.value ** 2 for a in state.excitations) or 1.0
        top = sorted(state.excitations, key=lambda a: -abs(a.value))[:2]
        texts = []
        for a in top:
            occupied = levels.get(a.spin) or levels.get("restricted")
            if occupied is None:
                texts.append(f"{a.occupied + 1} → {a.virtual + 1}")
            else:
                texts.append(f"{frontier_label(a.occupied, occupied, a.spin)} → "
                             f"{frontier_label(a.virtual, occupied, a.spin)}")
            texts[-1] += f" {100 * a.value ** 2 / norm:.0f}%"
        result.append("; ".join(texts))
    return tuple(result)


def read_vibrational(name: str, text: str) -> VibrationalData:
    if "O   R   C   A" in text[:200_000]:
        blocks = parse_orca_vibrations(text)
        modes = tuple(VibrationalMode(m.mode_id, m.frequency_cm1, m.ir, m.raman, m.vcd)
                      for m in blocks[-1].modes)
        source = f"ORCA frequency block at line {blocks[-1].line}"
        line = blocks[-1].line
    else:
        modes = gaussian_vibrations(text)
        source = "last Gaussian harmonic-frequency table"
        line = 1 + max(i for i, row in enumerate(text.removeprefix("\ufeff").splitlines())
                       if "Harmonic frequencies (cm**-1)" in row)
    return VibrationalData(name, source, modes, _spectrum_energy(text, line))


def _weights(data: Sequence[ElectronicData | VibrationalData], options: SetOptions,
             notes: list[str], failures: Sequence[tuple[str, str]] = ()) -> list[float] | None:
    if options.conformers == "off":
        return None
    # A file that could not be used would silently change the
    # ensemble, so weighting the remaining conformers needs the user's confirmation.
    if failures and not options.partial_ensemble:
        raise ValueError("Boltzmann weighting needs every conformer, but "
                         + "; ".join(f"{name} could not be used ({reason})"
                                     for name, reason in failures)
                         + ". Remove the file, or allow weighting of the remaining conformers")
    if len(data) < 2:
        return None
    if options.conformers == "gibbs":
        for d in data:
            t = d.energy.temperature
            # A Gibbs energy whose temperature is not printed is refused.
            if t is None and d.energy.gibbs is not None:
                raise ValueError(f"{d.name}: the temperature of the Gibbs free energy is not "
                                 "printed in the job of the spectrum")
            if t is not None and abs(t - options.temperature) > 0.01:
                raise ValueError(f"{d.name}: the Gibbs free energy was computed at {t:g} K, but "
                                 f"the weights are for {options.temperature:g} K; set the "
                                 "temperature to that of the files")
    energies = [d.energy.electronic if options.conformers == "electronic" else d.energy.gibbs
                for d in data]
    missing = [d.name for d, e in zip(data, energies, strict=True) if e is None]
    if missing:
        kind = "electronic" if options.conformers == "electronic" else "Gibbs free"
        raise ValueError(f"No {kind} energy printed in: {', '.join(missing)}")
    known = [e for e in energies if e is not None]
    weights = boltzmann_weights(known, options.temperature)
    lowest = min(known)
    if failures:
        notes.append(f"Boltzmann weights over {len(data)} of {len(data) + len(failures)} files, "
                     "as allowed; left out: " + ", ".join(name for name, _ in failures))
    notes.append(f"Boltzmann weights at {options.temperature:g} K from "
                 f"{'electronic' if options.conformers == 'electronic' else 'Gibbs free'} "
                 "energies (the files are assumed to be conformers of one molecule at one "
                 "level of theory): " + "; ".join(
                     f"{d.name} {100 * w:.1f}% (ΔE {2625.4996394799 * (e - lowest):.2f} "
                     "kJ/mol)" for d, w, e in zip(data, weights, known, strict=True)))
    borrowed = [f"{d.name} (job {d.energy.gibbs_job})" for d in data
                if options.conformers == "gibbs" and d.energy.gibbs_job is not None]
    if borrowed:
        notes.append("Gibbs free energies taken from an earlier job of the same file at the "
                     "same geometry, since the job of the spectrum prints none: "
                     + ", ".join(borrowed))
    return weights


def _experiment_ordinate(values: list[float], ordinate: str) -> tuple[list[float], str]:
    """An experimental IR ordinate as the user declared it (the kind is
    never guessed from the values). Transmittance, as a fraction or in %, is converted to
    absorbance A = -log10 T; absorbance and epsilon are used as given."""
    if ordinate == "absorbance":
        return values, ", absorbance or ε as given"
    full = {"transmittance": 1.0, "percent": 100.0}.get(ordinate)
    if full is None:
        raise ValueError("The experimental ordinate must be absorbance, transmittance or percent")
    if min(values) < 0 or max(values) > full * 1.005:
        raise ValueError(f"Transmittance{' (%)' if full == 100 else ''} must lie between 0 and "
                         f"{full:g}; check the declared ordinate of the experimental spectrum")
    # No floor is applied; a transmittance of zero has no
    # absorbance and is refused, so the converted values are exactly -log10 T.
    zero = [i + 1 for i, v in enumerate(values) if v <= 0]
    if zero:
        raise ValueError(f"The experimental transmittance is zero at {len(zero)} point(s) "
                         f"(first: point {zero[0]}), where the absorbance -log10 T is not "
                         "finite; remove those points or give the spectrum as absorbance")
    return ([-log10(v / full) for v in values],
            f", declared as transmittance ({'%' if full == 100 else 'fraction'}) and converted "
            "to absorbance −log10 T")


def _finish(series: list[dict[str, object]], weights: list[float] | None,
            experiments: Sequence[Experiment], options: SetOptions, notes: list[str],
            signed: bool, value_name: str, x_name: str,
            table: list[list[object]], failures: list[tuple[str, str]],
            left_out: Sequence[tuple[str, str]] = ()) -> SpectrumSet:
    """Weighted sum, experiment scaling, peaks and CSV rows for the computed curves."""
    if weights is not None:
        x = series[0]["x"]
        assert isinstance(x, list)
        total = [sum(w * s["y"][i] for w, s in zip(weights, series, strict=True))  # type: ignore[index]
                 for i in range(len(x))]
        for s in series:
            s["dashed"] = True
        label = ("Boltzmann-weighted" if not left_out else
                 f"Boltzmann-weighted ({len(weights)} of {len(weights) + len(left_out)} files)")
        series.append({"label": label, "x": x, "y": total, "sticks": [],
                       "colour": len(series)})
    calculated = [s for s in series if not s.get("dashed")] or series
    largest = max(max(abs(v) for v in s["y"]) for s in calculated)  # type: ignore[attr-defined]
    experiment_quantity: dict[str, str] = {}
    for n, exp_data in enumerate(experiments):
        values, converted = list(exp_data.y), ""
        if options.kind == "ir":
            values, converted = _experiment_ordinate(values, options.experiment_ordinate)
        top = max(abs(v) for v in values)
        factor = largest / top if options.scale_experiment and top > 0 else 1.0
        kind = ("absorbance from transmittance" if options.kind == "ir"
                and options.experiment_ordinate != "absorbance" else "experimental value as given")
        experiment_quantity[f"Experiment: {exp_data.name}"] = (
            f"{kind}; scaled by {factor:.6g}" if factor != 1.0 else kind)
        series.append({"label": f"Experiment: {exp_data.name}", "x": list(exp_data.x),
                       "y": [factor * v for v in values], "sticks": [],
                       "colour": len(series) + n, "experiment": True})
        notes.append(f"{exp_data.name}: experimental spectrum, {len(exp_data.x)} points{converted} "
                     + (f"scaled by {factor:.4g} to the calculated maximum"
                        if factor != 1.0 else "unscaled")
                     + f"; its x values are taken as {x_name}")
    peaks: list[list[object]] = [["curve", x_name, value_name]]
    for s in calculated:
        for position, value in extrema(s["x"], s["y"], signed=signed)[:8]:  # type: ignore[arg-type]
            peaks.append([s["label"], position, value])
    # Each row names its quantity, since an experimental curve is not in
    # the unit of the calculated ones.
    csv_rows: list[list[object]] = [["curve", x_name, "value", "quantity"]]
    for s in series:
        quantity = experiment_quantity.get(str(s["label"]), value_name)
        csv_rows.extend([s["label"], a, b, quantity]
                        for a, b in zip(s["x"], s["y"], strict=True))  # type: ignore[call-overload]
    return SpectrumSet(series, notes, table, csv_rows, peaks, failures)


def electronic_set(data: Sequence[ElectronicData], experiments: Sequence[Experiment],
                   options: SetOptions,
                   unread: Sequence[tuple[str, str]] = ()) -> SpectrumSet:
    """UV–Vis or ECD curves of every file on one common range. ``unread`` lists the
    selected files that could not be read at all; for conformer weighting they count as left
    out."""
    if not data:
        raise ValueError("No excited-state output to plot")
    notes: list[str] = []
    failures: list[tuple[str, str]] = []
    strengths = []
    usable = []
    for d in data:
        if options.kind == "ecd":
            if options.gauge not in d.rotatory:
                failures.append((d.name, f"no {options.gauge}-gauge rotatory strengths printed"))
                continue
            strengths.append(d.rotatory[options.gauge])
        else:
            strengths.append(d.oscillator)
        usable.append(d)
    if not usable:
        return SpectrumSet([], notes, [], [], [], failures)
    data = usable
    if options.value_range is None:
        lows, highs = [], []
        for d, s in zip(data, strengths, strict=True):
            x, _, _ = electronic_curve(d.energies_ev, s, options.kind, options.unit,
                                       options.width, options.shape, options.gaussian_weight,
                                       options.shift_ev, None, 2)
            lows.append(x[0])
            highs.append(x[-1])
        value_range = (min(lows), max(highs))
    else:
        value_range = options.value_range
    weights = _weights(data, options, notes, [*unread, *failures])
    series: list[dict[str, object]] = []
    table: list[list[object]] = [["file", "state", "energy_eV", "wavelength_nm",
                                  "oscillator_strength", "R_velocity_1e-40cgs",
                                  "R_length_1e-40cgs", "main_pairs"]]
    for n, (d, s) in enumerate(zip(data, strengths, strict=True)):
        x, y, sticks = electronic_curve(d.energies_ev, s, options.kind, options.unit,
                                        options.width, options.shape, options.gaussian_weight,
                                        options.shift_ev, value_range, options.points)
        if weights is not None:
            sticks = [(p, weights[n] * h) for p, h in sticks]
        series.append({"label": d.name, "x": x, "y": y, "sticks": [list(p) for p in sticks],
                       "colour": n})
        notes.append(f"{d.name}: {d.program}, {len(d.energies_ev)} transitions from the "
                     f"absorption section at line {d.line}"
                     + (f"; rotatory strengths, {options.gauge} gauge"
                        if options.kind == "ecd" else ""))
        if options.kind == "ecd" and all(abs(r) < 5e-6 for r in s):
            notes.append(f"{d.name}: every rotatory strength is zero, so the ECD curve is flat; "
                         "ECD needs a chiral molecule (an achiral or symmetric one has none)")
        for i, label in enumerate(d.labels):
            table.append([d.name, label, d.energies_ev[i], HC_EV_NM / d.energies_ev[i],
                          d.oscillator[i], d.rotatory.get("velocity", (None,) * (i + 1))[i],
                          d.rotatory.get("length", (None,) * (i + 1))[i], d.pairs[i]])
    if options.shift_ev:
        notes.append(f"Every transition shifted by {options.shift_ev:+g} eV before broadening")
    unit_name = {"nm": "wavelength_nm", "ev": "energy_eV", "cm-1": "wavenumber_cm-1"}[options.unit]
    value_name = "delta_epsilon_L_mol-1_cm-1" if options.kind == "ecd" else "epsilon_L_mol-1_cm-1"
    return _finish(series, weights, experiments, options, notes, options.kind == "ecd",
                   value_name, unit_name, table, failures,
                   [*unread, *failures])


def _vib_values(d: VibrationalData, options: SetOptions) -> tuple[list[tuple[float, float]], int]:
    attribute = {"ir": "ir", "raman": "raman", "vcd": "vcd"}[options.kind]
    real = [m for m in d.modes if m.frequency_cm1 != 0]
    if any(getattr(m, attribute) is None for m in real):
        name = {"ir": "IR intensities", "raman": "Raman activities",
                "vcd": "VCD rotational strengths"}[options.kind]
        raise ValueError(f"{name} are not printed for every mode")
    imaginary = sum(1 for m in real if m.frequency_cm1 < 0)
    peaks = []
    for m in real:
        if m.frequency_cm1 < 0:
            continue
        value = float(getattr(m, attribute))
        if options.kind == "raman" and options.raman == "intensity":
            if options.incident_nm is None:
                raise ValueError("Enter the excitation wavelength for Raman intensities")
            value = raman_intensity(m.frequency_cm1, value, 1e7 / options.incident_nm,
                                    options.raman_temperature)
        frequency = m.frequency_cm1
        if options.scaling == "uniform":
            frequency *= options.scale
        elif options.scaling == "power":
            frequency = power_law_scaled(frequency, *options.power)
        peaks.append((frequency, value))
    if not peaks:
        raise ValueError("No real vibrational modes to plot")
    return peaks, imaginary


def vibrational_set(data: Sequence[VibrationalData], experiments: Sequence[Experiment],
                    options: SetOptions,
                   unread: Sequence[tuple[str, str]] = ()) -> SpectrumSet:
    """IR, Raman or VCD curves of every file on one common range."""
    if not data:
        raise ValueError("No frequency output to plot")
    if options.scaling == "uniform" and not 0.5 <= options.scale <= 1.5:
        raise ValueError("The frequency scaling factor must be between 0.5 and 1.5")
    if options.scaling not in ("none", "uniform", "power"):
        raise ValueError("Unknown frequency scaling")
    if not (isfinite(options.width) and 0.1 <= options.width <= 1000):
        raise ValueError("FWHM must be between 0.1 and 1000 cm⁻¹")
    notes: list[str] = []
    failures: list[tuple[str, str]] = []
    usable, peaks_by_file = [], []
    for d in data:
        try:
            peaks_by_file.append(_vib_values(d, options))
        except ValueError as error:
            if "excitation wavelength" in str(error):
                raise
            failures.append((d.name, str(error)))
            continue
        usable.append(d)
    if not usable:
        return SpectrumSet([], notes, [], [], [], failures)
    data = usable
    if options.value_range is None:
        everything = [f for peaks, _ in peaks_by_file for f, _ in peaks]
        value_range = (max(0.0, min(everything) - 200), max(everything) + 200)
    else:
        value_range = options.value_range
    weights = _weights(data, options, notes, [*unread, *failures])
    series: list[dict[str, object]] = []
    table: list[list[object]] = [["file", "mode", "symmetry", "frequency_cm-1",
                                  "plotted_frequency_cm-1", "IR_km_mol-1",
                                  "Raman_activity_A4_amu-1", "VCD_R_1e-44_esu2_cm2"]]
    for n, (d, (peaks, imaginary)) in enumerate(zip(data, peaks_by_file, strict=True)):
        if options.kind in ("ir", "raman") and not (options.kind == "ir"
                                                   and options.ir_unit == "epsilon"):
            x, y, imag = vibrational_curve([VibrationalMode(i, f, v, v) for i, (f, v)
                                            in enumerate(peaks, 1)], options.kind,
                                           options.width, value_range, options.points,
                                           options.shape, options.gaussian_weight)
            sticks = [(f, v) for f, v in peaks]
        elif options.kind == "ir":
            x, y, sticks = area_curve(peaks, options.width, options.shape,
                                      options.gaussian_weight, value_range, options.points,
                                      IR_AREA_PER_KM_MOL)
        else:   # VCD: Delta epsilon = nu R 1e-44 / 2.296e-39 per unit-area band
            x, y, sticks = area_curve([(f, f * r * 1e-44 / ROTATORY_CONSTANT) for f, r in peaks],
                                      options.width, options.shape, options.gaussian_weight,
                                      value_range, options.points)
        if weights is not None:
            sticks = [(p, weights[n] * h) for p, h in sticks]
        series.append({"label": d.name, "x": x, "y": y, "sticks": [list(p) for p in sticks],
                       "colour": n})
        left_out = f"{imaginary} imaginary {'mode' if imaginary == 1 else 'modes'} left out"
        notes.append(f"{d.name}: {len(d.modes)} modes from the {d.source}"
                     + (f"; {left_out}" if imaginary else ""))
        plotted = dict(zip([m.frequency_cm1 for m in d.modes if m.frequency_cm1 > 0],
                           [f for f, _ in peaks], strict=False))
        for m in d.modes:
            if m.frequency_cm1 != 0:
                table.append([d.name, m.mode, m.symmetry, m.frequency_cm1,
                              plotted.get(m.frequency_cm1), m.ir, m.raman, m.vcd])
    if options.scaling == "uniform":
        notes.append(f"Frequencies scaled by {options.scale:g}")
    elif options.scaling == "power":
        notes.append(f"Frequencies scaled as {options.power[0]:g} ν^{options.power[1]:g}")
    if options.kind == "raman" and options.raman == "intensity":
        notes.append(f"Raman intensities from activities: excitation {options.incident_nm:g} "
                     f"nm, {options.raman_temperature:g} K, C = 1e-12 (Multiwfn’s convention)")
    value_name = {"ir": "epsilon_L_mol-1_cm-1" if options.ir_unit == "epsilon"
                  else "ir_intensity_peak_height_km_mol-1",
                  "raman": "raman_intensity_peak_height" if options.raman == "intensity"
                  else "raman_activity_peak_height",
                  "vcd": "delta_epsilon_L_mol-1_cm-1"}[options.kind]
    return _finish(series, weights, experiments, options, notes, options.kind == "vcd",
                   value_name, "wavenumber_cm-1", table, failures,
                   [*unread, *failures])
