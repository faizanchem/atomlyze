"""Excitation amplitudes of excited states.

Gaussian 16 TD/CIS: the last "Excitation energies and oscillator strengths:" block; per state
``i -> a  c`` (excitation, X) and ``i <- a  c`` (de-excitation, Y), 1-based orbitals. Gaussian
normalises the spin-orbital vector (<X+Y|X-Y> = 1). For a closed-shell reference it prints one
spin component, so sum(c_X^2 - c_Y^2) = 1/2 and amplitudes are scaled by sqrt(2). For an
unrestricted reference it prints both, ``iA -> aA`` and ``iB -> aB``, used as given.

ORCA 6 TDA: the last "TD-DFT/TDA EXCITED STATES (SINGLETS)" and "(TRIPLETS)" blocks (or the
CIS equivalents); per state ``i a -> a a : weight (c= coefficient)``, 0-based orbitals, X only,
sum(c^2) = 1. An unrestricted reference prints one block without a suffix, with ``ia -> aa``
and ``ib -> ab`` pairs (0-based within each spin set) normalised over both spins together
(ORCA 6.1.1, observed on a UKS allyl radical); they are used as given. The full-TDDFT output
prints weights only (no ``c=``, so no signs); its amplitudes are read from orca_2json below.

ORCA full TDDFT: ORCA prints only weights, so the amplitudes come from the JSON file
written by ``orca_2json BaseName.gbw`` with a ``BaseName.json.conf`` requesting "CIS"
(ORCA 6.1.1 manual, section 9.3; the route Multiwfn uses). Each root holds the full X+Y and
X-Y matrices over ORCA's orbital window (occupied OrbWin[0]..OrbWin[1], virtual
OrbWin[2]..OrbWin[3], 0-based); X and Y are their half-sum and half-difference, with
sum(X^2 - Y^2) = 1 for a closed-shell reference, the same normalisation as the TDA c.

Only the coefficients the program printed are available; the captured norm
N = sum(x^2 - y^2) is kept with every state so truncation is visible.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, replace
from math import isfinite, sqrt

from .gaussian_output import HARTREE_EV
from .spectra import Transition, excited_states

_FLOAT = r"-?\d+\.\d+"


@dataclass(frozen=True)
class Amplitude:
    occupied: int        # 0-based orbital index within its spin set
    virtual: int         # 0-based orbital index within its spin set
    value: float         # normalised amplitude
    spin: str = "restricted"    # "restricted" (spatial orbitals), "alpha" or "beta"


@dataclass(frozen=True)
class ExcitedState:
    number: int
    multiplicity: int | None     # None for states of an unrestricted reference
    label: str
    energy_ev: float
    oscillator_strength: float | None
    excitations: tuple[Amplitude, ...]      # X
    deexcitations: tuple[Amplitude, ...]    # Y
    line: int
    spin_squared: float | None = None       # <S^2> as printed

    @property
    def norm(self) -> float:
        return (sum(a.value ** 2 for a in self.excitations)
                - sum(a.value ** 2 for a in self.deexcitations))


@dataclass(frozen=True)
class ExcitationAmplitudes:
    program: str
    method: str          # how the amplitudes were obtained, for notes
    scaling: str         # the normalisation applied, for notes
    states: tuple[ExcitedState, ...]
    line: int            # first line of the block used
    unrestricted: bool = False


def read_amplitudes(text: str) -> ExcitationAmplitudes:
    """Amplitudes from a Gaussian or ORCA output, or an ORCA JSON file, by content."""
    if text.lstrip().startswith("{") and '"ORCA Header"' in text[:2000]:
        return read_orca_json(text)
    lines = text.removeprefix("﻿").splitlines()
    gaussian = [i for i, line in enumerate(lines)
                if "Excitation energies and oscillator strengths:" in line]
    orca = [i for i, line in enumerate(lines) if _ORCA_HEADING.match(line.strip())]
    if gaussian and orca:
        raise ValueError("Both Gaussian and ORCA excited-state sections found")
    if gaussian:
        return _gaussian(lines, gaussian[-1])
    if orca:
        return _orca(text, lines)
    raise ValueError("No excited-state amplitudes found (Gaussian TD/CIS or ORCA TDA output "
                     "expected)")


# --- Gaussian ---------------------------------------------------------------------------

_G_HEADER = re.compile(rf"^\s*Excited State\s+(\d+):\s+(\S+)\s+({_FLOAT}) eV\s+{_FLOAT} nm"
                       rf"\s+f=({_FLOAT})(?:\s+<S\*\*2>=({_FLOAT}))?")
_G_PAIR = re.compile(rf"^\s*(\d+)([AB]?)\s*(->|<-)\s*(\d+)([AB]?)\s+({_FLOAT})\s*$")
_G_UNRESTRICTED_LABEL = re.compile(r"^\d+\.\d+-")
_G_END = ("SavETr", "Leave Link", "Population analysis")


def _gaussian(lines: list[str], start: int) -> ExcitationAmplitudes:
    states: list[ExcitedState] = []
    header: re.Match[str] | None = None
    header_line = 0
    x: list[Amplitude] = []
    y: list[Amplitude] = []

    def kind(label: str) -> str:
        """'restricted' for Singlet/Triplet labels, 'unrestricted' for '<S^2>-derived' ones."""
        if label.split("-")[0] in ("Singlet", "Triplet"):
            return "restricted"
        if _G_UNRESTRICTED_LABEL.match(label):
            return "unrestricted"
        raise ValueError(f"Line {header_line}: unsupported state label {label!r}")

    def close() -> None:
        if header is None:
            return
        if not x:
            raise ValueError(f"Line {header_line}: no excitation amplitudes printed for state "
                             f"{header.group(1)}")
        label = header.group(2)
        restricted = kind(label) == "restricted"
        multiplicity = (1 if label.startswith("Singlet") else 3) if restricted else None
        spin_squared = float(header.group(5)) if header.group(5) else None
        states.append(ExcitedState(int(header.group(1)), multiplicity, label,
                                   float(header.group(3)), float(header.group(4)),
                                   tuple(x), tuple(y), header_line, spin_squared))

    for index in range(start + 1, len(lines)):
        line = lines[index]
        stripped = line.strip()
        if any(stripped.startswith(marker) for marker in _G_END):
            break
        if stripped.startswith("Excited State"):
            close()
            header = _G_HEADER.match(line)
            if header is None:
                raise ValueError(f"Line {index + 1}: unsupported excited-state row")
            header_line, x, y = index + 1, [], []
            continue
        if header is None or not re.match(r"^\s*\d+[AB]?\s*(->|<-)", line):
            continue
        pair = _G_PAIR.match(line)
        if pair is None or pair.group(2) != pair.group(5):
            raise ValueError(f"Line {index + 1}: malformed amplitude line")
        spin = {"": "restricted", "A": "alpha", "B": "beta"}[pair.group(2)]
        if (spin == "restricted") != (kind(header.group(2)) == "restricted"):
            raise ValueError(f"Line {index + 1}: amplitude spin labels do not match the state "
                             f"label {header.group(2)!r}")
        occupied, virtual = int(pair.group(1)) - 1, int(pair.group(4)) - 1
        if occupied >= virtual:
            raise ValueError(f"Line {index + 1}: amplitude from orbital {occupied + 1} to "
                             f"{virtual + 1} is not occupied to virtual")
        scale = sqrt(2) if spin == "restricted" else 1.0
        amplitude = Amplitude(occupied, virtual, scale * float(pair.group(6)), spin)
        (x if pair.group(3) == "->" else y).append(amplitude)
    close()
    if not states:
        raise ValueError(f"Line {start + 1}: the excited-state block lists no states")
    unrestricted = {s.multiplicity is None for s in states}
    if len(unrestricted) > 1:
        raise ValueError(f"Line {start + 1}: the block mixes closed-shell and unrestricted states")
    if unrestricted == {True}:
        return ExcitationAmplitudes(
            "Gaussian", "unrestricted TD/CIS amplitudes (α and β, excitation X and "
            "de-excitation Y as printed)", "printed spin-orbital coefficients used as given",
            tuple(states), start + 1, unrestricted=True)
    return ExcitationAmplitudes(
        "Gaussian", "TD/CIS amplitudes (excitation X and de-excitation Y as printed)",
        "printed coefficients multiplied by √2 (Gaussian normalises each spin component to 1/2)",
        tuple(states), start + 1)


# --- ORCA -------------------------------------------------------------------------------

_ORCA_HEADING = re.compile(
    r"^(TD-DFT/TDA|TD-DFT|CIS|RPA)\s+EXCITED STATES(?:\s*\((SINGLETS|TRIPLETS)\))?$")
_O_STATE = re.compile(rf"^\s*STATE\s+(\d+):\s+E=\s*({_FLOAT})\s*au\s+({_FLOAT})\s*eV")
_O_SPIN_SQUARED = re.compile(rf"<S\*\*2>\s*=\s*({_FLOAT})")
_O_MULT = re.compile(r"Mult\s+(\d+)")
_O_PAIR = re.compile(
    rf"^\s*(\d+)([ab])\s*->\s*(\d+)([ab])\s*:\s*({_FLOAT})\s*(\(c=\s*({_FLOAT})\))?")
_O_SYMMETRY = re.compile(r"Sym:\s*(\S+)")


def _orca(text: str, lines: list[str]) -> ExcitationAmplitudes:
    headings: dict[str, int] = {}
    kinds: set[str] = set()
    for i, line in enumerate(lines):
        match = _ORCA_HEADING.match(line.strip())
        if match:
            headings[match.group(2) or "UNRESTRICTED"] = i
            kinds.add(match.group(1))
    if kinds - {"TD-DFT/TDA", "CIS"}:
        raise ValueError("ORCA full TD-DFT prints only weights; add the JSON file written by "
                         "orca_2json with a name.json.conf containing \"CIS\": true, "
                         "\"CISNRoots\": true (or use the TDA, ORCA’s default)")
    unrestricted = "UNRESTRICTED" in headings
    if unrestricted and len(headings) > 1:
        raise ValueError("The ORCA output mixes closed-shell and unrestricted excited-state "
                         "blocks")
    states: list[ExcitedState] = []
    for block, multiplicity in (("SINGLETS", 1), ("TRIPLETS", 3), ("UNRESTRICTED", None)):
        if block in headings:
            found = _orca_block(lines, headings[block], multiplicity)
            # ORCA 5 numbers triplets from 1 again; ORCA 6 and both absorption tables
            # continue after the singlets, so state numbers stay unique.
            if block == "TRIPLETS" and states and found and found[0].number == 1:
                found = [replace(t, number=t.number + len(states)) for t in found]
            states.extend(found)
    if not states:
        raise ValueError("The ORCA excited-state blocks list no states")
    states = _orca_strengths(text, states)
    first = min(headings.values()) + 1
    if unrestricted:
        return ExcitationAmplitudes(
            "ORCA", "unrestricted TDA amplitudes (α and β, excitation X only)",
            "printed coefficients c used as given (ORCA normalises sum c² over α and β to 1)",
            tuple(states), first, unrestricted=True)
    return ExcitationAmplitudes(
        "ORCA", "TDA amplitudes (excitation X only)",
        "printed coefficients c used as given (ORCA normalises sum c² to 1)", tuple(states),
        first)


_JSON_THRESHOLD = 1e-10      # amplitudes below this are dropped (they do not change any index)


def _exact_int(value: object) -> int:
    """An integer written as a JSON integer (not a bool, a float or a string)."""
    if type(value) is not int:
        raise ValueError(f"expected an integer, found {value!r}")
    return value


def read_orca_json(text: str, output: str | None = None) -> ExcitationAmplitudes:
    """Full-TDDFT or TDA amplitudes from ``orca_2json`` output; ``output`` (the ORCA output
    of the same run) adds the printed oscillator strengths and, for open shells, <S^2>.

    The X+Y and X-Y matrices have one row per occupied index r of the window. Closed shells:
    the row holds the amplitudes from occupied orbital o0 + r to every virtual. Open shells
    (OrbWin = alpha window, then beta window): the row holds the alpha amplitudes of alpha
    occupied orbital r, then the beta amplitudes of beta occupied orbital r; rows beyond a
    spin's occupied count hold only the other spin (observed with ORCA 6.1.1;
    the amplitudes then reproduce ORCA's printed oscillator strengths and its largest printed
    weights)."""
    try:
        data = json.loads(text)
        molecule = data["Molecule"]
    except (ValueError, KeyError, TypeError):
        raise ValueError("Not an orca_2json file with a Molecule section") from None
    roots = molecule.get("TD-DFT")
    if not roots:
        raise ValueError("The ORCA JSON file has no TD-DFT amplitudes; write it with "
                         "orca_2json and a name.json.conf containing \"CIS\": true, "
                         "\"CISNRoots\": true")
    # The reference type, multiplicity and TDA flag are read, never
    # assumed; orca_2json (ORCA 6.1.1) writes all three.
    if "HFTyp" not in molecule:
        raise ValueError("The ORCA JSON file does not state the reference (HFTyp)")
    reference = str(molecule["HFTyp"]).upper()
    if reference not in ("RHF", "RKS", "UHF", "UKS"):
        raise ValueError(f"ORCA JSON reference {reference} is not supported (RHF/RKS or "
                         "UHF/UKS)")
    unrestricted = reference in ("UHF", "UKS")
    printed: list[tuple[int, int, float]] = []
    if not unrestricted:
        if output is None:
            raise ValueError("A closed-shell orca_2json file needs the ORCA output of the same "
                             "run: orca_2json 6.1.1 does not distinguish singlet from triplet "
                             "roots, and the output does")
        printed = _orca_printed_states(output)
    used: set[tuple[int, int]] = set()
    keys: list[tuple[int, int]] = []
    seen_roots: set[int] = set()
    printed_s2 = {} if output is None else {
        int(m.group(1)): float(m.group(2)) for m in re.finditer(
            rf"^STATE\s+(\d+):.*<S\*\*2>\s*=\s*({_FLOAT})", output, re.M)}
    states: list[ExcitedState] = []
    full = False
    for root in roots:
        try:
            # Identifiers must be exact integers (JSON 1.5 was
            # truncated to 1 before).
            window = [_exact_int(v) for v in root["OrbWin"]]
            plus = [[float(v) for v in row] for row in root["X+Y"]]
            minus = [[float(v) for v in row] for row in root["X-Y"]]
            number, energy_au = _exact_int(root["IRoot"]), float(root["Energy"])
            multiplicity = _exact_int(root["Multiplicity"])
            tda = str(root["TDA"]).upper()
        except (KeyError, TypeError, ValueError):
            raise ValueError("Malformed ORCA JSON TD-DFT root (IRoot, Energy, Multiplicity, "
                             "TDA, OrbWin, X+Y and X-Y are required; identifiers as "
                             "integers)") from None
        # Values are checked, not only their presence.
        if tda not in ("ON", "OFF"):
            raise ValueError(f"ORCA JSON root {number}: TDA is {root['TDA']!r}, not ON or OFF")
        if multiplicity < 1:
            raise ValueError(f"ORCA JSON root {number}: multiplicity {multiplicity} is not valid")
        if number < 1 or number in seen_roots:
            raise ValueError(f"ORCA JSON root number {number} is not a new positive integer")
        seen_roots.add(number)
        if any(v < 0 for v in window):
            raise ValueError(f"ORCA JSON root {number}: negative orbital index in {window}")
        if not isfinite(energy_au) or energy_au <= 0:
            raise ValueError(f"ORCA JSON root {number}: excitation energy {root['Energy']!r} is "
                             "not a finite positive number")
        if not all(isfinite(v) for row in (*plus, *minus) for v in row):
            raise ValueError(f"ORCA JSON root {number}: X+Y or X-Y holds a value that is not a "
                             "finite number")
        energy = energy_au * HARTREE_EV
        spins = (("alpha", window[0:4]), ("beta", window[4:8])) if unrestricted else (
            ("restricted", window[0:4]),)
        if any(len(w) != 4 for _, w in spins) or len(window) != 4 * len(spins):
            raise ValueError(f"ORCA JSON root {number}: unexpected orbital window {window}")
        occupied = [w[1] - w[0] + 1 for _, w in spins]
        virtual = [w[3] - w[2] + 1 for _, w in spins]
        expected = [sum(v for o, v in zip(occupied, virtual, strict=True) if r < o)
                    for r in range(max(occupied))]
        if [len(row) for row in plus] != expected or [len(row) for row in minus] != expected:
            raise ValueError(f"ORCA JSON root {number}: amplitude matrix does not match its "
                             "orbital window")
        x_list, y_list = [], []
        for r, (prow, mrow) in enumerate(zip(plus, minus, strict=True)):
            column = 0
            for (spin, (o0, _, v0, _)), n_occ, n_vir in zip(spins, occupied, virtual,
                                                             strict=True):
                if r >= n_occ:
                    continue
                for a in range(n_vir):
                    p_value, m_value = prow[column + a], mrow[column + a]
                    x, y = (p_value + m_value) / 2, (p_value - m_value) / 2
                    if abs(x) > _JSON_THRESHOLD:
                        x_list.append(Amplitude(o0 + r, v0 + a, x, spin))
                    if abs(y) > _JSON_THRESHOLD:
                        y_list.append(Amplitude(o0 + r, v0 + a, y, spin))
                column += n_vir
        full = full or tda == "OFF"
        if unrestricted:
            states.append(ExcitedState(number, None, f"Mult {multiplicity}", round(energy, 4),
                                       None, tuple(x_list), tuple(y_list), 1,
                                       printed_s2.get(number)))
        else:
            # orca_2json 6.1.1 writes Multiplicity 1 for the
            # triplet roots of a closed-shell run, so the multiplicity is taken from the
            # printed SINGLETS or TRIPLETS state of the same energy in the ORCA output.
            found = [(n, m) for n, m, e in printed if abs(e - energy_au) <= 2e-6]
            if len(found) != 1:
                raise ValueError(
                    f"ORCA JSON root {number} ({energy_au:.6f} au): "
                    + ("no state of that energy in the ORCA output; choose the output of the "
                       "same run" if not found else "a singlet and a triplet have that energy, "
                       "so its multiplicity cannot be assigned"))
            if found[0] in used:
                raise ValueError(f"ORCA JSON root {number}: two roots match ORCA state "
                                 f"{found[0][0]} ({'singlet' if found[0][1] == 1 else 'triplet'})")
            used.add(found[0])
            keys.append(found[0])
            label = "Singlet" if found[0][1] == 1 else "Triplet"
            states.append(ExcitedState(number, found[0][1], label, round(energy, 4), None,
                                       tuple(x_list), tuple(y_list), 1))
    if output is not None:
        states = _orca_strengths(output, states, keys if not unrestricted else None)
    kind = "full TD-DFT amplitudes X and Y" if full else "TDA amplitudes"
    return ExcitationAmplitudes(
        "ORCA", f"{'unrestricted ' if unrestricted else ''}{kind} from orca_2json",
        "X = ((X+Y) + (X-Y))/2 and Y = ((X+Y) - (X-Y))/2 as written by ORCA (sum X² - Y² = 1"
        + (" over α and β together)" if unrestricted else ")"),
        tuple(states), 1, unrestricted=unrestricted)


def _orca_block(lines: list[str], start: int, multiplicity: int | None) -> list[ExcitedState]:
    """States of one block; ``multiplicity`` None marks the unrestricted block."""
    states: list[ExcitedState] = []
    current: dict[str, object] | None = None
    amplitudes: list[Amplitude] = []
    spins = ({"a": "restricted"} if multiplicity is not None
             else {"a": "alpha", "b": "beta"})

    def close() -> None:
        if current is None:
            return
        if not amplitudes:
            raise ValueError(f"Line {current['line']}: no amplitudes printed for state "
                             f"{current['number']}")
        spin_squared = current["spin_squared"]
        states.append(ExcitedState(int(str(current["number"])), multiplicity,
                                   str(current["label"]), float(str(current["energy"])), None,
                                   tuple(amplitudes), (), int(str(current["line"])),
                                   None if spin_squared is None else float(str(spin_squared))))

    def label(line: str) -> str:
        symmetry = _O_SYMMETRY.search(line)
        suffix = f"-{symmetry.group(1)}" if symmetry else ""
        if multiplicity is not None:
            return f"{'Singlet' if multiplicity == 1 else 'Triplet'}{suffix}"
        printed = _O_MULT.search(line)
        return f"Mult {printed.group(1)}{suffix}" if printed else f"Unrestricted{suffix}"

    for index in range(start + 1, len(lines)):
        line = lines[index]
        stripped = line.strip()
        state = _O_STATE.match(line)
        if state:
            close()
            spin_squared = _O_SPIN_SQUARED.search(line)
            current = {"number": state.group(1), "energy": state.group(3), "line": index + 1,
                       "label": label(line),
                       "spin_squared": None if multiplicity is not None or spin_squared is None
                       else spin_squared.group(1)}
            amplitudes = []
            continue
        if current is None:
            continue
        pair = _O_PAIR.match(line)
        if pair:
            if pair.group(2) != pair.group(4):
                raise ValueError(f"Line {index + 1}: malformed amplitude line")
            if pair.group(2) not in spins:
                raise ValueError(f"Line {index + 1}: beta amplitudes in a closed-shell block")
            if pair.group(7) is None:
                raise ValueError(f"Line {index + 1}: the amplitude sign is not printed (no "
                                 "'c=' value); the hole-electron cross terms need it")
            occupied, virtual = int(pair.group(1)), int(pair.group(3))
            if occupied >= virtual:
                raise ValueError(f"Line {index + 1}: amplitude from orbital {occupied} to "
                                 f"{virtual} is not occupied to virtual")
            amplitudes.append(Amplitude(occupied, virtual, float(pair.group(7)),
                                        spins[pair.group(2)]))
            continue
        if re.match(r"^\s*\d+[ab]\s*->", line):
            raise ValueError(f"Line {index + 1}: malformed amplitude line")
        # ORCA 5 prints the state's symmetry on its own line after the amplitudes (ORCA 6
        # puts "Sym: Bu" on the STATE line).
        if (symmetry := re.match(r"^\s*Symmetry:\s*(\S+)\s*$", line)) and current is not None:
            if "-" not in str(current["label"]):
                current["label"] = f"{current['label']}-{symmetry.group(1)}"
            continue
        if stripped and not stripped.startswith("STATE") and set(stripped) != {"-"}:
            if states or amplitudes:
                break          # the block ends at the first other text after the states
    close()
    return states


def _orca_printed_states(text: str) -> list[tuple[int, int, float]]:
    """(state number, multiplicity, energy in au) of the last closed-shell SINGLETS and
    TRIPLETS blocks of an ORCA output (TDA or full TD-DFT)."""
    lines = text.splitlines()
    headings: dict[int, int] = {}
    for i, line in enumerate(lines):
        match = _ORCA_HEADING.match(line.strip())
        if match and match.group(2):
            headings[1 if match.group(2) == "SINGLETS" else 3] = i
    found: list[tuple[int, int, float]] = []
    for multiplicity, start in sorted(headings.items()):
        seen = False
        for line in lines[start + 1:]:
            state = _O_STATE.match(line)
            if state:
                found.append((int(state.group(1)), multiplicity, float(state.group(2))))
                seen = True
            elif seen and _ORCA_HEADING.match(line.strip()):
                break
            elif "ABSORPTION SPECTRUM" in line:
                break
    if not found:
        raise ValueError("The ORCA output lists no SINGLETS or TRIPLETS excited states")
    return found


def _orca_strengths(text: str, states: list[ExcitedState],
                    keys: list[tuple[int, int]] | None = None) -> list[ExcitedState]:
    """Attach the printed oscillator strengths. ORCA 6 labels each absorption row with the
    final state as ``n-<multiplicity><symmetry>``; ORCA 5 rows give the singlet number only.
    Unrestricted states are matched by number, the only state series of their block. ``keys``
    gives, per state, the printed (number, multiplicity) when it differs from the state's own
    (orca_2json numbers the roots of both blocks in one series)."""
    try:
        table = excited_states(text).transitions
    except ValueError:
        return states
    rows: dict[tuple[int, int], Transition] = {}
    for row in table:
        final = row.label.split("->")[-1].strip()
        labelled = re.match(r"^(\d+)-(\d)", final)
        key = ((int(labelled.group(1)), int(labelled.group(2))) if labelled
               else (int(final), 1) if final.isdigit() else None)
        if key is not None:
            rows[key] = row
    by_number: dict[int, list[Transition]] = {}
    for (number, _), row in rows.items():
        by_number.setdefault(number, []).append(row)
    result = []
    for k, state in enumerate(states):
        if state.multiplicity is None:
            candidates = by_number.get(state.number, [])
            match = candidates[0] if len(candidates) == 1 else None
        else:
            match = rows.get(keys[k] if keys is not None
                             else (state.number, state.multiplicity))
        if match is not None and abs(state.energy_ev - match.energy_ev) > 2e-3:
            raise ValueError(f"Line {match.line}: absorption row energy {match.energy_ev} eV "
                             f"does not match state {state.number} ({state.energy_ev} eV)")
        result.append(ExcitedState(state.number, state.multiplicity, state.label,
                                   state.energy_ev, None if match is None
                                   else match.oscillator_strength, state.excitations,
                                   state.deexcitations, state.line, state.spin_squared))
    return result


def frontier_label(index: int, occupied: int, spin: str = "restricted") -> str:
    """HOMO-k or LUMO+k name of a 0-based orbital index, with its 1-based number and spin."""
    offset = index - (occupied - 1)
    name = ("HOMO" if offset == 0 else f"HOMO−{-offset}" if offset < 0
            else "LUMO" if offset == 1 else f"LUMO+{offset - 1}")
    suffix = {"alpha": " α", "beta": " β"}.get(spin, "")
    return f"{name} ({index + 1}{suffix})"
