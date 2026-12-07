"""Natural bond orbitals and second-order perturbation (E(2)) analysis as NBO 7 printed
them, from Gaussian (Pop=NBO7 or NBO7Read) and ORCA (! NBO) outputs; pure text.

The NBO search and the E(2) analysis are NBO's own (Glendening, Landis and Weinhold, NBO 7);
Atomlyze reads what NBO printed and does not recompute them. The last NBO run in a file is
read (geometry optimizations run NBO at the end, ORCA at every step); open-shell runs give one
analysis per spin. Per analysis:

- every NBO of the summary table: number, type (CR, LP, BD, 3C, LV and their * and RY forms),
  label, atoms, occupancy (e), energy (Eh), Lewis or non-Lewis, principal delocalizations;
- for each Lewis and valence non-Lewis NBO, its hybrids from the main listing: polarization
  (% on each atom) and the s, p, d, f percentages of each hybrid;
- every E(2) row: donor, acceptor, E(2) (kcal/mol), E(NL) - E(L) and F(L,NL) (a.u.), and the
  molecular units involved;
- the Lewis percentage of each unit.

Printed-value check: NBO defines E(2) = -q F^2 / (E(NL) - E(L)) with q the donor occupancy
of a doubly (closed shell) or singly (spin orbital) occupied NBO, converted with
627.5095 kcal/mol per hartree; each printed E(2) must lie within the range that the printed
rounding of F and E(NL) - E(L) allows.
"""

import re
from dataclasses import dataclass, field

KCAL_PER_HARTREE = 627.5095        # NBO's conversion factor
_ANALYSIS = re.compile(r"^\s*NATURAL BOND ORBITAL ANALYSIS(?:, (alpha|beta) spin orbitals)?:\s*$")
_LABEL = r"((?:BD|LP|CR|3C|LV|RY|3Cn)\*?)\s*\(\s*(\d+)\)\s*((?:[A-Z][a-z]?\s*\d+\s*-?\s*)+)"
_SUMMARY = re.compile(r"^\s*(\d+)\.\s+" + _LABEL + r"\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)\s*(.*)$")
_HEADER = re.compile(r"^\s*(\d+)\.\s+\((\s*-?\d+\.\d+)\)\s+" + _LABEL + r"\s*(.*)$")
_POLAR = re.compile(r"^\s*\(\s*(\d+\.\d+)%\)\s+(-?\d+\.\d+)\*\s*([A-Z][a-z]?)\s*(\d+)\s+(.*)$")
_E2 = re.compile(r"^\s*(\d+)\.\s+(.+?)\s+(\d+)\.\s+(.+?)"
                 r"\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s*$")
_SHARE = re.compile(r"([spdfg])\s*(\d+\.\d+)?\s*\(\s*(\d+\.\d+)%\)")
_ATOM = re.compile(r"([A-Z][a-z]?)\s*(\d+)")


@dataclass(frozen=True)
class Hybrid:
    atom: str                         # e.g. "C1"
    polarization: float               # % of the NBO on this atom (100 for one-centre NBOs)
    shares: dict[str, float]          # % s, p, d, f, g character of the hybrid

    @property
    def label(self) -> str:
        """NBO's sp^lambda label from the s and p shares (s for pure s, p for no s)."""
        s, p = self.shares.get("s", 0.0), self.shares.get("p", 0.0)
        if p < 0.005:
            return "s"
        if s < 0.005:
            return "p"
        return "s" if p / s < 0.005 else f"sp{p / s:.2f}"


@dataclass(frozen=True)
class Nbo:
    number: int
    kind: str                         # CR, LP, BD, 3C, LV, BD*, RY …
    label: str                        # "BD ( 1) C 1- O 2" as NBO writes it, spaces tidied
    atoms: tuple[str, ...]
    occupancy: float
    energy: float                     # Eh
    lewis: bool
    delocalizations: str = ""
    hybrids: tuple[Hybrid, ...] = ()


@dataclass(frozen=True)
class Delocalization:
    donor: int
    donor_label: str
    acceptor: int
    acceptor_label: str
    e2: float                         # kcal/mol
    gap: float                        # E(NL) - E(L), a.u.
    fock: float                       # F(L,NL), a.u.
    units: str                        # "within unit 1" or "from unit 1 to unit 2"
    consistent: bool                  # E(2) within the printed rounding of F and the gap


@dataclass(frozen=True)
class NboAnalysis:
    spin: str                         # "closed shell", "alpha" or "beta"
    line: int                         # first line of this analysis
    nbos: tuple[Nbo, ...]
    delocalizations: tuple[Delocalization, ...]
    lewis_percent: tuple[float, ...]  # per molecular unit
    threshold: float | None = None    # E(2) printing threshold, kcal/mol
    notes: tuple[str, ...] = field(default=())


def _tidy(label: str) -> str:
    kind, rest = label.split("(", 1)
    number, atoms = rest.split(")", 1)
    centres = "-".join(f"{e}{n}" for e, n in _ATOM.findall(atoms))
    return f"{kind.strip()}({number.strip()}) {centres}"


def _shares(text: str) -> dict[str, float]:
    return {kind: float(percent) for kind, _, percent in _SHARE.findall(text)}


def nbo_analyses(text: str) -> tuple[NboAnalysis, ...]:
    """The analyses of the last NBO run; an empty tuple when the file has none."""
    lines = text.removeprefix("﻿").splitlines()
    starts = [(i, m.group(1) or "closed shell") for i, line in enumerate(lines)
              if (m := _ANALYSIS.match(line))]
    if not starts:
        return ()
    # The last run: the last closed-shell analysis, or the last alpha with its beta.
    last = len(starts) - 1
    if starts[last][1] == "beta":
        last -= 1
    chosen = starts[last:]
    analyses = []
    for position, (start, spin) in enumerate(chosen):
        stop = chosen[position + 1][0] if position + 1 < len(chosen) else len(lines)
        analyses.append(_analysis(lines, start, stop, spin))
    return tuple(analyses)


def _analysis(lines: list[str], start: int, stop: int, spin: str) -> NboAnalysis:
    hybrids = _hybrids(lines, start, stop)
    nbos: list[Nbo] = []
    delocalizations: list[Delocalization] = []
    lewis_percent: list[float] = []
    threshold = None
    section = ""
    units = ""
    occupancy_of: dict[int, float] = {}
    pending: list[tuple[int, str, int, str, float, float, float, str]] = []
    index = start
    while index < stop:
        stripped = lines[index].strip()
        if stripped.startswith("SECOND ORDER PERTURBATION THEORY"):
            section = "e2"
        elif stripped.startswith("NATURAL BOND ORBITALS (Summary)"):
            section = "summary"
        elif section == "e2" and (match := re.match(r"Threshold for printing:\s+(\d+\.\d+)",
                                                    stripped)):
            threshold = float(match[1])
        elif section == "e2" and (stripped.startswith("within unit")
                                  or stripped.startswith("from unit")):
            units = " ".join(stripped.split())
        elif section == "e2" and (match := _E2.match(lines[index])):
            pending.append((int(match[1]), _tidy(match[2]), int(match[3]), _tidy(match[4]),
                            float(match[5]), float(match[6]), float(match[7]), units))
        elif section == "summary" and "------ Lewis" in stripped:
            lewis = True
        elif section == "summary" and "------ non-Lewis" in stripped:
            lewis = False
        elif section == "summary" and (match := _SUMMARY.match(lines[index])):
            number = int(match[1])
            delocalization = match[7].strip()
            # Delocalization lists continue on indented lines without an NBO number.
            while index + 1 < stop and re.match(r"^\s{40,}\d+\(\w\)", lines[index + 1]):
                index += 1
                delocalization += "," + lines[index].strip()
            label = _tidy(f"{match[2]}({match[3]}){match[4]}")
            nbos.append(Nbo(number, match[2], label,
                            tuple(f"{e}{n}" for e, n in _ATOM.findall(match[4])),
                            float(match[5]), float(match[6]), lewis,
                            delocalization.replace(",", ", ").replace(",  ", ", "),
                            hybrids.get(number, ())))
            occupancy_of[number] = float(match[5])
        elif section == "summary" and (match := re.match(
                r"Total Lewis\s+\d+\.\d+\s+\(\s*(\d+\.\d+)%\)", stripped)):
            lewis_percent.append(float(match[1]))
        index += 1
    singly = spin != "closed shell"
    for donor, donor_label, acceptor, acceptor_label, e2, gap, fock, unit in pending:
        delocalizations.append(Delocalization(donor, donor_label, acceptor, acceptor_label,
                                              e2, gap, fock, unit,
                                              _consistent(e2, gap, fock, singly)))
    notes = () if all(d.consistent for d in delocalizations) else (
        "Some printed E(2) values are not reproduced from the printed F and gap",)
    return NboAnalysis(spin, start + 1, tuple(nbos), tuple(delocalizations),
                       tuple(lewis_percent), threshold, notes)


def _hybrids(lines: list[str], start: int, stop: int) -> dict[int, tuple[Hybrid, ...]]:
    """Hybrid compositions from the main NBO listing (Lewis and valence non-Lewis NBOs)."""
    found: dict[int, tuple[Hybrid, ...]] = {}
    index = start
    while index < stop and not lines[index].strip().startswith(
            ("SECOND ORDER PERTURBATION", "NATURAL BOND ORBITALS (Summary)")):
        header = _HEADER.match(lines[index])
        if header is None:
            index += 1
            continue
        number, atoms, tail = int(header[1]), _ATOM.findall(header[5]), header[6]
        hybrids: list[Hybrid] = []
        if len(atoms) == 1 and tail.strip():
            text = tail + _continuation(lines, index + 1)
            hybrids.append(Hybrid(f"{atoms[0][0]}{atoms[0][1]}", 100.0, _shares(text)))
        else:
            for k in range(index + 1, min(index + 200, stop)):
                if _HEADER.match(lines[k]):
                    break
                if polar := _POLAR.match(lines[k]):
                    text = polar[5] + _continuation(lines, k + 1)
                    hybrids.append(Hybrid(f"{polar[3]}{polar[4]}", float(polar[1]),
                                          _shares(text)))
        found[number] = tuple(hybrids)
        index += 1
    return found


def _continuation(lines: list[str], index: int) -> str:
    """An 'f 0.00(  0.01%)' line that continues a hybrid's composition."""
    if index < len(lines) and re.match(r"^\s{40,}[dfg]\s*\d", lines[index]):
        return " " + lines[index].strip()
    return ""


def _consistent(e2: float, gap: float, fock: float, singly: bool) -> bool:
    """E(2) within the values allowed by F and the gap rounded to 3 and 2 decimals."""
    q = 1.0 if singly else 2.0
    low_f, high_f = max(abs(fock) - 5e-4, 0.0), abs(fock) + 5e-4
    low_gap, high_gap = max(gap - 5e-3, 1e-6), gap + 5e-3
    lowest = q * low_f ** 2 / high_gap * KCAL_PER_HARTREE
    highest = q * high_f ** 2 / low_gap * KCAL_PER_HARTREE
    return lowest - 5e-3 <= e2 <= highest + 5e-3
