"""One properties table for ORCA and Gaussian outputs.

Replaces the separate ORCA and Gaussian spreadsheets and the polarizability table
 with one tool: each file's program is recognised from its text, its row is built by
that program's own reader (atomlyze.orca_table, atomlyze.gaussian_output), and the rows
share one column set. A column is kept only when some file has a value in it. Every
printed value carries the line it was read from. Files that print polarizabilities also
get rows in a second table (atomlyze.polarizability), one per wavelength; a file without
them is not a failure. Files with NBO 7 output (atomlyze.nbo_output) also give their
natural bond orbitals and E(2) delocalizations, one row each, per spin for open shells.
"""

from dataclasses import asdict, dataclass, field
from typing import Any

from . import gaussian_output, nbo_output, orca_table, polarizability
from .parsers import parse_orca_properties
from .tables import Cell, csv_text, workbook_bytes

Row = dict[str, float | int | str | None]

# The union of both programs' columns, in reading order. ORCA's ground-state SCF energy of an
# excited-state run is the SCF energy; Gaussian rows also get the total electron count.
COLUMNS: tuple[tuple[str, str], ...] = (
    ("File", ""), ("Program", ""), ("Final Single Point Energy", "Eh"), ("Energy Method", ""),
    ("SCF Energy", "Eh"), ("Excited-State Root", ""), ("Excited-State Total Energy", "Eh"),
    ("Gibbs Free Energy", "Eh"), ("Enthalpy", "Eh"), ("Zero-Point Energy", "Eh"),
    ("Entropy", "cal/(mol K)"), ("Temperature", "K"), ("Dipole Moment", "Debye"),
    ("HOMO Energy", "eV"), ("LUMO Energy", "eV"), ("HOMO-LUMO Gap", "eV"),
    ("HOMO Energy Alpha", "eV"), ("LUMO Energy Alpha", "eV"), ("HOMO-LUMO Gap Alpha", "eV"),
    ("HOMO Energy Beta", "eV"), ("LUMO Energy Beta", "eV"), ("HOMO-LUMO Gap Beta", "eV"),
    ("Lowest Vibrational Frequency", "cm^-1"), ("Imaginary Frequencies", ""),
    ("Number of Atoms", ""), ("Molecular Charge", ""), ("Spin Multiplicity", ""),
    ("Number of Electrons", ""), ("Number of Alpha Electrons", ""),
    ("Number of Beta Electrons", ""), ("<S**2>", ""), ("Molecular Formula", ""),
    ("Optimizations Converged", ""), ("Normal Terminations", ""), ("Error Terminations", ""),
    ("Diagnostics", ""),
)
_RENAMED = {"Ground-State SCF Energy": "SCF Energy"}
NBO_COLUMNS: tuple[tuple[str, str], ...] = (
    ("File", ""), ("Spin", ""), ("NBO", ""), ("Type", ""), ("Label", ""), ("Lewis", ""),
    ("Occupancy", "e"), ("Energy", "Eh"), ("Hybrids", ""), ("Principal delocalizations", ""),
)
E2_COLUMNS: tuple[tuple[str, str], ...] = (
    ("File", ""), ("Spin", ""), ("Donor", ""), ("Acceptor", ""), ("E(2)", "kcal/mol"),
    ("E(NL)-E(L)", "a.u."), ("F(L,NL)", "a.u."), ("Units", ""), ("Printed-value check", ""),
)
MAX_SOURCE_TEXT = 200


def _rows(columns: list[tuple[str, str]],
          rows: list[Row] | list[dict[str, float | str | None]]) -> list[list[Cell]]:
    """Header row, unit row, then one row per file (or per file and wavelength)."""
    header: list[Cell] = [n for n, _ in columns]
    units: list[Cell] = [u for _, u in columns]
    return [header, units] + [[row[n] for n, _ in columns] for row in rows]


def _source_text(column: str, line: str) -> str:
    text = line.strip()[:MAX_SOURCE_TEXT]
    # Orbital energies and frequencies come from a block; its first line is the source.
    if column.startswith(("HOMO", "LUMO")) or column == "Lowest Vibrational Frequency":
        return f"{text} (first line of the block read)"
    return text


@dataclass
class PropertiesTable:
    rows: list[Row] = field(default_factory=list)
    # Per row: column -> (1-based line, the line's text) for every printed value.
    sources: list[dict[str, tuple[int, str]]] = field(default_factory=list)
    polar_rows: list[dict[str, float | str | None]] = field(default_factory=list)
    nbo_rows: list[Row] = field(default_factory=list)
    e2_rows: list[Row] = field(default_factory=list)
    failures: list[dict[str, str]] = field(default_factory=list)
    details: list[dict[str, Any]] = field(default_factory=list)

    def add(self, file: str, text: str | None) -> None:
        """Read one output; a file that cannot be read is listed with the reason."""
        if text is None:
            self.failures.append({"file": file,
                                  "reason": "Unreadable encoding or larger than 25 MB"})
            return
        lines = text.removeprefix("\ufeff").splitlines()
        lines_at: dict[str, int] = {}
        try:
            properties = gaussian_output.gaussian_properties(text)
        except ValueError:
            result = parse_orca_properties(text)
            if not result.properties and not result.orbitals and not result.termination_lines:
                self.failures.append({"file": file, "reason": "Neither a Gaussian output (no "
                                      "banner) nor an ORCA output with supported properties"})
                return
            own = orca_table.orca_summary_row(result, file, text, lines_at)
            program, detail = "ORCA", asdict(result)
        else:
            own = gaussian_output.summary_row(properties, file, lines_at)
            alpha, beta = own["Number of Alpha Electrons"], own["Number of Beta Electrons"]
            if isinstance(alpha, int) and isinstance(beta, int):
                own["Number of Electrons"] = alpha + beta
            program, detail = "Gaussian", asdict(properties)
        row: Row = {name: None for name, _ in COLUMNS}
        row.update({_RENAMED.get(k, k): v for k, v in own.items()})
        row["Program"] = program
        self.rows.append(row)
        self.sources.append({_RENAMED.get(k, k): (n, _source_text(k, lines[n - 1]))
                             for k, n in lines_at.items() if 0 < n <= len(lines)})
        self.details.append({"file": file, "program": program, **detail})
        self._add_polarizabilities(file, text)
        self._add_nbo(file, text)

    def _add_nbo(self, file: str, text: str) -> None:
        analyses = nbo_output.nbo_analyses(text)
        for analysis in analyses:
            for nbo in analysis.nbos:
                if not nbo.lewis and nbo.kind.startswith("RY") and nbo.occupancy < 0.01:
                    continue          # Rydberg NBOs that hold almost nothing
                self.nbo_rows.append({
                    "File": file, "Spin": analysis.spin, "NBO": nbo.number, "Type": nbo.kind,
                    "Label": nbo.label, "Lewis": "Lewis" if nbo.lewis else "non-Lewis",
                    "Occupancy": nbo.occupancy, "Energy": nbo.energy,
                    "Hybrids": " · ".join(f"{h.atom} {h.polarization:g}% {h.label}"
                                          for h in nbo.hybrids) or None,
                    "Principal delocalizations": nbo.delocalizations or None})
            for d in sorted(analysis.delocalizations, key=lambda d: -d.e2):
                self.e2_rows.append({
                    "File": file, "Spin": analysis.spin,
                    "Donor": f"{d.donor}. {d.donor_label}",
                    "Acceptor": f"{d.acceptor}. {d.acceptor_label}", "E(2)": d.e2,
                    "E(NL)-E(L)": d.gap, "F(L,NL)": d.fock, "Units": d.units,
                    "Printed-value check": "agrees" if d.consistent else "differs"})
        if analyses:
            self.details[-1]["nbo"] = [asdict(a) for a in analyses]

    def _add_polarizabilities(self, file: str, text: str) -> None:
        try:
            result = polarizability.polarizabilities(text)
        except ValueError as error:
            if not str(error).startswith("No "):    # a block was found but is malformed
                self.failures.append({"file": file, "reason": f"Polarizability: {error}"})
            return
        self.polar_rows.extend(polarizability.summary_rows(result, file))
        self.details[-1]["polarizabilities"] = {
            **asdict(result), "checks": [{**asdict(c), "agrees": c.agrees} for c in result.checks]}

    def columns(self) -> list[tuple[str, str]]:
        """The columns with at least one value; File and Program always."""
        return [(name, unit) for name, unit in COLUMNS
                if name in ("File", "Program") or any(r[name] is not None for r in self.rows)]

    @staticmethod
    def polar_columns() -> list[tuple[str, str]]:
        return list(polarizability.COLUMNS)

    def table(self) -> list[list[Cell]]:
        return _rows(self.columns(), self.rows)

    def polar_table(self) -> list[list[Cell]]:
        return _rows(self.polar_columns(), self.polar_rows)

    def nbo_table(self) -> list[list[Cell]]:
        return _rows(list(NBO_COLUMNS), self.nbo_rows)

    def e2_table(self) -> list[list[Cell]]:
        return _rows(list(E2_COLUMNS), self.e2_rows)

    def xlsx(self) -> bytes:
        sheets = [("Properties", self.table())]
        if self.polar_rows:
            sheets.append(("Polarizabilities", self.polar_table()))
        if self.nbo_rows:
            sheets += [("NBOs", self.nbo_table()), ("E(2)", self.e2_table())]
        return workbook_bytes(sheets)

    def csv(self) -> str:
        return csv_text(self.table())

    def polar_csv(self) -> str | None:
        return csv_text(self.polar_table()) if self.polar_rows else None

    def nbo_csv(self) -> str | None:
        return csv_text(self.nbo_table()) if self.nbo_rows else None

    def e2_csv(self) -> str | None:
        return csv_text(self.e2_table()) if self.e2_rows else None
