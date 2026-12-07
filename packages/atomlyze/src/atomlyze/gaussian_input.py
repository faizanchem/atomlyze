"""Gaussian 16 input (.gjf) writer with explicit state; pure text.

Section layout follows the Gaussian 16 manual as hosted by CONFLEX (Link 0,
route, blank line, title, blank line, charge/multiplicity and Cartesian atoms,
blank line, then optional sections each ending with a blank line). Method,
basis and extra route keywords are the user's text: they are checked for
shape (one route line, no separators that would split it) but not for
chemical validity. In addition:

- charge/multiplicity are validated for electron-count consistency;
- Gen/GenECP requires basis-set input and basis-set input requires Gen/GenECP
- free-form sections are placed explicitly before or after the basis-set input,
  so, e.g., ModRedundant input is not written after Gen basis data;
- title characters the manual says to avoid (@ # ! - _ \\ and control
  characters) are rejected, and the title is one line.

Structured choices (keywords from gaussian.com, Gaussian 16): job-type presets (Opt, Freq,
Opt=(TS,CalcFC) Freq, TD, NMR), implicit solvent (SCRF=(PCM|SMD,Solvent=...)),
EmpiricalDispersion, SCF=Tight and Opt=Tight. The free-text method, basis and keywords stay for
everything else.
"""

import re
from collections.abc import Sequence
from dataclasses import dataclass
from math import isfinite

from .state import electronic_state

_MEMORY = re.compile(r"[1-9][0-9]{0,6}(KB|MB|GB|TB|KW|MW|GW|TW)?", re.IGNORECASE)
_TOKEN = re.compile(r"[A-Za-z0-9()+*,.=:'\-]+")
_ROUTE = re.compile(r"[ -~]*")  # printable ASCII, one line


JOB_TYPES = {
    "Single point": "",
    "Optimization": "Opt",
    "Frequency": "Freq",
    "Optimization + Frequency": "Opt Freq",
    "Transition state (TS + Freq)": "Opt=(TS,CalcFC) Freq",   # gaussian.com/opt
    "Excited states (TD-DFT)": "TD",                          # gaussian.com/td
    "NMR shielding": "NMR",
}
# Solvent keyword names from the SCRF solvent table (gaussian.com/scrf).
SOLVENTS = {"water": "Water", "methanol": "Methanol", "ethanol": "Ethanol",
            "2-propanol": "2-Propanol", "acetonitrile": "Acetonitrile", "acetone": "Acetone",
            "dmso": "DiMethylSulfoxide", "dmf": "n,n-DiMethylFormamide",
            "dichloromethane": "Dichloromethane", "chloroform": "Chloroform",
            "thf": "TetraHydroFuran", "diethylether": "DiethylEther",
            "ethylacetate": "EthylEthanoate", "toluene": "Toluene", "benzene": "Benzene",
            "n-hexane": "n-Hexane", "cyclohexane": "CycloHexane", "pyridine": "Pyridine",
            "ccl4": "CarbonTetraChloride", "nitromethane": "NitroMethane"}
DISPERSION = ("", "GD3BJ", "GD3")
# Functionals that already include an empirical dispersion term (gaussian.com/dft).
_WITH_DISPERSION = {"wb97xd", "b97d", "b97d3", "apfd"}


@dataclass(frozen=True)
class GaussianJob:
    method: str
    basis: str
    keywords: str = ""
    title: str = "Gaussian Job"
    memory: str = "8GB"
    processors: int = 8
    checkpoint: str = "atomlyze"
    basis_input: str = ""
    sections_before_basis: str = ""
    sections_after_basis: str = ""
    # Structured choices; the defaults give the basic route.
    job_type: str = "Single point"
    solvent: str = ""                 # key of SOLVENTS; "" = gas phase
    solvation: str = "PCM"            # "PCM" or "SMD"
    dispersion: str = ""              # "", "GD3BJ" or "GD3"
    tight_scf: bool = False
    tight_opt: bool = False
    states: int = 10                  # TD
    triplets: bool = False            # TD: 50-50 singlets and triplets (closed shell)
    tda: bool = False


def unused_options(job: GaussianJob) -> tuple[str, ...]:
    """Choices that the route for this job does not use, for the user's notes."""
    if job.tight_opt and "Opt" not in (JOB_TYPES.get(job.job_type) or ""):
        return (f"Tight optimization convergence applies only to optimizations; not used for "
                f"{job.job_type.lower()}",)
    return ()


def route_keywords(job: GaussianJob, multiplicity: int) -> str:
    """The route keywords for the structured choices (validated)."""
    if job.job_type not in JOB_TYPES:
        raise ValueError("Unsupported job type")
    words = []
    preset = JOB_TYPES[job.job_type]
    if job.job_type == "Excited states (TD-DFT)":
        if type(job.states) is not int or not 1 <= job.states <= 100:
            raise ValueError("The number of excited states must be a whole number from 1 to 100")
        if job.triplets and multiplicity != 1:
            raise ValueError("Singlets and triplets (50-50) need a closed-shell singlet reference")
        options = [f"NStates={job.states}"] + (["50-50"] if job.triplets else [])
        # TDA is its own keyword taking the TD options (Gaussian 16 C.01 rejects TD=(...,TDA)).
        words.append(f"{'TDA' if job.tda else 'TD'}=({','.join(options)})")
    elif preset:
        words.append(preset)
    if job.tight_opt and "Opt" in preset:
        words[0] = words[0].replace("Opt=(TS,CalcFC)", "Opt=(TS,CalcFC,Tight)") \
            if "Opt=(" in words[0] else words[0].replace("Opt", "Opt=Tight", 1)
    if job.solvent:
        if job.solvent not in SOLVENTS:
            raise ValueError("Unsupported solvent")
        if job.solvation not in ("PCM", "SMD"):
            raise ValueError("Unsupported solvation model")
        words.append(f"SCRF=({job.solvation},Solvent={SOLVENTS[job.solvent]})")
    if job.dispersion not in DISPERSION:
        raise ValueError("Unsupported dispersion correction")
    if job.dispersion:
        if job.method.lower() in _WITH_DISPERSION:
            raise ValueError(f"{job.method} already includes dispersion; choose no correction")
        words.append(f"EmpiricalDispersion={job.dispersion}")
    if job.tight_scf:
        words.append("SCF=Tight")
    return " ".join(words)


def _section(text: str, name: str) -> list[str]:
    lines = [line.rstrip() for line in text.replace("\r\n", "\n").split("\n")]
    while lines and not lines[0]:
        lines.pop(0)
    while lines and not lines[-1]:
        lines.pop()
    if any(not _ROUTE.fullmatch(line) for line in lines):
        raise ValueError(f"{name} must be printable ASCII text")
    return lines


_DECIMAL = re.compile(r"[+-]?(\d+\.\d*|\.\d+)")


def _real(value: str) -> str:
    """A coordinate as a decimal real number: Gaussian rejects an integer such as ``0`` in a
    Cartesian line ("Wanted a floating point number", Gaussian 16 C.01).
    Decimal tokens are kept as written; others are rewritten with ten decimals."""
    if _DECIMAL.fullmatch(value):
        return value
    text = f"{float(value):.10f}".rstrip("0")
    return text + "0" if text.endswith(".") else text


def gaussian_input(atoms: Sequence[tuple[str, tuple[str, str, str]]], charge: object,
                   multiplicity: object, job: GaussianJob) -> str:
    """Complete .gjf text ending with the blank line Gaussian requires."""
    if not 1 <= len(atoms) <= 10000:
        raise ValueError("Gaussian input supports 1 to 10,000 atoms")
    for _, xyz in atoms:
        if len(xyz) != 3 or not all(isfinite(float(value)) for value in xyz):
            raise ValueError("Coordinates must be three finite numbers in angstroms")
    state = electronic_state([element for element, _ in atoms], charge, multiplicity)
    for value, name in ((job.method, "Method"), (job.basis, "Basis set")):
        if not _TOKEN.fullmatch(value):
            raise ValueError(f"{name} must be one route token without spaces or '/'")
    keywords = job.keywords.strip()
    if not _ROUTE.fullmatch(keywords) or any(c in keywords for c in "#!") or len(keywords) > 400:
        raise ValueError("Additional keywords must be one line of printable ASCII without # or !")
    # The coordinates are written in angstroms, so a Units
    # keyword would make Gaussian read them in other units.
    if re.search(r"(?i)\bunits\s*[=(]", keywords):
        raise ValueError("The coordinates are written in angstroms; remove the Units keyword")
    title = job.title.strip()
    if not title or len(title) > 80 or not _ROUTE.fullmatch(title) \
            or any(c in title for c in "@#!-_\\"):
        raise ValueError("Title must be one line (1–80 characters) without @ # ! - _ or \\")
    if not _MEMORY.fullmatch(job.memory):
        raise ValueError("Memory must be a whole number with an optional unit "
                         "(KB, MB, GB, TB, KW, MW, GW, TW), e.g. 8GB")
    if type(job.processors) is not int or not 1 <= job.processors <= 1024:
        raise ValueError("Processors must be an integer from 1 to 1024")
    checkpoint = re.sub(r"[^A-Za-z0-9_-]+", "_", job.checkpoint).strip("_")[:64] or "atomlyze"
    basis_lines = _section(job.basis_input, "Basis-set input")
    uses_gen = job.basis.lower() in {"gen", "genecp"}
    if uses_gen and not basis_lines:
        raise ValueError(f"{job.basis} requires basis-set input")
    if basis_lines and not uses_gen:
        raise ValueError("Basis-set input is only used with Gen or GenECP")
    structured = route_keywords(job, state.multiplicity)
    route = f"#P {job.method}/{job.basis}" + "".join(f" {w}" for w in (structured, keywords) if w)
    lines = [f"%chk={checkpoint}.chk", f"%mem={job.memory}",
             f"%nprocshared={job.processors}", route, "", title, "",
             f"{state.charge} {state.multiplicity}",
             *("  ".join((element, *map(_real, xyz))) for element, xyz in atoms)]
    for block in (_section(job.sections_before_basis, "Sections before basis-set input"),
                  basis_lines,
                  _section(job.sections_after_basis, "Sections after basis-set input")):
        if block:
            lines += ["", *block]
    return "\n".join([*lines, "", ""])
