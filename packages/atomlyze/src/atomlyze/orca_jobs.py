"""ORCA 6 methods and job types with manual-checked keywords; pure text.

Every keyword was checked against the ORCA 6.0 manual (FACCTs). In particular:

- DLPNO-CCSD(T) has no analytic gradients in ORCA 6.0 (manual, geometry
  optimization chapter), so it is offered for single points only.
- A frequency job needs TightSCF; methods that request StrongSCF are raised to
  TightSCF instead of receiving both keywords.
- MD keeps the user's time step exactly and initializes velocities at the
  thermostat temperature.
- Basis/auxiliary-basis element coverage from the manual's tables is enforced.

Checked against the ORCA 6.1.1 manual: further methods (GFN2-xTB,
wB97X-3c, PBEh-3c, B3LYP-3c, wB97M-D4 and wB97X-D4), job types (transition state, GOAT,
TD-DFT, NMR) and options (implicit solvent, SCF and optimization convergence, excited-state
settings, pass-through keywords and blocks).
"""

from collections.abc import Sequence
from dataclasses import dataclass
from math import isfinite
from re import sub

from .state import ATOMIC_NUMBERS, electronic_state

_TAIL = " noautostart miniprint nopop"


def _span(first: str, last: str) -> frozenset[str]:
    return frozenset(s for s, z in ATOMIC_NUMBERS.items()
                     if ATOMIC_NUMBERS[first] <= z <= ATOMIC_NUMBERS[last])


_H_RN = _span("H", "Rn")
# def2/JK covers H–Ba and Hf–Rn (no La–Lu); ORCA 6.0 manual basis-set tables.
_DEF2_JK = _span("H", "Ba") | _span("Hf", "Rn")
# cc-pVTZ (H–Ar, Ca–Kr, Y, Ag, Au) ∩ cc-pVTZ/JK (H, B–F, Al–Cl, Ga–Br)
# ∩ cc-pVTZ/C (H–Ar, Sc–Kr).
_CC_PVTZ_JK_C = frozenset({"H"}) | _span("B", "F") | _span("Al", "Cl") | _span("Ga", "Br")


@dataclass(frozen=True)
class OrcaMethod:
    label: str
    template: str          # simple-input line; "{}" receives the job keywords
    elements: frozenset[str]
    analytic_gradients: bool
    kind: str = "dft"      # "xtb", "dft" or "cc": decides solvation and allowed jobs


METHODS: dict[str, OrcaMethod] = {m.label: m for m in (
    OrcaMethod("B97-3c", "! B97-3c{}" + _TAIL, _H_RN, True),
    OrcaMethod("r2SCAN-3c", "! r2SCAN-3c{}" + _TAIL, _H_RN, True),
    OrcaMethod("RI-B3LYP-D3(BJ)/def2-SVP",
               "! B3LYP D3 def2-SVP def2/J RIJCOSX{}" + _TAIL, _H_RN, True),
    OrcaMethod("RI-B3LYP-D3(BJ)/def2-TZVP(-f)",
               "! B3LYP D3 def2-TZVP(-f) def2/J RIJCOSX{}" + _TAIL, _H_RN, True),
    OrcaMethod("RI-B3LYP-D3(BJ)/def2-TZVP",
               "! B3LYP D3 def2-TZVP def2/J RIJCOSX{}" + _TAIL, _H_RN, True),
    OrcaMethod("RI-PBE0-D3(BJ)/def2-TZVP",
               "! PBE0 D3 def2-TZVP def2/J RIJCOSX{}" + _TAIL, _H_RN, True),
    OrcaMethod("RI-wB97X-D3/def2-TZVP",
               "! wB97X-D3 def2-TZVP def2/J RIJCOSX{}" + _TAIL, _H_RN, True),
    OrcaMethod("RI-M06-2X/def2-TZVP",
               "! M062X def2-TZVP def2/J RIJCOSX{} defgrid3" + _TAIL, _H_RN, True),
    OrcaMethod("RI-wB97M-V/def2-TZVP",
               "! wB97M-V def2-TZVP def2/J RIJCOSX strongSCF{}" + _TAIL, _H_RN, True),
    OrcaMethod("DLPNO-CCSD(T)/cc-pVTZ",
               "! DLPNO-CCSD(T) normalPNO RIJK cc-pVTZ cc-pVTZ/JK cc-pVTZ/C tightSCF{}" + _TAIL,
               _CC_PVTZ_JK_C, False, "cc"),
    OrcaMethod("DLPNO-CCSD(T)/def2-TZVPP",
               "! DLPNO-CCSD(T) normalPNO RIJK def2-TZVPP def2/JK def2-TZVPP/C tightSCF{}"
               + _TAIL, _DEF2_JK, False, "cc"),
    # Further methods (ORCA 6.1.1 manual §3.5.2 Table 3.25, §3.6.4–3.6.6, functional tables).
    OrcaMethod("GFN2-xTB", "! XTB{}" + _TAIL, _H_RN, True, "xtb"),
    OrcaMethod("wB97X-3c", "! wB97X-3c{}" + _TAIL, _H_RN, True),
    OrcaMethod("PBEh-3c", "! PBEh-3c{}" + _TAIL, _H_RN, True),
    OrcaMethod("B3LYP-3c", "! B3LYP-3c{}" + _TAIL, _H_RN, True),
    OrcaMethod("RI-wB97M-D4/def2-TZVP", "! wB97M-D4 def2-TZVP def2/J RIJCOSX{}" + _TAIL, _H_RN,
               True),
    OrcaMethod("RI-wB97X-D4/def2-TZVP", "! wB97X-D4 def2-TZVP def2/J RIJCOSX{}" + _TAIL, _H_RN,
               True),
)}
DEFAULT_METHOD = "r2SCAN-3c"     # ORCA 6.1.1 manual §3.6.3: robust "Swiss army knife"

JOBS: dict[str, str] = {
    "Single point": "",
    "Optimization": "opt",
    "Frequency": "freq tightSCF",
    "Optimization + Frequency": "opt freq tightSCF",
    "Molecular dynamics (MD)": "MD",
    "Transition state (OptTS + Freq)": "OptTS freq tightSCF",
    "Conformer search (GOAT)": "GOAT",
    "Excited states (TD-DFT)": "",
    "NMR shielding": "NMR",
}
OPTIMIZATIONS = ("Optimization", "Optimization + Frequency", "Transition state (OptTS + Freq)")
_NOT_FOR_XTB = ("Excited states (TD-DFT)", "NMR shielding")

# Solvents listed for both C-PCM and SMD (ORCA 6.1.1 manual Table 2.56); those also with
# ALPB parameters for xTB (Table 3.24).
SOLVENTS = ("water", "methanol", "ethanol", "2-propanol", "acetonitrile", "acetone", "dmso",
            "dmf", "dichloromethane", "chloroform", "thf", "diethylether", "ethylacetate",
            "toluene", "benzene", "n-hexane", "cyclohexane", "pyridine", "ccl4", "nitromethane")
ALPB_SOLVENTS = frozenset(SOLVENTS) - {"2-propanol", "ccl4", "cyclohexane", "pyridine"}
SCF_LEVELS = ("", "TightSCF", "VeryTightSCF")


@dataclass(frozen=True)
class OrcaOptions:
    """Input options; the defaults give the basic input of the chosen method and job."""
    solvent: str = ""                 # "" = gas phase
    solvation: str = "CPCM"           # "CPCM" or "SMD"; GFN2-xTB always uses ALPB
    scf: str = ""                     # "" = the method/job default
    tight_opt: bool = False
    roots: int = 10                   # excited states
    triplets: bool = False
    tda: bool = True
    keywords: str = ""                # passed through as a second "!" line
    blocks: str = ""                  # passed through before %maxcore


@dataclass(frozen=True)
class MdSettings:
    timestep_fs: float = 0.5
    temperature_k: float = 298.15
    steps: int = 2000


def _positive(value: object, name: str, upper: float) -> float:
    if not isinstance(value, int | float) or isinstance(value, bool):
        raise ValueError(f"{name} must be a number")
    number = float(value)
    if not isfinite(number) or not 0 < number <= upper:
        raise ValueError(f"{name} must be a positive number up to {upper:g}")
    return number


def _number(value: float) -> str:
    return repr(value) if value != int(value) else f"{value:.1f}"


def simple_input(method: str, job: str) -> str:
    """The ORCA simple-input line for a method/job pair (validated)."""
    if method not in METHODS:
        raise ValueError("Unsupported method")
    if job not in JOBS:
        raise ValueError("Unsupported job type")
    chosen = METHODS[method]
    if job != "Single point" and not chosen.analytic_gradients:
        raise ValueError(f"{method} is available for single points only: ORCA 6 has no "
                         "analytic gradients for it")
    if chosen.kind == "xtb" and job in _NOT_FOR_XTB:
        raise ValueError(f"{job} is not available with GFN2-xTB; choose a DFT method")
    template = chosen.template
    if "tightSCF" in JOBS[job]:
        template = template.replace(" strongSCF", "")  # TightSCF supersedes StrongSCF
    keywords = JOBS[job]
    return template.format(f" {keywords}" if keywords else "")


def md_block(settings: MdSettings, trajectory: str) -> str:
    timestep = _positive(settings.timestep_fs, "MD time step (fs)", 5.0)
    temperature = _positive(settings.temperature_k, "MD temperature (K)", 10000.0)
    if type(settings.steps) is not int or not 1 <= settings.steps <= 10_000_000:
        raise ValueError("MD steps must be an integer from 1 to 10,000,000")
    return (
        "%md\n"
        f" timestep {_number(timestep)}_fs\n"
        f" initvel {_number(temperature)}_K no_overwrite\n"
        f" thermostat CSVR {_number(temperature)}_K timecon 30.0_fs\n"
        f' dump position stride 1 format xyz filename "{trajectory}"\n'
        f" run {settings.steps} CenterCOM\n"
        "end"
    )


def trajectory_name(stem: str) -> str:
    """Safe local trajectory file name derived from the input file stem."""
    clean = sub(r"[^A-Za-z0-9_-]+", "_", stem).strip("_")[:64]
    return f"{clean or 'atomlyze'}_traj.xyz"


def _with_options(line: str, method: str, job: str, options: OrcaOptions,
                  multiplicity: int) -> tuple[str, list[str]]:
    """The simple-input line(s) and job blocks for the options (validated)."""
    chosen = METHODS[method]
    extra: list[str] = []
    if options.solvent:
        if options.solvent not in SOLVENTS:
            raise ValueError("Unsupported solvent")
        if chosen.kind == "xtb":
            if options.solvent not in ALPB_SOLVENTS:
                raise ValueError(f"GFN2-xTB solvation (ALPB) has no parameters for "
                                 f"{options.solvent}")
            extra.append(f"ALPB({options.solvent})")
        elif options.solvation in ("CPCM", "SMD"):
            extra.append(f"{options.solvation}({options.solvent})")
        else:
            raise ValueError("Unsupported solvation model")
    if options.scf not in SCF_LEVELS:
        raise ValueError("Unsupported SCF convergence level")
    if options.scf:
        line = line.replace(" strongSCF", "").replace(" tightSCF", "")
        extra.append(options.scf)
    if extra:
        line = line.removesuffix(_TAIL) + " " + " ".join(extra) + _TAIL
    keywords = " ".join(options.keywords.split())
    if any(c in keywords for c in "*%!"):
        raise ValueError("Additional keywords must be simple-input keywords (no *, % or !)")
    # The coordinates are written in angstroms; the Bohrs
    # keyword would make ORCA read them in bohr.
    if "bohrs" in keywords.lower().split():
        raise ValueError("The coordinates are written in angstroms; remove the Bohrs keyword")
    if keywords:
        line += f"\n! {keywords}"
    blocks: list[str] = []
    geom = []
    if job == "Transition state (OptTS + Freq)":
        geom.append(" Calc_Hess true")      # exact Hessian before the first step (§4.3.2)
    if options.tight_opt and job in OPTIMIZATIONS:
        geom.append(" Convergence tight")    # same thresholds as !TightOpt (§4.1)
    if geom:
        blocks.append("%geom\n" + "\n".join(geom) + "\nend")
    if job == "Excited states (TD-DFT)":
        if type(options.roots) is not int or not 1 <= options.roots <= 100:
            raise ValueError("The number of excited states must be a whole number from 1 to 100")
        if options.triplets and multiplicity != 1:
            raise ValueError("Triplet excited states need a closed-shell (singlet) reference")
        blocks.append("%tddft\n" + f" nroots {options.roots}\n"
                      + ("" if options.tda else " tda false\n")
                      + (" triplets true\n" if options.triplets else "") + "end")
    custom = options.blocks.strip("\n")
    if custom:
        if any(row.lstrip().startswith("*") for row in custom.splitlines()):
            raise ValueError("Additional blocks cannot contain lines starting with * (they "
                             "would end the input)")
        blocks.append(custom)
    return line, blocks


def unused_options(method: str, job: str, options: OrcaOptions) -> tuple[str, ...]:
    """Choices that the input for this method and job does not use, for the user's notes
    (so that nothing chosen is dropped silently)."""
    notes = []
    if options.tight_opt and job not in OPTIMIZATIONS:
        notes.append(f"Tight optimization convergence applies only to optimizations; not used "
                     f"for {job.lower()}")
    if options.solvent and METHODS[method].kind == "xtb":
        notes.append(f"GFN2-xTB uses its own ALPB solvation, so ALPB({options.solvent}) was "
                     f"written instead of {options.solvation}")
    return tuple(notes)


def orca_job_input(atoms: Sequence[tuple[str, tuple[str, str, str]]], charge: object,
                   multiplicity: object, method: str = "B97-3c", job: str = "Single point",
                   cores: int = 6, memory_mb: int = 4000, md: MdSettings | None = None,
                   stem: str = "", options: OrcaOptions | None = None) -> str:
    """Complete ORCA 6 input with an explicit, validated electronic state."""
    if type(cores) is not int or not 1 <= cores <= 1024:
        raise ValueError("Processes must be an integer from 1 to 1024.")
    if type(memory_mb) is not int or not 1 <= memory_mb <= 1_000_000:
        raise ValueError("Memory per process must be an integer from 1 to 1,000,000 MB.")
    if not 1 <= len(atoms) <= 10000:
        raise ValueError("ORCA input supports 1 to 10,000 atoms.")
    for _, coordinates in atoms:
        if len(coordinates) != 3 or not all(isfinite(float(value)) for value in coordinates):
            raise ValueError("Coordinates must be three finite numbers in angstroms.")
    header = simple_input(method, job)
    unsupported = sorted({e for e, _ in atoms} - METHODS[method].elements,
                         key=lambda e: ATOMIC_NUMBERS.get(e, 999))
    if unsupported:
        raise ValueError(f"{method} basis sets do not cover: {', '.join(unsupported)}")
    state = electronic_state([element for element, _ in atoms], charge, multiplicity)
    header, blocks = _with_options(header, method, job, options or OrcaOptions(),
                                   state.multiplicity)
    if job == "Molecular dynamics (MD)":
        blocks.insert(0, md_block(md or MdSettings(), trajectory_name(stem)))
    if blocks:
        header += "\n" + "\n".join(blocks)
    return (header + f"\n%maxcore {memory_mb}\n%pal nprocs {cores} end\n"
            f"* xyz {state.charge} {state.multiplicity}\n"
            + "".join("  ".join((element, *xyz)) + "\n" for element, xyz in atoms) + "*")
