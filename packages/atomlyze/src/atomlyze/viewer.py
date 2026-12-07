"""Validated structure payload for the local 3D viewer; pure text.

Every file is first read by its Atomlyze reader, so the
viewer only shows structures those readers accept. Formats the renderer
reads natively (XYZ, MOL/SDF, PDB, MOL2) are passed on as the validated text so
that bonds, residues and chains are drawn; GJF is converted to XYZ of the
validated atoms.

Also shown: Gaussian and ORCA outputs (every printed geometry as a frame with
its energy; the proven optimized geometry, otherwise the last, is shown first; normal modes
when a frequency table is present), multi-frame XYZ trajectories, and the structure of a
Gaussian .fchk or Molden file.

The viewer also reports what structure files declare (``details``: GJF route, title, charge and
multiplicity; MOL2 partial charges) and the page offers the shown frame as XYZ.
"""

import re
from dataclasses import dataclass

from .jobs import geometry_rows
from .normal_modes import normal_modes
from .orca import parse_xyz
from .output_structures import read_output

MAX_FRAMES = 10_000
_ENERGY_COMMENT = re.compile(r"(?:\bE\b|energy)\s*[:=]?\s*(-?\d+\.\d+)", re.IGNORECASE)
Atoms = tuple[tuple[str, tuple[float, float, float]], ...]


@dataclass(frozen=True)
class ViewerFrame:
    label: str
    energy: float | None        # hartree, when printed
    atoms: Atoms


@dataclass(frozen=True)
class ViewerMode:
    number: int
    frequency_cm1: float
    symmetry: str
    ir: float | None
    displacements: tuple[tuple[float, float, float], ...]

@dataclass(frozen=True)
class ViewerSpectrum:
    kind: str                           # "ir", "raman" or "vcd"
    x: tuple[float, ...]                # cm^-1
    y: tuple[float, ...]


_NATIVE = {"xyz": "xyz", "mol": "sdf", "sdf": "sdf", "pdb": "pdb", "mol2": "mol2"}


@dataclass(frozen=True)
class ViewerModel:
    renderer_format: str
    text: str
    atoms: tuple[tuple[str, tuple[float, float, float]], ...]
    source_format: str
    frames: tuple[ViewerFrame, ...] = ()
    frame: int = 0                      # 0-based frame shown first
    modes: tuple[ViewerMode, ...] = ()
    mode_atoms: Atoms = ()              # geometry the modes refer to
    note: str = ""
    # The IR, Raman and VCD spectra of the modes that the output prints, each as the
    # IR/Raman/VCD tool draws it by default (Gaussian bands of FWHM 15 cm^-1; IR as molar
    # absorption coefficient, Raman as activity, VCD as delta epsilon).
    spectra: tuple[ViewerSpectrum, ...] = ()
    details: tuple[str, ...] = ()       # what the file declares, one sentence each


def viewer_model(text: str, fmt: str) -> ViewerModel:
    fmt, text = fmt.lower(), text.removeprefix("\ufeff")
    if fmt in {"log", "out"}:
        return _output_model(text)
    if fmt in {"fchk", "fch", "molden", "input"}:
        from .wavefunction import read_wavefunction, structure_angstrom
        atoms = tuple(structure_angstrom(read_wavefunction(text)))
        return ViewerModel("xyz", _xyz(atoms, "Atomlyze"), atoms, fmt)
    if fmt in {"sdf", "mol"} and len(records := _sdf_frames(text)) > 1:
        return ViewerModel("xyz", _xyz(records[0].atoms, records[0].label), records[0].atoms,
                           fmt, frames=records,
                           note=f"{len(records)} SDF records (conformers); the first is shown")
    if fmt == "xyz" and len(frames := _xyz_frames(text)) > 1:
        return ViewerModel("xyz", _xyz(frames[0].atoms, frames[0].label), frames[0].atoms, "xyz",
                           frames=frames, note=f"{len(frames)} frames; the first is shown")
    rows, _ = geometry_rows(text, fmt)
    atoms = tuple((element, (float(x), float(y), float(z))) for element, (x, y, z) in rows)
    if fmt in _NATIVE and not _v3000(text, fmt):
        return ViewerModel(_NATIVE[fmt], text.removeprefix("﻿"), atoms, fmt,
                           details=_declared(text, fmt))
    return ViewerModel("xyz", _xyz(atoms, "Atomlyze"), atoms, fmt, details=_declared(text, fmt))


def _v3000(text: str, fmt: str) -> bool:
    """The renderer's V3000 reader expects fixed line positions and no continuation
    lines, so V3000 MOL/SDF is drawn from the validated atoms (bonds by distance)."""
    lines = text.splitlines()
    return fmt in {"mol", "sdf"} and len(lines) > 3 and "V3000" in lines[3]


MAX_LISTED_CHARGES = 60


def _declared(text: str, fmt: str) -> tuple[str, ...]:
    """What a structure file states beyond its coordinates; nothing is inferred."""
    if fmt in {"gjf", "com"}:
        from .gjf import gjf_geometry
        from .jobs import gjf_note
        gjf = gjf_geometry(text)
        note = gjf_note(gjf)
        return (f"Charge {gjf.charge} and multiplicity {gjf.multiplicity}, as declared in the "
                "file (not checked)", f"Route: {' '.join(gjf.route.split())}",
                *((f"Title: {gjf.title}",) if gjf.title else ()),
                *((note[0].upper() + note[1:],) if note else ()))
    if fmt == "mol2":
        from .mol2 import mol2_geometry
        mol2 = mol2_geometry(text)
        charged = [a for a in mol2.atoms if a.partial_charge is not None]
        if not charged:
            return ()
        listed = ", ".join(f"{a.element}{i} {a.partial_charge:+.4f}".replace("-", "−")
                           for i, a in enumerate(mol2.atoms[:MAX_LISTED_CHARGES], 1)
                           if a.partial_charge is not None)
        more = (f" (first {MAX_LISTED_CHARGES} of {len(mol2.atoms)} atoms)"
                if len(mol2.atoms) > MAX_LISTED_CHARGES else "")
        return (f"Partial charges ({mol2.charge_type}){more}, as listed in the file; they do not "
                f"set the molecular charge: {listed}",)
    if _v3000(text, fmt):
        return ("V3000 connection table: the atoms are drawn and bonds are assigned from "
                "distances",)
    if fmt == "pdb":
        return ("PDB files do not store the molecular charge or spin multiplicity",)
    return ()


def _xyz(atoms: tuple[tuple[str, tuple[float, float, float]], ...], comment: str) -> str:
    return f"{len(atoms)}\n{comment}\n" + "".join(
        f"{e} {x!r} {y!r} {z!r}\n" for e, (x, y, z) in atoms)


def _output_model(text: str) -> ViewerModel:
    output = read_output(text)
    frames = tuple(ViewerFrame(f"{g.index}: line {g.line}", g.energy, g.atoms)
                   for g in output.geometries)
    chosen = (output.optimized or len(frames)) - 1
    note = (output.reason if output.optimized is not None
            else f"{len(frames)} geometries; the last is shown" if len(frames) > 1 else "")
    modes: tuple[ViewerMode, ...] = ()
    mode_atoms: Atoms = ()
    try:
        found = normal_modes(text)
    except ValueError:
        found = None
    if found is not None:
        modes = tuple(ViewerMode(m.number, m.frequency_cm1, m.symmetry, m.ir, m.displacements)
                      for m in found.modes)
        mode_atoms = found.atoms
    atoms = frames[chosen].atoms
    return ViewerModel("xyz", _xyz(atoms, f"{output.program} geometry {chosen + 1}"), atoms,
                       output.program.lower(), frames=frames if len(frames) > 1 else (),
                       frame=chosen if len(frames) > 1 else 0, modes=modes,
                       mode_atoms=mode_atoms, note=note,
                       spectra=_spectra(text) if modes else ())


VIBRATIONAL_FWHM_CM1 = 15.0      # the IR/Raman/VCD tool's default band width


def _spectra(text: str) -> tuple[ViewerSpectrum, ...]:
    """Every kind of spectrum the frequency output prints for all its modes, built by the
    IR/Raman/VCD tool's own code with its default options."""
    from .spectrum_sets import SetOptions, read_vibrational, vibrational_set
    try:
        data = read_vibrational("modes", text)
    except ValueError:
        return ()
    spectra = []
    for kind in ("ir", "raman", "vcd"):
        built = vibrational_set([data], [], SetOptions(kind, VIBRATIONAL_FWHM_CM1))
        if built.series:
            series = built.series[0]
            spectra.append(ViewerSpectrum(kind, tuple(series["x"]),  # type: ignore[arg-type]
                                          tuple(series["y"])))      # type: ignore[arg-type]
    return tuple(spectra)


def _sdf_frames(text: str) -> tuple[ViewerFrame, ...]:
    """The records of a multi-record SDF as frames; they must hold the same atoms in the
    same order (conformers), as frames of a trajectory do. No energies are read: SDF data
    items carry them under program-specific names and units."""
    from .parsers import _sdf_records, sdf_records
    if len(_sdf_records(text)) < 2:
        return ()
    frames: list[ViewerFrame] = []
    for number, (name, rows) in enumerate(sdf_records(text), 1):
        atoms = tuple((e, (float(x), float(y), float(z)))
                      for e, x, y, z in (row.split() for row in rows))
        if frames and [e for e, _ in atoms] != [e for e, _ in frames[0].atoms]:
            raise ValueError(f"SDF record {number} holds a different molecule from record 1; "
                             "the viewer shows several records only as conformers of one "
                             "molecule")
        frames.append(ViewerFrame(f"{number}: {name[:60]}" if name else str(number), None, atoms))
        if len(frames) > MAX_FRAMES:
            raise ValueError(f"At most {MAX_FRAMES:,} frames are shown")
    return tuple(frames)


def _xyz_frames(text: str) -> tuple[ViewerFrame, ...]:
    """Consecutive XYZ frames (count, comment, rows); each frame is read by the XYZ reader."""
    lines = text.splitlines()
    frames: list[ViewerFrame] = []
    position = 0
    while position < len(lines):
        if not lines[position].strip():
            position += 1
            continue
        try:
            count = int(lines[position].strip())
        except ValueError:
            raise ValueError(f"Line {position + 1}: expected the atom count of an XYZ frame") \
                from None
        chunk = lines[position:position + count + 2]
        if len(chunk) < count + 2:
            raise ValueError("The last XYZ frame is incomplete")
        atoms = tuple((a.symbol, (float(a.coordinates[0]), float(a.coordinates[1]),
                                  float(a.coordinates[2])))
                      for a in parse_xyz("\n".join(chunk)))
        if frames and [e for e, _ in atoms] != [e for e, _ in frames[0].atoms]:
            raise ValueError(f"Frame {len(frames) + 1} has different atoms from the first frame")
        comment = chunk[1].strip()
        match = _ENERGY_COMMENT.search(comment)
        frames.append(ViewerFrame(f"{len(frames) + 1}: {comment[:60]}" if comment
                                  else str(len(frames) + 1),
                                  float(match.group(1)) if match else None, atoms))
        if len(frames) > MAX_FRAMES:
            raise ValueError(f"At most {MAX_FRAMES:,} frames are shown")
        position += count + 2
    return tuple(frames)
