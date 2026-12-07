"""Several structure files to ORCA or Gaussian inputs in one local ZIP archive.

A file that declares its charge and multiplicity uses them; any other file uses the
entered charge and either the entered multiplicity or, when the user left it at its
prefilled default, the lowest multiplicity for that file's electron count. Every entry
records the state used and its source.

Every file is converted with the same explicit settings (state, method and job), member
names are sanitized and made unique case-insensitively (renames are reported), so two files
with the same stem never collide, and an archive is produced only when every file converts:
failures are listed per file, never dropped.

The same rules write Gaussian 16 inputs (``gaussian_batch``); each input's checkpoint is
named after its own file. Inputs from both batches were run with ORCA 6.1.1 and
Gaussian 16 C.01.
"""

import io
import zipfile
from collections.abc import Callable, Sequence
from dataclasses import dataclass, replace
from re import sub

from .gaussian_input import GaussianJob
from .jobs import (
    FORMATS,
    gaussian_job_input,
    lowest_multiplicity,
    orca_single_point,
    structure_info,
)
from .orca_jobs import MdSettings, OrcaOptions

MAX_FILES = 50
MANIFEST = "atomlyze-manifest.txt"


@dataclass(frozen=True)
class BatchEntry:
    source: str
    name: str
    renamed: bool
    state: str = ""          # "charge 0, multiplicity 1 (from the file)" etc.


@dataclass(frozen=True)
class BatchFailure:
    source: str
    reason: str


@dataclass(frozen=True)
class OrcaBatch:
    entries: tuple[BatchEntry, ...]
    failures: tuple[BatchFailure, ...]
    inputs: tuple[str, ...]
    archive: bytes | None


def _split(filename: str) -> tuple[str, str]:
    base = filename.replace("\\", "/").rsplit("/", 1)[-1]
    stem, dot, suffix = base.rpartition(".")
    return (stem, suffix.lower()) if dot and stem else (base, "")


def clean_stem(stem: str) -> str:
    """Portable member stem: ASCII letters, digits, '_' and '-' only (≤ 64)."""
    return sub(r"[^A-Za-z0-9_-]+", "_", stem).strip("_")[:64] or "atomlyze"


def unique_stems(filenames: Sequence[str]) -> list[str]:
    """Sanitized stems, unique ignoring case, in input order (``_2``, ``_3`` …)."""
    used: set[str] = set()
    result = []
    for filename in filenames:
        base = clean_stem(_split(filename)[0])
        stem, n = base, 1
        while stem.lower() in used:
            n += 1
            stem = f"{base[:60]}_{n}"
        used.add(stem.lower())
        result.append(stem)
    return result


def zip_archive(members: Sequence[tuple[str, str]]) -> bytes:
    """Deterministic ZIP (fixed 1980 timestamps, DEFLATE) of UTF-8 text members."""
    names = [name for name, _ in members]
    if len({n.lower() for n in names}) != len(names):
        raise ValueError("ZIP member names must be unique")
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        for name, text in members:
            if not name or name.startswith("/") or ".." in name.split("/"):
                raise ValueError(f"Unsafe ZIP member name: {name!r}")
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            archive.writestr(info, text.encode("utf-8"))
    return buffer.getvalue()


def orca_batch(files: Sequence[tuple[str, str | None]], charge: object,
               multiplicity: object, cores: int = 6, memory_mb: int = 4000,
               method: str = "B97-3c", job: str = "Single point",
               md: MdSettings | None = None, options: OrcaOptions | None = None,
               lowest_spin: bool = False) -> OrcaBatch:
    """Convert every (file name, text) pair with the same settings (state: see above).

    ``text`` is None when the caller could not decode the file; that file is
    reported as a failure. The format comes from the extension only.
    """
    def convert(text: str, fmt: str, state: tuple[object, object], stem: str) -> str:
        return orca_single_point(text, fmt, state[0], state[1], cores, memory_mb, method, job,
                                 md, stem, None, options)

    settings = (f"Settings for every file: {method}; {job}; {cores} cores; "
                f"{memory_mb} MB per core\n"
                + (f"MD: {md.timestep_fs} fs, {md.temperature_k} K, {md.steps} steps\n"
                   if md is not None and job == "Molecular dynamics (MD)" else ""))
    return _batch(files, charge, multiplicity, lowest_spin, convert, ".inp", "ORCA", settings)


def gaussian_batch(files: Sequence[tuple[str, str | None]], charge: object,
                   multiplicity: object, job: GaussianJob,
                   lowest_spin: bool = False) -> OrcaBatch:
    """Gaussian 16 inputs for every file with the same job; see ``orca_batch``."""
    def convert(text: str, fmt: str, state: tuple[object, object], stem: str) -> str:
        return gaussian_job_input(text, fmt, state[0], state[1], replace(job, checkpoint=stem))

    settings = (f"Settings for every file: {job.method}/{job.basis}; {job.job_type}; "
                f"%mem={job.memory}; %nprocshared={job.processors}; each %chk is named after "
                "its input\n")
    return _batch(files, charge, multiplicity, lowest_spin, convert, ".gjf", "Gaussian",
                  settings)


def _batch(files: Sequence[tuple[str, str | None]], charge: object, multiplicity: object,
           lowest_spin: bool,
           convert: Callable[[str, str, tuple[object, object], str], str],
           suffix: str, program: str, settings: str) -> OrcaBatch:
    if not files:
        raise ValueError("Choose at least one structure file")
    if len(files) > MAX_FILES:
        raise ValueError(f"Choose at most {MAX_FILES} structure files")
    stems = unique_stems([name for name, _ in files])
    entries, failures, inputs = [], [], []
    for (source, text), stem in zip(files, stems, strict=True):
        original, fmt = _split(source)
        if fmt not in FORMATS:
            failures.append(BatchFailure(source, "unsupported extension; use "
                                         + ", ".join("." + f for f in FORMATS)))
            continue
        if text is None:
            failures.append(BatchFailure(source, "not readable as UTF-8 or BOM-marked "
                                         "UTF-16 text within the size limit"))
            continue
        try:
            info = structure_info(text, fmt)
            state: tuple[object, object]
            if info.declared_state is not None:
                state, origin = info.declared_state, "from the file"
            elif info.declared_charge is not None:
                # A MOL/SDF formal charge takes precedence over
                # the batch-wide charge; the multiplicity is the lowest for that charge unless
                # one was entered for the batch.
                if lowest_spin:
                    state = (info.declared_charge,
                             lowest_multiplicity(info.nuclear_charge, info.declared_charge))
                    origin = "charge from the file, multiplicity lowest for the electron count"
                else:
                    state = (info.declared_charge, multiplicity)
                    origin = "charge from the file, multiplicity entered"
            elif lowest_spin and type(charge) is int:
                state = (charge, lowest_multiplicity(info.nuclear_charge, charge))
                origin = "lowest for the electron count"
            else:
                state, origin = (charge, multiplicity), "entered"
            generated = convert(text, fmt, state, stem)
        except ValueError as error:
            failures.append(BatchFailure(source, str(error)))
            continue
        entries.append(BatchEntry(source, stem + suffix, stem != original,
                                  f"charge {state[0]}, multiplicity {state[1]} ({origin})"))
        inputs.append(generated)
    archive = None
    if entries and not failures:
        manifest = (f"Atomlyze {program} batch (generated locally in the browser)\n" + settings
                    + "\nsource\tinput\tstate\n"
                    + "".join(f"{e.source}\t{e.name}\t{e.state}\n" for e in entries))
        archive = zip_archive([(e.name, t) for e, t in zip(entries, inputs, strict=True)]
                              + [(MANIFEST, manifest)])
    return OrcaBatch(tuple(entries), tuple(failures), tuple(inputs), archive)
