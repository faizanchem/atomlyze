"""Package web/dist as a versioned, verifiable static release (no upload).

Usage: python3 scripts/build_release.py [--out DIR]

Run after `npm run build` from a clean checkout. The archive contains only
web/dist (never the rest of the repository, sample data or secrets). It is
reproducible for a given commit: entries are sorted, owners are 0/0 and all
timestamps are the commit time. SHA256SUMS lists every file and the archive
itself so the same artifact can be verified before and after transfer.
"""

import argparse
import gzip
import hashlib
import io
import re
import subprocess
import sys
import tarfile
from datetime import UTC, datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DIST = ROOT / "web/dist"
FORBIDDEN_PARTS = {".git", "legacy", "legacy-sanitized", "samples", "node_modules", ".audit-local"}
FORBIDDEN_SUFFIXES = {".pem", ".key", ".p12", ".pfx", ".env", ".map", ".log"}
REQUIRED = ("index.html", "404.html", "help/index.html", "runtime/pyodide.asm.wasm", "runtime/assets.json",
            "runtime/THIRD-PARTY-NOTICES.txt", "tools/orca-input/index.html",
            "favicon.ico", "favicon.svg", "site.webmanifest", "brand/logo-light.svg",
            "brand/logo-dark.svg", "brand/social-card.png")


def git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=ROOT, check=True, capture_output=True,
                          text=True).stdout.strip()


def check_tree(files: list[Path]) -> None:
    missing = [p for p in REQUIRED if not (DIST / p).is_file()]
    if missing:
        raise SystemExit(f"dist is incomplete (run npm run build): {missing}")
    for path in files:
        rel = path.relative_to(DIST)
        if FORBIDDEN_PARTS & set(rel.parts) or path.suffix.lower() in FORBIDDEN_SUFFIXES \
                or rel.name.startswith(".env"):
            raise SystemExit(f"Refusing to package {rel}")
        if path.is_symlink():
            raise SystemExit(f"Refusing symlink {rel}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--out", type=Path, default=ROOT / "release")
    parser.add_argument("--allow-dirty", action="store_true",
                        help="package an uncommitted tree (never for staging/production)")
    parser.add_argument("--source-commit",
                        help="in the release repository: the development commit named in "
                             "RELEASE, so that the rebuilt archive has the deployed name")
    args = parser.parse_args()
    if git("status", "--porcelain") and not args.allow_dirty:
        raise SystemExit("Working tree is not clean; commit first or pass --allow-dirty")
    commit = git("rev-parse", "HEAD")
    if args.source_commit is not None:
        # The release repository commit carries the development
        # commit's time, so only the name and the inner RELEASE need the original commit.
        if not re.fullmatch(r"[0-9a-f]{40}", args.source_commit):
            raise SystemExit("--source-commit must be a full 40-character commit id")
        commit = args.source_commit
    stamp = int(git("show", "-s", "--format=%ct", "HEAD"))
    when = datetime.fromtimestamp(stamp, UTC).strftime("%Y%m%dT%H%M%SZ")
    name = f"atomlyze-{when}-{commit[:12]}"
    files = sorted(p for p in DIST.rglob("*") if p.is_file() or p.is_symlink())
    check_tree(files)

    sums = [f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {name}/{p.relative_to(DIST).as_posix()}"
            for p in files]
    manifest = (f"commit {commit}\ncommit_time {when}\nfiles {len(files)}\n"
                f"bytes {sum(p.stat().st_size for p in files)}\n").encode()
    raw = io.BytesIO()
    with tarfile.open(fileobj=raw, mode="w", format=tarfile.PAX_FORMAT) as tar:
        def add(arcname: str, data: bytes, mode: int = 0o644) -> None:
            info = tarfile.TarInfo(arcname)
            info.size, info.mtime, info.mode = len(data), stamp, mode
            info.uid = info.gid = 0
            info.uname = info.gname = ""
            tar.addfile(info, io.BytesIO(data))
        for path in files:
            add(f"{name}/{path.relative_to(DIST).as_posix()}", path.read_bytes())
        add(f"{name}/RELEASE", manifest)
    archive = gzip.compress(raw.getvalue(), compresslevel=9, mtime=stamp)
    args.out.mkdir(parents=True, exist_ok=True)
    target = args.out / f"{name}.tar.gz"
    target.write_bytes(archive)
    digest = hashlib.sha256(archive).hexdigest()
    (args.out / f"{name}.SHA256SUMS").write_text(
        "\n".join(sums) + f"\n{digest}  {target.name}\n", encoding="utf-8")
    print(f"{target.name}\nsha256 {digest}\n{len(files)} files, {len(archive)} bytes compressed")


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as error:
        sys.exit(f"git failed: {error}")
