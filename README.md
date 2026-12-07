# Atomlyze releases

Atomlyze is a set of browser tools for computational chemistry, served at
<https://atomlyze.com>. Files are processed in the visitor's browser with Pyodide;
nothing is uploaded.

Each commit on `main` is one production release, tagged with its version (the
release date, YYYY.MM.DD, as shown in the site footer). The repository holds the source
the site is built from and the user manual:

- `packages/atomlyze/src`: the Python package that performs every analysis.
- `web/`: the web interface.
- `docs/USER-MANUAL.md`: the user manual, published as the Help page.
- `scripts/`: the build scripts.
- `prototypes/checks.py`: the browser diagnostics of the site.
- `pyproject.toml`: the package metadata (the package needs NumPy).
- `RELEASE`: the version, the name of the archive deployed to atomlyze.com, its SHA-256 and
  the commit of the development repository it was built from.

## Rebuilding a release

You need Python 3.14 and Node.js 24.21.0. The build downloads Pyodide packages and
Python wheels whose checksums are fixed in `web/python-wheels.lock.json` and
`web/package-lock.json`.

```bash
cd web && npm ci --ignore-scripts && cd ..
python3 scripts/prepare_web.py
cd web && npm run build && cd ..
```

The version is read from the commit date, so build from a checkout of the release
commit. The site is written to `web/dist`.

## Checking the archives

Each release tag names two archives in its message (`git tag -v` or `git show <tag>`):

- **Source archive:** the uncompressed `git archive` of the tag. Its SHA-256 is printed by

  ```bash
  git archive --format=tar --prefix=atomlyze-<tag>/ <tag> | sha256sum
  ```

  and the tag message also gives the git tree id of the release.
- **Deployment archive:** the archive deployed to atomlyze.com, named in `RELEASE`. After
  the rebuild above, recreate it under its deployed name and compare its SHA-256 with
  `RELEASE`:

  ```bash
  python3 scripts/build_release.py --allow-dirty --out release \
    --source-commit "$(sed -n 's/^commit //p' RELEASE)"
  sha256sum release/*.tar.gz
  ```

## Licence

Copyright (C) 2026 Faizan Ullah

Atomlyze is free software: you can redistribute it and/or modify it under the terms of
the GNU General Public License as published by the Free Software Foundation, either
version 3 of the License, or (at your option) any later version.

Atomlyze is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
PURPOSE. See the GNU General Public License in `LICENSE` for more details.

Third-party components keep their own licences. The build collects those of everything
the site ships into `runtime/THIRD-PARTY-NOTICES.txt` of the built site, from
`third_party/notices` and the installed packages. The example outputs from cclib in `web/public/examples`
(listed in `SOURCES.txt` there) keep cclib's licence, `third_party/notices/cclib-LICENSE.txt`.

Contact: support@atomlyze.com
