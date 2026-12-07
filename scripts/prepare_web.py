"""Build-time public dependency fetching; never handles research inputs."""
from pathlib import Path
import hashlib
import json
import shutil
import urllib.request
from runtime_notices import generate

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / 'web/public/runtime'
DEST.mkdir(parents=True, exist_ok=True)
SOURCE = ROOT / 'web/node_modules/pyodide'
lock = json.loads((SOURCE / 'pyodide-lock.json').read_text())
for name in ('pyodide.mjs', 'pyodide.asm.mjs', 'pyodide.asm.wasm', 'python_stdlib.zip', 'pyodide-lock.json'):
    shutil.copyfile(SOURCE / name, DEST / name)


def download(url, name, expected):
    path = DEST / name
    if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        with urllib.request.urlopen(url, timeout=120) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError('Public dependency checksum mismatch')
        path.write_bytes(data)


selected = set()
def package(name):
    if name in selected:
        return
    entry = lock['packages'][name]
    for dependency in entry['depends']:
        package(dependency)
    download('https://cdn.jsdelivr.net/pyodide/v314.0.7/full/' + entry['file_name'],
             entry['file_name'], entry['sha256'])
    selected.add(name)

# packaging and pyparsing are needed by cclib.
for name in ('numpy', 'scipy', 'micropip', 'typing-extensions', 'packaging', 'pyparsing'):
    package(name)

wheel_lock_path = ROOT / 'web/python-wheels.lock.json'
if wheel_lock_path.exists():
    wheels = json.loads(wheel_lock_path.read_text())
else:
    wheels = []
    for name, version in [('cclib', '1.8.1'), ('periodictable', '2.1.0')]:
        with urllib.request.urlopen(f'https://pypi.org/pypi/{name}/{version}/json') as response:
            metadata = json.load(response)
        wheel = next(f for f in metadata['urls'] if f['filename'].endswith('none-any.whl'))
        wheels.append({'name': name, 'version': version, 'file': wheel['filename'],
                       'url': wheel['url'], 'sha256': wheel['digests']['sha256'],
                       'requires_dist': metadata['info']['requires_dist'],
                       'license': metadata['info'].get('license_expression') or metadata['info'].get('license')})
    wheel_lock_path.write_text(json.dumps(wheels, indent=2) + '\n')
for wheel in wheels:
    download(wheel['url'], wheel['file'], wheel['sha256'])
(DEST / 'wheels.json').write_text(json.dumps([w['file'] for w in wheels]))
shutil.copyfile(ROOT / 'packages/atomlyze/src/atomlyze/orca.py', DEST / 'orca.py')
shutil.copyfile(ROOT / 'packages/atomlyze/src/atomlyze/parsers.py', DEST / 'parsers.py')
shutil.copyfile(ROOT / 'packages/atomlyze/src/atomlyze/rmsd.py', DEST / 'rmsd.py')
shutil.copyfile(ROOT / 'packages/atomlyze/src/atomlyze/pdb.py', DEST / 'pdb.py')
shutil.copyfile(ROOT / 'packages/atomlyze/src/atomlyze/gjf.py', DEST / 'gjf.py')
shutil.copyfile(ROOT / 'packages/atomlyze/src/atomlyze/mol2.py', DEST / 'mol2.py')
for name in ('state.py', 'jobs.py', 'orca_jobs.py', 'gaussian_log.py', 'gaussian_input.py',
             'gaussian_output.py', 'tables.py', 'orca_table.py', 'spectra.py', 'dos.py', 'polarizability.py', 'wavefunction.py', 'population.py',
             'molden.py', 'hirshfeld.py', 'free_atom_densities.py',
             'excitation_amplitudes.py', 'hole_electron.py', 'output_structures.py', 'spectrum_sets.py', 'normal_modes.py', 'pdos.py', 'natural_population.py',
             'geometry.py', 'viewer.py', 'batch.py', 'masses.py', 'properties_table.py', 'esp.py', 'nbo_output.py'):
    shutil.copyfile(ROOT / 'packages/atomlyze/src/atomlyze' / name, DEST / name)
shutil.copyfile(ROOT / 'packages/atomlyze/src/atomlyze/__init__.py', DEST / 'atomlyze-init.py')
shutil.copyfile(ROOT / 'prototypes/checks.py', DEST / 'checks.py')
# Remove files an earlier run left behind (e.g. a module since deleted) so that a local build
# ships exactly what a clean checkout would; downloads above are kept and reused.
copied = {'pyodide.mjs', 'pyodide.asm.mjs', 'pyodide.asm.wasm', 'python_stdlib.zip',
          'pyodide-lock.json', 'wheels.json', 'atomlyze-init.py', 'checks.py'}
copied |= {lock['packages'][name]['file_name'] for name in selected}
copied |= {wheel['file'] for wheel in wheels}
copied |= {p.name for p in (ROOT / 'packages/atomlyze/src/atomlyze').glob('*.py')}
for stale in [p for p in DEST.iterdir() if p.is_file() and p.name not in copied]:
    stale.unlink()
generate(DEST)
manifest = [{'path': '/runtime/' + p.name, 'bytes': p.stat().st_size,
             'sha256': hashlib.sha256(p.read_bytes()).hexdigest()}
            for p in sorted(DEST.iterdir()) if p.is_file() and p.name != 'assets.json']
(DEST / 'assets.json').write_text(json.dumps(manifest, indent=2) + '\n')
print('Prepared', len(manifest), 'self-hosted runtime assets; research data is never involved.')
