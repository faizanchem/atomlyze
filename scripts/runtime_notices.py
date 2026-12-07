"""Inventory exact prepared wheel notices without importing third-party code.

This captures available evidence, not a complete native-runtime compliance audit.
"""
from pathlib import Path
import email
import hashlib
import json
import re
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def digest(data):
    return hashlib.sha256(data).hexdigest()


def generate(destination):
    lock = json.loads((ROOT / 'web/node_modules/pyodide/pyodide-lock.json').read_text())
    wheels = json.loads((ROOT / 'web/python-wheels.lock.json').read_text())
    expected = {v['file_name']: v['sha256'] for v in lock['packages'].values()}
    expected.update({v['file']: v['sha256'] for v in wheels})
    inventory = []
    notices = ['Atomlyze: third-party notices\n\n'
               'Atomlyze ships the software and data listed below. Each licence text is copied\n'
               'unchanged from its source. Libraries compiled into the Pyodide runtime\n'
               '(pyodide.asm.wasm), other than Pyodide and CPython, are not yet listed separately.\n']
    for path in sorted(destination.glob('*.whl')):
        data = path.read_bytes()
        if path.name not in expected or digest(data) != expected[path.name]:
            raise ValueError(f'Unverified runtime wheel: {path.name}')
        with zipfile.ZipFile(path) as archive:
            metadata_path = next(n for n in archive.namelist() if n.endswith('.dist-info/METADATA'))
            metadata = email.message_from_bytes(archive.read(metadata_path))
            entry = {'name': metadata['Name'], 'version': metadata['Version'],
                     'artifact': path.name, 'sha256': digest(data),
                     'license_expression': metadata['License-Expression'],
                     'license_classifiers': [v for v in metadata.get_all('Classifier', []) if v.startswith('License ::')],
                     'notices': []}
            for name in sorted(archive.namelist()):
                # Match the file name only: a folder such as packaging/licenses/ holds code.
                base = name.lower().rsplit('/', 1)[-1]
                if name.endswith('/') or not any(term in base for term in ('license', 'licence', 'copying', 'copyright', 'notice')):
                    continue
                content = archive.read(name)
                text = content.decode('utf-8')
                entry['notices'].append({'member': name, 'sha256': digest(content), 'bytes': len(content)})
                notices.append(f"\n=== {metadata['Name']} {metadata['Version']} / {name} ===\n" + text)
            if not entry['notices']:
                raise ValueError(f'Missing embedded notice: {path.name}')
            inventory.append(entry)
    supplements = json.loads((ROOT / 'third_party/notices.lock.json').read_text())
    runtime_version = json.loads((ROOT / 'web/node_modules/pyodide/package.json').read_text())['version']
    versions = {'pyodide': runtime_version, 'cpython': 'v' + lock['info']['python']}
    if {entry['component']: entry['version'] for entry in supplements} != versions:
        raise ValueError('Supplemental notice runtime version mismatch')
    for entry in supplements:
        data = (ROOT / entry['file']).read_bytes()
        if digest(data) != entry['sha256']:
            raise ValueError('Supplemental notice checksum mismatch')
        notices.append(f"\n=== {entry['component']} {entry['version']} ===\nSource: {entry['source_url']}\nSource tree: {entry['source_tree']}\n" + data.decode('utf-8'))
    # Browser JavaScript shipped in the build: 3Dmol.js (viewer chunk). Its prebuilt ES module
    # embeds pako, netcdfjs, iobuffer and upng-js; their exact embedded versions are not
    # stated by the bundle, so the texts of the versions resolved in package-lock are included.
    javascript = []
    lock = json.loads((ROOT / 'web/package-lock.json').read_text())['packages']
    for name in ('3dmol', 'pako', 'netcdfjs', 'iobuffer', 'upng-js'):
        folder = ROOT / 'web/node_modules' / name
        metadata = json.loads((folder / 'package.json').read_text())
        if metadata['version'] != lock[f'node_modules/{name}']['version']:
            raise ValueError(f'Installed {name} does not match package-lock')
        files = sorted(p for p in folder.iterdir()
                       if p.is_file() and p.name.lower().startswith(('license', 'licence', 'copying')))
        if not files:
            raise ValueError(f'Missing license text for {name}')
        entry = {'name': name, 'version': metadata['version'], 'license': metadata.get('license'),
                 'role': 'shipped' if name == '3dmol' else 'embedded in 3Dmol.es6-min.js',
                 'notices': []}
        for path in files:
            data = path.read_bytes()
            entry['notices'].append({'member': path.name, 'sha256': digest(data), 'bytes': len(data)})
            notices.append(f"\n=== {name} {metadata['version']} ({entry['role']}) / {path.name} ===\n"
                           + data.decode('utf-8'))
        javascript.append(entry)
    # Example calculation outputs under /examples/ are public cclib files (BSD 3-Clause).
    examples = ROOT / 'web/public/examples'
    cclib_license = (ROOT / 'third_party/notices/cclib-LICENSE.txt').read_bytes()
    listed = dict((name, sha) for sha, name in re.findall(r'^([0-9a-f]{64})  (\S+)$',
                  (examples / 'SOURCES.txt').read_text(encoding='utf-8'), re.MULTILINE))
    for name in ('orca6-ir.out', 'orca6-td.out', 'gaussian16-td.out', 'gaussian16-polar.out',
                 'gaussian16-dvb-sp.fchk', 'gaussian16-raman.out', 'molden57-water-rhf.molden'):
        if hashlib.sha256((examples / name).read_bytes()).hexdigest() != listed.get(name):
            raise ValueError(f'Example {name} differs from the SHA-256 in examples/SOURCES.txt')
    notices.append('\n=== cclib example outputs (examples/orca6-ir.out, orca6-td.out, gaussian16-td.out, gaussian16-polar.out, gaussian16-dvb-sp.fchk, gaussian16-raman.out, molden57-water-rhf.molden) ===\n'
                   'Source: https://github.com/cclib/cclib revision f90be37ffa1ab4cfec97495bdd01d670ca329f17\n'
                   + cclib_license.decode('utf-8'))
    notices.append('\n=== Multiwfn 2026.10.1 free-atom densities (runtime/free_atom_densities.py) ===\n'
                   'The free-atom radial densities used for Hirshfeld and CM5 charges were generated\n'
                   'with Multiwfn (Tian Lu). Multiwfn may be redistributed, and work that uses it\n'
                   'cites these two papers:\n'
                   'T. Lu, F. Chen, J. Comput. Chem. 33, 580-592 (2012), https://doi.org/10.1002/jcc.22885\n'
                   'T. Lu, J. Chem. Phys. 161, 082503 (2024), https://doi.org/10.1063/5.0216272\n')
    # The server sends .txt as text/plain without a charset; the byte-order mark makes browsers
    # read the file as UTF-8 instead of Windows-1252.
    (destination / 'THIRD-PARTY-NOTICES.txt').write_text('\ufeff' + '\n'.join(notices), encoding='utf-8')
    result = {'scope': 'Prepared wheels, pinned upstream Pyodide/CPython license texts and shipped '
                       'JavaScript; native-runtime completeness pending',
              'wheels': inventory, 'supplements': supplements, 'javascript': javascript}
    (destination / 'notices.json').write_text(json.dumps(result, indent=2) + '\n')
    return result


if __name__ == '__main__':
    result = generate(ROOT / 'web/public/runtime')
    print(f"Collected notices for {len(result['wheels'])} verified wheels and {len(result['supplements'])} upstream supplements")
