"""Browser diagnostics: synthetic checks of the numerical libraries and of streaming large
text. They are not scientific tools.

No filesystem/network/UI operations. Dependencies load only inside each check.
"""
import io
import json
import sys
import time


def numpy_probe(runtime_ms):
    import numpy as np
    x = np.linspace(-100, 100, 1001)
    y = np.exp(-(x / 15.0) ** 2)
    assert y[500] == 1.0 and np.isfinite(y).all()
    return json.dumps({'python': sys.version.split()[0], 'numpy': np.__version__,
                       'points': len(x), 'center': float(y[500]), 'runtimeMs': runtime_ms})


def stream_probe():
    started = time.perf_counter()
    total = 0
    blocks = 0
    last_energy = None
    while total < 100_000_000:
        block = (f'STEP {blocks}\nORBITAL ENERGIES\nNO OCC E(Eh) E(eV)\n'
                 '0 2.0000 -0.5 -13.6057\n1 0.0000 0.1 2.7211\n'
                 f'FINAL SINGLE POINT ENERGY {-1-blocks/1000000:.6f}\n'
                 'ORCA TERMINATED NORMALLY\n')
        total += len(block.encode())
        for line in block.splitlines():
            if line.startswith('FINAL SINGLE POINT ENERGY'):
                last_energy = float(line.split()[-1])
        blocks += 1
    assert abs(last_energy - (-1-(blocks-1)/1000000)) < 1e-9
    return json.dumps({'syntheticBytes': total, 'blocks': blocks, 'lastEnergyHartree': last_energy,
                       'seconds': time.perf_counter()-started,
                       'scope': 'generated streaming probe, not file I/O or full ORCA parser'})


class EnergyScan:
    """Bounded diagnostic line scanner; no claim of complete ORCA parsing."""
    def __init__(self):
        self.pending = ''
        self.records = 0
        self.last = None

    def feed(self, chunk):
        lines = (self.pending + chunk).split('\n')
        self.pending = lines.pop()
        if len(self.pending) > 1_000_000:
            raise ValueError('Line exceeds diagnostic limit')
        for line in lines:
            if line.startswith('FINAL SINGLE POINT ENERGY '):
                self.last = float(line.split()[-1])
                self.records += 1

    def result(self):
        if self.pending:
            self.feed('\n')
        return json.dumps({'records': self.records, 'lastEnergyHartree': self.last})
