#!/usr/bin/env python3
"""
tests/test_constants.py
=======================
Single source of the Boltzmann constant.

1. ``structure.units.kB_eV`` is the CODATA 2018 value, exact since the 2019
   SI: 1.380649e-23 J/K divided by the elementary charge 1.602176634e-19 C.
2. The Fortran parameter ``kB`` in ``src_linretrace/params.f90`` equals it.
3. No other file defines it: no literal value of k_B outside these two
   files (this test, the deprecated Fortran sources and the documentation
   excepted).
"""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from structure.units import kB_eV  # noqa: E402

FAILED = []
DEFINITIONS = {'structure/units.py', 'src_linretrace/params.f90', 'testsuite/tests/test_constants.py'}
EXEMPT = ('src_linretrace/deprecated/', 'documentation/')
LITERAL = re.compile(r'8\.617\d*')


def check(cond, msg):
    print(('  ok    ' if cond else '  FAIL  ') + msg)
    if not cond:
        FAILED.append(msg)


def fortran_kB():
    text = (ROOT / 'src_linretrace' / 'params.f90').read_text()
    m = re.search(r'::\s*kB\s*=\s*([0-9.]+)[dD]([-+]?\d+)', text)
    return float(m.group(1) + 'e' + m.group(2)) if m else None


def tracked_files():
    try:
        out = subprocess.run(['git', 'ls-files'], cwd=ROOT, capture_output=True, text=True, check=True).stdout
        return [ROOT / f for f in out.split()]
    except (OSError, subprocess.CalledProcessError):
        return [p for p in ROOT.rglob('*') if p.is_file() and '.git' not in p.parts]


def main():
    print('Boltzmann constant')
    codata = 1.380649e-23 / 1.602176634e-19
    check(abs(kB_eV - codata) <= 1e-9 * codata, 'units.kB_eV = {} is CODATA 2018 ({:.12e})'.format(kB_eV, codata))
    fk = fortran_kB()
    check(fk == kB_eV, 'Fortran params.f90 kB = {} equals units.kB_eV'.format(fk))

    copies = []
    for path in tracked_files():
        rel = path.relative_to(ROOT).as_posix()
        if rel in DEFINITIONS or rel.startswith(EXEMPT) or path.suffix in ('.md', '.tex', '.txt', '.pdf', '.png'):
            continue
        try:
            text = path.read_text()
        except (UnicodeDecodeError, OSError):
            continue
        for n, line in enumerate(text.splitlines(), 1):
            if LITERAL.search(line):
                copies.append('{}:{}'.format(rel, n))
    check(not copies, 'no other definition of the Boltzmann constant' +
          ('' if not copies else ': ' + ', '.join(copies)))

    print()
    if FAILED:
        print('{} check(s) failed.'.format(len(FAILED)))
        return 1
    print('All tests passed.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
