"""
tests/test_lwann_units.py
=========================
Length units of the Wannier90 interface (``lwann``).

Wannier90 writes ``seedname.nnkp`` in Angstrom (real lattice) and inverse
Angstrom with the factor 2pi (reciprocal lattice), whatever ``length_unit``
is set to; ``length_unit`` only changes the ``.wout`` output.  ``lwann`` must
therefore give identical results whether ``.wout`` reports Ang or Bohr.

A three-orbital, non-orthogonal, three-dimensional tight-binding model
(kagome layers with distinct on-site energies, stacked with an interlayer
hopping) is built with ``ltb``, exported with ``write_wannier90`` and read
back with ``lwann``.  Checks:

1. The exported ``.nnkp`` follows the Wannier90 convention b_i . a_j = 2pi.
2. ``lwann`` output is bitwise identical for ``Length Unit = Ang`` and
   ``Length Unit = Bohr`` in ``.wout``.
3. ``lwann`` output agrees with ``ltb`` on the same mesh: cell volume,
   reciprocal lattice, energies and band-diagonal optical elements.  This is
   an absolute check of the units, independent of the Wannier90 files.

The distinct on-site energies lift the kagome band touching at Gamma and the
mesh avoids K, so no exact degeneracy sits on a mesh point (cf. KI-11).

Run from the linretrace package root::

    python testsuite/tests/test_lwann_units.py
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

FAILED = []

MODEL = """begin hopping
  # on-site energies (distinct: no band touching at Gamma)
   0  0  0     1 1  0.00
   0  0  0     2 2  0.30
   0  0  0     3 3 -0.20
  # intra-cell hopping
   0  0  0     1 2 1.00
   0  0  0     1 3 1.00
   0  0  0     2 3 1.00
   0  0  0     3 2 1.00
   0  0  0     3 1 1.00
   0  0  0     2 1 1.00
  # inter-cell, in plane
  +1  0  0     2 1 1.00
  -1  0  0     1 2 1.00
   0 +1  0     3 1 1.00
   0 -1  0     1 3 1.00
  -1 +1  0     3 2 1.00
  +1 -1  0     2 3 1.00
  # interlayer
   0  0 +1     1 1 0.15
   0  0 -1     1 1 0.15
   0  0 +1     2 2 0.10
   0  0 -1     2 2 0.10
   0  0 +1     3 3 0.12
   0  0 -1     3 3 0.12
end hopping

begin atoms
  1 0.25 0.25 0
  1 0.75 0.25 0
  1 0.25 0.75 0
end atoms

begin orbitals
  1 0.25 0.25 0
  2 0.75 0.25 0
  3 0.25 0.75 0
end orbitals

begin real_lattice
  3.70 0.000000 0.0
  1.85 3.204293 0.0
  0.00 0.000000 5.2
end real_lattice
"""

NK = (5, 5, 4)      # 5 divisions: K = (1/3, 1/3) is not a mesh point
CHARGE = 2.0
DATASETS = ('.unitcell/volume', '.unitcell/rvec', '.unitcell/kvec',
            'energies', 'momentsDiagonal')


def check(cond, msg):
    print(('  ok    ' if cond else '  FAIL  ') + msg)
    if not cond:
        FAILED.append(msg)


def run(args, cwd):
    res = subprocess.run([sys.executable] + [str(a) for a in args], cwd=cwd,
                         env=dict(os.environ, PYTHONPATH=str(ROOT)),
                         capture_output=True, text=True, stdin=subprocess.DEVNULL)
    if res.returncode != 0:
        raise RuntimeError('{} failed:\n{}'.format(args[0], res.stderr[-2000:]))
    return res


def read(path):
    with h5py.File(path, 'r') as h5:
        return {key: h5[key][()] for key in DATASETS}


def main():
    from structure.tb import TightBinding
    from structure.wannier_export import write_wannier90

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        tbfile = tmp / 'model.tbdata'
        tbfile.write_text(MODEL)

        # reference: ltb on the reducible mesh
        run([ROOT / 'ltb', 'run', tbfile, *NK, CHARGE, '--red',
             '-o', tmp / 'ltb.hdf5'], tmp)

        # Wannier90 file set exported from the same model
        tb = TightBinding(nkx=NK[0], nky=NK[1], nkz=NK[2], irreducible=False, kshift=False)
        tb.computeData(tbfile=str(tbfile), charge=CHARGE)
        for unit in ('ang', 'bohr'):
            (tmp / unit).mkdir()
            write_wannier90(tb, str(tmp / unit / 'wann'))
        wout = tmp / 'bohr' / 'wann.wout'
        wout.write_text(wout.read_text().replace('Length Unit = Ang', 'Length Unit = Bohr'))

        print('exported .nnkp follows the Wannier90 convention')
        with open(tmp / 'ang' / 'wann.nnkp') as f:
            lines = f.read().split('\n')
        i = lines.index('begin real_lattice')
        a = np.array([[float(x) for x in lines[i+1+j].split()] for j in range(3)])
        i = lines.index('begin recip_lattice')
        b = np.array([[float(x) for x in lines[i+1+j].split()] for j in range(3)])
        check(np.allclose(b @ a.T, 2*math.pi*np.eye(3), atol=1e-5),
              'b_i . a_j = 2 pi delta_ij in the file')
        check('Bohr' in wout.read_text(), 'variant with Length Unit = Bohr prepared')

        for unit in ('ang', 'bohr'):
            run([ROOT / 'lwann', tmp / unit, '-c', CHARGE, '-o', tmp / (unit + '.hdf5')], tmp)

        ang, bohr, ltb = (read(tmp / name) for name in ('ang.hdf5', 'bohr.hdf5', 'ltb.hdf5'))

        print('lwann: .wout length unit does not change the result')
        for key in DATASETS:
            check(np.array_equal(ang[key], bohr[key]), key + ' bitwise identical (Ang vs Bohr)')

        print('lwann vs ltb on the same mesh (absolute units)')
        check(np.isclose(ang['.unitcell/volume'], ltb['.unitcell/volume'], rtol=1e-6),
              'volume {:.6f} vs {:.6f} A^3'.format(float(ang['.unitcell/volume']),
                                                   float(ltb['.unitcell/volume'])))
        check(np.allclose(ang['.unitcell/kvec'], ltb['.unitcell/kvec'], atol=1e-6),
              'reciprocal lattice')
        check(np.allclose(np.sort(ang['energies'], axis=1),
                          np.sort(ltb['energies'], axis=1), atol=1e-6), 'energies')
        scale = np.abs(ltb['momentsDiagonal']).max()
        dev = np.abs(ang['momentsDiagonal'] - ltb['momentsDiagonal']).max()
        check(dev < 1e-5 * scale, 'momentsDiagonal (max rel. dev. {:.1e})'.format(dev/scale))

    print()
    if FAILED:
        print('{} check(s) failed.'.format(len(FAILED)))
        return 1
    print('All tests passed.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
