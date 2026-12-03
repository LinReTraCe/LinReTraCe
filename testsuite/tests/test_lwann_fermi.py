"""
tests/test_lwann_fermi.py
=========================
How ``lwann`` fixes the number of electrons: ``--charge``, ``--fermi-energy``
or ``fermi_energy`` in ``case.win``.

The three-orbital model of ``test_lwann_units.py`` is shifted by +6 eV, so
that, as in a plane-wave DFT calculation, the Fermi level does not sit at
0 eV. A run with ``--charge 2`` is the reference. Checks:

1. ``--fermi-energy`` near the reference chemical potential gives the same
   charge and chemical potential as the reference.
2. ``fermi_energy`` in ``case.win`` does the same; ``--fermi-energy``
   overrides a wrong value there.
3. With neither (and no ``--charge``) a warning is issued: the charge is then
   determined at 0 eV.
4. ``--charge`` together with ``--fermi-energy`` is refused.
5. A missing ``case.nnkp``, which defines the seed name, is reported as such.

Run from the linretrace package root::

    python testsuite/tests/test_lwann_fermi.py
"""

from __future__ import annotations

import importlib.util
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_spec = importlib.util.spec_from_file_location(
    'test_lwann_bfield', Path(__file__).resolve().parent / 'test_lwann_bfield.py')
_bfield = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_bfield)

SHIFT = 6.0
FAILED = []


def check(cond, msg):
    print(('  ok    ' if cond else '  FAIL  ') + msg)
    if not cond:
        FAILED.append(msg)


def lwann(folder, out, extra=()):
    res = subprocess.run([sys.executable, str(ROOT / 'lwann'), str(folder), '-o', str(out)] + list(extra),
                         env=dict(os.environ, PYTHONPATH=str(ROOT)), capture_output=True,
                         text=True, stdin=subprocess.DEVNULL, timeout=600)
    return res.returncode, res.stdout + res.stderr


def charge_mu(path):
    with h5py.File(path, 'r') as h5:
        return float(h5['.bands/charge'][()]), float(h5['.bands/mu'][()])


def shifted_model():
    """On-site energies of the three orbitals shifted by SHIFT."""
    lines = []
    for line in _bfield.MODEL.split('\n'):
        f = line.split()
        if len(f) == 6 and f[:3] == ['0', '0', '0'] and f[3] == f[4]:
            line = '   0  0  0     {} {} {:.2f}'.format(f[3], f[4], float(f[5]) + SHIFT)
        lines.append(line)
    return '\n'.join(lines)


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        folder = tmp / 'model'
        _bfield.export(folder, shifted_model(), _bfield.NK)
        win = folder / 'wann.win'
        win.unlink(missing_ok=True)

        rc, log = lwann(folder, tmp / 'ref.hdf5', ['--charge', '2'])
        q_ref, mu_ref = charge_mu(tmp / 'ref.hdf5')
        check(rc == 0 and q_ref == 2.0 and mu_ref > SHIFT - 3.0,
              'reference --charge 2: mu = {:.4f} eV'.format(mu_ref))

        print('--fermi-energy and case.win')
        rc, log = lwann(folder, tmp / 'fe.hdf5', ['--fermi-energy', '{:.4f}'.format(mu_ref + 0.02)])
        q, mu = charge_mu(tmp / 'fe.hdf5')
        check(rc == 0 and q == q_ref and abs(mu - mu_ref) < 1e-8 and 'Fermi energy from --fermi-energy' in log,
              '--fermi-energy: charge {:.0f}, mu {:.4f} eV as the reference'.format(q, mu))

        win.write_text('num_wann = 3\nfermi_energy = {:.4f}\n'.format(mu_ref - 0.02))
        rc, log = lwann(folder, tmp / 'win.hdf5')
        q, mu = charge_mu(tmp / 'win.hdf5')
        check(rc == 0 and q == q_ref and abs(mu - mu_ref) < 1e-8 and 'No --charge' not in log,
              'fermi_energy in case.win: charge {:.0f}, mu {:.4f} eV, no warning'.format(q, mu))

        win.write_text('num_wann = 3\nfermi_energy = 0.0\n')
        rc, log = lwann(folder, tmp / 'over.hdf5', ['--fermi-energy', '{:.4f}'.format(mu_ref)])
        q, mu = charge_mu(tmp / 'over.hdf5')
        check(rc == 0 and q == q_ref and abs(mu - mu_ref) < 1e-8,
              '--fermi-energy overrides a wrong fermi_energy in case.win')

        print('missing Fermi energy, conflicting options, missing files')
        win.write_text('num_wann = 3\n')
        rc, log = lwann(folder, tmp / 'none.hdf5')
        check('No --charge, no --fermi-energy and no fermi_energy in case.win' in log,
              'no Fermi energy anywhere: warning issued')

        rc, log = lwann(folder, tmp / 'both.hdf5', ['--charge', '2', '--fermi-energy', '6.0'])
        check(rc != 0 and 'mutually exclusive' in log and not (tmp / 'both.hdf5').exists(),
              '--charge with --fermi-energy refused')

        (folder / 'wann.nnkp').unlink()
        rc, log = lwann(folder, tmp / 'nonnkp.hdf5', ['--charge', '2'])
        check(rc != 0 and 'no *.nnkp file' in log, 'missing case.nnkp reported as such')
    print()
    if FAILED:
        print('{} check(s) failed.'.format(len(FAILED)))
        return 1
    print('All tests passed.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
