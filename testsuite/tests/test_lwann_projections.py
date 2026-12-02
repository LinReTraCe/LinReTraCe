"""
tests/test_lwann_projections.py
===============================
Projection blocks of ``seedname.nnkp`` read by ``lwann``.

Wannier90 writes one of three variants (``kmesh_write``):

* ``projections``          two lines per projection,
* ``spinor_projections``   three lines per projection (spinor Wannier
                           functions, spin-orbit coupling), no plain block,
* ``auto_projections``     SCDM: the count only, plus an empty plain block.

Checks, on the three-orbital model of ``test_lwann_units.py``:

1. Spinor: the model doubled into two identical spin copies and written with
   ``spinor_projections`` reproduces the plain model -- same chemical
   potential, every band twice, same band-diagonal optical elements -- and
   ``weightsum = 1`` is set although ``--soc`` is not given.
2. SCDM: with the centres only in the 'Final State' block of ``.wout``, the
   output equals the plain run (band-diagonal and inter-band elements), for
   centres printed in Ang and in Bohr. Without centres a warning is given,
   the band-diagonal elements are unchanged and the inter-band ones lose the
   generalised Peierls correction.
3. Broken files raise an error instead of hanging: missing k-point block,
   no projection block at all.

Every ``lwann`` call runs with a timeout, so a hang is reported as a failure.

Run from the linretrace package root::

    python testsuite/tests/test_lwann_projections.py
"""

from __future__ import annotations

import importlib.util
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

_spec = importlib.util.spec_from_file_location(
    'test_lwann_units', Path(__file__).resolve().parent / 'test_lwann_units.py')
_units = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_units)
MODEL, NK, CHARGE = _units.MODEL, _units.NK, _units.CHARGE

BOHR = 0.529177249   # Angstrom, as structure.units.bohr2angstrom
TIMEOUT = 120        # s; a hang is a failure
FAILED = []


def check(cond, msg):
    print(('  ok    ' if cond else '  FAIL  ') + msg)
    if not cond:
        FAILED.append(msg)


def lwann(folder, out, extra=()):
    """Run lwann; returns (returncode or 'timeout', combined output)."""
    try:
        res = subprocess.run([sys.executable, str(ROOT / 'lwann'), str(folder), '-c', str(CHARGE),
                              '-o', str(out)] + list(extra),
                             env=dict(os.environ, PYTHONPATH=str(ROOT)), capture_output=True,
                             text=True, stdin=subprocess.DEVNULL, timeout=TIMEOUT)
        return res.returncode, res.stdout + res.stderr
    except subprocess.TimeoutExpired:
        return 'timeout', ''


def read(path):
    with h5py.File(path, 'r') as h5:
        data = {key: h5[key][()] for key in ('energies', 'momentsDiagonal', '.bands/mu',
                                             '.kmesh/weightsum')}
        data['moments'] = np.array([h5['kPoint/{:010}/moments'.format(ik)][()]
                                    for ik in range(1, h5['.kmesh/nkp'][()] + 1)])
    return data


def spin_doubled(model):
    """Two identical, uncoupled copies of the model: orbitals 1-3 and 4-6."""
    out, block = [], None
    for line in model.split('\n'):
        out.append(line)
        if line.startswith('begin '):
            block = line.split()[1]
            continue
        if line.startswith('end '):
            block = None
            continue
        f = line.split()
        if block == 'hopping' and f and not f[0].startswith('#'):
            out.append('  '.join(f[:3] + [str(int(f[3]) + 3), str(int(f[4]) + 3)] + f[5:]))
        elif block == 'orbitals' and f and not f[0].startswith('#'):
            out.append('  '.join([str(int(f[0]) + 3)] + f[1:]))
    return '\n'.join(out)


def export(tmp, name, model):
    from structure.tb import TightBinding
    from structure.wannier_export import write_wannier90
    (tmp / (name + '.tbdata')).write_text(model)
    tb = TightBinding(nkx=NK[0], nky=NK[1], nkz=NK[2], irreducible=False, kshift=False)
    tb.computeData(tbfile=str(tmp / (name + '.tbdata')), charge=CHARGE)
    folder = tmp / name
    folder.mkdir()
    write_wannier90(tb, str(folder / 'wann'))
    return folder, tb


def replace_block(text, name, new_block):
    pattern = re.compile(r'begin {0}\n.*?end {0}\n'.format(name), re.S)
    assert pattern.search(text), name
    return pattern.sub(new_block, text, count=1)


def projection_lines(text):
    block = re.search(r'begin projections\n(.*?)end projections\n', text, re.S).group(1)
    lines = block.split('\n')
    return int(lines[0]), lines[1:-1]


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        plain, tb = export(tmp, 'plain', MODEL)
        rc, _ = lwann(plain, tmp / 'plain.hdf5')
        assert rc == 0, 'reference run failed'
        ref = read(tmp / 'plain.hdf5')

        # ── 1. spinor projections ──────────────────────────────────────────
        print('spinor_projections (spin-orbit coupling)')
        spin, _ = export(tmp, 'spinor', spin_doubled(MODEL))
        nnkp = (spin / 'wann.nnkp').read_text()
        n, lines = projection_lines(nnkp)
        rows = []
        for i in range(n):
            spin_line = '  {:3d} {:11.7f}{:11.7f}{:11.7f}'.format(1 if i < n//2 else -1, 0., 0., 1.)
            rows += [lines[2*i], lines[2*i + 1], spin_line]
        nnkp = replace_block(nnkp, 'projections',
                             'begin spinor_projections\n{:6d}\n{}\nend spinor_projections\n'.format(
                                 n, '\n'.join(rows)))
        (spin / 'wann.nnkp').write_text(nnkp)
        rc, log = lwann(spin, tmp / 'spinor.hdf5')
        check(rc == 0, 'runs (no hang), exit code {}'.format(rc))
        if rc == 0:
            s = read(tmp / 'spinor.hdf5')
            check(int(s['.kmesh/weightsum']) == 1 and 'without --soc' in log,
                  'weightsum = 1 set automatically, with a warning')
            check(np.isclose(s['.bands/mu'], ref['.bands/mu'], atol=1e-8),
                  'chemical potential equals the plain model ({:.6f} eV)'.format(float(ref['.bands/mu'])))
            check(np.allclose(s['energies'][:, 0::2], ref['energies'], atol=1e-10) and
                  np.allclose(s['energies'][:, 1::2], ref['energies'], atol=1e-10),
                  'every band appears twice')
            check(np.allclose(s['momentsDiagonal'][:, 0::2], ref['momentsDiagonal'], rtol=1e-10, atol=1e-12) and
                  np.allclose(s['momentsDiagonal'][:, 1::2], ref['momentsDiagonal'], rtol=1e-10, atol=1e-12),
                  'band-diagonal optical elements equal the plain model')
        try:
            res = subprocess.run([sys.executable, str(ROOT / 'lwann'), str(spin), '-c', '7.0',
                                  '-o', str(tmp / 'spinor7.hdf5')],
                                 env=dict(os.environ, PYTHONPATH=str(ROOT)), capture_output=True,
                                 text=True, stdin=subprocess.DEVNULL, timeout=TIMEOUT)
            rc7 = res.returncode
        except subprocess.TimeoutExpired:
            rc7 = 'timeout'
        check(rc7 not in (0, 'timeout'), '7 electrons in 6 spinor bands rejected')

        # ── 2. automatic projections (SCDM) ────────────────────────────────
        print('auto_projections (SCDM), centres from .wout')
        nnkp_plain = (plain / 'wann.nnkp').read_text()
        n, _ = projection_lines(nnkp_plain)
        nnkp_auto = replace_block(nnkp_plain, 'projections',
                                  'begin projections\n     0\nend projections\n\n'
                                  'begin auto_projections\n{:6d}\n     0\nend auto_projections\n'.format(n))
        cart = np.asarray(tb.orbitals) @ np.asarray(tb.rvec)   # Angstrom

        def scdm_folder(name, unit, centres=True):
            folder = tmp / name
            folder.mkdir()
            (folder / 'wann.nnkp').write_text(nnkp_auto)
            (folder / 'wann_hr.dat').write_text((plain / 'wann_hr.dat').read_text())
            scale = 1.0 if unit == 'Ang' else 1.0 / BOHR
            text = '                 Length Unit = {}\n'.format(unit)
            if centres:
                text += ' Final State\n'
                for i, c in enumerate(cart * scale):
                    text += '  WF centre and spread {:4d}  ({:11.6f},{:11.6f},{:11.6f} ) {:15.8f}\n'.format(
                        i + 1, c[0], c[1], c[2], 1.0)
                text += '  Sum of centres and spreads ({:11.6f},{:11.6f},{:11.6f} ) {:15.8f}\n'.format(
                    *(cart * scale).sum(axis=0), float(n))
            (folder / 'wann.wout').write_text(text)
            return folder

        def dev(a, b):
            """Max. deviation relative to max |b|, on the common components.
            lwann keeps the 3 imaginary components (9 instead of 6) once any
            exceeds 1e-6 in absolute terms, which the 6-decimal centres of
            .wout can trigger; such extra components must be negligible."""
            n = min(a.shape[-1], b.shape[-1])
            extra = max(np.abs(a[..., n:]).max(initial=0.0), np.abs(b[..., n:]).max(initial=0.0))
            return max(np.abs(a[..., :n] - b[..., :n]).max(), extra) / np.abs(b).max()
        for unit in ('Ang', 'Bohr'):
            rc, log = lwann(scdm_folder('scdm_' + unit, unit), tmp / ('scdm_' + unit + '.hdf5'))
            check(rc == 0, 'centres in {}: runs, exit code {}'.format(unit, rc))
            if rc == 0:
                a = read(tmp / ('scdm_' + unit + '.hdf5'))
                check(np.allclose(a['energies'], ref['energies'], atol=1e-12) and
                      dev(a['momentsDiagonal'], ref['momentsDiagonal']) < 1e-12,
                      'centres in {}: energies and band-diagonal elements unchanged'.format(unit))
                check(dev(a['moments'], ref['moments']) < 1e-5,
                      'centres in {}: inter-band elements equal the plain run (rel. dev. {:.1e})'.format(
                          unit, dev(a['moments'], ref['moments'])))

        rc, log = lwann(scdm_folder('scdm_none', 'Ang', centres=False), tmp / 'scdm_none.hdf5')
        check(rc == 0 and 'correction switched off' in log, 'no centres: runs, with a warning')
        if rc == 0:
            a = read(tmp / 'scdm_none.hdf5')
            check(dev(a['momentsDiagonal'], ref['momentsDiagonal']) < 1e-12,
                  'no centres: band-diagonal elements unchanged')
            check(dev(a['moments'], ref['moments']) > 1e-3,
                  'no centres: inter-band elements differ (correction off)')

        # ── 3. broken files: error, not hang ───────────────────────────────
        print('broken .nnkp files')
        for name, text in (('no kpoints block', replace_block(nnkp_plain, 'kpoints', '')),
                           ('no projection block', replace_block(nnkp_plain, 'projections', ''))):
            folder = tmp / name.replace(' ', '_')
            folder.mkdir()
            (folder / 'wann.nnkp').write_text(text)
            for f in ('wann_hr.dat', 'wann.wout'):
                (folder / f).write_text((plain / f).read_text())
            rc, log = lwann(folder, tmp / 'broken.hdf5')
            check(rc not in (0, 'timeout') and ('not found' in log or 'no projections found' in log),
                  '{}: error message, no hang (exit code {})'.format(name, rc))

    print()
    if FAILED:
        print('{} check(s) failed.'.format(len(FAILED)))
        return 1
    print('All tests passed.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
