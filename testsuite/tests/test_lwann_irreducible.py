"""
tests/test_lwann_irreducible.py
===============================
``lwann --irreducible``, the symmetry check of the interpolated bands, the
``case.win`` reader, and the k-point weights of ``lepw kpoints``.

1. ``case.win`` / ``case.wout`` reader (structure/w90input.py): keyword
   syntax (case, separators, comments, postw90 keywords next to
   ``fermi_energy``), ``unit_cell_cart`` / ``atoms_frac`` / ``atoms_cart`` with
   units, the atom table of ``case.wout`` (labels capitalised before
   Wannier90 v4, lower-case since), species from labels.
2. Symmetric models exported to Wannier90 format (fcc, one orbital,
   non-orthogonal primitive cell; graphene, two orbitals, hexagonal, 2D):
   the irreducible mesh of ``lwann`` equals that of ``ltb`` (k-points and
   multiplicities), and the Brillouin-zone sums of energies and moments
   equal those of the reducible ``lwann`` run.
3. A copy with one hopping changed (symmetry broken): ``--irreducible`` stops
   with the list of remedies, ``--sym-tol inf`` passes, ``--check-symmetry``
   on the reducible mesh warns and writes the file; the symmetric model
   passes all checks silently.
4. A grid that is not invariant under the point group is refused, from
   ``case.nnkp`` or from ``--kmesh``.
5. ``lepw kpoints`` writes weights proportional to the multiplicities.

Run from the linretrace package root::

    python testsuite/tests/test_lwann_irreducible.py
"""

from __future__ import annotations

import os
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

MODELS = {
    # name: (template, mesh, charge)
    'fcc':      ('fcc.tbdata',      (8, 8, 8), 1.0),
    'graphene': ('graphene.tbdata', (8, 8, 1), 2.0),
}


def check(cond, msg):
    print(('  ok    ' if cond else '  FAIL  ') + msg)
    if not cond:
        FAILED.append(msg)


def run(prog, args, cwd):
    return subprocess.run([sys.executable, str(ROOT / prog)] + [str(a) for a in args], cwd=cwd,
                          env=dict(os.environ, PYTHONPATH=str(ROOT)),
                          capture_output=True, text=True, stdin=subprocess.DEVNULL)


def read(path):
    with h5py.File(path, 'r') as h5:
        data = {key: h5[key][()] for key in ('.kmesh/points', '.kmesh/multiplicity',
                                             '.kmesh/weights', '.kmesh/irreducible',
                                             'energies', 'momentsDiagonal')}
        w = data['.kmesh/weights']
        nk = w.shape[0]
        full = np.zeros_like(h5['kPoint/{:010d}/moments'.format(1)][()]) if 'kPoint' in h5 else None
        if full is not None:
            for ik in range(nk):
                full = full + w[ik] * h5['kPoint/{:010d}/moments'.format(ik+1)][()]
        data['moments_sum'] = full
    return data


def write_win(folder, tb, extra=''):
    lines = ['! written by test_lwann_irreducible', 'begin unit_cell_cart', 'ang']
    lines += ['  {:.10f} {:.10f} {:.10f}'.format(*row) for row in tb.rvec]
    lines += ['end unit_cell_cart', '', 'Begin Atoms_Frac']
    lines += ['  X{} {:.10f} {:.10f} {:.10f}'.format(int(a[0]), *a[1:]) for a in tb.atoms]
    lines += ['End Atoms_Frac', extra]
    (folder / 'wann.win').write_text('\n'.join(lines) + '\n')


def export(folder, name, mesh=None):
    from structure.tb import TightBinding
    from structure.wannier_export import write_wannier90
    template, default, charge = MODELS[name]
    mesh = mesh or default
    folder.mkdir()
    tb = TightBinding(nkx=mesh[0], nky=mesh[1], nkz=mesh[2], irreducible=False, kshift=False)
    tb.computeData(tbfile=str(ROOT / 'templates' / template), charge=charge)
    write_wannier90(tb, str(folder / 'wann'))
    write_win(folder, tb)
    return tb


def test_reader(tmp):
    from structure.w90input import readWin, winLattice, winAtoms, woutAtoms, speciesNumbers
    from structure.wannier import Wannier90Calculation
    print('case.win reader')
    cases = (('fermi_energy=6.2', 6.2),
             ('fermi_energy = 6.2 ! eV', 6.2),
             ('Fermi_Energy : 6.2  # comment', 6.2),
             ('fermi_energy_min = 0.0\nfermi_energy_max = 9\nfermi_energy 6.2', 6.2),
             ('fermi_energy = 6.2d0', 6.2))
    for text, expected in cases:
        f = tmp / 'case.win'
        f.write_text(text + '\n')
        keys, _ = readWin(f)
        ham = Wannier90Calculation.__new__(Wannier90Calculation)
        ham.fwin = str(f)
        ham._readWin()
        check(ham.eferfound and abs(ham.efer - expected) < 1e-12,
              'fermi_energy from {!r}'.format(text.replace('\n', ' | ')))

    a = 5.43
    f.write_text('BEGIN unit_cell_cart\n bohr\n 0 {0} {0}\n {0} 0 {0}\n {0} {0} 0 ! fcc\nend UNIT_CELL_CART\n'
                 'begin atoms_cart\nang\nFe1 0 0 0\nfe2 {1} {1} {1}\nO 0.1 0.2 0.3\nend atoms_cart\n'.format(a/2, 0.25*a*0.529177))
    _, blocks = readWin(f)
    lat = winLattice(blocks)
    labels, frac = winAtoms(blocks, lat)
    check(np.allclose(lat, 0.529177*a/2*(np.ones((3, 3)) - np.eye(3))), 'unit_cell_cart in bohr')
    check(labels == ['fe1', 'fe2', 'o'] and np.allclose(frac[1], [0.25, 0.25, 0.25]),
          'atoms_cart in Ang converted to fractional')
    check(list(speciesNumbers(['fe1', 'fe2', 'o', 'fe1'])) == [1, 2, 3, 1],
          'species from labels: Fe1 and Fe2 distinct')

    for label in ('Si', 'si'):
        f = tmp / 'case.wout'
        f.write_text(' *-----*\n |   Site       Fractional Coordinate          Cartesian Coordinate (Ang)     |\n'
                     ' +-----+\n | {0}   1  -0.25000   0.75000  -0.25000   |    1.34940   1.34940   1.34940    |\n'
                     ' | {0}   2   0.00000   0.00000   0.00000   |    0.00000   0.00000   0.00000    |\n'
                     ' *-----*\n'.format(label))
        labels, frac = woutAtoms(f)
        check(labels == ['si', 'si'] and np.allclose(frac[0], [-0.25, 0.75, -0.25]),
              'case.wout atom table with label {!r}'.format(label))


def test_symmetric(tmp, name):
    template, mesh, charge = MODELS[name]
    print('{}: irreducible vs reducible lwann, and vs ltb'.format(name))
    folder = tmp / name
    export(folder, name)
    nk = [str(n) for n in mesh]
    red = run('lwann', [folder, '-c', charge, '-o', tmp / (name + '_red.hdf5')], tmp)
    irr = run('lwann', [folder, '-c', charge, '--irreducible', '-o', tmp / (name + '_irr.hdf5')], tmp)
    chk = run('lwann', [folder, '-c', charge, '--kmesh'] + nk + ['--check-symmetry', '50',
                        '-o', tmp / (name + '_chk.hdf5')], tmp)
    ltb = run('ltb', ['run', ROOT / 'templates' / template] + nk + [charge, '-o', tmp / (name + '_ltb.hdf5')], tmp)
    check(red.returncode == 0 and irr.returncode == 0 and chk.returncode == 0 and ltb.returncode == 0,
          'runs succeed' + ''.join(r.stderr[-500:] for r in (red, irr, chk, ltb) if r.returncode))
    if any(r.returncode for r in (red, irr, chk, ltb)):
        return None
    check('WARNING' not in chk.stdout + chk.stderr, 'symmetric model: --check-symmetry silent')
    r, i, t = (read(tmp / (name + suffix)) for suffix in ('_red.hdf5', '_irr.hdf5', '_ltb.hdf5'))
    check(bool(i['.kmesh/irreducible']) and i['.kmesh/points'].shape[0] < r['.kmesh/points'].shape[0],
          '{} of {} k-points'.format(i['.kmesh/points'].shape[0], r['.kmesh/points'].shape[0]))
    check(np.array_equal(i['.kmesh/points'], t['.kmesh/points']) and
          np.array_equal(i['.kmesh/multiplicity'], t['.kmesh/multiplicity']),
          'k-points and multiplicities identical to ltb')
    check(np.isclose(i['.kmesh/weights'].sum(), r['.kmesh/weights'].sum(), rtol=1e-14), 'total weight')
    for key in ('energies', 'momentsDiagonal'):
        si = np.einsum('k,k...->...', i['.kmesh/weights'], i[key])
        sr = np.einsum('k,k...->...', r['.kmesh/weights'], r[key])
        scale = np.einsum('k,k...->...', r['.kmesh/weights'], np.abs(r[key])).max()
        dev = np.abs(si - sr).max() / scale
        check(dev < 1e-12, 'BZ sum of {} (rel. dev. {:.1e})'.format(key, dev))
    if r['moments_sum'] is not None:
        dev = np.abs(i['moments_sum'].sum(axis=(0, 1)) - r['moments_sum'].sum(axis=(0, 1))).max() \
            / np.abs(r['moments_sum']).max()
        check(dev < 1e-12, 'BZ sum of the full moments, traced over bands (rel. dev. {:.1e})'.format(dev))
    return folder


def test_broken(tmp, folder):
    print('graphene with one hopping changed: symmetry broken')
    broken = tmp / 'broken'
    broken.mkdir()
    for f in folder.iterdir():
        (broken / f.name).write_bytes(f.read_bytes())
    hr = (broken / 'wann_hr.dat').read_text().splitlines()
    for j, line in enumerate(hr):
        if line[:25].split() == ['1', '0', '0', '2', '1']:
            hr[j] = line[:25] + '{:12.6f}{:12.6f}'.format(-1.2, 0.0)
    (broken / 'wann_hr.dat').write_text('\n'.join(hr) + '\n')
    out = tmp / 'broken.hdf5'
    res = run('lwann', [broken, '-c', 2.0, '--irreducible', '-o', out], tmp)
    check(res.returncode != 0 and 'Star spread' in res.stderr and 'mp_grid' in res.stderr
          and 'use_ws_distance' in res.stderr and not out.exists(),
          '--irreducible stops with the remedies, no file written')
    res = run('lwann', [broken, '-c', 2.0, '--irreducible', '--sym-tol', 'inf', '-o', out], tmp)
    check(res.returncode == 0 and out.exists(), '--sym-tol inf overrides')
    out = tmp / 'broken_red.hdf5'
    res = run('lwann', [broken, '-c', 2.0, '--check-symmetry', '-o', out], tmp)
    check(res.returncode == 0 and out.exists() and 'Star spread' in res.stdout + res.stderr,
          '--check-symmetry on the reducible mesh warns and writes the file')


def test_grid(tmp, folder):
    print('grid not invariant under the point group')
    export(tmp / 'grid', 'graphene', mesh=(6, 4, 1))
    res = run('lwann', [tmp / 'grid', '-c', 2.0, '--irreducible', '-o', tmp / 'g.hdf5'], tmp)
    check(res.returncode != 0 and 'not invariant under the point group' in res.stderr,
          '6 x 4 x 1 Wannier90 mesh on a hexagonal lattice refused')
    res = run('lwann', [folder, '-c', 2.0, '--irreducible', '--kmesh', 6, 4, 1, '-o', tmp / 'g.hdf5'], tmp)
    check(res.returncode != 0 and not (tmp / 'g.hdf5').exists(), '--kmesh 6 4 1 refused')
    res = run('lwann', [folder, '-c', 2.0, '--irreducible', '--wien2k', '-o', tmp / 'g.hdf5'], tmp)
    check(res.returncode != 0, '--irreducible with --wien2k refused')


def test_lepw(tmp):
    print('lepw kpoints: weights of an irreducible energy file')
    res = run('lepw', ['kpoints', tmp / 'graphene_irr.hdf5', '-o', tmp / 'kfine.dat'], tmp)
    body = np.loadtxt(tmp / 'kfine.dat', skiprows=1)
    with h5py.File(tmp / 'graphene_irr.hdf5', 'r') as h5:
        mult = h5['.kmesh/multiplicity'][()]
    check(res.returncode == 0 and abs(body[:, 3].sum() - 1) < 1e-12 and
          np.allclose(body[:, 3], mult / mult.sum(), rtol=1e-12),
          'weights proportional to the multiplicities, sum 1')


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        test_reader(tmp)
        test_symmetric(tmp, 'fcc')
        folder = test_symmetric(tmp, 'graphene')
        if folder is not None:
            test_broken(tmp, folder)
            test_grid(tmp, folder)
            test_lepw(tmp)

    print()
    if FAILED:
        print('{} check(s) failed.'.format(len(FAILED)))
        return 1
    print('All checks passed.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
