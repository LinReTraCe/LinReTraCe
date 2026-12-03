"""
tests/test_lwann_bfield.py
==========================
``lwann --bfield-intraonly``, ``--intraonly``, ``--no-bfield`` and
``--wout-centres``.

Correctness, on the three-orbital non-orthogonal model of
``test_lwann_units.py``:

1. ``--bfield-intraonly`` reproduces the default run in everything it keeps
   (energies, band-diagonal optical elements, the full inter-band optical
   elements of every k-point, band-diagonal B-field elements) and drops only
   the per-k-point inter-band B-field elements.
2. ``--intraonly`` keeps band-diagonal optical and B-field elements, equal to
   the default run, and drops all per-k-point arrays.
3. ``--no-bfield`` (alone and with ``--intraonly``) keeps all optical
   elements bitwise and writes no B-field datasets. If the kernel has been
   built (``bin/linretrace``), its zero-field output is bitwise identical
   for the default and the ``--no-bfield`` file, and ``BFieldMode = T`` is
   refused for the latter.
4. The symmetrising branch of ``computeHamiltonian`` (refined / irreducible
   meshes), driven through the refinement generator, gives the same
   band-diagonal B-field elements with and without ``bfield_intraonly``,
   and the same optical elements without any B-field data under
   ``nobfield``.
5. ``--wout-centres`` takes the Peierls positions from ``.wout``: inter-band
   elements equal those of a run whose ``.nnkp`` carries the same positions
   as projection centres; band-diagonal elements are unchanged; without the
   flag, or without centres in ``.wout``, the projection centres are used.

Memory, on a random 16-orbital model on a 16^3 mesh: peak resident memory
and wall time of the modes; ``--bfield-intraonly`` must need less than half
the memory of the default run, ``--no-bfield`` less than
``--bfield-intraonly``.

Run from the linretrace package root::

    python testsuite/tests/test_lwann_bfield.py
"""

from __future__ import annotations

import importlib.util
import os
import re
import subprocess
import sys
import tempfile
import time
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

FAILED = []

# runs lwann in-process and reports its own peak resident memory [kB] last
RSS_WRAPPER = """
import resource, runpy, sys
sys.argv = sys.argv[1:]
try:
    runpy.run_path(sys.argv[0], run_name='__main__')
except SystemExit as e:
    if e.code not in (None, 0):
        raise
print('MAXRSS', resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
"""


def check(cond, msg):
    print(('  ok    ' if cond else '  FAIL  ') + msg)
    if not cond:
        FAILED.append(msg)


def lwann(folder, out, extra=(), charge=CHARGE):
    """Run lwann; returns (wall time [s], peak RSS [MB], log)."""
    t0 = time.perf_counter()
    res = subprocess.run([sys.executable, '-c', RSS_WRAPPER, str(ROOT / 'lwann'), str(folder),
                          '-c', str(charge), '-o', str(out)] + list(extra),
                         env=dict(os.environ, PYTHONPATH=str(ROOT)), capture_output=True,
                         text=True, stdin=subprocess.DEVNULL, timeout=1800)
    wall = time.perf_counter() - t0
    if res.returncode != 0:
        raise RuntimeError('lwann failed:\n' + res.stderr[-3000:])
    rss = int(re.search(r'MAXRSS (\d+)', res.stdout).group(1)) / 1024.0
    return wall, rss, res.stdout + res.stderr


def read(path):
    with h5py.File(path, 'r') as h5:
        nkp = int(h5['.kmesh/nkp'][()])
        data = {key: (h5[key][()] if key in h5 else None)
                for key in ('energies', 'momentsDiagonal', 'momentsDiagonalBfield')}
        data['moments'] = (np.array([h5['kPoint/{:010}/moments'.format(ik)][()]
                                     for ik in range(1, nkp + 1)])
                           if 'kPoint/0000000001/moments' in h5 else None)
        data['momentsBfield'] = 'kPoint/0000000001/momentsBfield' in h5
    return data


def same(a, b, rtol=0.0):
    if a.shape != b.shape:
        return False
    if rtol == 0.0:
        return np.array_equal(a, b)
    return np.abs(a - b).max() <= rtol * max(np.abs(b).max(), 1e-300)


def rel_dev(a, b):
    """Max |a - b| / max |b| on the common components. lwann keeps the 3
    imaginary components (9 instead of 6) once any exceeds 1e-6 absolute,
    which centres rounded to the 6 decimals of .wout can trigger (KI-16);
    such extra components count as deviation."""
    n = min(a.shape[-1], b.shape[-1])
    extra = max(np.abs(a[..., n:]).max(initial=0.0), np.abs(b[..., n:]).max(initial=0.0))
    return max(np.abs(a[..., :n] - b[..., :n]).max(), extra) / np.abs(b).max()


def export(folder, model, nk):
    from structure.tb import TightBinding
    from structure.wannier_export import write_wannier90
    folder.mkdir()
    (folder / 'model.tbdata').write_text(model)
    tb = TightBinding(nkx=nk[0], nky=nk[1], nkz=nk[2], irreducible=False, kshift=False)
    tb.computeData(tbfile=str(folder / 'model.tbdata'), charge=CHARGE)
    write_wannier90(tb, str(folder / 'wann'))
    return tb


def random_model(norb, seed=1):
    """Random real hermitian model, P1 structure, orthorhombic cell."""
    rng = np.random.default_rng(seed)
    lines = ['begin hopping']
    for R in ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)):
        t = rng.normal(scale=0.3, size=(norb, norb))
        if R == (0, 0, 0):
            t = 0.5 * (t + t.T)
            t[np.diag_indices(norb)] = rng.uniform(-1.0, 1.0, norb)
        for a in range(norb):
            for b in range(norb):
                lines.append('{} {} {} {} {} {:.6f}'.format(*R, a + 1, b + 1, t[a, b]))
                if R != (0, 0, 0):   # hermitian partner (-R, b, a)
                    lines.append('{} {} {} {} {} {:.6f}'.format(-R[0], -R[1], -R[2], b + 1, a + 1, t[a, b]))
    lines.append('end hopping\n\nbegin atoms')
    pos = rng.uniform(0.0, 1.0, (norb, 3))
    lines += ['{} {:.5f} {:.5f} {:.5f}'.format(i + 1, *p) for i, p in enumerate(pos)]
    lines.append('end atoms\n\nbegin orbitals')
    lines += ['{} {:.5f} {:.5f} {:.5f}'.format(i + 1, *p) for i, p in enumerate(pos)]
    lines.append('end orbitals\n\nbegin real_lattice\n3.1 0 0\n0 3.7 0\n0 0 4.3\nend real_lattice\n')
    return '\n'.join(lines)


def test_modes(tmp):
    print('--bfield-intraonly / --intraonly against the default run')
    folder = tmp / 'kagome'
    export(folder, MODEL, NK)
    runs = {}
    for name, flags in (('default', []), ('bfield', ['--bfield-intraonly']), ('intra', ['--intraonly']),
                        ('nob', ['--no-bfield']), ('nobintra', ['--no-bfield', '--intraonly'])):
        lwann(folder, tmp / (name + '.hdf5'), flags)
        runs[name] = read(tmp / (name + '.hdf5'))
    d, b, i = runs['default'], runs['bfield'], runs['intra']
    check(d['moments'] is not None and d['momentsBfield'], 'default writes inter-band moments and momentsBfield')
    check(same(b['energies'], d['energies']) and same(b['momentsDiagonal'], d['momentsDiagonal']),
          'bfield-intraonly: energies and band-diagonal optical elements bitwise identical')
    check(b['moments'] is not None and same(b['moments'], d['moments']),
          'bfield-intraonly: inter-band optical elements of every k-point bitwise identical')
    check(same(b['momentsDiagonalBfield'], d['momentsDiagonalBfield'], rtol=1e-13),
          'bfield-intraonly: band-diagonal B-field elements equal')
    check(not b['momentsBfield'], 'bfield-intraonly: no per-k-point momentsBfield written')
    check(same(i['momentsDiagonal'], d['momentsDiagonal']) and
          same(i['momentsDiagonalBfield'], d['momentsDiagonalBfield'], rtol=1e-13),
          'intraonly: band-diagonal optical and B-field elements equal')
    check(i['moments'] is None and not i['momentsBfield'], 'intraonly: no per-k-point arrays written')
    n, ni = runs['nob'], runs['nobintra']
    check(same(n['energies'], d['energies']) and same(n['momentsDiagonal'], d['momentsDiagonal']) and
          n['moments'] is not None and same(n['moments'], d['moments']),
          'no-bfield: energies, band-diagonal and inter-band optical elements bitwise identical')
    check(n['momentsDiagonalBfield'] is None and not n['momentsBfield'], 'no-bfield: no B-field datasets written')
    check(same(ni['momentsDiagonal'], i['momentsDiagonal']) and ni['moments'] is None and
          ni['momentsDiagonalBfield'] is None and not ni['momentsBfield'],
          'no-bfield with intraonly: band-diagonal optical elements only')
    test_kernel(tmp)
    return folder


def test_kernel(tmp):
    """Zero-field kernel output for the default and the --no-bfield file."""
    exe = ROOT / 'bin' / 'linretrace'
    if not exe.is_file():
        print('  skip  kernel not built (bin/linretrace)')
        return
    config = """[General]
EnergyFile = {e}
OutputFile = {o}
RunMode = temp
BFieldMode = {b}
[TempMode]
[[Scattering]]
TMinimum = 50
TMaximum = 400
TPoints = 4
ScatteringCoefficients = 0.01
QuasiParticleCoefficients = 1.0
"""
    def kernel(name, energy, bfield):
        cfg = tmp / (name + '.cfg')
        cfg.write_text(config.format(e=tmp / energy, o=tmp / (name + '.out.hdf5'), b=bfield))
        res = subprocess.run([str(exe), str(cfg)], cwd=tmp, capture_output=True, text=True,
                             env=dict(os.environ, OMP_NUM_THREADS='1'), stdin=subprocess.DEVNULL, timeout=600)
        return res.stdout + res.stderr, tmp / (name + '.out.hdf5')
    _, out_d = kernel('kd', 'default.hdf5', 'F')
    _, out_n = kernel('kn', 'nob.hdf5', 'F')
    with h5py.File(out_d, 'r') as a, h5py.File(out_n, 'r') as b:
        keys = []
        a.visit(lambda k: keys.append(k) if isinstance(a[k], h5py.Dataset) else None)
        differ = [k for k in keys if k not in b or not np.array_equal(a[k][()], b[k][()])]
    check(len(keys) > 0 and not differ,
          'kernel, BFieldMode = F: {} output datasets bitwise identical for default and no-bfield file'.format(len(keys)))
    log, out_t = kernel('kt', 'nob.hdf5', 'T')
    check('Bfield optical elements required' in log and not out_t.exists(),
          'kernel, BFieldMode = T: no-bfield file refused')


def test_symmetrised(folder, tmp):
    print('symmetrising branch (refinement generator)')
    from structure.generators.lwann_gen import WannGenerator
    rng = np.random.default_rng(3)
    points = rng.uniform(0.0, 1.0, (40, 3))
    weights = np.full(40, 2.0 / 40)
    symop = np.eye(3)[None, :, :]          # identity only: star of one point
    out = {}
    for flag in (False, True, 'nob'):
        gen = WannGenerator(folder, charge=CHARGE, symop=symop, bfield_intraonly=(flag is True),
                            nobfield=(flag == 'nob'), dims=[True, True, True])
        path = tmp / 'sym_{}.hdf5'.format(flag)
        gen.generate(points, weights, str(path))
        out[flag] = read(path)
    check(same(out[True]['momentsDiagonalBfield'], out[False]['momentsDiagonalBfield'], rtol=1e-13) and
          same(out[True]['momentsDiagonal'], out[False]['momentsDiagonal']),
          'band-diagonal elements equal with and without bfield_intraonly')
    check(out[True]['moments'] is not None and same(out[True]['moments'], out[False]['moments']),
          'inter-band optical elements kept and equal')
    check(out[False]['momentsBfield'] and not out[True]['momentsBfield'],
          'per-k-point momentsBfield only without bfield_intraonly')
    n = out['nob']
    check(same(n['momentsDiagonal'], out[False]['momentsDiagonal']) and same(n['moments'], out[False]['moments'])
          and n['momentsDiagonalBfield'] is None and not n['momentsBfield'],
          'nobfield: optical elements equal, no B-field datasets')


def test_wout_centres(tmp):
    print('--wout-centres')
    shift = np.array([0.10, -0.05, 0.02])   # Angstrom, applied to function 2
    base = tmp / 'centres_base'
    tb = export(base, MODEL, NK)
    rvec = np.asarray(tb.rvec)
    frac = np.array(tb.orbitals, dtype=float)
    cart = frac @ rvec
    cart[1] += shift

    # .wout with the shifted centres in its Final State block
    text = (base / 'wann.wout').read_text() + ' Final State\n'
    for n, c in enumerate(cart):
        text += '  WF centre and spread {:4d}  ({:11.6f},{:11.6f},{:11.6f} ) {:15.8f}\n'.format(n + 1, *c, 1.0)
    text += '  Sum of centres and spreads ({:11.6f},{:11.6f},{:11.6f} ) {:15.8f}\n'.format(*cart.sum(0), 3.0)
    (base / 'wann.wout').write_text(text)

    # reference: the same shifted positions as projection centres in .nnkp
    ref = tmp / 'centres_ref'
    ref.mkdir()
    for f in ('wann_hr.dat', 'wann.wout'):
        (ref / f).write_text((base / f).read_text())
    lines = (base / 'wann.nnkp').read_text().split('\n')
    i0 = lines.index('begin projections') + 2
    shifted = cart @ np.linalg.inv(rvec)
    for n in range(3):
        old = lines[i0 + 2*n]
        lines[i0 + 2*n] = '{:10.5f} {:10.5f} {:10.5f} '.format(*shifted[n]) + old[33:]
    (ref / 'wann.nnkp').write_text('\n'.join(lines))

    _, _, log = lwann(base, tmp / 'wout.hdf5', ['--wout-centres'])
    lwann(base, tmp / 'proj.hdf5')
    lwann(ref, tmp / 'ref.hdf5')
    w, p, r = (read(tmp / n) for n in ('wout.hdf5', 'proj.hdf5', 'ref.hdf5'))
    dist = re.search(r'largest distance to its projection centre: ([\d.]+) Ang \(function (\d+)\)', log)
    check(dist is not None and abs(float(dist.group(1)) - np.linalg.norm(shift)) < 2e-4 and dist.group(2) == '2',
          'shift reported: {} Ang for function {} (expected {:.4f}, 2)'.format(
              dist.group(1) if dist else '?', dist.group(2) if dist else '?', np.linalg.norm(shift)))
    dev = rel_dev(w['moments'], r['moments'])
    check(dev < 1e-5, 'inter-band elements equal the shifted-projection reference (rel. dev. {:.1e})'.format(dev))
    check(rel_dev(w['moments'], p['moments']) > 1e-3,
          'inter-band elements differ from the projection-centre run (rel. dev. {:.1e})'.format(
              rel_dev(w['moments'], p['moments'])))
    check(rel_dev(w['momentsDiagonal'], p['momentsDiagonal']) < 1e-12,
          'band-diagonal elements unchanged')

    # no Final State block: warning, fall back to the projection centres
    nocentres = tmp / 'centres_none'
    nocentres.mkdir()
    for f in ('wann_hr.dat', 'wann.nnkp'):
        (nocentres / f).write_text((base / f).read_text())
    (nocentres / 'wann.wout').write_text('                 Length Unit = Ang\n')
    _, _, log = lwann(nocentres, tmp / 'none.hdf5', ['--wout-centres'])
    n = read(tmp / 'none.hdf5')
    check('keeping the projection centres' in log and same(n['moments'], p['moments']),
          'no centres in .wout: warning, projection centres kept')


def test_memory(tmp):
    print('memory and time, random 16-orbital model on a 16^3 mesh')
    folder = tmp / 'random16'
    export(folder, random_model(16), (2, 2, 2))
    stats = {}
    for name, flags in (('default', []), ('--bfield-intraonly', ['--bfield-intraonly']),
                        ('--no-bfield', ['--no-bfield']), ('--intraonly', ['--intraonly']),
                        ('--intraonly --no-bfield', ['--intraonly', '--no-bfield'])):
        wall, rss, _ = lwann(folder, tmp / 'mem.hdf5', ['--kmesh', '16', '16', '16'] + flags, charge=16.0)
        size = os.stat(tmp / 'mem.hdf5').st_size / 1e6
        stats[name] = (wall, rss, size)
        print('        {:24s} peak RSS {:7.0f} MB   wall {:6.1f} s   file {:7.1f} MB'.format(name, rss, wall, size))
    check(stats['--bfield-intraonly'][1] < 0.5 * stats['default'][1],
          '--bfield-intraonly needs less than half the memory of the default run')
    check(stats['--no-bfield'][1] < stats['--bfield-intraonly'][1] and
          stats['--no-bfield'][2] < stats['--bfield-intraonly'][2],
          '--no-bfield needs less memory and disk than --bfield-intraonly')


def main():
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        folder = test_modes(tmp)
        test_symmetrised(folder, tmp)
        test_wout_centres(tmp)
        test_memory(tmp)
    print()
    if FAILED:
        print('{} check(s) failed.'.format(len(FAILED)))
        return 1
    print('All tests passed.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
