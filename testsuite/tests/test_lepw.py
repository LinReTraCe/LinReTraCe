"""
tests/test_lepw.py
==================
``lepw``: EPW electron self-energies -> LinReTraCe scattering file.

A three-orbital Wannier model (``test_lwann_units.py``) gives the energy file.
EPW output is imitated in its exact text formats (``linewidth.elself.<T>K``
and the main output at ``iverbosity = 1``) with known rates and weights,
energies relative to a Fermi energy and a Fermi window that leaves some
states and k-points outside. Checks:

1. ``lepw kpoints`` writes the k-points of the energy file, in order, in the
   ``<nk> crystal`` format of an EPW ``filkf`` list, weights summing to 1.
2. ``lepw convert``: temperatures sorted; Gamma = |Im Sigma| / 1000 inside
   the window; outside (by energy, by band or by missing line) the largest
   Gamma of that temperature, times ``--filler-scale``; the floor; Z from the
   output with ``--z``, 1 otherwise.
3. Refusals: energies shifted by a wrong Fermi energy, k-points in another
   order, Z > 1 (accepted with ``--z-clip``), a temperature without a block in
   the output, an existing output file without ``--force``.
4. If the kernel is built (``bin/linretrace``): a constant rate written
   through ``lepw`` gives output identical to the same constant given in the
   configuration file.

Run from the linretrace package root::

    python testsuite/tests/test_lepw.py
"""

from __future__ import annotations

import importlib.util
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

_spec = importlib.util.spec_from_file_location(
    'test_lwann_bfield', Path(__file__).resolve().parent / 'test_lwann_bfield.py')
_bfield = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_bfield)

FAILED = []
EF = 0.37          # Fermi energy of the imitated EPW run [eV]
FSTHICK = 0.9      # Fermi window [eV]
BANDS = (2, 3)     # band range EPW prints (1-based): band 1 never appears
TEMPS = (300.0, 50.0, 125.5)


def check(cond, msg):
    print(('  ok    ' if cond else '  FAIL  ') + msg)
    if not cond:
        FAILED.append(msg)


def run(args, cwd):
    res = subprocess.run([sys.executable, str(ROOT / 'lepw')] + [str(a) for a in args], cwd=cwd,
                         env=dict(os.environ, PYTHONPATH=str(ROOT)), capture_output=True, text=True,
                         stdin=subprocess.DEVNULL, timeout=600)
    return res.returncode, res.stdout + res.stderr


def fake_epw(folder, energies, kgrid, kperm=None, zmax=0.98, eshift=0.0, skip_k=()):
    """EPW-format output with known Im Sigma [meV] and Z per (T, k, band)."""
    rng = np.random.default_rng(7)
    nk, nb = energies.shape
    folder.mkdir(exist_ok=True)
    truth = {}
    order = np.arange(nk) if kperm is None else kperm
    lines = ['     Fermi energy coarse grid =   9.999999 eV',
             '     Fermi energy is read from the input file: Ef = {:12.6f} eV'.format(EF),
             '     Fermi Surface thickness = {:10.6f} eV'.format(FSTHICK)]
    for temp in TEMPS:
        im = rng.uniform(5.0, 60.0, (nk, nb)) * (temp / 300.0)
        re = rng.uniform(-30.0, 30.0, (nk, nb))
        zq = rng.uniform(0.6, zmax, (nk, nb))
        truth[temp] = (im, zq)
        lw = ['# Electron linewidth = 2*Im(Sigma) (meV)',
              '#      ik       ibnd                 E(ibnd)      Im(Sigma)(meV)']
        lines += ['', '     Temperature: {:8.3f}K'.format(temp),
                  '     WARNING: only the eigenstates within the Fermi window are meaningful', '']
        for ik in range(1, nk + 1):
            k = order[ik - 1]
            if k in skip_k:
                continue
            e = energies[k] - EF + eshift
            inwin = np.any(np.abs(e[BANDS[0]-1:BANDS[1]]) <= FSTHICK)
            lines.append('     ik = {:7d} coord.: {:12.7f}{:12.7f}{:12.7f}'.format(ik, *kgrid[k]))
            lines.append('     ' + '-' * 67)
            for b in range(BANDS[0], BANDS[1] + 1):
                val = im[k, b-1] if inwin else 0.0
                lw.append('{:9d}{:11d}{:24.14E}{:24.14E}'.format(ik, b, e[b-1], val))
                lines.append('     E({:4d} )={:9.4f} eV   Re[Sigma]={:15.6f} meV Im[Sigma]={:15.6f} meV'
                             '     Z={:15.6f} lam={:15.6f}'.format(b, e[b-1], re[k, b-1], val,
                                                                    zq[k, b-1], 1/zq[k, b-1] - 1))
            lines.append('     ' + '-' * 67)
        (folder / 'linewidth.elself.{:.3f}K'.format(temp)).write_text('\n'.join(lw) + '\n')
    (folder / 'epw.out').write_text('\n'.join(lines) + '\n')
    return truth


def expected(energies, truth, temp, scale=1.0, floor=1e-6, usez=False, skip_k=()):
    im, zq = truth[temp]
    e = energies - EF
    inside = np.zeros_like(e, dtype=bool)
    inside[:, BANDS[0]-1:BANDS[1]] = np.abs(e[:, BANDS[0]-1:BANDS[1]]) <= FSTHICK
    inside[list(skip_k), :] = False
    gin = im * 1e-3
    gamma = np.where(inside, gin, scale * gin[inside].max())
    z = np.where(inside, zq, 1.0) if usez else np.ones_like(gamma)
    return np.maximum(gamma, floor), z, inside


def read_scat(path):
    with h5py.File(path, 'r') as h5:
        temps = h5['.quantities/tempAxis'][()]
        g = [h5['step/{:06d}/scatrate'.format(i + 1)][()] for i in range(len(temps))]
        z = [h5['step/{:06d}/qpweight'.format(i + 1)][()] for i in range(len(temps))]
    return temps, g, z


def main():
    from scattering.fullscattering import FullScattering
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        folder = tmp / 'model'
        _bfield.export(folder, _bfield.MODEL, _bfield.NK)
        _bfield.lwann(folder, tmp / 'energy.hdf5', ['--no-bfield'])
        fs = FullScattering(str(tmp / 'energy.hdf5'))
        energies, kgrid = fs.getEnergies()[0], fs.getMomentumGrid()

        print('lepw kpoints')
        rc, log = run(['kpoints', tmp / 'energy.hdf5', '-o', tmp / 'kfine.dat'], tmp)
        lines = (tmp / 'kfine.dat').read_text().splitlines()
        body = np.loadtxt(tmp / 'kfine.dat', skiprows=1)
        check(rc == 0 and lines[0].split() == [str(len(kgrid)), 'crystal'] and
              np.allclose(body[:, :3], kgrid, atol=1e-12) and abs(body[:, 3].sum() - 1) < 1e-12,
              '{} k-points in energy-file order, "<nk> crystal" header, weights sum to 1'.format(len(kgrid)))

        print('lepw convert')
        skip = (3,)
        truth = fake_epw(tmp / 'epw', energies, kgrid, skip_k=skip)
        lwfiles = sorted(str(p) for p in (tmp / 'epw').glob('linewidth.elself.*K'))
        base = ['convert', tmp / 'energy.hdf5', '--linewidth'] + lwfiles + ['--epw-out', tmp / 'epw' / 'epw.out']
        rc, log = run(base + ['-o', tmp / 's.hdf5'], tmp)
        temps, g, z = read_scat(tmp / 's.hdf5')
        ok = rc == 0 and np.array_equal(temps, sorted(TEMPS))
        ninside = []
        for it, temp in enumerate(temps):
            ge, ze, inside = expected(energies, truth, temp, skip_k=skip)
            ninside.append(int(inside.sum()))
            ok = ok and np.allclose(g[it], ge, rtol=1e-13, atol=0) and np.all(z[it] == 1.0)
        check(ok and 0 < min(ninside) and max(ninside) < energies.size,
              'Gamma inside/outside the window, temperatures sorted ({} of {} states inside)'.format(
                  ninside[0], energies.size))

        rc, log = run(base + ['-o', tmp / 's2.hdf5', '--filler-scale', '2', '--z', '--floor', '0.02'], tmp)
        _, g2, z2 = read_scat(tmp / 's2.hdf5')
        ok = rc == 0
        for it, temp in enumerate(sorted(TEMPS)):
            ge, ze, _ = expected(energies, truth, temp, scale=2.0, floor=0.02, usez=True, skip_k=skip)
            ok = ok and np.allclose(g2[it], ge, rtol=1e-13, atol=0) and np.allclose(z2[it], ze, rtol=1e-6, atol=0)
        check(ok, '--filler-scale 2, --floor, --z (Z inside the window, 1 outside)')

        print('refusals')
        rc, log = run(base + ['-o', tmp / 's.hdf5'], tmp)
        check(rc != 0 and 'exists' in log, 'existing output without --force')
        rc, log = run(base + ['-o', tmp / 'e.hdf5', '--efermi', str(EF + 0.01)], tmp)
        check(rc != 0 and 'differs from the energy file' in log, 'wrong Fermi energy: energy check fails')
        fake_epw(tmp / 'perm', energies, kgrid, kperm=np.roll(np.arange(len(kgrid)), 1))
        rc, log = run(['convert', tmp / 'energy.hdf5', '--linewidth', str(tmp / 'perm' / 'linewidth.elself.*K'),
                       '--epw-out', tmp / 'perm' / 'epw.out', '-o', tmp / 'p.hdf5'], tmp)
        check(rc != 0 and 'k-points differ' in log, 'k-points in another order: coordinate check fails')
        fake_epw(tmp / 'zbig', energies, kgrid, zmax=1.4)
        zbase = ['convert', tmp / 'energy.hdf5', '--linewidth', str(tmp / 'zbig' / 'linewidth.elself.*K'),
                 '--epw-out', tmp / 'zbig' / 'epw.out', '--z']
        rc, log = run(zbase + ['-o', tmp / 'z.hdf5'], tmp)
        check(rc != 0 and 'Z > 1' in log, 'Z > 1 refused')
        rc, log = run(zbase + ['--z-clip', '-o', tmp / 'z.hdf5'], tmp)
        _, _, zc = read_scat(tmp / 'z.hdf5')
        check(rc == 0 and max(x.max() for x in zc) == 1.0 and 'set to 1' in log, '--z-clip caps Z at 1')
        out = (tmp / 'epw' / 'epw.out').read_text().replace('Temperature:  125.500K', 'Temperature:  999.000K')
        (tmp / 'epw' / 'epw_bad.out').write_text(out)
        rc, log = run(['convert', tmp / 'energy.hdf5', '--linewidth'] + lwfiles +
                      ['--epw-out', tmp / 'epw' / 'epw_bad.out', '-o', tmp / 'b.hdf5'], tmp)
        check(rc != 0 and 'no block' in log, 'temperature without a block in the EPW output refused')

        test_kernel(tmp, energies, kgrid)
    print()
    if FAILED:
        print('{} check(s) failed.'.format(len(FAILED)))
        return 1
    print('All tests passed.')
    return 0


def test_kernel(tmp, energies, kgrid):
    exe = ROOT / 'bin' / 'linretrace'
    if not exe.is_file():
        print('  skip  kernel not built (bin/linretrace)')
        return
    gconst = 0.0123
    folder = tmp / 'const'
    folder.mkdir()
    lw = ['# Electron linewidth = 2*Im(Sigma) (meV)',
          '#      ik       ibnd                 E(ibnd)      Im(Sigma)(meV)']
    lw += ['{:9d}{:11d}{:24.14E}{:24.14E}'.format(ik + 1, b + 1, energies[ik, b] - EF, gconst * 1e3)
           for ik in range(len(kgrid)) for b in range(energies.shape[1])]
    for temp in (100.0, 200.0, 300.0):
        (folder / 'linewidth.elself.{:.3f}K'.format(temp)).write_text('\n'.join(lw) + '\n')
    rc, log = run(['convert', tmp / 'energy.hdf5', '--linewidth', str(folder / 'linewidth.elself.*K'),
                   '--efermi', str(EF), '--fsthick', '100', '-o', tmp / 'const.hdf5'], tmp)
    common = '[General]\nEnergyFile = {e}\nOutputFile = {o}\nRunMode = temp\nBFieldMode = F\n[TempMode]\n[[Scattering]]\n'
    (tmp / 'a.cfg').write_text(common.format(e=tmp / 'energy.hdf5', o=tmp / 'a.out.hdf5') +
                               'ScatteringFile = {}\n'.format(tmp / 'const.hdf5'))
    (tmp / 'b.cfg').write_text(common.format(e=tmp / 'energy.hdf5', o=tmp / 'b.out.hdf5') +
                               'TMinimum = 100\nTMaximum = 300\nTPoints = 3\n'
                               'ScatteringCoefficients = {}\nQuasiParticleCoefficients = 1.0\n'.format(gconst))
    for name in ('a', 'b'):
        subprocess.run([str(exe), str(tmp / (name + '.cfg'))], cwd=tmp, capture_output=True,
                       env=dict(os.environ, OMP_NUM_THREADS='1'), stdin=subprocess.DEVNULL, timeout=600)
    if not ((tmp / 'a.out.hdf5').exists() and (tmp / 'b.out.hdf5').exists()):
        check(False, 'kernel runs with a lepw scattering file and with a constant rate')
        return
    with h5py.File(tmp / 'a.out.hdf5', 'r') as a, h5py.File(tmp / 'b.out.hdf5', 'r') as b:
        keys = []
        a.visit(lambda k: keys.append(k) if isinstance(a[k], h5py.Dataset) and '/L' in '/' + k else None)
        worst = max(np.abs(a[k][()] - b[k][()]).max() / max(np.abs(b[k][()]).max(), 1e-300) for k in keys)
    check(rc == 0 and len(keys) > 0 and worst < 1e-10,
          'kernel: constant rate via lepw equals the same constant from the configuration '
          '({} datasets, max rel. deviation {:.1e})'.format(len(keys), worst))


if __name__ == '__main__':
    sys.exit(main())
