"""
tests/test_fullscattering.py
============================
Tests for ``scattering/fullscattering.py`` and ``lscat_template``.

A small tight-binding energy file is generated with ``ltb`` and used to
check:

1. ``defineTemperatureList``: an arbitrary, strictly increasing axis is
   written verbatim (tempAxis, betaAxis, Tmin, Tmax, nT, muAxis), and the
   scattering array follows its order step by step.
2. ``defineTemperatureList`` rejects empty, multi-dimensional, non-finite,
   non-positive, unsorted and repeated temperatures.
3. ``defineTemperatures`` output is unchanged (bitwise) by the switch to
   ``structure.units.kB_eV``.
4. ``defineChemicalPotentials``: the logarithmic grid spans the shifted
   endpoints, reproducing the kernel's own MuMode grid (main.F90).
5. ``createOutput(overwrite=...)``: True overwrites, False keeps, None asks.
6. A temperature-independent array is written once and hard-linked.
7. ``lscat_template`` runs end to end once its path and file name are set.
8. ``lscat`` writes a template identical to the shipped ``lscat_template``,
   writes nothing on ``--help`` and never overwrites without ``--force``.

Run from the linretrace package root::

    python testsuite/tests/test_fullscattering.py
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

from scattering.fullscattering import FullScattering  # noqa: E402

KB_LITERAL = 8.61733034e-5   # value hard-coded before the switch to units.kB_eV
FAILED = []


def check(cond, msg):
    print(('  ok    ' if cond else '  FAIL  ') + msg)
    if not cond:
        FAILED.append(msg)


def make_energy_file(workdir):
    """4x4x4 single-band cubic model from the shipped template."""
    out = os.path.join(workdir, 'energy.hdf5')
    subprocess.run([sys.executable, str(ROOT / 'ltb'), 'run',
                    str(ROOT / 'templates' / 'cubic.tbdata'), '4', '4', '4', '1.0',
                    '-o', out], check=True, capture_output=True,
                   env=dict(os.environ, PYTHONPATH=str(ROOT)))
    return out


def test_temperature_list(efile, workdir):
    print('defineTemperatureList: arbitrary axis written verbatim')
    scat = FullScattering(efile)
    spins, nkp, nbands = scat.getDependencies()
    temps = np.array([10.0, 25.0, 77.0, 150.0, 300.0])
    returned = scat.defineTemperatureList(list(temps))
    gamma = np.empty((temps.size, spins, nkp, nbands))
    for it, t in enumerate(temps):
        gamma[it] = 1e-4 * t                  # distinct value per step
    scat.defineScatteringRates(gamma)
    out = os.path.join(workdir, 'scat_list.hdf5')
    scat.createOutput(out, overwrite=True)

    check(np.array_equal(returned, temps), 'returned axis equals input')
    with h5py.File(out, 'r') as h5:
        q = h5['.quantities']
        check(np.array_equal(q['tempAxis'][()], temps), 'tempAxis written verbatim')
        check(np.allclose(q['betaAxis'][()], 1.0/(KB_LITERAL*temps), rtol=1e-15, atol=0),
              'betaAxis = 1/(kB T)')
        check(q['Tmin'][()] == 10.0 and q['Tmax'][()] == 300.0, 'Tmin / Tmax from the list ends')
        check(q['nT'][()] == temps.size, 'nT = length of the list')
        check(bool(q['tempmode'][()]) and not bool(q['mumode'][()]), 'temperature mode set')
        check(np.allclose(q['muAxis'][()], scat.mudft), 'muAxis = DFT chemical potential')
        ok = all(np.allclose(h5['step/{:06}/scatrate'.format(it+1)][()], 1e-4*t)
                 for it, t in enumerate(temps))
        check(ok, 'step i holds the scattering rates of temps[i-1]')


def test_temperature_list_rejections(efile):
    print('defineTemperatureList: invalid input rejected')
    bad = {'empty': [], 'two-dimensional': [[10., 20.]], 'nan': [10., np.nan],
           'infinite': [10., np.inf], 'zero': [0., 10.], 'negative': [-5., 10.],
           'descending': [300., 10.], 'repeated': [10., 10., 20.]}
    for name, value in bad.items():
        scat = FullScattering(efile)
        try:
            scat.defineTemperatureList(value)
            check(False, name + ' accepted')
        except ValueError:
            check(True, name + ' rejected')


def test_define_temperatures_unchanged(efile):
    print('defineTemperatures: unchanged by the kB refactoring')
    for tlog in (False, True):
        scat = FullScattering(efile)
        temps = scat.defineTemperatures(tmin=10, tmax=300, nt=7, tlog=tlog)
        ref_t = (np.logspace(1, np.log10(300), 7) if tlog else np.linspace(10, 300, 7))
        check(np.array_equal(temps, ref_t) and
              np.array_equal(scat.betas, 1.0/(ref_t*KB_LITERAL)),
              'tlog={} bitwise identical'.format(tlog))


def test_chemical_potentials(efile):
    print('defineChemicalPotentials: grids match the kernel')
    scat = FullScattering(efile)
    mudft = scat.mudft
    mus = scat.defineChemicalPotentials(temp=300, mumin=-0.2, mumax=0.2, nmu=5)
    check(np.allclose(mus, mudft + np.linspace(-0.2, 0.2, 5)), 'linear, relative')

    # kernel (main.F90): shift, then QMM(i) = MuMin * dMu**(i-1),
    #                    dMu = (MuMax/MuMin)**(1/(n-1))
    # the half-filled test model has mudft = 0, which would hide a missing
    # shift; force a non-zero DFT chemical potential
    for muabs, lo, hi in ((False, 0.1, 1.0), (True, 1.0, 10.0)):
        scat = FullScattering(efile)
        scat.mudft = 0.3
        mus = scat.defineChemicalPotentials(temp=300, mumin=lo, mumax=hi, nmu=5,
                                            mlog=True, muabs=muabs)
        shift = 0.0 if muabs else 0.3
        a, b = lo + shift, hi + shift
        kernel = a * ((b/a)**(1.0/4))**np.arange(5)
        check(np.allclose(mus, kernel, rtol=1e-12),
              'logarithmic, muabs={} reproduces the kernel grid'.format(muabs))


def test_chemical_potential_list(efile, workdir):
    print('defineChemicalPotentialList: mu per temperature, muExplicit flag')
    import h5py
    temps = [10.0, 100.0, 300.0]
    scat = FullScattering(efile)
    try:
        scat.defineChemicalPotentialList([0.1, 0.2, 0.3])
        check(False, 'refused before a temperature axis exists')
    except ValueError:
        check(True, 'refused before a temperature axis exists')
    scat.defineTemperatureList(temps)
    for name, bad in (('wrong length', [0.1, 0.2]), ('non-finite', [0.1, np.nan, 0.3])):
        try:
            scat.defineChemicalPotentialList(bad)
            check(False, name + ' accepted')
        except ValueError:
            check(True, name + ' rejected')
    gam = np.full((3, scat.spins, 1, 1), 1e-3)

    def written(mus):
        scat.defineTemperatureList(temps)
        if mus is not None:
            scat.defineChemicalPotentialList(mus)
        scat.defineScatteringRates(gam)
        out = os.path.join(workdir, 'mulist.hdf5')
        scat.createOutput(out, overwrite=True)
        with h5py.File(out, 'r') as h5:
            return h5['.quantities/muAxis'][()], bool(h5['.quantities/muExplicit'][()])

    mus, explicit = written(None)
    check(np.all(mus == scat.mudft) and not explicit, 'default: energy-file mu, muExplicit = False')
    mus, explicit = written([0.1, 0.2, 0.3])
    check(np.array_equal(mus, [0.1, 0.2, 0.3]) and explicit, 'list written verbatim, muExplicit = True')
    mus, explicit = written(0.25)
    check(np.all(mus == 0.25) and explicit, 'scalar applies to all temperatures')
    scat.defineTemperatureList(temps)
    check(not scat.muexplicit, 'a new temperature axis resets the chemical potential')


def test_overwrite(efile, workdir):
    print('createOutput: overwrite switch')
    out = os.path.join(workdir, 'scat_overwrite.hdf5')

    def write(value, overwrite, answer=None):
        scat = FullScattering(efile)
        spins, nkp, nbands = scat.getDependencies()
        scat.defineTemperatures(tmin=10, tmax=20, nt=2)
        scat.defineScatteringRates(np.full((2, spins, nkp, nbands), value))
        if answer is not None:
            scat.inputmethod = lambda prompt: answer
        scat.createOutput(out, overwrite=overwrite)

    def stored():
        with h5py.File(out, 'r') as h5:
            return float(h5['step/000001/scatrate'][0, 0])

    write(1e-3, True)
    check(stored() == 1e-3, 'new file written')
    write(2e-3, True)
    check(stored() == 2e-3, 'overwrite=True replaces the file')
    write(3e-3, False)
    check(stored() == 2e-3, 'overwrite=False keeps the file')
    write(4e-3, None, answer='n')
    check(stored() == 2e-3, 'overwrite=None + answer "n" keeps the file')
    write(5e-3, None, answer='y')
    check(stored() == 5e-3, 'overwrite=None + answer "y" replaces the file')


def test_independence_hardlink(efile, workdir):
    print('createOutput: temperature-independent data written once')
    scat = FullScattering(efile)
    spins, nkp, nbands = scat.getDependencies()
    scat.defineTemperatureList([10., 20., 30.])
    scat.defineScatteringRates(np.full((3, spins, nkp, nbands), 1e-3))
    out = os.path.join(workdir, 'scat_const.hdf5')
    scat.createOutput(out, overwrite=True)
    with h5py.File(out, 'r') as h5:
        same = h5['step/000003'].id == h5['step/000001'].id
    check(same, 'steps 2..n are hard links to step 1')


def test_template(efile, workdir):
    print('lscat_template: runs end to end')
    text = (ROOT / 'lscat_template').read_text()
    text = text.replace("'/home/user/linretrace'", repr(str(ROOT)))
    text = text.replace("'tb-60-60-60-irr.hdf5'", repr(efile))
    script = os.path.join(workdir, 'lscat_run.py')
    Path(script).write_text(text)
    res = subprocess.run([sys.executable, '-I', script], cwd=workdir,
                         capture_output=True, text=True, stdin=subprocess.DEVNULL)
    check(res.returncode == 0, 'exit code 0' + ('' if res.returncode == 0
                                               else ': ' + res.stderr.strip().splitlines()[-1]))
    check(os.path.isfile(os.path.join(workdir, 'scattering_file.hdf5')),
          'scattering_file.hdf5 created')


def test_lscat(workdir):
    print('lscat: writes the shipped template, never silently overwrites')
    env = dict(os.environ, PYTHONPATH=str(ROOT))
    shipped = (ROOT / 'lscat_template').read_text()
    target = os.path.join(workdir, 'lscat_template')

    def run(*args):
        return subprocess.run([sys.executable, str(ROOT / 'lscat')] + list(args),
                              cwd=workdir, env=env, capture_output=True, text=True,
                              stdin=subprocess.DEVNULL)

    res = run('--help')
    check(res.returncode == 0 and not os.path.exists(target), '--help writes nothing')
    res = run()
    check(res.returncode == 0 and Path(target).read_text() == shipped,
          'generated template identical to the shipped lscat_template')
    Path(target).write_text('user edits\n')
    res = run()
    check(res.returncode != 0 and Path(target).read_text() == 'user edits\n',
          'existing template is not overwritten without --force')
    res = run('--force')
    check(res.returncode == 0 and Path(target).read_text() == shipped,
          '--force overwrites')


def main():
    with tempfile.TemporaryDirectory() as workdir:
        efile = make_energy_file(workdir)
        test_temperature_list(efile, workdir)
        test_temperature_list_rejections(efile)
        test_define_temperatures_unchanged(efile)
        test_chemical_potentials(efile)
        test_chemical_potential_list(efile, workdir)
        test_overwrite(efile, workdir)
        test_independence_hardlink(efile, workdir)
        test_template(efile, workdir)
    with tempfile.TemporaryDirectory() as workdir:
        test_lscat(workdir)
    print()
    if FAILED:
        print('{} check(s) failed.'.format(len(FAILED)))
        return 1
    print('All tests passed.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
