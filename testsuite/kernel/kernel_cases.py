#!/usr/bin/env python3
"""Input generation and case catalogue for the Fortran kernel tests.

Two tight-binding models (testsuite/kernel/models):
  metal          one band, simple cubic, particle-hole asymmetric, irreducible 12^3 mesh
  semiconductor  two bands, gap about 0.23 eV, reducible 10^3 mesh, interband elements

Every case is one LinReTraCe config. Cases are tagged by model, temperature
regime and the scattering mode they exercise. 'expect' is either
  'identical'          output must not change between two kernel versions
  'changes-by-design'  semantics are being changed on purpose; reported, not failed
"""

from __future__ import annotations

import os
import shlex
import subprocess
import sys
from pathlib import Path

import numpy as np
import h5py

ROOT = Path(__file__).resolve().parents[2]
MODELS = Path(__file__).resolve().parent / 'models'
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scattering.fullscattering import FullScattering  # noqa: E402
from structure.units import kB_eV  # noqa: E402

METAL_T = [30.0, 150.0, 400.0]          # scattering-file temperatures, metal
SEMI_T = [200.0, 450.0, 900.0]           # scattering-file temperatures, semiconductor
METAL_MU = [-0.09, -0.10, -0.12]         # explicit mu(T) on METAL_T [eV, absolute]
TEXT_T = [10.0, 60.0, 300.0, 800.0]      # ScatteringText temperatures
EQUIV_T = [100.0, 200.0, 300.0, 400.0]   # exactly the polynomial grid TMinimum=100 TMaximum=400 TPoints=4


# ---------------------------------------------------------------- inputs

def _ltb(model, mesh, filling, out, extra=()):
    cmd = [sys.executable, '-I', str(ROOT / 'ltb'), 'run', str(MODELS / model),
           *map(str, mesh), str(filling), '-o', str(out), *extra]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def _scattering_file(energyfile, temps, out, gap_shift, mus=None):
    """k- and band-dependent Gamma, Z and band shift on an explicit T list; optional mu(T)."""
    fs = FullScattering(str(energyfile))
    fs.defineTemperatureList(temps)
    if mus is not None:
        fs.defineChemicalPotentialList(mus)
    ns, nk, nb = fs.getDependencies()
    e = fs.getEnergies() - fs.mudft                       # [spin, k, band]
    t = np.asarray(temps)[:, None, None, None]
    gam = 2e-3 + 4e-2 * e[None] ** 2 + 2e-5 * t           # eV
    gam = np.ascontiguousarray(np.broadcast_to(gam, (len(temps), ns, nk, nb)), dtype=np.float64)
    zqp = 0.95 - 0.25 * np.tanh(np.abs(e[None]) / 0.3) - 1e-4 * t
    zqp = np.ascontiguousarray(np.broadcast_to(zqp, gam.shape), dtype=np.float64)
    shift = 5e-3 * np.cos(7.0 * e[None]) + np.zeros_like(t)
    if gap_shift:                                          # T-dependent gap change
        shift = shift + np.where(e[None] > 0.0, -4e-5 * t, 0.0)
    shift = np.ascontiguousarray(np.broadcast_to(shift, gam.shape), dtype=np.float64)
    fs.defineScatteringRates(gam, qpweight=zqp, bandshift=shift)
    fs.createOutput(str(out), overwrite=True)


def _scattering_file_constant(energyfile, temps, gamma, z, out):
    """Band- and k-independent rates: equivalent to the polynomial / text modes."""
    fs = FullScattering(str(energyfile))
    fs.defineTemperatureList(temps)
    ns = fs.getDependencies()[0]
    shape = (len(temps), ns, 1, 1)
    fs.defineScatteringRates(np.full(shape, gamma), qpweight=np.full(shape, z))
    fs.createOutput(str(out), overwrite=True)


def _spin_split_copy(src, dst, split=0.03):
    """Spin-polarised copy of a one-spin file: rigid exchange splitting +-split [eV]."""
    import shutil
    shutil.copy(src, dst)
    with h5py.File(dst, 'r+') as f:
        e = f['energies'][()]
        f['up/energies'] = e - split
        f['dn/energies'] = e + split
        del f['energies']
        for name in ('momentsDiagonal', 'momentsDiagonalBfield'):
            if name in f:
                f['up/' + name] = f[name][()]
                f['dn/' + name] = f[name][()]
                del f[name]
        gapped = bool(f['.bands/bandgap/gapped'][()])
        if gapped:
            raise ValueError('spin split copy implemented for metals only')
        f['.bands/bandgap/up/gapped'] = False
        f['.bands/bandgap/dn/gapped'] = False
        f['.bands/ispin'][...] = 2
        f['.kmesh/weightsum'][...] = 1
        f['.kmesh/weights'][...] = f['.kmesh/weights'][()] / 2.0


def _custom_mesh_copy(src, dst):
    """Same k-points and weights, flagged as a custom (refined-style) mesh: nkx=nky=nkz=1."""
    import shutil
    shutil.copy(src, dst)
    with h5py.File(dst, 'r+') as f:
        for d in ('nkx', 'nky', 'nkz'):
            f['.kmesh/' + d][...] = 1
        f['.kmesh/irreducible'][...] = False


def _perturbed_weights_copy(src, dst, rel=1e-6):
    """Regular grid whose file weights deviate from multiplicity/nk (relative rel), sum kept."""
    import shutil
    shutil.copy(src, dst)
    with h5py.File(dst, 'r+') as f:
        wts = f['.kmesh/weights'][()]
        r = np.random.default_rng(1).uniform(-1.0, 1.0, wts.size)
        new = wts * (1.0 + rel * r)
        f['.kmesh/weights'][...] = new * (wts.sum() / new.sum())


def intrinsic_mu(energyfile, temperature, nval):
    """Charge-neutral mu of an undoped gapped band structure at temperature [K], Fermi statistics.

    Solves log n(mu) = log p(mu) with log-sum-exp, free of the cancellation
    that limits a direct charge count. nval: number of valence bands.
    """
    with h5py.File(energyfile, 'r') as f:
        e = f['energies'][()]
        wts = f['.kmesh/weights'][()]
    beta = 1.0 / (kB_eV * temperature)
    ec, ev = e[:, nval:], e[:, :nval]
    lw = np.log(wts)[:, None]

    def g(mu):  # log n - log p  (Boltzmann tails are exact enough deep in the gap)
        ln = np.logaddexp.reduce((lw - beta * (ec - mu) - np.log1p(np.exp(-beta * (ec - mu)))).ravel())
        lp = np.logaddexp.reduce((lw - beta * (mu - ev) - np.log1p(np.exp(-beta * (mu - ev)))).ravel())
        return ln - lp

    lo, hi = ev.max(), ec.min()
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if g(mid) < 0 else (lo, mid)
    return 0.5 * (lo + hi)


def build_inputs(workdir):
    """Create all energy, scattering and text inputs in workdir. Idempotent."""
    w = Path(workdir)
    w.mkdir(parents=True, exist_ok=True)
    if not (w / 'metal.hdf5').exists():
        _ltb('metal.tbdata', (12, 12, 12), 0.8, w / 'metal.hdf5')
    if not (w / 'metal24.hdf5').exists():
        _ltb('metal.tbdata', (24, 24, 24), 0.8, w / 'metal24.hdf5')
    if not (w / 'semi.hdf5').exists():
        _ltb('semiconductor.tbdata', (10, 10, 10), 2.0, w / 'semi.hdf5', extra=('--red',))
    if not (w / 'metal_scat.hdf5').exists():
        _scattering_file(w / 'metal.hdf5', METAL_T, w / 'metal_scat.hdf5', gap_shift=False)
    if not (w / 'metal_scat_mu.hdf5').exists():
        _scattering_file(w / 'metal.hdf5', METAL_T, w / 'metal_scat_mu.hdf5', gap_shift=False, mus=METAL_MU)
    if not (w / 'metal_mu.txt').exists():
        (w / 'metal_mu.txt').write_text(''.join(f'{t!r} {m!r}\n' for t, m in zip(METAL_T, METAL_MU)))
    if not (w / 'semi_scat.hdf5').exists():
        _scattering_file(w / 'semi.hdf5', SEMI_T, w / 'semi_scat.hdf5', gap_shift=True)
    for name, ef in (('metal', 'metal.hdf5'), ('semi', 'semi.hdf5')):
        f = w / f'{name}_scat_const.hdf5'
        if not f.exists():
            _scattering_file_constant(w / ef, EQUIV_T, 4e-3, 0.8, f)
    if not (w / 'metal_spin.hdf5').exists():
        _spin_split_copy(w / 'metal.hdf5', w / 'metal_spin.hdf5')
    if not (w / 'semi_custom.hdf5').exists():
        _custom_mesh_copy(w / 'semi.hdf5', w / 'semi_custom.hdf5')
    if not (w / 'semi_wperturbed.hdf5').exists():
        _perturbed_weights_copy(w / 'semi.hdf5', w / 'semi_wperturbed.hdf5')
    txt = w / 'scat_const.txt'
    if not txt.exists():
        txt.write_text(''.join(f'{t:.1f} 4e-3 0.8\n' for t in EQUIV_T))
    txt = w / 'scat_var.txt'
    if not txt.exists():
        txt.write_text(''.join(f'{t:.1f} {1e-3 + 1e-5 * t:.6e} {0.9 - 1e-4 * t:.6f}\n' for t in TEXT_T))
    return w


# ---------------------------------------------------------------- cases

def _general(efile, mode, fermi=True, bfield=False, extra=''):
    return (f"[General]\nRunMode = {mode}\nEnergyFile = {efile}\nOutputFile = OUT\n"
            f"BFieldMode = {'T' if bfield else 'F'}\nFermiOccupation = {'T' if fermi else 'F'}\n"
            f"{extra}\n")


def _temp(scat, head=''):
    return f"[TempMode]\n{head}[[Scattering]]\n{scat}\n"


def _poly(tmin, tmax, n, gam, z, log=False, extra=''):
    return (f"TMinimum = {tmin}\nTMaximum = {tmax}\nTPoints = {n}\nTLogarithmic = {'T' if log else 'F'}\n"
            f"ScatteringCoefficients = {gam}\nQuasiParticleCoefficients = {z}\n{extra}")


def cases():
    """Return the case catalogue: list of dicts (name, config, tags, expect)."""
    M, S = '{W}/metal.hdf5', '{W}/semi.hdf5'
    c = []

    def add(name, cfg, tags, expect='identical', mpi_rtol=None):
        c.append(dict(name=name, config=cfg, tags=tags, expect=expect, mpi_rtol=mpi_rtol))

    # ---- metal
    add('metal_poly_lowT', _general(M, 'temp', bfield=True)
        + _temp(_poly(0, 40, 5, '1e-3 0 1e-7', '1.0')), ['metal', 'lowT', 'poly', 'T0'])
    add('metal_poly_lowT_log', _general(M, 'temp')
        + _temp(_poly(0, 50, 6, '5e-4 1e-6', '0.9', log=True)), ['metal', 'lowT', 'poly', 'T0'])
    add('metal_poly_highT_digamma', _general(M, 'temp', fermi=False, bfield=True)
        + _temp(_poly(300, 1000, 4, '1e-2 2e-5', '0.8 -1e-5')), ['metal', 'highT', 'poly', 'digamma'])
    add('metal_energycoeff', _general(M, 'temp')
        + _temp(_poly(100, 500, 3, '2e-3', '1.0', extra='EnergyCoefficients = 0 1e-2 5e-2\n')),
        ['metal', 'highT', 'poly', 'energycoeff'])
    add('metal_text', _general(M, 'temp')
        + _temp('ScatteringText = {W}/scat_var.txt\nScatteringOffset = 1e-3\n'),
        ['metal', 'lowT', 'highT', 'text'])
    add('metal_file', _general(M, 'temp', bfield=True)
        + _temp('ScatteringFile = {W}/metal_scat.hdf5\n'), ['metal', 'lowT', 'highT', 'file'])
    add('metal_file_additive', _general(M, 'temp', fermi=False)
        + _temp('ScatteringFile = {W}/metal_scat.hdf5\nScatteringOffset = 2e-3\n'
                'ScatteringCoefficients = 1e-3 1e-6\nQuasiParticleCoefficients = 0.9\n'),
        ['metal', 'lowT', 'highT', 'file', 'digamma'])
    add('metal_oldmutext', _general(M, 'temp')
        + _temp('ScatteringFile = {W}/metal_scat.hdf5\n', head='OldMuText = {W}/metal_mu.txt\n'),
        ['metal', 'lowT', 'highT', 'file', 'fixedmu'])
    add('metal_constmu', _general(M, 'temp')
        + _temp(_poly(50, 600, 3, '3e-3', '1.0'), head='ConstantMu = -0.05\n'),
        ['metal', 'highT', 'poly', 'fixedmu'])
    add('metal_mumode', _general(M, 'mu', bfield=True)
        + "[MuMode]\n[[Scattering]]\nTemperature = 300\nMuMinimum = -0.2\nMuMaximum = 0.2\n"
          "MuPoints = 5\nScatteringRate = 5e-3\nQuasiParticleWeight = 0.85\n",
        ['metal', 'highT', 'mumode'])
    # ---- spin-polarised metal (rigid exchange splitting of the metal model)
    MS = '{W}/metal_spin.hdf5'
    add('metal_spin_updn', _general(MS, 'temp')
        + _temp('TMinimum = 20\nTMaximum = 400\nTPoints = 3\n'
                'UpScatteringCoefficients = 2e-3 1e-6\nDnScatteringCoefficients = 3e-3\n'
                'QuasiParticleCoefficients = 0.9 -1e-4\n'),
        ['metal', 'spin', 'lowT', 'highT', 'poly'])
    add('metal_spin_energycoeff', _general(MS, 'temp', fermi=False)
        + _temp(_poly(100, 300, 2, '2e-3', '1.0', extra='EnergyCoefficients = 0 1e-2 5e-2\n')),
        ['metal', 'spin', 'highT', 'poly', 'energycoeff', 'digamma'])
    add('metal_spin_mumode', _general(MS, 'mu')
        + "[MuMode]\n[[Scattering]]\nTemperature = 100\nMuMinimum = -0.1\nMuMaximum = 0.1\n"
          "MuPoints = 3\nScatteringRate = 4e-3 6e-3\nQuasiParticleWeight = 0.9 0.8\n",
        ['metal', 'spin', 'mumode'])
    # ---- additive energy-dependent terms (EnergyCoefficients, FermiLiquid, ScatteringDOS)
    add('metal_terms_bare_poly', _general(M, 'temp')
        + _temp(_poly(0, 300, 4, '1e-3', '0.8',
                      extra='ScatteringDOS = 5e-3 1e-5\nFermiLiquid = 0.5\nEnergyCoefficients = 0 1e-2\n')),
        ['metal', 'lowT', 'highT', 'poly', 'terms', 'T0'])
    add('metal_terms_physical_file_digamma', _general(M, 'temp', fermi=False)
        + _temp('ScatteringFile = {W}/metal_scat.hdf5\nScatteringDOS = 1e-2\nScatteringDOSBroadening = 0.05\n'
                'FermiLiquid = 0.2\nEnergyReference = physical\n'),
        ['metal', 'lowT', 'highT', 'file', 'terms', 'digamma'])
    add('metal_terms_physical_mumode', _general(M, 'mu')
        + "[MuMode]\n[[Scattering]]\nTemperature = 300\nMuMinimum = -0.2\nMuMaximum = 0.2\n"
          "MuPoints = 3\nScatteringRate = 5e-3\nQuasiParticleWeight = 0.85\n"
          "ScatteringDOS = 1e-2\nScatteringDOSKernel = gaussian\nEnergyCoefficients = 0 0 0.1\n"
          "EnergyReference = physical\n",
        ['metal', 'highT', 'mumode', 'terms'])
    add('metal_spin_terms_updn', _general(MS, 'temp')
        + _temp(_poly(20, 400, 3, '2e-3', '0.9',
                      extra='UpScatteringDOS = 1e-2\nDnScatteringDOS = 2e-2 1e-5\nFermiLiquid = 0.3 0.1\n'
                            'EnergyReference = physical\n')),
        ['metal', 'spin', 'lowT', 'highT', 'poly', 'terms'])
    add('semi_terms_text_gaussian', _general(S, 'temp', fermi=False)
        + _temp('ScatteringText = {W}/scat_var.txt\nScatteringDOS = 1e-2\nScatteringDOSKernel = gaussian\n'
                'EnergyCoefficients = 0 0 0.05\n'),
        ['semi', 'lowT', 'highT', 'text', 'terms', 'digamma'],
        # 10 K: L12 is a near-cancellation of electron and hole terms; the rank
        # summation order of the DOS (1e-16) is amplified to ~1e-9
        mpi_rtol=1e-6)
    add('semi_terms_physical_file_bandshift', _general(S, 'temp', fermi=False)
        + _temp('ScatteringFile = {W}/semi_scat.hdf5\nScatteringDOS = 2e-2\nScatteringDOSBroadening = 0.02\n'
                'FermiLiquid = 0.3\nEnergyCoefficients = 0 0 0.05\nEnergyReference = physical\n'),
        ['semi', 'highT', 'file', 'bandshift', 'terms', 'digamma'])
    # ---- semiconductor
    add('semi_poly_lowT', _general(S, 'temp')
        + _temp(_poly(20, 120, 5, '1e-3 1e-6', '1.0')), ['semi', 'lowT', 'poly'],
        # at 20 K mu is resolved to ~1e-16 eV (refinement bracket 1e-15) and the summation
        # order of the ranks moves it within that; L12 is a near-cancellation of electron
        # and hole terms there and amplifies it to ~1e-7
        mpi_rtol=1e-6)
    add('semi_poly_highT_digamma', _general(S, 'temp', fermi=False)
        + _temp(_poly(300, 1000, 4, '5e-3 1e-5', '0.7')), ['semi', 'highT', 'poly', 'digamma'])
    add('semi_poly_T0', _general(S, 'temp')
        + _temp(_poly(0, 100, 3, '2e-3', '1.0')), ['semi', 'lowT', 'poly', 'T0'])
    add('semi_doped_impurity', _general(S, 'temp')
        + _temp(_poly(50, 600, 4, '2e-3 5e-6', '1.0'),
                head='Doping = 1e19\nNImp = 1\n')
        + "[[Impurities]]\n[[[1]]]\nConduction = +1 5e18 0.03 1\n",
        ['semi', 'lowT', 'highT', 'poly', 'doping'])
    add('semi_text', _general(S, 'temp', fermi=False)
        + _temp('ScatteringText = {W}/scat_var.txt\n'), ['semi', 'lowT', 'highT', 'text', 'digamma'])
    add('semi_file_bandshift', _general(S, 'temp')
        + _temp('ScatteringFile = {W}/semi_scat.hdf5\nScatteringOffset = 1e-3\n'),
        ['semi', 'highT', 'file', 'bandshift'])
    add('semi_mumode', _general(S, 'mu')
        + "[MuMode]\n[[Scattering]]\nTemperature = 50\nMuMinimum = -0.3\nMuMaximum = 0.1\n"
          "MuPoints = 5\nScatteringRate = 2e-3\nQuasiParticleWeight = 1.0\n",
        ['semi', 'lowT', 'mumode'])
    return c


# ---------------------------------------------------------------- running

def write_config(case_or_text, workdir, rundir, outname='out.hdf5'):
    text = case_or_text['config'] if isinstance(case_or_text, dict) else case_or_text
    text = text.replace('{W}', str(Path(workdir).resolve())).replace('OUT', outname)
    rundir = Path(rundir)
    rundir.mkdir(parents=True, exist_ok=True)
    cfg = rundir / 'config.lrtc'
    cfg.write_text(text)
    return cfg


def run_config(binary, cfg, mpirun=None, timeout=600):
    """Run the kernel on cfg inside its directory. Returns (returncode, log path)."""
    cfg = Path(cfg)
    log = cfg.with_suffix('.log')
    cmd = (shlex.split(mpirun) if mpirun else []) + [str(Path(binary).resolve()), cfg.name]
    with open(log, 'w') as fh:
        rc = subprocess.run(cmd, cwd=cfg.parent, stdout=fh, stderr=subprocess.STDOUT,
                            timeout=timeout, env=dict(os.environ, OMP_NUM_THREADS='1')).returncode
    return rc, log


def run_case(binary, case, workdir, rundir, mpirun=None):
    cfg = write_config(case, workdir, rundir)
    rc, log = run_config(binary, cfg, mpirun)
    return rc, cfg.parent / 'out.hdf5', log


# ---------------------------------------------------------------- comparison

IGNORE_PREFIXES = ('.config',)   # input paths and run metadata, not results


def h5_datasets(path):
    out = {}
    with h5py.File(path, 'r') as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Dataset) and not name.startswith(IGNORE_PREFIXES):
                out[name] = obj[()]
        f.visititems(visit)
    return out


def residual_atol(path, frac=1e-10):
    """Absolute tolerance for '.quantities/carrier' [cm^-3].

    In an undoped run the carrier concentration is the residual of the charge-
    neutrality root search, i.e. numerical noise. It is compared against a
    fraction of the total electron density instead of relatively.
    """
    with h5py.File(path, 'r') as f:
        n = float(f['.structure/charge'][()]) / float(f['.unitcell/vol'][()]) * 1e24
    return {'.quantities/carrier': frac * n}


def compare_h5(ref, new, rtol=0.0, atol=0.0, only=None, atol_map=None):
    """Compare all numerical datasets. Returns (ok, report lines, max relative deviation).

    atol_map: optional {dataset prefix: absolute tolerance}; such datasets are
    compared with that absolute tolerance only and excluded from the reported maximum.
    """
    a, b = h5_datasets(ref), h5_datasets(new)
    keys = sorted(set(a) | set(b))
    if only is not None:
        keys = [k for k in keys if any(k.startswith(p) for p in only)]
    lines, ok, worst = [], True, 0.0
    for k in keys:
        if k not in a or k not in b:
            ok = False
            lines.append(f'  missing in {"reference" if k not in a else "new"}: {k}')
            continue
        x, y = np.asarray(a[k]), np.asarray(b[k])
        if x.shape != y.shape:
            ok = False
            lines.append(f'  shape {x.shape} != {y.shape}: {k}')
            continue
        if x.dtype.kind in 'SUOb' or y.dtype.kind in 'SUOb':
            if not np.array_equal(x, y):
                ok = False
                lines.append(f'  differs: {k}')
            continue
        if np.iscomplexobj(x) or np.iscomplexobj(y):
            x = np.stack([np.real(x), np.imag(x)])
            y = np.stack([np.real(y), np.imag(y)])
        same_nan = (np.array_equal(np.isnan(x), np.isnan(y))
                    and np.array_equal(np.isposinf(x), np.isposinf(y))
                    and np.array_equal(np.isneginf(x), np.isneginf(y)))
        if not same_nan:
            ok = False
            lines.append(f'  NaN/Inf pattern differs: {k}')
            continue
        m = np.isfinite(x)
        dev = np.abs(x[m] - y[m])
        special = [v for p_, v in (atol_map or {}).items() if k.startswith(p_)]
        if special:
            if dev.size and float(np.max(dev)) > special[0]:
                ok = False
                lines.append(f'  max abs dev {float(np.max(dev)):.3e} > {special[0]:.1e}: {k}')
            continue
        scale = np.maximum(np.abs(x[m]), np.abs(y[m]))
        rel = float(np.max(np.where(scale > 0, dev / np.where(scale > 0, scale, 1), 0.0))) if dev.size else 0.0
        worst = max(worst, rel)
        good = (np.allclose(x[m], y[m], rtol=rtol, atol=atol) if (rtol or atol)
                else np.array_equal(x[m], y[m]))
        if not good:
            ok = False
            lines.append(f'  max rel dev {rel:.3e}: {k}')
    return ok, lines, worst
