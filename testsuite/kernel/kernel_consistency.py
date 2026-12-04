#!/usr/bin/env python3
"""Internal consistency checks of the Fortran kernel.

These checks need no stored reference: each compares two runs that must agree
by construction.

  mpi_ranks          serial build vs MPI build on N ranks, every regression case
  mode_equivalence   constant Gamma and Z given as polynomial, ScatteringText and
                     ScatteringFile give the same transport and chemical potential
  mumode_vs_constmu  TempMode with ConstantMu equals MuMode at the same T and mu
  fermi_vs_digamma   at small Gamma the two occupation functions give the same mu
  kweights           a regular grid flagged as custom mesh gives the same result; inconsistent
                     file weights trigger the fallback warning; the low-T mu of the undoped
                     semiconductor equals the intrinsic mu from an independent log-space solver
  mu_sources         MuFromScatteringFile uses the file's mu(T) and equals OldMuText with the same
                     values; OldMuHdf5 reproduces the run it was taken from; conflicting or
                     mismatched mu sources are refused

Checks for the scattering extensions in development are listed in PENDING and
reported as SKIP until the corresponding keywords exist.

Usage
  python3 testsuite/kernel/kernel_consistency.py --binary bin/linretrace \
      [--mpi-binary path --mpirun "mpirun -np 3"] [--work /tmp/lrtc_cons] [--checks name ...]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import h5py
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import kernel_cases as kc  # noqa: E402

RESULTS = []


def report(name, ok, detail=''):
    tag = {True: 'PASS', False: 'FAIL', None: 'SKIP'}[ok]
    print(f'{tag}  {name}{"   " + detail if detail else ""}')
    RESULTS.append((name, ok))


def run(binary, text, work, tag, mpirun=None):
    cfg = kc.write_config(text, work / 'inputs', work / tag)
    rc, log = kc.run_config(binary, cfg, mpirun)
    out = cfg.parent / 'out.hdf5'
    if rc != 0 or not out.exists():
        raise RuntimeError(f'kernel failed for {tag} (see {log})')
    return out


TRANSPORT = ('L11', 'L12', 'L22', 'L11B', 'L12B', 'L22B', '.quantities/mu', '.quantities/occupation',
             '.quantities/carrier', '.quantities/electrons', '.quantities/holes', '.quantities/energy')


# ---------------------------------------------------------------- checks

def check_mpi_ranks(a, work):
    if not (a.mpi_binary and a.mpirun):
        report('mpi_ranks', None, 'needs --mpi-binary and --mpirun')
        return
    for c in kc.cases():
        try:
            ser = run(a.binary, c['config'], work, f'mpi/{c["name"]}/serial')
            par = run(a.mpi_binary, c['config'], work, f'mpi/{c["name"]}/mpi', a.mpirun)
        except RuntimeError as e:
            report(f'mpi_ranks/{c["name"]}', False, str(e))
            continue
        ok, lines, worst = kc.compare_h5(ser, par, rtol=max(a.rtol, c.get('mpi_rtol') or 0.0), atol=0.0,
                                         atol_map=kc.residual_atol(ser))
        report(f'mpi_ranks/{c["name"]}', ok, f'max rel dev {worst:.1e}' + ('' if ok else '\n' + '\n'.join(lines[:8])))


def check_mode_equivalence(a, work):
    for model, ef in (('metal', 'metal.hdf5'), ('semi', 'semi.hdf5')):
        for fermi in (True, False):
            g = kc._general('{W}/' + ef, 'temp', fermi=fermi)
            poly = g + kc._temp(kc._poly(100, 400, 4, '4e-3', '0.8'))
            text = g + kc._temp('ScatteringText = {W}/scat_const.txt\n')
            hdf5 = g + kc._temp(f'ScatteringFile = {{W}}/{model}_scat_const.hdf5\n')
            tag = f'modes/{model}_{"fermi" if fermi else "digamma"}'
            outs = [run(a.binary, t, work, f'{tag}/{n}') for n, t in (('poly', poly), ('text', text), ('file', hdf5))]
            for name, o in (('text', outs[1]), ('file', outs[2])):
                ok, lines, worst = kc.compare_h5(outs[0], o, rtol=a.rtol, only=TRANSPORT,
                                                 atol_map=kc.residual_atol(outs[0]))
                report(f'mode_equivalence/{model}/{"fermi" if fermi else "digamma"}/poly_vs_{name}', ok,
                       f'max rel dev {worst:.1e}' + ('' if ok else '\n' + '\n'.join(lines[:8])))


def check_mumode_vs_constmu(a, work):
    for model, ef, mu, T in (('metal', 'metal.hdf5', -0.08, 300.0), ('semi', 'semi.hdf5', -0.05, 600.0)):
        g = '{W}/' + ef
        tmode = (kc._general(g, 'temp')
                 + kc._temp(kc._poly(T, T, 1, '3e-3', '0.85'), head=f'ConstantMu = {mu}\n'))
        mmode = (kc._general(g, 'mu')
                 + f"[MuMode]\n[[Scattering]]\nTemperature = {T}\nMuMinimum = {mu}\nMuMaximum = {mu}\n"
                   "MuPoints = 1\nMuAbsolute = T\nScatteringRate = 3e-3\nQuasiParticleWeight = 0.85\n")
        o1 = run(a.binary, tmode, work, f'mumode/{model}/temp')
        o2 = run(a.binary, mmode, work, f'mumode/{model}/mu')
        only = tuple(p for p in TRANSPORT if p.startswith('L'))
        ok, lines, worst = kc.compare_h5(o1, o2, rtol=a.rtol, only=only)
        report(f'mumode_vs_constmu/{model}', ok, f'max rel dev {worst:.1e}' + ('' if ok else '\n' + '\n'.join(lines[:8])))


def check_fermi_vs_digamma(a, work, gamma=1e-5, tol=2e-4):
    g = '{W}/metal.hdf5'
    mus = []
    for fermi in (True, False):
        t = kc._general(g, 'temp', fermi=fermi) + kc._temp(kc._poly(200, 600, 3, f'{gamma}', '1.0'))
        with h5py.File(run(a.binary, t, work, f'occ/{"fermi" if fermi else "digamma"}'), 'r') as f:
            mus.append(f['.quantities/mu'][()])
    dev = float(np.max(np.abs(mus[0] - mus[1])))
    report('fermi_vs_digamma/metal', dev < tol, f'max |dmu| = {dev:.1e} eV (tolerance {tol:.0e})')


def check_kweights(a, work):
    """Quad-precision k weights: custom-mesh rescaling, fallback, and low-T mu in a gap."""
    base = kc._temp(kc._poly(20, 120, 3, '1e-3 1e-6', '1.0'))
    reg = run(a.binary, kc._general('{W}/semi.hdf5', 'temp') + base, work, 'kw/regular')
    cus = run(a.binary, kc._general('{W}/semi_custom.hdf5', 'temp') + base, work, 'kw/custom')
    ok, lines, worst = kc.compare_h5(reg, cus, rtol=1e-9, only=TRANSPORT, atol_map=kc.residual_atol(reg))
    report('kweights/custom_mesh_equals_regular', ok,
           f'max rel dev {worst:.1e}' + ('' if ok else '\n' + '\n'.join(lines[:8])))

    per = run(a.binary, kc._general('{W}/semi_wperturbed.hdf5', 'temp') + base, work, 'kw/perturbed')
    warned = 'weights differ from multiplicity' in per.with_name('config.log').read_text()
    report('kweights/inconsistent_weights_warn', warned, 'fallback warning printed' if warned else 'no warning')

    with h5py.File(reg, 'r') as f:
        T, mu = f['.quantities/tempAxis'][()], f['.quantities/mu'][()]
    ref = np.array([kc.intrinsic_mu(work / 'inputs' / 'semi.hdf5', t, nval=1) for t in T])
    dev = float(np.max(np.abs(mu - ref)))
    report('kweights/intrinsic_mu_lowT', dev < 1e-6,
           f'max |mu - mu_intrinsic| = {dev:.1e} eV over T = {T.min():.0f}..{T.max():.0f} K')


def run_failing(binary, text, work, tag):
    """Run a config that must stop; returns the log text (the kernel exits 0 on errors, KI-20)."""
    cfg = kc.write_config(text, work / 'inputs', work / tag)
    kc.run_config(binary, cfg)
    return cfg.with_suffix('.log').read_text(), (cfg.parent / 'out.hdf5').exists()


def check_mu_sources(a, work):
    """Fixed chemical potential from the scattering file, OldMuText and OldMuHdf5."""
    M = '{W}/metal.hdf5'
    scat_mu = 'ScatteringFile = {W}/metal_scat_mu.hdf5\n'
    fromfile = run(a.binary, kc._general(M, 'temp') + kc._temp(scat_mu, head='MuFromScatteringFile = T\n'),
                   work, 'mu/fromfile')
    with h5py.File(fromfile, 'r') as f:
        mu = f['.quantities/mu'][()]
    report('mu_sources/file_mu_used', np.array_equal(mu, kc.METAL_MU), f'mu = {mu}')

    text = run(a.binary, kc._general(M, 'temp') + kc._temp(scat_mu, head='OldMuText = {W}/metal_mu.txt\n'),
               work, 'mu/text')
    ok, lines, worst = kc.compare_h5(fromfile, text, only=TRANSPORT, atol_map=kc.residual_atol(fromfile))
    report('mu_sources/file_equals_oldmutext', ok, f'max rel dev {worst:.1e}' + ('' if ok else '\n' + '\n'.join(lines[:8])))

    search = run(a.binary, kc._general(M, 'temp') + kc._temp(scat_mu), work, 'mu/search')
    old = run(a.binary, kc._general(M, 'temp') + kc._temp(scat_mu, head=f'OldMuHdf5 = {search}\n'), work, 'mu/oldhdf5')
    # the search keeps mu in quad precision, the output file stores it in double
    ok, lines, worst = kc.compare_h5(search, old, rtol=1e-12, only=TRANSPORT, atol_map=kc.residual_atol(search))
    report('mu_sources/oldmuhdf5_roundtrip', ok, f'max rel dev {worst:.1e}' + ('' if ok else '\n' + '\n'.join(lines[:8])))

    log = (work / 'mu' / 'search' / 'config.log').read_text()
    report('mu_sources/search_ignores_file_mu', 'from scattering file' not in log,
           'without MuFromScatteringFile the kernel determines mu itself')

    log, _ = run_failing(a.binary, kc._general(M, 'temp') + kc._temp('ScatteringFile = {W}/metal_scat.hdf5\n',
                         head='MuFromScatteringFile = T\n'), work, 'mu/implicit')
    report('mu_sources/implicit_file_mu_warns', 'not set explicitly' in log, 'warning for a file without explicit mu')

    poly = kc._poly(30, 400, 3, '2e-3', '1.0')
    cases = [
        ('two_sources', kc._temp(scat_mu, head='MuFromScatteringFile = T\nConstantMu = -0.1\n'), 'at most one'),
        ('two_old_sources', kc._temp(scat_mu, head='OldMuText = {W}/metal_mu.txt\nConstantMu = -0.1\n'), 'at most one'),
        ('needs_file', kc._temp(poly, head='MuFromScatteringFile = T\n'), 'requires a ScatteringFile'),
        ('text_wrong_T', kc._temp(kc._poly(30, 400, 3, '2e-3', '1.0'), head='OldMuText = {W}/metal_mu.txt\n'),
         'OldMuText: temperature'),
        ('hdf5_wrong_T', kc._temp(kc._poly(30, 400, 3, '2e-3', '1.0'), head=f'OldMuHdf5 = {search}\n'),
         'OldMuHdf5: temperature'),
    ]
    for name, body, msg in cases:
        log, made = run_failing(a.binary, kc._general(M, 'temp') + body, work, f'mu/err_{name}')
        report(f'mu_sources/refuses_{name}', msg in log and not made, f'stops with "{msg}"')


CHECKS = {
    'mpi_ranks': check_mpi_ranks,
    'mode_equivalence': check_mode_equivalence,
    'mumode_vs_constmu': check_mumode_vs_constmu,
    'fermi_vs_digamma': check_fermi_vs_digamma,
    'kweights': check_kweights,
    'mu_sources': check_mu_sources,
}

# Checks for the scattering extensions, enabled once the keywords exist.
PENDING = {
    'zero_terms_are_inert':
        'ScatteringDOS = 0, FermiLiquid = 0 and zero EnergyCoefficients reproduce the run without them bitwise',
    'bare_equals_physical_at_Z1':
        'EnergyReference bare and physical agree for Z = 1, no band shifts and mu = mu_0',
    'dos_matches_python':
        'kernel DOS on its grid equals structure.dos.calcDOS for the same mesh, kernel and width',
    'dos_uniform_Z_identity':
        'physical D at width eta equals bare D at width eta/Z for uniform Z',
    'dos_parabolic_band':
        'Gamma_DOS follows sqrt(e - e_0) near the band bottom of a parabolic band',
    'fermi_liquid_equivalence':
        'FermiLiquid = A equals ScatteringCoefficients 0 0 A(pi kB)^2 plus EnergyCoefficients 0 0 A',
    'mu_dependent_terms_fixed_mu':
        'with ConstantMu, the mu-dependent terms give identical results in Fermi and digamma ordering paths',
    'additive_terms_mode_equivalence':
        'each new term added to polynomial, text and file modes gives identical results for identical inputs',
    'default_eta_reproducible':
        'default broadening is printed, independent of the MPI rank count, and scales as 1/N_k per direction',
}


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--binary', required=True)
    p.add_argument('--mpi-binary', default=None)
    p.add_argument('--mpirun', default=None)
    p.add_argument('--work', default='/tmp/lrtc_consistency')
    p.add_argument('--rtol', type=float, default=1e-10)
    p.add_argument('--checks', nargs='*', default=None)
    a = p.parse_args(argv)

    work = Path(a.work)
    kc.build_inputs(work / 'inputs')
    for name, fn in CHECKS.items():
        if a.checks is None or name in a.checks:
            try:
                fn(a, work)
            except RuntimeError as e:
                report(name, False, str(e))
    for name, what in PENDING.items():
        if a.checks is None or name in a.checks:
            report(name, None, 'pending: ' + what)
    nfail = sum(1 for _, ok in RESULTS if ok is False)
    print(f'\n{nfail} failed, {sum(1 for _, ok in RESULTS if ok)} passed, '
          f'{sum(1 for _, ok in RESULTS if ok is None)} skipped')
    return 1 if nfail else 0


if __name__ == '__main__':
    sys.exit(main())
