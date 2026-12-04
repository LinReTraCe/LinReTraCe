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

  zero_terms_are_inert, bare_equals_physical_at_Z1, dos_matches_python,
  dos_normalisation, dos_uniform_Z_identity, fermi_liquid_equivalence,
  mu_gamma_selfconsistent, additive_terms_mode_equivalence, default_eta,
  new_keyword_errors
                     additive energy-dependent scattering terms (EnergyCoefficients,
                     FermiLiquid, ScatteringDOS); see testsuite/README.md

  fermi_level_T0     T = 0 with Fermi statistics: the level at the Fermi energy is filled
                     fractionally, the occupation equals N (plus doping)

Checks for features in development can be listed in PENDING; they are
reported as SKIP.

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
    """Run a config that must stop; returns the log text (the kernel exits 0 on errors, KI-18)."""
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



# ---------------------------------------------------------------- additive scattering terms

from structure.units import kB_eV as KB  # Boltzmann constant [eV/K], same as the kernel


def gammas(out):
    """Gamma and Z of every state and step (Debug: WriteScattering), [step][nkp, ispin, nband]."""
    with h5py.File(out, 'r') as f:
        n = len(f['.quantities/tempAxis'][()])
        return ([f[f'.scattering/step/{i+1:06d}/gamma'][()] for i in range(n)],
                [f[f'.scattering/step/{i+1:06d}/zqp'][()] for i in range(n)])


def energy_file(name, work):
    with h5py.File(work / 'inputs' / name, 'r') as f:
        if 'energies' in f:
            e = f['energies'][()][:, None, :]
        else:
            e = np.stack([f['up/energies'][()], f['dn/energies'][()]], axis=1)
        return e, f['.kmesh/weights'][()], float(f['.bands/mu'][()])


def dos_python(points, positions, weights, eta, kernel, norm):
    """Untruncated reference DOS at points [eV] (positions, weights flattened)."""
    out = np.empty(points.size)
    for i0 in range(0, points.size, 2000):
        x = points[i0:i0+2000, None] - positions[None, :]
        if kernel == 'lorentzian':
            k = eta / np.pi / (x**2 + eta**2)
        else:
            k = np.exp(-0.5 * (x / eta)**2) / (np.sqrt(2 * np.pi) * eta)
        out[i0:i0+2000] = norm * (k * weights[None, :]).sum(axis=1)
    return out


DEBUG = '[Debug]\nWriteScattering\n'
ONLY_T = tuple(p for p in TRANSPORT)


def compare_report(name, ref, new, rtol=0.0, only=TRANSPORT):
    ok, lines, worst = kc.compare_h5(ref, new, rtol=rtol, only=only, atol_map=kc.residual_atol(ref))
    report(name, ok, f'max rel dev {worst:.1e}' + ('' if ok else '\n' + '\n'.join(lines[:8])))


def check_zero_terms_are_inert(a, work):
    zero = 'ScatteringDOS = 0\nFermiLiquid = 0\nEnergyCoefficients = 0\n'
    poly = kc._poly(50, 400, 3, '2e-3 1e-6', '0.8')
    cases = {
        'poly_bare':       (kc._general('{W}/metal.hdf5', 'temp', fermi=False), poly, ''),
        'poly_physical':   (kc._general('{W}/metal.hdf5', 'temp', fermi=False), poly, 'EnergyReference = physical\n'),
        'text':            (kc._general('{W}/semi.hdf5', 'temp'), 'ScatteringText = {W}/scat_var.txt\n', ''),
        'file_physical':   (kc._general('{W}/semi.hdf5', 'temp', fermi=False),
                            'ScatteringFile = {W}/semi_scat.hdf5\n', 'EnergyReference = physical\n'),
        'mumode_physical': (kc._general('{W}/metal.hdf5', 'mu'), None, 'EnergyReference = physical\n'),
    }
    for name, (g, body, ref) in cases.items():
        if body is None:
            base = (g + "[MuMode]\n[[Scattering]]\nTemperature = 300\nMuMinimum = -0.1\nMuMaximum = 0.1\n"
                    "MuPoints = 3\nScatteringRate = 4e-3\nQuasiParticleWeight = 0.9\n")
            plain, zeroed = base, base + zero + ref
        else:
            plain, zeroed = g + kc._temp(body), g + kc._temp(body + zero + ref)
        o1 = run(a.binary, plain, work, f'terms/zero/{name}/plain')
        o2 = run(a.binary, zeroed, work, f'terms/zero/{name}/zero')
        compare_report(f'zero_terms_are_inert/{name}', o1, o2)


def check_bare_equals_physical_at_Z1(a, work):
    _, _, mu0 = energy_file('metal.hdf5', work)
    terms = 'ScatteringDOS = 5e-3 1e-5\nScatteringDOSBroadening = 0.08\nFermiLiquid = 0.4\nEnergyCoefficients = 0 1e-2 0.1\n'
    outs = []
    for ref in ('bare', 'physical'):
        cfg = (kc._general('{W}/metal.hdf5', 'temp')
               + kc._temp(kc._poly(50, 400, 3, '2e-3', '1.0', extra=terms + f'EnergyReference = {ref}\n'),
                          head=f'ConstantMu = {mu0!r}\n'))
        outs.append(run(a.binary, cfg, work, f'terms/z1/{ref}'))
    compare_report('bare_equals_physical_at_Z1', outs[0], outs[1])


def check_dos_matches_python(a, work):
    for model, kernel in (('metal.hdf5', 'lorentzian'), ('semi.hdf5', 'gaussian')):
        e, wts, mu0 = energy_file(model, work)
        eta = 0.05
        terms = (f'ScatteringDOS = 1e-2 2e-5\nScatteringDOSBroadening = {eta}\nScatteringDOSKernel = {kernel}\n'
                 'FermiLiquid = 0.3\nEnergyCoefficients = 1e-3 0 0.05\n')
        cfg = kc._general('{W}/' + model, 'temp') + kc._temp(kc._poly(0, 300, 3, '1e-3', '0.7', extra=terms)) + DEBUG
        out = run(a.binary, cfg, work, f'terms/dos/{model}_{kernel}')
        pos = (e - mu0).ravel()
        wflat = np.repeat(wts, e.shape[1] * e.shape[2])
        with h5py.File(out, 'r') as f:
            grid, dgrid = f['.scattering/dos/energy'][()], f['.scattering/dos/dos'][()][0]
            T = f['.quantities/tempAxis'][()]
        # band range only: beyond it the kernel tails are truncated (100 eta Lorentzian, 6 eta Gaussian)
        sel = (dgrid > 1e-3 * dgrid.max()) & (grid >= pos.min()) & (grid <= pos.max())
        dref = dos_python(grid[sel], pos, wflat, eta, kernel, 0.5)
        dev = float(np.max(np.abs(dgrid[sel] - dref) / dref))
        report(f'dos_matches_python/grid_{kernel}', dev < 2e-3,
               f'max rel dev {dev:.1e} within the band range where D > 1e-3 max')
        dstate = dos_python(pos, pos, wflat, eta, kernel, 0.5).reshape(e.shape)
        g, z = gammas(out)
        worst = 0.0
        for it, t in enumerate(T):
            x = e - mu0
            ref = 0.7 * (1e-3 + 1e-3 + 0.05 * x**2 + 0.3 * (x**2 + (np.pi * KB * t)**2) + (1e-2 + 2e-5 * t) * dstate)
            worst = max(worst, float(np.max(np.abs(g[it] - ref) / ref)))
        report(f'dos_matches_python/gamma_{kernel}', worst < 1e-3, f'max rel dev of Gamma_nk {worst:.1e}')


def check_dos_normalisation(a, work):
    for model, nb in (('metal.hdf5', 1), ('semi.hdf5', 2), ('metal_spin.hdf5', 1)):
        cfg = (kc._general('{W}/' + model, 'temp')
               + kc._temp(kc._poly(100, 100, 1, '1e-3', '1.0',
                                   extra='ScatteringDOS = 1e-2\nScatteringDOSBroadening = 0.03\nScatteringDOSKernel = gaussian\n')))
        out = run(a.binary, cfg, work, f'terms/norm/{model}')
        with h5py.File(out, 'r') as f:
            eg, dg = f['.scattering/dos/energy'][()], f['.scattering/dos/dos'][()]
        integrals = [float(np.sum(d) * (eg[1] - eg[0])) for d in dg]
        ok = all(abs(i - nb) < 1e-6 * nb for i in integrals)
        report(f'dos_normalisation/{model}', ok, f'integral per spin channel {integrals} (expected {nb})')


def check_dos_uniform_Z_identity(a, work):
    _, _, mu0 = energy_file('metal.hdf5', work)
    Z, eta = 0.6, 0.06
    outs = []
    for ref, width in (('physical', eta), ('bare', eta / Z)):
        cfg = (kc._general('{W}/metal.hdf5', 'temp')
               + kc._temp(kc._poly(50, 300, 2, '2e-3', f'{Z}',
                                   extra=f'ScatteringDOS = 1e-2\nScatteringDOSBroadening = {width!r}\nEnergyReference = {ref}\n'),
                          head=f'ConstantMu = {mu0!r}\n') + DEBUG)
        outs.append(run(a.binary, cfg, work, f'terms/uniformZ/{ref}'))
    g1, _ = gammas(outs[0])
    g2, _ = gammas(outs[1])
    dev = max(float(np.max(np.abs(x - y) / x)) for x, y in zip(g1, g2))
    report('dos_uniform_Z_identity', dev < 1e-9, f'physical(eta) vs bare(eta/Z): max rel dev of Gamma_nk {dev:.1e}')


def check_fermi_liquid_equivalence(a, work):
    A = 0.4
    c2 = A * (np.pi * KB)**2
    for ref in ('bare', 'physical'):
        fl = kc._general('{W}/metal.hdf5', 'temp') + kc._temp(kc._poly(
            50, 400, 3, '2e-3', '0.8', extra=f'FermiLiquid = {A}\nEnergyReference = {ref}\n'))
        eq = kc._general('{W}/metal.hdf5', 'temp') + kc._temp(kc._poly(
            50, 400, 3, f'2e-3 0 {c2!r}', '0.8', extra=f'EnergyCoefficients = 0 0 {A}\nEnergyReference = {ref}\n'))
        o1 = run(a.binary, fl, work, f'terms/fl/{ref}/fl')
        o2 = run(a.binary, eq, work, f'terms/fl/{ref}/eq')
        compare_report(f'fermi_liquid_equivalence/{ref}', o1, o2, rtol=1e-10)


def check_mu_gamma_selfconsistent(a, work):
    """digamma + physical terms: the final mu is charge neutral for the final Gamma."""
    terms = 'ScatteringDOS = 2e-2\nScatteringDOSBroadening = 0.02\nFermiLiquid = 0.3\nEnergyReference = physical\n'
    cfg = (kc._general('{W}/semi.hdf5', 'temp', fermi=False)
           + kc._temp('ScatteringFile = {W}/semi_scat.hdf5\n' + terms) + DEBUG)
    out = run(a.binary, cfg, work, 'terms/selfcons/search')
    with h5py.File(out, 'r') as f:
        T, mu = f['.quantities/tempAxis'][()], f['.quantities/mu'][()]
    (work / 'inputs' / 'selfcons_mu.txt').write_text(''.join(f'{float(t)!r} {float(m)!r}\n' for t, m in zip(T, mu)))
    fixed = (kc._general('{W}/semi.hdf5', 'temp', fermi=False)
             + kc._temp('ScatteringFile = {W}/semi_scat.hdf5\n' + terms,
                        head='OldMuText = {W}/selfcons_mu.txt\n') + DEBUG)
    out2 = run(a.binary, fixed, work, 'terms/selfcons/fixed')
    g1, _ = gammas(out)
    g2, _ = gammas(out2)
    dev = max(float(np.max(np.abs(x - y) / x)) for x, y in zip(g1, g2))
    with h5py.File(out2, 'r') as f:
        occ, charge = f['.quantities/occupation'][()], float(f['.structure/charge'][()])
    report('mu_gamma_selfconsistent/gamma', dev < 1e-8, f'Gamma at the fixed mu vs search: max rel dev {dev:.1e}')
    report('mu_gamma_selfconsistent/neutral', float(np.max(np.abs(occ - charge))) < 1e-8,
           f'max |occupation - charge| at the final mu {float(np.max(np.abs(occ - charge))):.1e}')


def check_additive_terms_mode_equivalence(a, work):
    for ref in ('bare', 'physical'):
        terms = ('ScatteringDOS = 1e-2 1e-5\nScatteringDOSBroadening = 0.04\nFermiLiquid = 0.3\n'
                 f'EnergyCoefficients = 0 1e-2\nEnergyReference = {ref}\n')
        for fermi in (True, False):
            g = kc._general('{W}/semi.hdf5', 'temp', fermi=fermi)
            poly = g + kc._temp(kc._poly(100, 400, 4, '4e-3', '0.8', extra=terms))
            text = g + kc._temp('ScatteringText = {W}/scat_const.txt\n' + terms)
            hdf5 = g + kc._temp('ScatteringFile = {W}/semi_scat_const.hdf5\n' + terms)
            tag = f'terms/modes/{ref}_{"fermi" if fermi else "digamma"}'
            outs = [run(a.binary, t, work, f'{tag}/{n}') for n, t in (('poly', poly), ('text', text), ('file', hdf5))]
            for name, o in (('text', outs[1]), ('file', outs[2])):
                compare_report(f'additive_terms_mode_equivalence/{ref}/{"fermi" if fermi else "digamma"}/poly_vs_{name}',
                               outs[0], o, rtol=1e-12)


def check_default_eta(a, work):
    import re
    def eta_of(model, mesh_tag, binary=a.binary, mpirun=None):
        cfg = (kc._general('{W}/' + model, 'temp')
               + kc._temp(kc._poly(300, 300, 1, '1e-3', '1.0', extra='ScatteringDOS = 1e-2\n')))
        c = kc.write_config(cfg, work / 'inputs', work / 'terms' / 'eta' / mesh_tag)
        kc.run_config(binary, c, mpirun)
        m = re.search(r'eta\s*=\s*([0-9.Ee+-]+) eV\s*\(default', c.with_suffix('.log').read_text())
        return float(m.group(1)) if m else None
    e12 = eta_of('metal.hdf5', 'metal12')
    e24 = eta_of('metal24.hdf5', 'metal24')
    ok = e12 is not None and e24 is not None and 0.4 < e24 / e12 < 0.6
    report('default_eta/mesh_scaling', ok, f'eta(12^3) = {e12}, eta(24^3) = {e24} eV: ratio {None if not ok else round(e24/e12, 3)}')
    ec = eta_of('semi_custom.hdf5', 'custom')
    report('default_eta/fallback_custom_mesh', ec is not None and ec > 0, f'eta = {ec} eV (band width / k-points per direction)')
    if a.mpi_binary and a.mpirun:
        em = eta_of('metal.hdf5', 'metal12_mpi', a.mpi_binary, a.mpirun)
        report('default_eta/mpi', em == e12, f'serial {e12}, MPI {em}')


def check_new_keyword_errors(a, work):
    poly = kc._poly(50, 300, 2, '1e-3', '1.0', extra='{X}')
    cases = [
        ('broadening_without_dos', 'ScatteringDOSBroadening = 0.1\n', 'without ScatteringDOS'),
        ('kernel_without_dos', 'ScatteringDOSKernel = gaussian\n', 'without ScatteringDOS'),
        ('bad_kernel', 'ScatteringDOS = 1e-2\nScatteringDOSKernel = cauchy\n', 'lorentzian or gaussian'),
        ('bad_reference', 'FermiLiquid = 0.1\nEnergyReference = dressed\n', 'bare or physical'),
        ('negative_broadening', 'ScatteringDOS = 1e-2\nScatteringDOSBroadening = -0.1\n', 'must be positive'),
        ('up_without_dn', 'UpScatteringDOS = 1e-2\n', 'must be given together'),
        ('mixed_spin_keys', 'ScatteringDOS = 1e-2\nUpScatteringDOS = 1e-2\nDnScatteringDOS = 1e-2\n', 'and Up/Dn'),
        ('updn_one_spin', 'UpScatteringDOS = 1e-2\nDnScatteringDOS = 2e-2\n', 'do not match system'),
        ('fermiliquid_three', 'FermiLiquid = 0.1 0.2 0.3\n', '1 or 2'),
    ]
    for name, extra, msg in cases:
        cfg = kc._general('{W}/metal.hdf5', 'temp') + kc._temp(poly.replace('{X}', extra))
        log, made = run_failing(a.binary, cfg, work, f'terms/err/{name}')
        report(f'new_keyword_errors/{name}', msg in log and not made, f'stops with "{msg}"')



def check_fermi_level_T0(a, work):
    """T = 0, Fermi statistics: the level at mu is filled fractionally, occupation = N."""
    import re
    poly = kc._poly(0, 10, 2, '1e-3', '1.0')
    cases = [
        ('metal', kc._general('{W}/metal.hdf5', 'temp') + kc._temp(poly), 0.0),
        ('metal24', kc._general('{W}/metal24.hdf5', 'temp') + kc._temp(poly), 0.0),
        ('metal_spin', kc._general('{W}/metal_spin.hdf5', 'temp') + kc._temp(poly), 0.0),
        ('metal_doped', kc._general('{W}/metal.hdf5', 'temp')
         + kc._temp(poly, head='Doping = 0.01\nNominalDoping = T\n'), 0.01),
        ('semi_doped', kc._general('{W}/semi.hdf5', 'temp')
         + kc._temp(poly, head='Doping = 0.003\nNominalDoping = T\n'), 0.003),
    ]
    for name, cfg, doping in cases:
        out = run(a.binary, cfg, work, f'fermilevel/{name}')
        with h5py.File(out, 'r') as f:
            T, occ = f['.quantities/tempAxis'][()], f['.quantities/occupation'][()]
            charge = float(f['.structure/charge'][()])
        i0 = int(np.argmin(T))
        dev = abs(occ[i0] - (charge + doping))
        report(f'fermi_level_T0/occupation_{name}', T[i0] == 0.0 and dev < 1e-13,
               f'|occupation - (N + doping)| at T = 0: {dev:.1e}')

    # the filling is (N - W_below) / W_level at the mu of the run
    e, wts, _ = energy_file('metal.hdf5', work)
    out = work / 'fermilevel' / 'metal' / 'out.hdf5'
    with h5py.File(out, 'r') as f:
        mu = float(f['.quantities/mu'][int(np.argmin(f['.quantities/tempAxis'][()]))])
        charge = float(f['.structure/charge'][()])
    wfull = np.broadcast_to(wts[:, None, None], e.shape)
    below = float(wfull[e < mu - 1e-10].sum())
    level = float(wfull[np.abs(e - mu) <= 1e-10].sum())
    m = re.search(r'filling ([0-9.]+)', (out.parent / 'config.log').read_text())
    ref = (charge - below) / level
    report('fermi_level_T0/filling', m is not None and abs(float(m.group(1)) - ref) < 1e-6,
           f'printed {m.group(1) if m else None}, (N - W_below) / W_level = {ref:.6f}')

    # electrons, holes and total energy at T = 0 are the T -> 0 limit
    # (values at 1 K and 2 K; the energy is linear in T there)
    for name, model, head in (('metal', 'metal.hdf5', ''),
                              ('semi_doped', 'semi.hdf5', 'Doping = 0.003\nNominalDoping = T\n')):
        cfg = kc._general('{W}/' + model, 'temp') + kc._temp(kc._poly(0, 2, 3, '1e-3', '1.0'), head=head)
        out = run(a.binary, cfg, work, f'fermilevel/limit_{name}')
        with h5py.File(out, 'r') as f:
            el, ho, en = (f['.quantities/' + q][()] for q in ('electrons', 'holes', 'energy'))
        dcar = max(abs(el[0] - el[1]), abs(ho[0] - ho[1]))
        den = abs(en[0] - (2 * en[1] - en[2]))
        report(f'fermi_level_T0/limit_{name}', dcar < 1e-9 and den < 1e-8,
               f'T = 0 vs 1 K: electrons/holes {dcar:.1e}; energy vs linear extrapolation {den:.1e} eV')

    # N exactly on a plateau boundary: no level, the count is exact without it
    f0 = '{W}/metal.hdf5'
    cfg = kc._general(f0, 'temp', extra=f'ElectronOccupation = {below!r}\n') + kc._temp(poly)
    out = run(a.binary, cfg, work, 'fermilevel/plateau')
    with h5py.File(out, 'r') as f:
        occ = float(f['.quantities/occupation'][int(np.argmin(f['.quantities/tempAxis'][()]))])
    log = (out.parent / 'config.log').read_text()
    report('fermi_level_T0/plateau_boundary', abs(occ - below) < 1e-13 and 'Fermi level at' not in log,
           f'N = W_below: occupation - N = {occ - below:.1e}, no level filled')

CHECKS = {
    'mpi_ranks': check_mpi_ranks,
    'mode_equivalence': check_mode_equivalence,
    'mumode_vs_constmu': check_mumode_vs_constmu,
    'fermi_vs_digamma': check_fermi_vs_digamma,
    'kweights': check_kweights,
    'mu_sources': check_mu_sources,
    'zero_terms_are_inert': check_zero_terms_are_inert,
    'bare_equals_physical_at_Z1': check_bare_equals_physical_at_Z1,
    'dos_matches_python': check_dos_matches_python,
    'dos_normalisation': check_dos_normalisation,
    'dos_uniform_Z_identity': check_dos_uniform_Z_identity,
    'fermi_liquid_equivalence': check_fermi_liquid_equivalence,
    'mu_gamma_selfconsistent': check_mu_gamma_selfconsistent,
    'additive_terms_mode_equivalence': check_additive_terms_mode_equivalence,
    'default_eta': check_default_eta,
    'new_keyword_errors': check_new_keyword_errors,
    'fermi_level_T0': check_fermi_level_T0,
}

# Checks for features in development, reported as SKIP until they exist.
PENDING = {}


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
