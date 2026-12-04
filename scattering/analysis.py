#! /usr/bin/env python3

'''
Statistics of a LinReTraCe scattering file (Gamma per temperature, spin,
k-point and band) together with its energy file.

Per temperature T:
  * Fermi-surface average: states weighted by w_k (-df/de) at mu(T);
    separately for electron-like (e > mu) and hole-like (e < mu) states.
  * Transport-equivalent rate per direction a: the constant Gamma that gives
    the same Boltzmann conductivity sigma_aa,
      Gamma_a = sum W v_a^2 / sum W v_a^2 / Gamma,   W = w_k (-df/de).
    In the Boltzmann limit a constant rate drops out of the Seebeck
    coefficient, so this constant is the natural baseline for comparing S
    with the full rate.
  * Energy windows [emin, emax] relative to mu(T): k-weighted mean, standard
    deviation, minimum and maximum of Gamma.

Gamma is the rate as stored, i.e. before multiplication with the
quasi-particle weight. States that lepw marked as outside the EPW Fermi
window (filler values) are excluded.
'''

import h5py
import numpy as np
from scipy.optimize import brentq

from structure.units import kB_eV


def _fermi(x, kT):
  return 0.5 * (1.0 - np.tanh(0.5 * x / kT))


def _mfermi_prime(x, kT):
  ''' -df/de '''
  f = _fermi(x, kT)
  return f * (1.0 - f) / kT


def chemicalPotential(energies, weights, charge, temp, guess):
  ''' mu(T) from the electron count with the Fermi function '''
  kT = max(temp, 1e-3) * kB_eV
  def excess(mu):
    return np.einsum('k,skn->', weights, _fermi(energies - mu, kT)) - charge
  lo, hi = guess - 0.5, guess + 0.5
  while excess(lo) > 0: lo -= 1.0
  while excess(hi) < 0: hi += 1.0
  return brentq(excess, lo, hi, xtol=1e-10)


def _wstats(g, w):
  ''' weighted mean, standard deviation, min, max '''
  if g.size == 0 or w.sum() <= 0:
    return np.nan, np.nan, np.nan, np.nan
  mean = np.sum(w * g) / np.sum(w)
  std = np.sqrt(np.sum(w * (g - mean)**2) / np.sum(w))
  return mean, std, g.min(), g.max()


def load(energyfile, scatteringfile):
  ''' Energies, weights, velocities^2 and rates as numpy arrays. '''
  d = {}
  with h5py.File(energyfile, 'r') as h5:
    spins = int(h5['.bands/ispin'][()])
    prefixes = [''] if spins == 1 else ['up/', 'dn/']
    d['energies'] = np.stack([h5[p + 'energies'][()] for p in prefixes])
    d['weights'] = h5['.kmesh/weights'][()]
    d['charge'] = float(h5['.bands/charge'][()])
    d['mu0'] = float(h5['.bands/mu'][()])
    if all(p + 'momentsDiagonal' in h5 for p in prefixes):
      bmin, bmax = int(h5['.bands/opticalBandMin'][()]) - 1, int(h5['.bands/opticalBandMax'][()])
      d['vsq'] = np.stack([h5[p + 'momentsDiagonal'][()][..., :3].real for p in prefixes])
      d['optrange'] = (bmin, bmax)
    else:
      d['vsq'] = None
  with h5py.File(scatteringfile, 'r') as h5:
    nt = int(h5['.quantities/nT'][()])
    if int(h5['.quantities/iSpin'][()]) != spins:
      raise IOError('Spin channels of energy and scattering file differ.')
    if not bool(h5['.quantities/tempmode'][()]):
      raise IOError('Scattering file is not in temperature mode.')
    d['temps'] = np.atleast_1d(h5['.quantities/tempAxis'][()])
    sp = ['/'] if spins == 1 else ['/up/', '/dn/']
    d['gamma'] = np.stack([np.stack([h5['{}step/{:06d}/scatrate'.format(p, it + 1)][()] for p in sp])
                           for it in range(nt)])
    d['inside'] = h5['.lepw/inside'][()].astype(bool) if '.lepw/inside' in h5 else None
  if d['gamma'].shape[1:] != d['energies'].shape:
    raise IOError('Scattering file {} does not match the energy file {} (shape {} vs {}).'.format(
                  scatteringfile, energyfile, d['gamma'].shape[1:], d['energies'].shape))
  return d


def analyse(energyfile, scatteringfile, windows=(), mu=None):
  '''
    Returns a list of dicts, one per temperature, with keys
      T, mu, nstates, fs (mean, std, min, max), fs_e, fs_h, weight_excluded,
      transport (3 values or None), windows [(emin, emax, n, mean, std, min, max)].
    The thermal window for min/max of the Fermi-surface statistics is
    |e - mu| <= 10 kT.
  '''
  d = load(energyfile, scatteringfile)
  ener, wk = d['energies'], d['weights']
  valid = np.ones_like(ener, dtype=bool) if d['inside'] is None else d['inside'].reshape(ener.shape)
  results = []
  for it, temp in enumerate(d['temps']):
    g = d['gamma'][it]
    kT = max(temp, 1e-3) * kB_eV
    m = mu if mu is not None else chemicalPotential(ener, wk, d['charge'], temp, d['mu0'])
    x = ener - m
    wfs = wk[None, :, None] * _mfermi_prime(x, kT)
    thermal = np.abs(x) <= 10.0 * kT
    sel = valid & thermal
    res = {'T': temp, 'mu': m, 'nstates': int(sel.sum())}
    res['weight_excluded'] = float(wfs[~valid].sum() / wfs.sum()) if wfs.sum() > 0 else 0.0
    res['fs'] = _wstats(g[sel], wfs[sel])
    res['fs_e'] = _wstats(g[sel & (x > 0)], wfs[sel & (x > 0)])
    res['fs_h'] = _wstats(g[sel & (x <= 0)], wfs[sel & (x <= 0)])

    res['transport'] = None
    if d['vsq'] is not None:
      b0, b1 = d['optrange']
      wv = (wfs * valid)[..., b0:b1, None] * d['vsq']
      with np.errstate(divide='ignore', invalid='ignore'):
        res['transport'] = wv.sum(axis=(0, 1, 2)) / (wv / g[..., b0:b1, None]).sum(axis=(0, 1, 2))

    res['windows'] = []
    for emin, emax in windows:
      inwin = valid & (x >= emin) & (x <= emax)
      wwin = np.broadcast_to(wk[None, :, None], ener.shape)[inwin]
      res['windows'].append((emin, emax, int(inwin.sum())) + _wstats(g[inwin], wwin))
    results.append(res)
  return results
