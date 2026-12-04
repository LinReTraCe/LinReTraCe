#! /usr/bin/env python3

'''
Interface to the electron self-energy of EPW (Electron-Phonon Wannier).

EPW writes, for each temperature T, a file linewidth.elself.<T>K with one line
per state: k-point index, band index (within the Wannier bands), band energy
relative to the Fermi energy [eV] and Im Sigma [meV]. The k-points carry no
coordinates there; they are numbered in the order of the list given to EPW
through filkf. The main EPW output (iverbosity = 1) repeats the states with
the k-point coordinates, Re Sigma and the quasi-particle weight Z.

Workflow:
  1. writeKpoints: k-points of a LinReTraCe energy file -> filkf list for EPW.
  2. EPW computes the self-energy on exactly these k-points.
  3. convert: EPW output -> LinReTraCe scattering file (via FullScattering).
'''

import logging
import os
import re

import h5py
import numpy as np

from scattering.fullscattering import FullScattering

logger = logging.getLogger(__name__)

_LINEWIDTH_T = re.compile(r'linewidth\.elself\.([0-9.]+)K$')
_FLOAT = r'([-+]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][-+]?\d+)?|\*+|NaN)'
_OUT_TEMP  = re.compile(r'^\s*Temperature:\s*([0-9.]+)\s*K')
_OUT_KPT   = re.compile(r'^\s*ik\s*=\s*(\d+)\s+coord\.:\s*' + r'\s+'.join([_FLOAT]*3))
_OUT_STATE = re.compile(r'^\s*E\(\s*(\d+)\s*\)=\s*' + _FLOAT + r'\s*eV'
                        r'(?:\s+Re\[Sigma\]=\s*' + _FLOAT + r'\s*meV)?'
                        r'\s+Im\[Sigma\]=\s*' + _FLOAT + r'\s*meV'
                        r'(?:\s+Z=\s*' + _FLOAT + r')?')
_OUT_EF    = re.compile(r'Ef\s*=\s*' + _FLOAT + r'\s*eV')
_OUT_FST   = re.compile(r'Fermi Surface thickness\s*=\s*' + _FLOAT + r'\s*eV')


def _num(text):
  ''' Fortran-style number; overflow fields (****) become NaN '''
  if text is None or text.startswith('*'):
    return np.nan
  return float(text.replace('d', 'e').replace('D', 'e'))


def writeKpoints(energyfile, outname):
  '''
    Write the k-points of a LinReTraCe energy file as an EPW filkf list:
    first line '<nk> crystal', then 'kx ky kz weight' in fractional
    coordinates of the reciprocal lattice, in the order of the energy file.
    Weights are the k-point weights of the energy file (multiplicities for an
    irreducible mesh), normalised to 1. Returns the number of k-points.
  '''
  scat = FullScattering(energyfile)
  kgrid = np.asarray(scat.getMomentumGrid(), dtype=np.float64)
  nk = kgrid.shape[0]
  with h5py.File(energyfile, 'r') as h5:
    weights = np.asarray(h5['.kmesh/weights'][()], dtype=np.float64)
  weights = weights / weights.sum()
  with open(outname, 'w') as f:
    f.write('{:12d}  crystal\n'.format(nk))
    for k, w in zip(kgrid, weights):
      f.write('{:16.12f} {:16.12f} {:16.12f} {:20.14e}\n'.format(k[0], k[1], k[2], w))
  logger.info('Wrote {} k-points to {}'.format(nk, outname))
  return nk


def readLinewidth(fname):
  '''
    Read linewidth.elself.<T>K. Returns (T, ik, ibnd, energy [eV], imsigma [meV]);
    ik and ibnd are 1-based as in the file.
  '''
  match = _LINEWIDTH_T.search(os.path.basename(fname))
  if match is None:
    raise IOError('{}: file name does not follow linewidth.elself.<T>K'.format(fname))
  temp = float(match.group(1))
  with open(fname, 'r') as f:
    header = [f.readline() for _ in range(2)]
  if 'Im(Sigma)' not in header[1] or '(meV)' not in header[1]:
    raise IOError('{}: unexpected header (expected columns ik, ibnd, E(ibnd), Im(Sigma)(meV)):\n{}'
                  .format(fname, ''.join(header)))
  data = np.loadtxt(fname, comments='#', ndmin=2)
  if data.shape[1] != 4:
    raise IOError('{}: expected 4 columns, found {}'.format(fname, data.shape[1]))
  return temp, data[:,0].astype(int), data[:,1].astype(int), data[:,2], data[:,3]


def readEpwOutput(fname):
  '''
    Parse the main EPW output of an electron self-energy run.
    Returns a dict with
      'efermi'  : Fermi energy used [eV] (last 'Ef =' line), or None
      'fsthick' : Fermi surface thickness [eV], or None
      'kcoords' : {ik: (kx, ky, kz)} crystal coordinates
      'states'  : {T: array [nstate, 5] = ik, ibnd, Re Sigma [meV], Im Sigma [meV], Z}
                  (Re Sigma and Z are NaN if not printed, i.e. iverbosity = 0)
  '''
  efermi, fsthick = None, None
  kcoords, states = {}, {}
  temp, ik, rows = None, None, None
  with open(fname, 'r') as f:
    for line in f:
      m = _OUT_STATE.match(line)
      if m is not None:
        if rows is not None and ik is not None:
          rows.append((ik, int(m.group(1)), _num(m.group(3)), _num(m.group(4)), _num(m.group(5))))
        continue
      m = _OUT_KPT.match(line)
      if m is not None:
        ik = int(m.group(1))
        kcoords[ik] = tuple(_num(m.group(i)) for i in (2, 3, 4))
        continue
      m = _OUT_TEMP.match(line)
      if m is not None:
        temp = float(m.group(1))
        rows = states.setdefault(temp, [])
        ik = None
        continue
      m = _OUT_EF.search(line)
      if m is not None:
        efermi = _num(m.group(1))
        continue
      m = _OUT_FST.search(line)
      if m is not None:
        fsthick = _num(m.group(1))
  states = {t: np.array(r, dtype=np.float64).reshape(-1, 5) for t, r in states.items()}
  return {'efermi': efermi, 'fsthick': fsthick, 'kcoords': kcoords, 'states': states}


def readMuText(fname, temps, ttol=1e-3):
  '''
    Chemical potential per temperature from a text file with two columns,
    T [K] and mu [eV] ('#' starts a comment). Returns mu in the order of
    temps; every temperature must be present (tolerance ttol K).
  '''
  data = np.atleast_2d(np.loadtxt(fname, comments='#', dtype=np.float64))
  if data.shape[1] < 2:
    raise IOError('{}: need two columns, T [K] and mu [eV].'.format(fname))
  mus = []
  for t in temps:
    hit = np.flatnonzero(np.abs(data[:, 0] - t) <= ttol)
    if hit.size != 1:
      raise IOError('{}: {} entries for T = {} K (need exactly one).'.format(fname, hit.size, t))
    mus.append(data[hit[0], 1])
  return np.array(mus)


def convert(energyfile, linewidthfiles, outname, epwout=None, efermi=None, fsthick=None,
            fillerscale=1.0, floor=1e-6, etol=1e-3, ktol=1e-5, usez=False, zclip=False,
            overwrite=False, mu=None):
  '''
    Build a LinReTraCe scattering file from EPW self-energies.

    energyfile     : LinReTraCe energy file whose k-points were given to EPW (filkf)
    linewidthfiles : list of linewidth.elself.<T>K files (one per temperature)
    epwout         : main EPW output; source of Ef, fsthick, k coordinates and Z
    efermi         : Fermi energy of the EPW run [eV] (overrides epwout)
    fsthick        : Fermi window of the EPW run [eV] (overrides epwout)
    fillerscale    : states outside the window get fillerscale * max Gamma of that T
    floor          : lower bound of Gamma [eV]
    etol           : tolerance of |E_EPW + Ef - E_LRTC| [eV]
    ktol           : tolerance of the k-point coordinates (modulo 1)
    usez           : take Z of states inside the window from epwout (else Z = 1)
    zclip          : clip Z > 1 to 1 instead of refusing
    mu             : chemical potential stored for each temperature [eV, absolute]:
                     None -> the Fermi energy of the EPW run at every temperature;
                     a number -> that value; a sequence -> one value per temperature,
                     in ascending temperature order; a file name -> text file with
                     columns T [K] and mu [eV] (readMuText). Used by the kernel with
                     [TempMode] MuFromScatteringFile = T.

    Gamma = |Im Sigma| (a half-width) in eV. The states that received EPW
    values (inside the window at every temperature) are recorded in the
    dataset .lepw/inside [spins, nkp, nbands], ignored by the kernel and
    used by `lepw analyse`. Returns a summary dict.
  '''
  scat = FullScattering(energyfile)
  spins, nkp, nbands = scat.getDependencies()
  if spins != 1:
    raise IOError('EPW self-energies are spin-degenerate; the energy file has {} spin channels.'.format(spins))
  elrtc = scat.getEnergies()[0]
  kgrid = np.asarray(scat.getMomentumGrid(), dtype=np.float64)

  out = readEpwOutput(epwout) if epwout is not None else None
  if efermi is None:
    efermi = out['efermi'] if out is not None else None
  if fsthick is None:
    fsthick = out['fsthick'] if out is not None else None
  if efermi is None or fsthick is None:
    raise IOError('Fermi energy and Fermi window of the EPW run are needed: '
                  'give the EPW output or --efermi and --fsthick.')
  if usez and out is None:
    raise IOError('Z is read from the EPW output; give it with --epw-out.')

  data = sorted((readLinewidth(f) for f in linewidthfiles), key=lambda d: d[0])
  temps = np.array([d[0] for d in data])
  if len(temps) == 0:
    raise IOError('No linewidth files given.')
  if len(np.unique(temps)) != len(temps):
    raise IOError('Duplicate temperatures among the linewidth files: {}'.format(temps))
  if out is not None and out['states']:
    missing = [t for t in temps if not any(abs(t - s) < 1e-3 for s in out['states'])]
    if missing:
      raise IOError('Temperatures {} K have a linewidth file but no block in {}.'.format(missing, epwout))

  # k-point coordinates printed by EPW must be those of the energy file
  kdev = 0.0
  if out is not None and out['kcoords']:
    iks = np.array(sorted(out['kcoords']))
    if iks.max() > nkp:
      raise IOError('EPW k-point index {} exceeds the {} k-points of {}.'.format(iks.max(), nkp, energyfile))
    diff = np.array([out['kcoords'][i] for i in iks]) - kgrid[iks-1]
    kdev = np.abs(diff - np.rint(diff)).max()
    if kdev > ktol:
      raise IOError('EPW k-points differ from those of {} by up to {:.2e} (crystal coordinates). '
                    'Was filkf written from this energy file?'.format(energyfile, kdev))

  nt = len(temps)
  gamma = np.zeros((nt, 1, nkp, nbands), dtype=np.float64)
  zqp = np.ones_like(gamma)
  insideall = np.ones((nkp, nbands), dtype=bool)
  summary = {'temps': temps, 'efermi': efermi, 'fsthick': fsthick, 'kdev': kdev,
             'edev': 0.0, 'inside': [], 'filler': [], 'gmin': [], 'gmax': [], 'zclipped': 0}

  for it, (temp, ik, ibnd, ener, imsig) in enumerate(data):
    if ik.min() < 1 or ik.max() > nkp:
      raise IOError('T = {} K: k-point indices {}..{} outside 1..{}.'.format(temp, ik.min(), ik.max(), nkp))
    if ibnd.min() < 1 or ibnd.max() > nbands:
      raise IOError('T = {} K: band indices {}..{} outside 1..{}.'.format(temp, ibnd.min(), ibnd.max(), nbands))
    k0, b0 = ik - 1, ibnd - 1
    edev = np.abs(ener + efermi - elrtc[k0, b0])
    summary['edev'] = max(summary['edev'], edev.max())
    if edev.max() > etol:
      worst = np.argmax(edev)
      raise IOError('T = {} K: EPW energy of k-point {}, band {} differs from the energy file by {:.2e} eV '
                    '(Ef = {} eV). Same Wannier Hamiltonian, Fermi energy and k-point list?'
                    .format(temp, ik[worst], ibnd[worst], edev[worst], efermi))
    inside = np.abs(ener) <= fsthick * (1.0 + 1e-9)
    if not np.any(inside):
      raise IOError('T = {} K: no state inside the Fermi window of {} eV.'.format(temp, fsthick))
    gin = np.abs(imsig[inside]) * 1e-3
    filler = fillerscale * gin.max()
    gamma[it, 0] = filler
    gamma[it, 0, k0[inside], b0[inside]] = gin
    mask = np.zeros((nkp, nbands), dtype=bool)
    mask[k0[inside], b0[inside]] = True
    insideall &= mask
    summary['inside'].append(int(inside.sum()))
    summary['filler'].append(filler)
    summary['gmin'].append(gin.min())
    summary['gmax'].append(gin.max())

    if usez:
      block = out['states'][min(out['states'], key=lambda s: abs(s - temp))]
      zmap = np.full((nkp, nbands), np.nan)
      zmap[block[:,0].astype(int) - 1, block[:,1].astype(int) - 1] = block[:,4]
      zin = zmap[k0[inside], b0[inside]]
      if np.any(np.isnan(zin)):
        raise IOError('T = {} K: Z missing for {} states inside the window (iverbosity = 1 needed).'
                      .format(temp, int(np.isnan(zin).sum())))
      if np.any(zin <= 0.0):
        raise IOError('T = {} K: {} states with Z <= 0.'.format(temp, int((zin <= 0).sum())))
      above = zin > 1.0
      if np.any(above):
        if not zclip:
          raise IOError('T = {} K: {} states with Z > 1 (max {:.3f}); a linearised Z must lie in (0, 1]. '
                        'Use --z-clip to set them to 1.'.format(temp, int(above.sum()), zin.max()))
        summary['zclipped'] += int(above.sum())
        zin = np.minimum(zin, 1.0)
      zqp[it, 0, k0[inside], b0[inside]] = zin

  gamma = np.maximum(gamma, floor)
  scat.defineTemperatureList(temps)
  if isinstance(mu, (str, os.PathLike)):
    mu = readMuText(mu, temps)
  summary['mu'] = scat.defineChemicalPotentialList(efermi if mu is None else mu)
  scat.defineScatteringRates(gamma, qpweight=zqp if usez else None)
  scat.createOutput(outname, overwrite=overwrite)
  with h5py.File(outname, 'r+') as h5:
    h5['.lepw/inside'] = insideall[None, ...].astype(np.int8)
    h5['.lepw/efermi'] = efermi
    h5['.lepw/fsthick'] = fsthick
  return summary
