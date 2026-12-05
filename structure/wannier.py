#! /usr/bin/env python

from __future__ import print_function, division, absolute_import
import os
import re
import glob
import sys
import logging
logger = logging.getLogger(__name__)

from structure.auxiliary import progressBar
from structure.dft       import DftCalculation
from structure.es        import ElectronicStructure
from structure.inout     import h5output
from structure.auxiliary import levicivita
from structure.units     import bohr2angstrom
from structure.w90input  import readWin, winLattice, winAtoms, woutAtoms, speciesNumbers
from structure.irreducible import irreducibleMesh, starsOnGrid, pointGroup

import numpy as np

class Wannier90Calculation(DftCalculation):
  '''
  Wannier90 calculation class which reads all the relevant information
  hopping parameteres
  lattice vectors
  kmesh
  to _calculate_ the energy dispersion, band velocities and band curvatures
  this allows (after rotation into the Kohn Sham basis) to create
  intra + inter band optical elements ~ velocities**2
  intra + inter band magnetic optical elements ~ velocities**2 * curvature
  '''

  def __init__(self, directory, charge, soc, woutcentres=False, **kwargs):
    '''
      woutcentres : take the positions for the generalised Peierls correction
                    from the final Wannier centres in case.wout* instead of
                    the projection centres in case.nnkp (see _readNnkp).
    '''
    logger.info("\nInitializing Wannier90 calculation.")
    super(Wannier90Calculation, self).__init__()
    self.directory   = directory
    self.charge      = charge
    self.soc         = soc
    self.woutcentres = woutcentres

    if isinstance(self.charge, float):
      if self.charge < 0: raise ValueError('Provided charge must be >= 0')

    if not os.path.exists(self.directory):
      raise IOError("Supplied path does not exist: " + self.directory)
    if not os.path.isdir(self.directory):
      raise IOError("Supplied path is not a directory: " + self.directory)

    self._defineCase()        # filename prefix
    self._defineFiles()       # define all possible hr file variants
    self._detectCalculation() # check which hr files we have -> calculation type
    self._checkFiles()        # check if all files are okay
    logger.info("Files successfully loaded.")

    ''' and some flags '''
    self.opticdiag  = True
    self.bopticdiag = True
    self.customMesh = False

    ''' symmetry check of the interpolated bands (_checkStarSpread) [eV] '''
    self.symtol    = 0.01
    self.symwindow = 1.0

    ''' define the usual spin resolved arrays '''
    self.energies        = []
    self.velocities      = []
    self.curvatures      = []
    self.opticalDiag     = []
    self.BopticalDiag    = []
    self.opticalMoments  = []
    self.BopticalMoments = []

  def readData(self):
    ''' get the lattice vectors, number of k-points
        number of projections, projection centers,
        hopping parameters '''
    try:
      self._readWout()
    except:
      # informational only: case.nnkp is in Angstrom whatever case.wout says
      logger.warning('Could not read the length unit from case.wout* (not needed for units).')
      self.lengthscale = 1.0
    self._readWin()
    self._readNnkp()
    self._readHr()
    logger.info("Files successfully read.")

    if self.nproj > 1:
      self.opticfull  = True
      self.bopticfull = True

    # internal variables stemming from DFTcalculations
    self.energyBandMax  = self.nproj
    self.opticalBandMin = 0
    self.opticalBandMax = self.nproj

    if isinstance(self.charge, float):
      # maximum: electrons per band (weightsum) x bands x spin channels
      if self.charge > self.weightsum*self.nproj*self.spins:
        raise IOError('Provided charge is larger than possible in projected bands.')

    minarr = np.array([np.min(self.kpoints[:,i]) for i in range(3)])
    if np.any(minarr > 0):
      self.kshift = True
    else:
      self.kshift = False
    maxarr = np.array([np.max(self.kpoints[:,i]) for i in range(3)])
    spacing = (1-maxarr+minarr) # minarr is > 0 for shifted grids
    self.nkx, self.nky, self.nkz = [int(np.around(1./i)) for i in spacing]
    self.w90mesh = (self.nkx, self.nky, self.nkz) # Wannier90 k-mesh; kept when --kmesh overrides
    logger.info("   Momentum Grid:  {} x {} x {}".format(self.nkx,self.nky,self.nkz))
    logger.info("   Momentum Shift: {}".format(self.kshift))

    if not (self.nkx*self.nky*self.nkz == self.nkp):
      raise IOError('{}: the kpoints block must hold the full Monkhorst-Pack grid '
                    '({} points found, {} x {} x {} expected).'.format(
                    self.fnnkp, self.nkp, self.nkx, self.nky, self.nkz))

    self._defineDimensions()
    logger.info("   Number of dimensions: {}".format(self.ndim))

    self.multiplicity = np.ones((self.nkp,), dtype=int)
    self.weights = self.multiplicity * self.weightsum / (self.nkx*self.nky*self.nkz)
    # wannier90 should always give us a reducible grid
    self.irreducible = False

  def setCustomKmesh(self, custom_kpoints, custom_weights, dims=None, symop=None):
    '''
      Replace the Wannier90 k-mesh with a caller-supplied one (fractional
      coordinates + integration weights).  Used by the adaptive mesh
      refinement, which hands over an irregular, locally subdivided mesh.

      Must be called AFTER readData(): the grid dimensions nkx/nky/nkz that
      readData() derives from the nnkp k-points are overwritten with the
      custom-mesh convention (1,1,1).  *dims* (typically .unitcell/dims of
      the coarse HDF5) is adopted verbatim when given, so that the refined
      file inherits the dimensionality of the parent calculation; without it
      the dimensions are inferred from the k-point spread.  Points are mapped
      into the primitive reciprocal cell [0,1)^3.  The total weight is
      expected to be conserved by the caller and is checked against weightsum.

      *symop* (.unitcell/symop of the coarse HDF5) marks the mesh as an
      IRREDUCIBLE wedge: computeHamiltonian then takes the symmetrising path
      (selected by self.symmetrize) and group-averages the optical / B-field
      moments over the star of every k-point.  Without it the mesh is assumed
      to cover the full BZ.  self.irreducible stays False in both cases: a
      custom mesh is never a regular grid, so its weights can only come from
      the explicit .kmesh/weights dataset.  See
      ElectronicStructure._setCustomSymmetries for why this matters.

      NOTE: a custom mesh is NOT a regular grid.  Any code path that indexes
      k-points by grid address (e.g. the disorder extension, which builds
      shape=(nkx,nky,nkz) index maps) must refuse to run on it; the
      customMesh flag set here is the hook for that check.
    '''

    custom_kpoints = np.asarray(custom_kpoints, dtype=np.float64)
    custom_weights = np.asarray(custom_weights, dtype=np.float64).ravel()

    if custom_kpoints.ndim != 2 or custom_kpoints.shape[1] != 3:
      raise ValueError('Custom k-points must be an Nx3 array (fractional coordinates).')
    if custom_weights.shape[0] != custom_kpoints.shape[0]:
      raise ValueError('Custom weights must have the same length as the k-points.')

    self.kpoints      = self._checkBrillouinZone(custom_kpoints, 'lwann custom k-mesh')
    self.weights      = custom_weights
    self.nkp          = self.kpoints.shape[0]
    self.multiplicity = np.ones((self.nkp,), dtype=int)
    self.customMesh   = True

    # custom-mesh convention (as in structure/tb.py): no regular grid exists
    self.nkx = self.nky = self.nkz = 1
    self._defineDimensionsFromKpoints(self.kpoints, dims=dims)
    self._setCustomSymmetries(symop)

    wsum = float(np.sum(self.weights))
    if not np.isclose(wsum, float(self.weightsum), rtol=1e-10, atol=1e-12):
      logger.warning('Custom k-mesh weights sum to {} but weightsum is {}.'.format(
                     wsum, self.weightsum))

    logger.info('   Custom k-mesh set: {} k-points, {} dimensions.'.format(
                self.nkp, self.ndim))

  def expandKmesh(self, kmesh, kirr=False):
    '''
      Instead of the kmesh found in the Wannier90 calculation
      define a new one. also redefine multiplicities and weights
    '''

    logger.info('Overwriting kmesh information with provided one: {}'.format(kmesh))
    raise_error = False
    if self.nkx == self.nky and kmesh[0] != kmesh[1]:
        raise_error = True
    if self.nkx == self.nkz and kmesh[0] != kmesh[2]:
        raise_error = True
    if self.nky == self.nkz and kmesh[1] != kmesh[2]:
        raise_error = True

    for iknew, ikold in zip(kmesh, [self.nkx, self.nky, self.nkz]):
      if iknew < 1: raise_error = True
      if ikold == 1 and not (iknew == 1): raise_error = True

    if raise_error:
      raise IOError('Provided kmesh does not conform to original kmesh')

    self.nkx, self.nky, self.nkz = kmesh
    self.nkp = self.nkx*self.nky*self.nkz

    self._kmeshx = np.linspace(0,1,self.nkx,endpoint=False)
    self._kmeshy = np.linspace(0,1,self.nky,endpoint=False)
    self._kmeshz = np.linspace(0,1,self.nkz,endpoint=False)

    if self.kshift:
      self._kmeshshift = []
      for ik in [self.nkx,self.nky,self.nkz]:
        if ik > 1:
          self._kmeshshift.append(1./ik/2.)
        else:
          self._kmeshshift.append(0.0)
      self._kmeshshift = np.array(self._kmeshshift, dtype=np.float64)

    self.kpoints = []
    for ikx in self._kmeshx:
      for iky in self._kmeshy:
        for ikz in self._kmeshz:
          self.kpoints.append([ikx,iky,ikz])
    self.kpoints = np.array(self.kpoints)
    if self.kshift: self.kpoints += self._kmeshshift[None,:]

    self.multiplicity = np.ones((self.nkp,), dtype=int)
    self.weights = self.multiplicity * self.weightsum / (self.nkx*self.nky*self.nkz)

  def _readStructure(self):
    '''
      Atomic structure for spglib: lattice from case.nnkp (the lattice of
      case_hr.dat), atoms from atoms_frac / atoms_cart of case.win, else from
      the atom table of case.wout.  unit_cell_cart, if present, must agree
      with case.nnkp.
    '''
    if hasattr(self, 'atomnumbers'):
      return
    lattice = np.asarray(self.rvec, dtype=np.float64)
    winlat  = winLattice(self.winblocks)
    if winlat is not None:
      if not np.allclose(winlat, lattice, rtol=0, atol=1e-4*np.abs(lattice).max()):
        raise IOError('unit_cell_cart of {} differs from real_lattice of {}:\n{}\n{}'.format(
                      self.fwin, self.fnnkp, winlat, lattice))
    atoms  = winAtoms(self.winblocks, winlat if winlat is not None else lattice)
    source = self.fwin
    if atoms is None:
      for fwout in self.fwoutaccess:
        if os.path.isfile(fwout):
          atoms, source = woutAtoms(fwout), fwout
          break
    if atoms is None:
      raise IOError('Symmetry analysis needs the atomic positions: neither atoms_frac / atoms_cart '
                    'in case.win nor an atom table in case.wout.')
    self.atomlabels, self.atompositions = atoms
    self.atomnumbers = speciesNumbers(self.atomlabels)
    logger.info('   Atomic structure from {}: {} atoms, species {}'.format(
                source, len(self.atomlabels), ' '.join(sorted(set(self.atomlabels)))))

  def setIrreducibleKmesh(self, kmesh=None):
    '''
      Irreducible wedge of the regular grid (kmesh, else the case.nnkp grid)
      with the point group of the structure (spglib, structure/irreducible.py,
      as ltb).  computeHamiltonian then expands every point into its star,
      and outputData checks the symmetry of the interpolated bands
      (_checkStarSpread).
    '''
    if kmesh is not None:
      self.expandKmesh(np.asarray(kmesh, dtype=int))
    self._readStructure()

    kgrid    = np.array([self.nkx, self.nky, self.nkz], dtype=int)
    is_shift = np.array([int(self.kshift and nk > 1) for nk in kgrid], dtype=int)
    mesh = irreducibleMesh(self.rvec, self.atompositions, self.atomnumbers, kgrid,
                           is_shift, self.dims, canonicalize=True)
    if mesh['non_standard']:
      raise IOError('Non-standardised unit cell: the point-group operations are not integer '
                    'matrices in this basis. Use the reducible mesh.')
    if not starsOnGrid(mesh['kpoints'], mesh['symop'], kgrid, is_shift):
      raise IOError('The {} x {} x {} grid{} is not invariant under the point group of the '
                    'structure ({} operations, space group {}). Use a grid with equal divisions '
                    'along symmetry-equivalent directions, or the reducible mesh.'.format(
                    self.nkx, self.nky, self.nkz, ' (shifted)' if self.kshift else '',
                    mesh['symop'].shape[0], mesh['spacegroup']))

    self.kpoints      = mesh['kpoints']
    self.nkp          = self.kpoints.shape[0]
    self.multiplicity = mesh['multiplicity']
    self.weights      = self.weightsum * self.multiplicity / float(np.sum(self.multiplicity))
    self.symop        = mesh['symop']
    self.invsymop     = np.linalg.inv(self.symop)
    self.nsym         = self.symop.shape[0]
    self.irreducible  = True
    logger.info('   Irreducible mesh: {} of {} k-points, {} symmetry operations.'.format(
                self.nkp, self.nkx*self.nky*self.nkz, self.nsym))

  def sampleStarSpread(self, nsample=200, seed=0):
    '''
      Symmetry check for any mesh: band energies at nsample random k-points
      (active dimensions only) and at all their star partners under the point
      group of the structure.  Stores the energies of the sampled points and
      the largest deviation over the star per band; reported by outputData.
    '''
    self._readStructure()
    symop = pointGroup(self.rvec, self.atompositions, self.atomnumbers, self.dims)
    rng   = np.random.default_rng(seed)
    kpts  = rng.random((nsample, 3)) * self.dims[None,:]
    redk  = (np.einsum('nji,bj->bni', symop, kpts) % 1).reshape(-1, 3)
    ee    = np.exp(2j*np.pi*np.einsum('ni,ri->nr', redk, self.rlist)) / self.rmultiplicity[None,:]
    self.sampledSpread, self.sampledEnergies = [], []
    for ispin in range(self.spins):
      ek  = np.linalg.eigvalsh(self._ftHamiltonian(ee, self.hrlist[ispin]))
      ek  = ek.reshape(nsample, symop.shape[0], -1)
      self.sampledEnergies.append(ek[:,0,:])
      self.sampledSpread.append(np.abs(ek - ek[:,:1,:]).max(axis=1))
    logger.info('   Symmetry check: {} random k-points, {} operations each.'.format(nsample, symop.shape[0]))

  def _edgeHopping(self):
    '''
      Decay of the hoppings at the edge of the Wannier90 supercell.

      The supercell is spanned by N_i a_i (N_i: k-mesh of case.nnkp); its
      Wigner-Seitz cell has the inscribed radius r_in, half the shortest
      supercell vector.  A hopping H_mn(R) = <m0|H|nR> spans the distance
      |R + tau_n - tau_m| between the Wannier centres (case.wout, else the
      projection centres of case.nnkp).  Hoppings that are
      not small beyond r_in are aliased by the Fourier interpolation: the
      Wannier90 k-mesh is too coarse.

      Returns (largest |H_mn(R)| / ndegen with distance >= r_in,
               largest |H_mn(R)| / ndegen of all non-local terms, r_in), in eV and Ang.
    '''
    rvec  = np.asarray(self.rvec, dtype=np.float64)
    scell = np.asarray(self.w90mesh, dtype=np.float64)[:,None] * rvec
    n     = np.arange(-3, 4)
    combo = np.array(np.meshgrid(n, n, n, indexing='ij')).reshape(3,-1).T
    combo = combo[np.any(combo != 0, axis=1)]
    r_in  = 0.5 * np.linalg.norm(combo @ scell, axis=1).min()

    ''' final Wannier centres where available (case.wout): they define the
        functions of case_hr.dat; projection centres otherwise '''
    tau   = self._readWannierCentres()
    if tau is None:
      tau = self.plist
    tau   = np.asarray(tau, dtype=np.float64)
    dtau  = tau[None,:,:] - tau[:,None,:]                  # tau_n - tau_m, (m, n, 3)
    edge, largest = 0.0, 0.0
    for ir, rr in enumerate(np.asarray(self.rlist, dtype=np.float64)):
      dist = np.linalg.norm((rr[None,None,:] + dtau) @ rvec, axis=-1)
      habs = np.zeros(dist.shape)
      for hr in self.hrlist:
        habs = np.maximum(habs, np.abs(hr[ir]) / self.rmultiplicity[ir])
      if np.any(dist > 1e-6):
        largest = max(largest, habs[dist > 1e-6].max())
      if np.any(dist >= r_in):
        edge = max(edge, habs[dist >= r_in].max())
    return edge, largest, r_in

  def _wsCorrected(self):
    '''
      True if case_hr.dat was written with use_ws_distance and
      write_ndegen_applied (Wannier90 >= 4.0.3): the header of
      case_wsvec.dat records both.
    '''
    for fhr in self.fhraccess:
      fws = str(fhr).replace('_hr.dat', '_wsvec.dat')
      try:
        with open(fws, 'r') as f:
          header = f.readline().lower().replace(' ', '')
      except IOError:
        return False
      if 'use_ws_distance=.true.' not in header or 'write_ndegen_applied=.true.' not in header:
        return False
    return True

  def _checkStarSpread(self):
    '''
      Report the symmetry breaking of the interpolated bands near the Fermi
      level: the largest deviation |E_n(Sk) - E_n(k)| over the star of every
      k-point, for states within symwindow of mu.  On a symmetrised mesh
      (irreducible or refined wedge) the run stops above symtol; for the
      sampled check of a reducible mesh it warns.
    '''
    sources = []
    if getattr(self, 'starSpread', None):
      sources.append(('mesh', self.energies, self.starSpread, True))
    if getattr(self, 'sampledSpread', None):
      sources.append(('sampled', self.sampledEnergies, self.sampledSpread, False))
    if not sources:
      return

    edge, inter, r_in = self._edgeHopping()
    for label, energies, spreads, stop in sources:
      inwin, allmax = [], 0.0
      for ek, sk in zip(energies, spreads):
        ek, sk = np.asarray(ek), np.asarray(sk)
        allmax = max(allmax, float(sk.max()))
        inwin.append(sk[np.abs(ek - self.mu) <= self.symwindow])
      inwin = np.concatenate([w.ravel() for w in inwin])
      winmax = float(inwin.max()) if inwin.size else 0.0
      logger.info('Symmetry of the interpolated bands ({} k-points): largest star spread '
                  '{:.3f} meV within {:g} eV of mu, {:.3f} meV over all bands.'.format(
                  label, 1e3*winmax, self.symwindow, 1e3*allmax))
      logger.info('   Largest hopping beyond the inscribed radius of the Wannier90 supercell '
                  '({:.2f} Ang): {:.2f} meV ({:.1e} of the largest hopping).'.format(
                  r_in, 1e3*edge, edge/inter if inter > 0 else 0.0))
      if winmax <= self.symtol:
        continue
      remedies = ['a denser Wannier90 k-mesh (mp_grid; repeat the non-self-consistent DFT step '
                  'and Wannier90); the largest hopping beyond the inscribed radius of the Wannier90 '
                  'supercell is {:.1f} meV'.format(1e3*edge)]
      if not self._wsCorrected():
        remedies.append('use_ws_distance = .true. and write_ndegen_applied = .true. (Wannier90 >= 4.0.3)')
      remedies += ['a frozen window (dis_froz_max) that covers the energy range of transport',
                   'symmetry-adapted Wannier functions (site_symmetry = .true., Quantum ESPRESSO)']
      message = ('Star spread of the band energies within {:g} eV of the Fermi level: {:.1f} meV, '
                 'above the tolerance of {:.1f} meV.\n'
                 'The interpolated Wannier bands do not have the symmetry of the structure. '
                 'They are exact only on the Wannier90 k-mesh; in between, the interpolation '
                 'error differs between symmetry-equivalent points.\n'
                 'To reduce it, in order of impact:\n{}\n'
                 'A magnetic or hand-built Hamiltonian may also have a lower symmetry than '
                 'the structure.').format(self.symwindow, 1e3*winmax, 1e3*self.symtol,
                 '\n'.join('  {}. {}'.format(i+1, r) for i, r in enumerate(remedies)))
      if stop:
        raise IOError(message + '\nOtherwise use a reducible mesh, or raise the tolerance with --sym-tol.')
      logger.warning('\n' + message + '\nThe reducible mesh averages this error over the Brillouin '
                     'zone; an irreducible mesh would not.\n')

  def readWien2k(self):
    '''
      Read Wien2K struct and klist file as new kmesh
    '''

    self.fstruct = self.case+'.struct'
    self.fklist = self.case+'.klist'

    self._readWien2kStruct()
    self._computePrimitiveSymmetries()
    self._readWien2kKlist()
    self._detectKshift()

  def _readWien2kKlist(self):
    '''
    Read the kpoint list.
    Read the multiplicity.
    Define the weights.
    '''

    logger.info("Wien2K reading: {}".format(self.fklist))
    with open(str(self.fklist), 'r') as klist:
      # first we get the divisor
      firstline = klist.readline()
      pos1 = firstline.find('(')+1
      pos2 = firstline.find(')')
      divisor = []
      divisor.append(int(firstline[pos1:pos1+3]))
      divisor.append(int(firstline[pos1+3:pos1+6]))
      divisor.append(int(firstline[pos1+6:pos1+9]))
      divisor = np.array(divisor, dtype=int)

      raise_error = False
      if self.nkx == self.nky and divisor[0] != divisor[1]:
          raise_error = True
      if self.nkx == self.nkz and divisor[0] != divisor[2]:
          raise_error = True
      if self.nky == self.nkz and divisor[1] != divisor[1]:
          raise_error = True

      for iknew, ikold in zip(divisor, [self.nkx, self.nky, self.nkz]):
        if iknew < 1: raise_error = True
        if ikold == 1 and not (iknew == 1): raise_error = True

      if raise_error:
        raise IOError('Provided kmesh does not conform to original kmesh')

      self.nkx, self.nky, self.nkz = divisor
      # determine dimension whether we find '1's in the divisor
      self.dims = np.logical_not(divisor == np.ones(3, dtype=int))
      self.ndim = 3 - np.sum(divisor == np.ones(3, dtype=int))

      # now we reset the file
      klist.seek(0)

      myklist = []
      mymult  = []
      for line in klist:
        if ("END" in line):
          break
        else:
          kx   = float(line[10:20])
          ky   = float(line[20:30])
          kz   = float(line[30:40])
          mult = int(float(line[50:55]))
          myklist.append([kx,ky,kz])
          mymult.append(mult)
      else: # if we did not find the break condition
        raise IOError('Wien2k {}: Did not find END statement.'.format(str(self.fklist)))

    self.kpoints = np.array(myklist, dtype=np.float64)
    self.multiplicity = np.array(mymult, dtype=int)
    self.weights = self.weightsum * self.multiplicity / float(np.sum(self.multiplicity))
    self.nkp = self.kpoints.shape[0]
    self.irreducible = not (self.nkx*self.nky*self.nkz == self.nkp)

    '''
        the kx ky kz refer to cartesian coordinates
        we need to transform them back to 'internal' ones where
        each k-value refers to a fraction of the reciprocal lattice vector
    '''

    # Gx = np.max(np.abs(self.kvec[:,0])) # maximum x entry
    # Gy = np.max(np.abs(self.kvec[:,1])) # maximum y entry
    # Gz = np.max(np.abs(self.kvec[:,2])) # maximum z entry
    # -> numpy version of that code:
    G = np.array([np.max(np.abs(self.kvec[:,i])) for i in range(3)])

    for i in range(self.nkp):
      self.kpoints[i,:] *= G / divisor # -> Cartesian
      # solve G x = cartesian to get internal
      # multiply and divide by divisor to maximize accuracy
      self.kpoints[i,:] = np.around(np.linalg.solve(self.kvec, self.kpoints[i,:]) * divisor).astype(int)
      self.kpoints[i,:] /= divisor

    logger.info("   Wien2K number of dimensions: {}".format(self.ndim))
    logger.info("   Wien2K number of k-points: {}".format(self.nkp))

  def _readWien2kStruct(self):
    '''
    Read the number of inequivalent atoms.
    Necessary for the header of the energy files.
        Get the orthogonality of our system (check for 90 degree angles).
    '''

    logger.info("Wien2K Reading: {}".format(self.fstruct))
    with open(str(self.fstruct), 'r') as struct:
      # get the number of inequivalent atoms
      self.iatms = 0 # inequivalent atoms
      for line in struct:
        if line.startswith('ATOM'):
          self.iatms += 1

      if self.iatms == 0:
        raise IOError('Wien2k {}: Reading number of inequivalent atoms failed.'.format(str(self.fstruct)))
      else:
        logger.info("   Number of inequivalent atoms: {}".format(self.iatms))

      struct.seek(0)
      # get the number of symmetry operations
      for line in struct:
        if 'NUMBER OF SYMMETRY OPERATIONS' in line:
          self.nsym = int(line[:4])
          logger.info("   Number of symmetry operations: {}".format(self.nsym))
          break
      else:
        raise IOError('Wien2k {}: Reading number of symmetry operations failed.'.format(str(self.fstruct)))

      # without resetting we can continue reading the operations
      self.symop    = np.zeros((self.nsym,3,3), dtype=np.float64)
      self.invsymop = np.zeros((self.nsym,3,3), dtype=np.float64)
      for isym in range(self.nsym):
        for i in range(3):
          temp = struct.readline()
          self.symop[isym,i,:] = np.array([temp[:2],temp[2:4],temp[4:6]], dtype=np.float64)
        struct.readline() # skip
        self.invsymop[isym] = np.linalg.inv(self.symop[isym])

      if struct.readline() != "": # exactly at the EOF
        raise IOError('Wien2K {} is not at the EOF after reading'.format(str(self.fstruct)))

      self._computeMomentumSymmetries()
      logger.debug('Symmetry operations')
      logger.debug(self.symop)

  def computeHamiltonian(self, peierlscorrection=True, kblock=None,
                         memory_budget_gb=None, intraonly=False,
                         bfield_intraonly=False, nobfield=False):
    ''' calculate e(r), v(r), c(r)
        we need to generate:
          self.energies[[nkp,nband]]
          self.velocties[[nkp,nband,3]]
          self.curvatures[[nkp,nband,6]]
          self.opticalDiag[[nkp,nband,3/6]]  3 if ortho
          self.BopticalDiag[[nkp,nband,3,3,3]]
          self.opticalMoments[[nkp,nband,nband,3/6]]  3 if ortho
          self.BopticalMoments[[nkp,nband,nband,3,3,3]] + write output function

        Parameters
        ----------
        peierlscorrection : bool
          Include the generalised (multi-atomic) Peierls correction.
        kblock : int or None
          Number of k-points evaluated per pass on a reducible grid.  None
          (default) sizes the block from *memory_budget_gb*.  Results are
          independent of the block size.
        memory_budget_gb : float or None
          Budget [GB] for the transient per-block arrays.  None uses a
          quarter of the detected available memory (2 GB if undetectable).
        intraonly : bool
          Only the band-diagonal optical and B-field elements are needed.
          The full (nband x nband) moment arrays are then never allocated,
          which removes the dominant memory term for many-orbital models.
          Sets opticfull/bopticfull to False, matching outputData(intraonly).
        bfield_intraonly : bool
          Keep the full (inter-band) optical elements but only the
          band-diagonal B-field elements.  The full B-field array, 432 bytes
          per band pair and k-point, is the dominant output term; this keeps
          inter-band transport at zero field while dropping it.  Sets
          bopticfull to False, matching outputData(bfield_intraonly).
          Implied by intraonly.
        nobfield : bool
          Compute no B-field elements at all: the curvature Hamiltonian is
          never built and no B-field arrays are written.  Zero-field
          transport (conductivity, Seebeck, thermal conductivity) is
          unaffected; Hall, Nernst and magnetoresistance need the B-field
          elements.  Sets bopticdiag/bopticfull to False.  Combines with
          intraonly.

        Under intraonly, bfield_intraonly or nobfield the stored velocities and
        curvatures are band-diagonal only, (nkp, nband, 3) and (nkp, nband, 6):
        the full matrices are not read by any consumer of this class.
    '''

    logger.info('Calculating Hamiltonian')
    self.starSpread = [] # filled on the symmetrising branch, see _checkStarSpread

    if intraonly:
      # only band-diagonal elements are wanted -> never allocate the full
      # (nband x nband) moment arrays (see the kblock discussion below)
      self.opticfull  = False
      self.bopticfull = False
    if bfield_intraonly:
      self.bopticfull = False
    if nobfield:
      self.bopticdiag = False
      self.bopticfull = False
    bdiag = intraonly or bfield_intraonly or nobfield # B-field elements band-diagonal only (or none)

    ''' r vector for hv(k) in Cartesian coordinates'''
    prefactor_r = np.einsum('id,ri->dr', self.rvec, self.rlist)
    prefactor_r2 = np.zeros((6,self.nrp), dtype=np.float64)

    ''' r.r matrix for hc(k) in Cartesian coordinates -- we only need the upper triangle '''
    for idir, i, j in zip(range(6), [0,1,2,0,0,1], [0,1,2,1,2,2]):
      prefactor_r2[idir,:] = prefactor_r[i,:] * prefactor_r[j,:]

    # devine levicity matrix so we can use it in einsteinsummations
    levmatrix = np.zeros((3,3,3), dtype=np.float64)
    for i in range(3):
      for j in range(3):
        for k in range(3):
          levmatrix[i,j,k] = levicivita(i,j,k)

    for ispin in range(self.spins):

      # hamiltonian H(r)
      hr = self.hrlist[ispin] # self.nrp, self.nproj, self.nproj
      # H(k), d_dk H(k) and d2_dk2 H(k) are transient: the irreducible branch
      # builds its own red_* copies, the reducible branch allocates them per
      # k-block.  Allocating them here at full (nkp,nproj,nproj[,3/6]) size
      # cost 160*nproj^2 bytes per k-point for nothing.

      if self.irreducible or self.symmetrize:
        ''' irreducible grid : every k-point is expanded into its full star
            of nsym symmetry partners, all of them are evaluated, and the
            optical / B-field moments are the average over the star.

            The expansion is done for a BLOCK of irreducible k-points at a
            time, so that every einsum / eigh call sees a batch of
            (kblock * nsym) matrices instead of nsym.  The previous version
            looped over k-points in Python, which cost ~50x the reducible
            path on a 584-point mesh with nsym=48 -- almost entirely loop
            overhead on small matrices. '''

        nb   = self.nproj
        ndir = 3 if self.ortho else 9
        diag = np.arange(nb)

        kblock = self._resolveKblock(kblock, memory_budget_gb, nb, self.nrp,
                                     ndir, nsym=self.nsym,
                                     fullmoments=not intraonly,
                                     fullbfield=not bdiag, fullvelocities=False,
                                     bfield=not nobfield,
                                     label='k-blocking (symmetrised)')

        if intraonly:
          loc_opticalMoments  = np.zeros((self.nkp,nb,ndir), dtype=np.float64)
        else:
          loc_opticalMoments  = np.zeros((self.nkp,nb,nb,ndir), dtype=np.float64)
        if nobfield:
          loc_BopticalMoments = None
        elif bdiag:
          loc_BopticalMoments = np.zeros((self.nkp,nb,3,3,3), dtype=np.complex128)
        else:
          loc_BopticalMoments = np.zeros((self.nkp,nb,nb,3,3,3), dtype=np.complex128)

        loc_ek = np.zeros((self.nkp,nb), dtype=np.float64)
        loc_spread = np.zeros((self.nkp,nb), dtype=np.float64) # max_S |E_n(Sk) - E_n(k)|

        if peierlscorrection:
          # Jan's code snippet
          # generalized Peierls for multi-atomic unit-cells (and, obviously, supercells)
          # correction term: -1j (rho_l^alpha - rho_l'^alpha) H_ll' (k)
          distances = self.plist[:,None,:] - self.plist[None,:,:] # nproj nproj 3 -- w.r.t basis vectors
          ri_minus_rj = np.einsum('id,abi->abd', self.rvec, distances) # cartesian directions

        for k0 in range(0, self.nkp, kblock):
          k1 = min(k0 + kblock, self.nkp)
          nk = k1 - k0
          progressBar(k1, self.nkp, status='k-points')

          ''' generate reducible k-points and bring back to first BZ
              (nk, nsym, 3) -> flattened to (nk*nsym, 3) '''
          redk = np.einsum('nji,bj->bni', self.symop, self.kpoints[k0:k1]) # k_red = P^T . k_irr
          redk = (redk % 1).reshape(nk*self.nsym, 3)

          ''' generate hamiltonian '''
          red_rdotk = 2*np.pi*np.einsum('ni,ri->nr', redk, self.rlist)
          red_ee = np.exp(1j * red_rdotk) / self.rmultiplicity[None,:] # rmultiplicity takes care of double counting issues
          del red_rdotk, redk
          red_hk = self._ftHamiltonian(red_ee, hr)
          red_hk[np.abs(red_hk) < 1e-14] = 0.0

          red_hvk = self._ftHamiltonian(red_ee, hr, 1j*prefactor_r)

          if peierlscorrection:
            red_hvk += - 1j * red_hk[:,:,:,None] * ri_minus_rj[None,:,:,:]

          ''' generate curvature hamiltonian '''
          if not nobfield:
            red_hck = self._ftHamiltonian(red_ee, hr, -prefactor_r2)
            red_hck_mat = np.zeros((nk*self.nsym,nb,nb,3,3), dtype=np.complex128)
            red_hck_mat[:,:,:, [0,1,2,0,0,1], [0,1,2,1,2,2]] = red_hck[:,:,:,:]
            red_hck_mat[:,:,:, [1,2,2], [0,0,1]] = red_hck_mat[:,:,:,[0,0,1], [1,2,2]]
            del red_hck
          del red_ee

          ''' diagonalize all hamiltonians of the symmetry connected k-points '''
          red_ek, red_U = np.linalg.eigh(red_hk)
          red_ek = red_ek.real
          del red_hk

          ''' to get a full one-to-one comparison we need to sort these now:
              through the application of rotations pairs of columns and rows
              can be interchanged '''
          order  = np.argsort(red_ek, axis=1)
          red_ek = np.take_along_axis(red_ek, order, axis=1)
          red_U  = np.take_along_axis(red_U, order[:,None,:], axis=2)

          ''' the irreducible point itself is the first star member '''
          loc_ek[k0:k1,:] = red_ek.reshape(nk,self.nsym,nb)[:,0,:]
          ''' symmetry breaking of the interpolated bands over the star '''
          loc_spread[k0:k1,:] = np.abs(red_ek.reshape(nk,self.nsym,nb)
                                       - loc_ek[k0:k1,None,:]).max(axis=1)
          red_Uinv = np.linalg.inv(red_U)

          ''' transform velocity hamiltonian into Kohn Sham basis '''
          vel = self._rotateToBandBasis(red_Uinv, red_hvk, red_U)
          velconj = np.conjugate(vel)
          ''' transform curvature hamiltonian into Kohn Sham basis '''
          if not nobfield:
            curmat = self._rotateToBandBasis(red_Uinv, red_hck_mat, red_U)
            del red_hck_mat
          del red_hvk, red_U, red_Uinv, red_ek

          if intraonly:
            vel     = vel[:,diag,diag,:]
            velconj = velconj[:,diag,diag,:]
            if not nobfield:
              curmat  = curmat[:,diag,diag,:,:]

          ''' take the mean over the opt matrix (velocity squares) '''
          vk2 = velconj[...,[0,1,2,0,0,1]] * vel[...,[0,1,2,1,2,2]]
          vk2 = vk2.reshape((nk,self.nsym) + vk2.shape[1:]).mean(axis=1)

          if self.ortho:
            loc_opticalMoments[k0:k1,...] = vk2[...,:3].real
          else:
            loc_opticalMoments[k0:k1,...,:6] = vk2.real
            loc_opticalMoments[k0:k1,...,6:] = vk2[...,3:].imag
          del vk2

          ''' take the mean over the optb matrix '''
          #           epsilon_cij v_a v_i c_bj -> abc
          if not nobfield:
            if bfield_intraonly and not intraonly: # band-diagonal B-field only
              mb = self._bfieldMoment(levmatrix, velconj[:,diag,diag,:],
                                      vel[:,diag,diag,:], curmat[:,diag,diag,:,:])
            else:
              mb = self._bfieldMoment(levmatrix, velconj, vel, curmat)
            loc_BopticalMoments[k0:k1,...] = \
                mb.reshape((nk,self.nsym) + mb.shape[1:]).mean(axis=1)
            del mb, curmat
          del vel, velconj

        self.energies.append(loc_ek)
        self.starSpread.append(loc_spread)

        self.opticalMoments.append(loc_opticalMoments)
        self.BopticalMoments.append(loc_BopticalMoments)
        if intraonly:
          self.opticalDiag.append(loc_opticalMoments)
        else:
          self.opticalDiag.append(loc_opticalMoments[:,diag,diag,:])
        if bdiag:     # band-diagonal or None
          self.BopticalDiag.append(loc_BopticalMoments)
        else:
          self.BopticalDiag.append(loc_BopticalMoments[:,diag,diag,...])

      else:
        ''' reducible grid : evaluate h(k), hv(k), hc(k) in blocks of
            k-points.  Blocking is numerically transparent -- every quantity
            is local in k -- but it bounds the transient memory, which the
            previous single-shot version did not:

              exp(i r.k) alone is nkp x nrp complex128, i.e. 16 GB for
              1e5 k-points and 1e4 Wannier r-points, and the transient
              H(k)/U/curvature stack adds ~1e3 * nproj^2 bytes per k-point.

            What blocking cannot reduce are the OUTPUT arrays, which have to
            exist in full before h5output is called.  Their dominant term is
            BopticalMoments at 432*nproj^2 bytes per k-point; pass
            intraonly=True when only the band diagonal is needed. '''

        nb    = self.nproj
        ndir  = 3 if self.ortho else 9
        debug = logging.getLogger().isEnabledFor(logging.DEBUG)
        diag  = np.arange(nb)

        kblock = self._resolveKblock(kblock, memory_budget_gb, nb, self.nrp,
                                     ndir, nsym=1,
                                     fullmoments=not intraonly,
                                     fullbfield=not bdiag,
                                     fullvelocities=not bdiag,
                                     bfield=not nobfield, debug=debug)

        ''' output arrays (full size, unavoidable) '''
        ek_full = np.zeros((self.nkp, nb), dtype=np.float64)
        if nobfield:  # band-diagonal velocities, no curvatures / B-field
          vk_full = np.zeros((self.nkp, nb, 3), dtype=np.complex128)
          ck_full = None
          mb_full = None
        elif bdiag: # band-diagonal velocities / curvatures suffice
          vk_full = np.zeros((self.nkp, nb, 3), dtype=np.complex128)
          ck_full = np.zeros((self.nkp, nb, 6), dtype=np.complex128)
          mb_full = np.zeros((self.nkp, nb, 3, 3, 3), dtype=np.complex128)
        else:
          vk_full = np.zeros((self.nkp, nb, nb, 3), dtype=np.complex128)
          ck_full = np.zeros((self.nkp, nb, nb, 6), dtype=np.complex128)
          mb_full = np.zeros((self.nkp, nb, nb, 3, 3, 3), dtype=np.complex128)
        if intraonly:
          vel2_full = np.zeros((self.nkp, nb, ndir), dtype=np.float64)
        else:
          vel2_full = np.zeros((self.nkp, nb, nb, ndir), dtype=np.float64)

        ''' save the full hamiltonian and its derivatives
            if in debug mode and only for the reducible structure '''
        if debug:
          self.hk           = np.zeros((self.nkp, nb, nb),    dtype=np.complex128)
          self.hvk          = np.zeros((self.nkp, nb, nb, 3), dtype=np.complex128)
          self.hck          = np.zeros((self.nkp, nb, nb, 6), dtype=np.complex128)
          self.Ukohnsham    = np.zeros((self.nkp, nb, nb),    dtype=np.complex128)
          self.Uinvkohnsham = np.zeros((self.nkp, nb, nb),    dtype=np.complex128)

        if peierlscorrection:
          # Jan's code snippet
          # generalized Peierls for multi-atomic unit-cells (and, obviously, supercells)
          # correction term: -1j (rho_l^alpha - rho_l'^alpha) H_ll' (k)
          distances = self.plist[:,None,:] - self.plist[None,:,:] # nproj nproj 3 -- w.r.t basis vectors
          ri_minus_rj = np.einsum('id,abi->abd', self.rvec, distances) # cartesian directions

        complex_energies = False

        for k0 in range(0, self.nkp, kblock):
          k1   = min(k0 + kblock, self.nkp)
          kpts = self.kpoints[k0:k1]

          ''' FORUIERTRANSFORM hk = sum_r e^{i r.k} * weight(r) * h(r) '''
          rdotk = 2*np.pi*np.einsum('ki,ri->kr', kpts, self.rlist) # no scaling to recip vector / lattice vectors here ?
          ee    = np.exp(1j * rdotk) / self.rmultiplicity[None,:] # rmultiplicity takes care of double counting issues
          del rdotk
          hk  = self._ftHamiltonian(ee, hr)
          ''' FORUIERTRANSFORM hvk(j) = sum_r r_j e^{i r.k} * weight(r) * h(r) '''
          hvk = self._ftHamiltonian(ee, hr,  1j*prefactor_r)
          hck = None if nobfield else self._ftHamiltonian(ee, hr, -prefactor_r2)
          del ee

          if peierlscorrection:
            hvk += - 1j * hk[:,:,:,None] * ri_minus_rj[None,:,:,:]

          # eigk  : nkp, nproj
          # U     : nkp, nproj, nproj
          #       U[0, :, i] is the eigenvector corresponding to ek[0, i]
          # inv(U) @ hk @ U = ek
          ek, U = np.linalg.eigh(hk)

          ''' Sort eigenvalues from smallest to largest
              Required for detection of possible gaps '''
          order = np.argsort(ek, axis=1)
          ek    = np.take_along_axis(ek, order, axis=1)
          U     = np.take_along_axis(U, order[:,None,:], axis=2)

          ''' the velocities and curvatures are ordered according to e(k)
              due to the reordering of U '''
          Uinv = np.linalg.inv(U)

          if debug:
            self.hk[k0:k1]           = hk
            self.hvk[k0:k1]          = hvk
            self.hck[k0:k1]          = hck
            self.Ukohnsham[k0:k1]    = U
            self.Uinvkohnsham[k0:k1] = Uinv

          vk = self._rotateToBandBasis(Uinv, hvk, U)
          ck = None if nobfield else self._rotateToBandBasis(Uinv, hck, U)
          del hk, hvk, hck, U, Uinv

          if np.any(np.abs(ek.imag) > 1e-5):
            complex_energies = True

          ''' energies, velocities, curvatures '''
          ek_full[k0:k1] = ek.real
          if nobfield:
            vk_full[k0:k1] = vk[:,diag,diag,:]
          elif bdiag:
            vk_full[k0:k1] = vk[:,diag,diag,:]
            ck_full[k0:k1] = ck[:,diag,diag,:]
          else:
            vk_full[k0:k1] = vk
            ck_full[k0:k1] = ck

          ''' calculate optical elements'''
          vk_conj = np.conjugate(vk)

          # transform into matrix form
          nk_blk = k1 - k0
          if nobfield:
            curmat = None
          else:
            curmat = np.zeros((nk_blk, nb, nb, 3, 3), dtype=np.complex128)
            curmat[:,:,:, [0,1,2,0,0,1], [0,1,2,1,2,2]] = ck[:,:,:,:]
            curmat[:,:,:, [1,2,2], [0,0,1]] = curmat[:,:,:, [0,0,1], [1,2,2]]
          del ck

          if intraonly:
            vkd, vkcd = vk[:,diag,diag,:], vk_conj[:,diag,diag,:]
            curd = None if nobfield else curmat[:,diag,diag,:,:]
            vel2 = vkcd[:,:,[0,1,2,0,0,1]] * vkd[:,:,[0,1,2,1,2,2]]
            if self.ortho:
              vel2_full[k0:k1] = vel2[:,:,:3].real
            else:
              vel2_full[k0:k1,:,:6] = vel2.real
              vel2_full[k0:k1,:,6:] = vel2[:,:,3:].imag
            #           epsilon_cij v_a v_i c_bj -> abc
            if not nobfield:
              mb_full[k0:k1] = self._bfieldMoment(levmatrix, vkcd, vkd, curd)
            del vkd, vkcd, curd
          else:
            vel2 = vk_conj[:,:,:,[0,1,2,0,0,1]] * vk[:,:,:,[0,1,2,1,2,2]]
            if self.ortho:
              vel2_full[k0:k1] = vel2[:,:,:,:3].real
            else:
              vel2_full[k0:k1,:,:,:6] = vel2.real
              vel2_full[k0:k1,:,:,6:] = vel2[:,:,:,3:].imag
            #           epsilon_cij v_a v_i c_bj -> abc
            if nobfield:
              pass
            elif bfield_intraonly: # band-diagonal B-field only
              mb_full[k0:k1] = self._bfieldMoment(levmatrix, vk_conj[:,diag,diag,:],
                                                  vk[:,diag,diag,:], curmat[:,diag,diag,:,:])
            else:
              mb_full[k0:k1] = self._bfieldMoment(levmatrix, vk_conj, vk, curmat)
          del vk, vk_conj, vel2, curmat

        if complex_energies:
          logger.warning('Detected complex energies ... truncating')
        ''' apparently complex velocities and curvatures are allowed now '''

        self.energies.append(ek_full)
        self.velocities.append(vk_full)
        self.curvatures.append(ck_full)

        self.opticalMoments.append(vel2_full)
        self.BopticalMoments.append(mb_full)
        if intraonly: # already band-diagonal
          self.opticalDiag.append(vel2_full)
        else:
          self.opticalDiag.append(vel2_full[:,diag,diag,:])
        if bdiag:     # already band-diagonal (or None)
          self.BopticalDiag.append(mb_full)
        else:
          self.BopticalDiag.append(mb_full[:,diag,diag,...])

    ''' after spin loop : truncate possible unnecessary data '''
    if not self.ortho:
      truncate = True
      for ispin in range(self.spins):
        if np.any(np.abs(self.opticalMoments[ispin][...,6:]) > 1e-6):
          truncate = False
      if truncate:
        for ispin in range(self.spins):
          self.opticalMoments[ispin]  = self.opticalMoments[ispin][...,:6]
          self.opticalDiag[ispin]     = self.opticalDiag[ispin][...,:6]

  # def calcOptical(self):
  #   '''
  #     from the velocities and curvatures : calculate
  #     the optical elements and b-field optical elements
  #   '''

  #   logger.info('Calculating optical elements from derivatives')

  #   if self.irreducible: # requires symmetry operations
  #     for ispin in range(self.spins):

  #       rotsymop  = np.einsum('ij,njk,kl->nil',np.linalg.inv(self.kvec),self.invsymop,self.kvec)
  #       rotsymopT = np.einsum('ij,njk,kl->nli',np.linalg.inv(self.kvec),self.invsymop,self.kvec)
  #       for ikp in range(self.nkp):
  #         progressBar(ikp+1,self.nkp,status='k-points')

  #         vel     = self.velocities[0][ikp,:,:,:] # bands, bands, 3
  #         cur     = self.curvatures[0][ikp,:,:,:] # bands, bands, 6

  #         # put the curvatures into matrix form
  #         curmat  = np.zeros((self.energyBandMax,self.energyBandMax,3,3), dtype=np.complex128)
  #         curmat[:,:, [0,1,2,0,0,1], [0,1,2,1,2,2]] = cur[:,:,:]
  #         curmat[:,:, [1,2,2], [0,0,1]] = curmat[:,:, [0,0,1], [1,2,2]]

  #         # generate the transformed velocities and curvatures
  #         vk = np.einsum('nij,bpj->bpni',rotsymop,vel)
  #         vk_conj = np.conjugate(vk)
  #         ck = np.einsum('nij,bpjk,nkl->bpnil',rotsymop,curmat,rotsymopT) # bands, bands, nsym, 3, 3

  #         # take the mean over the squares
  #         vk2 = vk_conj[:,:,:,[0,1,2,0,0,1]] * vk[:,:,:,[0,1,2,1,2,2]]
  #         vk2 = np.mean(vk2,axis=2)

  #         if self.ortho:
  #           loc_opticalMoments[ikp,...] = vk2[...,:3].real
  #         else:
  #           loc_opticalMoments[ikp,:,:,:6] = vk2.real
  #           loc_opticalMoments[ikp,:,:,6:] = vk2[...,3:].imag

  #         #           epsilon_cij v_a v_i c_bj -> abc
  #         mb = np.einsum('zij,bpnx,bpni,bpnyj->bpnxyz',levmatrix,vk_conj,vk,ck)
  #         mb = np.mean(mb,axis=2)
  #         loc_BopticalMoments[ikp,...] = mb


  #       self.opticalMoments.append(loc_opticalMoments)
  #       self.BopticalMoments.append(loc_BopticalMoments)
  #       self.opticalDiag.append(loc_opticalMoments[:,np.arange(self.nproj),np.arange(self.nproj),:])
  #       self.BopticalDiag.append(loc_BopticalMoments[:,np.arange(self.nproj),np.arange(self.nproj),...])

  #   else:
  #     for ispin in range(self.spins):
  #       vel = self.velocities[ispin] # nkp, nproj, nproj, 3
  #       vel_conj = np.conjugate(vel)
  #       cur = self.curvatures[ispin] # nkp, nproj, nproj, 6

  #       # transform into matrix form
  #       curmat  = np.zeros((self.nkp,self.nproj,self.nproj,3,3), dtype=np.complex128)
  #       curmat[:,:,:, [0,1,2,0,0,1], [0,1,2,1,2,2]] = cur[:,:,:,:]
  #       curmat[:,:,:, [1,2,2], [0,0,1]] = curmat[:,:,:, [0,0,1], [1,2,2]]
  #       vel2 = vel_conj[:,:,:,[0,1,2,0,0,1]] * vel[:,:,:,[0,1,2,1,2,2]]
  #       if self.ortho:
  #         vel2 = vel2[:,:,:,:3].real
  #       else:
  #         temp = vel2.copy()
  #         vel2 = np.empty((self.nkp,self.nproj,self.nproj,9), dtype=np.float64)
  #         vel2[:,:,:,:6] = temp.real
  #         vel2[:,:,:,6:] = temp[:,:,:,:3].imag
  #       self.opticalMoments.append(vel2)
  #       vel2diag = vel2[:,np.arange(self.nproj),np.arange(self.nproj),:]
  #       self.opticalDiag.append(vel2diag)

  #         #           epsilon_cij v_a v_i c_bj -> abc
  #       mb = np.einsum('cij,knma,knmi,knmbj->knmabc',levmatrix,vel_conj,vel,curmat)
  #       self.BopticalMoments.append(mb)
  #       mbdiag = mb[:,np.arange(self.nproj),np.arange(self.nproj),:,:,:]
  #       self.BopticalDiag.append(mbdiag)


  def outputData(self, fname, mu=None, intraonly=False, bfield_intraonly=False):
    ''' call the output function
        intraonly        : write band-diagonal optical and B-field elements only
        bfield_intraonly : write full optical, band-diagonal B-field elements '''
    if intraonly:
      self.opticfull = False
      self.bopticfull = False
    if bfield_intraonly:
      self.bopticfull = False

    ''' we either get mu=None (with self.charge = number)
        or we get mu=0.0 with self.charge = None '''
    if mu is None:
      self._calcFermiLevel(mu)
    else:
      # determine charge for mu = 0.0
      self.charge = 0 # charge needs to be set to 0 in order for _calcOccupation to deliver the charge itself !
      self.charge_old = self._calcOccupation(mu, raiseError=False)
      logger.warning('\n\nDetermined charge in the projection: {}'.format(self.charge_old))

      # round to nearest integer (we expect an integer number of electrons from any type projection)
      self.charge = np.around(self.charge_old)

      if self.charge != self.charge_old:
        logger.warning('Rounding to nearest integer: {}\nIf this behavior is not intended provide the desired charge with --charge\n\n'.format(self.charge))
        self._calcFermiLevel() # find new mu
      else:
        self._calcFermiLevel(mu) # if charges agree, input mu is correct, just find the auxiliary info
    self._checkStarSpread()
    h5output(fname, self, self)

  def _defineCase(self):
    '''
    Get the Path prefix for a Wannier90 calculation
    case = /path/to/folder/calc/calc
    the files then can be described with case.fileending
    custom case -> path/custom.filending
    '''

    nnkp = os.path.join(self.directory,'*.nnkp')
    files = glob.glob(nnkp)
    if len(files) >= 1:
      if len(files) > 1:
        logger.warn('Detected more than 1 nnkp file in provided folder: Choosing {}'.format(files[0]))
      purennkp = os.path.basename(files[0])
      temp = purennkp.split('.')  # abc.def.nnkp -> [abc,def,nnkp]
      self.case = '.'.join(temp[:-1]) # abc.def
    else:
      raise IOError('Could not detect Wannier90 calculation: no *.nnkp file in {} '
                    '(it defines the seed name; wannier90.x -pp <seed> writes it).'.format(self.directory))
    self.case = os.path.join(self.directory,self.case)

  def _defineFiles(self):
    '''
      static file endings with varialbe file beginnings
    '''
    self.fhr     = self.case + '_hr.dat'
    self.fhrup   = self.case + '_hr.datup'
    self.fhrdn   = self.case + '_hr.datdn'

    self.fnnkp   = self.case + '.nnkp'

    self.fwin    = self.case + '.win'
    self.fwout   = self.case + '.wout'
    self.fwoutup = self.case + '.woutup'
    self.fwoutdn = self.case + '.woutdn'

  def _detectCalculation(self):
    '''
      Depending on the existance of hr file variations
      detect the type of calculation
      currently restricted to polarized and unpolarized
      self.calctype:  1 - spin polarized
                      2 - spin unpolarized
    '''

    if os.path.isfile(self.fhrup) and os.stat(str(self.fhrup)).st_size != 0 \
       and os.path.isfile(self.fhrdn) and os.stat(str(self.fhrdn)).st_size != 0:
      self.calctype = 1
      logger.info("Detected spin polarized calculation.")
    elif os.path.isfile(self.fhr) and os.stat(str(self.fhr)).st_size != 0:
      self.calctype = 2
      self.weightsum = 2
      self.spins = 1
      logger.info("Detected spin unpolarized calculation.")
    else:
      raise IOError("Error: No matching hr file combinations found")

    if self.soc:
      logger.info("Detected spin-orbit coupling flag. Adjusting weights accordingly.")

  def _checkFiles(self):
    '''
      Check that all necessary files are existing files and are not empty
      Also set the number of spins and weightsum accordingly.
    '''
    if not os.path.isfile(self.fnnkp):
      raise IOError('Error: case.nnkp is missing')
    if os.stat(str(self.fnnkp)).st_size == 0:
      raise IOError('Error: case.nnkp is empty.')

    if self.calctype == 1:
      self.weightsum = 1
      self.spins = 2
      self.fhraccess = [self.fhrup, self.fhrdn]
      self.fwoutaccess = [self.fwoutup, self.fwoutdn]
    elif self.calctype == 2:
      if self.soc:
        self.weightsum = 1
      else:
        self.weightsum = 2
      self.spins = 1
      self.fhraccess = [self.fhr]
      self.fwoutaccess = [self.fwout]

    for i in self.fhraccess:
      if not os.path.isfile(i):
        raise IOError('Error: case_hr.dat* is missing')
      if os.stat(i).st_size == 0:
        raise IOError('Error: case_hr.dat* is empty.')

  def _readWout(self):
    '''
      get the length unit Wannier90 used for case.wout* (keyword length_unit).
      Informational only: length_unit affects the .wout output alone, while
      case.nnkp is always written in Angstrom (see _readNnkp), so no length
      read by lwann is rescaled with it.
    '''

    self.lengthscale = []

    for fwout in self.fwoutaccess:
      logger.info("Reading: {}".format(fwout))
      with open(str(fwout), 'r') as wout:
        for line in wout:
          if 'Length Unit' in line:
            if 'Ang' in line:
              logger.info("   Length unit of .wout: Ang")
              self.lengthscale.append(1.0)
            else:
              logger.info("   Length unit of .wout: Bohr (case.nnkp is in Ang regardless)")
              self.lengthscale.append(bohr2angstrom)
            break
        else:
          raise IOError('Length scale not detected in case.wout* file')

    if len(self.lengthscale) == 2:
      if self.lengthscale[0] != self.lengthscale[1]:
        raise IOError('Up and Dn files have two different length scales')

    self.lengthscale = self.lengthscale[0]

  def _readWin(self):
    '''
      Read case.win (structure.w90input.readWin): fermi_energy if available;
      keywords and blocks are kept for the structure (_readStructure).
    '''

    self.eferfound = False # fermi_energy present in case.win
    self.winkeywords, self.winblocks = {}, {}
    if not os.path.isfile(self.fwin):
      logger.debug("{} not available.".format(self.fwin))
      self.efer = 0.0
      return

    self.efer = None
    logger.info("Reading: {}".format(self.fwin))
    self.winkeywords, self.winblocks = readWin(self.fwin)
    if 'fermi_energy' in self.winkeywords:
      value = self.winkeywords['fermi_energy']
      try:
        self.efer = float(value.split()[0].lower().replace('d', 'e'))
      except (ValueError, IndexError):
        raise IOError('{}: cannot read fermi_energy = {}'.format(self.fwin, value))

    if self.efer is not None:
      self.eferfound = True
      logger.info("   Fermi level: {} eV".format(self.efer))
    else:
      logger.info("   Fermi level not detected. Assuming 0 eV")
      self.efer = 0.0


  def _readNnkp(self):
    '''
      Retrieve all possible information from case.nnkp
      real lattice vector
      reciprocal lattice vector
      number of k-points
      array of k-points
      number of projections and the atomic position of each of them
    '''
    self.rvec = []
    logger.info("Reading: {}".format(self.fnnkp))
    with open(str(self.fnnkp),'r') as nnkp:
      self._seekNnkpBlock(nnkp, 'real_lattice')
      for i in range(3):
        line = nnkp.readline()
        rx, ry, rz = float(line[:12]), float(line[12:24]), float(line[24:36])
        self.rvec.append([rx,ry,rz])
      if not nnkp.readline().startswith('end real_lattice'):
        raise IOError('Wannier90 {} is not at the end of real_lattice after reading'.format(str(self.fnnkp)))
    # Wannier90 writes real_lattice in Angstrom and recip_lattice in 1/Angstrom
    # (2pi included) independent of length_unit, so no rescaling here
    self.rvec = np.array(self.rvec, dtype=np.float64)
    logger.debug('   real_lattice (rows): \n{}'.format(self.rvec))

    ''' if a_1 + a_2 + a_3 is a scaled vector of the maximal entries -> ortho '''
    sum_vecs = np.sum(self.rvec, axis=0) # a_1 + a_2 + a_3
    max_vecs = np.array([np.max(np.abs(self.rvec[:,i])) for i in range(3)]) # maximal entries
    ratio = sum_vecs / max_vecs
    self.ortho = np.all(np.isclose(ratio, ratio[0]))
    logger.info('   Orthogonal lattice: {}'.format(self.ortho))

    # V = (axb . c)
    self.vol = np.abs(np.dot(np.cross(self.rvec[0,:], self.rvec[1,:]),self.rvec[2,:]))
    logger.info('   Deduced volume: {}'.format(self.vol))


    self.kvec = []
    with open(str(self.fnnkp),'r') as nnkp:
      self._seekNnkpBlock(nnkp, 'recip_lattice')
      for i in range(3):
        line = nnkp.readline()
        kx, ky, kz = float(line[:12]), float(line[12:24]), float(line[24:36])
        self.kvec.append([kx,ky,kz])
      if not nnkp.readline().startswith('end recip_lattice'):
        raise IOError('Wannier90 {} is not at the end of recip_lattice after reading'.format(str(self.fnnkp)))
    self.kvec = np.array(self.kvec, dtype=np.float64)
    logger.debug('   recip_lattice (rows): \n{}'.format(self.kvec))

    with open(str(self.fnnkp),'r') as nnkp:
      self.kpoints = []
      self._seekNnkpBlock(nnkp, 'kpoints')
      self.nkp = int(nnkp.readline())
      logger.info('   Number of kpoints: {}'.format(self.nkp))
      for i in range(self.nkp):
        line = nnkp.readline()
        kx, ky, kz = float(line[:14]), float(line[14:28]), float(line[28:42])
        self.kpoints.append([kx,ky,kz])
      if not nnkp.readline().startswith('end kpoints'):
        raise IOError('Wannier90 {} is not at the end of kpoints after reading'.format(str(self.fnnkp)))
    self.kpoints = np.array(self.kpoints, dtype=np.float64)

    ''' projection centres (fractional), used for the generalised Peierls
        correction. Wannier90 (kmesh_write) writes one of three variants:
          projections         2 lines per projection
          spinor_projections  3 lines per projection (extra spin line);
                              spinor Wannier functions, i.e. spin-orbit
                              coupling; no plain 'projections' block then
          auto_projections    SCDM: the count only, no centres; written
                              next to an empty 'projections' block '''
    self.plist = None
    spinor     = False
    for block, nlines in (('projections', 2), ('spinor_projections', 3)):
      with open(str(self.fnnkp),'r') as nnkp:
        if not self._seekNnkpBlock(nnkp, block, required=False):
          continue
        nproj = int(nnkp.readline())
        if nproj == 0:
          continue
        plist = []
        for i in range(nproj):
          line = nnkp.readline()
          rx, ry, rz = float(line[:10]), float(line[10:21]), float(line[21:32])
          plist.append([rx,ry,rz])
          for iskip in range(nlines-1): # orientation (+ spin) lines
            nnkp.readline()
        if not nnkp.readline().startswith('end {}'.format(block)):
          raise IOError('Wannier90 {} is not at the end of {} after reading'.format(str(self.fnnkp), block))
      self.nproj = nproj
      self.plist = np.array(plist, dtype=np.float64)
      spinor     = (block == 'spinor_projections')
      break

    if self.plist is None:
      with open(str(self.fnnkp),'r') as nnkp:
        if not self._seekNnkpBlock(nnkp, 'auto_projections', required=False):
          raise IOError('Wannier90 {}: no projections found (neither projections, '
                        'spinor_projections nor auto_projections).'.format(str(self.fnnkp)))
        self.nproj = int(nnkp.readline())
      logger.info('   Automatic projections (SCDM): no centres in case.nnkp')
      self.plist = self._readWannierCentres()
      if self.plist is None:
        logger.warning('No final Wannier centres in case.wout*: generalised Peierls '
                       'correction switched off (affects inter-band elements only).')
        self.plist = np.zeros((self.nproj, 3), dtype=np.float64)
    elif self.woutcentres:
      ''' converged Wannier centres instead of the projections' initial guess:
          after disentanglement, or for hybrid / bond-centred functions, the
          two can differ, and the inter-band elements follow (KI-15) '''
      centres = self._readWannierCentres()
      if centres is None:
        logger.warning('--wout-centres: no final Wannier centres in case.wout*, '
                       'keeping the projection centres of case.nnkp.')
      else:
        shift = np.linalg.norm((centres - self.plist) @ self.rvec, axis=1) # Angstrom
        logger.info('   Using final Wannier centres; largest distance to its '
                    'projection centre: {:.4f} Ang (function {})'.format(shift.max(), shift.argmax()+1))
        self.plist = centres
    logger.info('   Number of projections: {}'.format(self.nproj))

    if spinor:
      logger.info('   Spinor projections: spinor Wannier functions (spin-orbit coupling)')
      if self.calctype == 2 and not self.soc:
        # one electron per band; without --soc weightsum = 2 would double
        # every occupation and density silently
        logger.warning('Spinor Wannier functions detected without --soc: '
                       'setting weightsum = 1 (one electron per band).')
        self.soc       = True
        self.weightsum = 1

  def _seekNnkpBlock(self, nnkp, name, required=True):
    '''
      Advance the open case.nnkp handle to the line after 'begin <name>'.
      Returns True if found. At the end of the file, raises IOError if the
      block is required, else returns False (a missing block previously made
      the search loop run forever).
    '''
    while True:
      line = nnkp.readline()
      if line == '':
        if required:
          raise IOError('Wannier90 {}: block "begin {}" not found.'.format(str(self.fnnkp), name))
        return False
      if line.startswith('begin {}'.format(name)):
        return True

  def _readWannierCentres(self):
    '''
      Final Wannier centres from the 'Final State' block of case.wout*, as
      fractional coordinates of the real-space lattice, for the generalised
      Peierls correction: needed when case.nnkp carries no projection centres
      (SCDM), optional otherwise (woutcentres). .wout prints Cartesian
      centres in its length_unit, hence the conversion with self.lengthscale.
      Centres are not folded into the home cell: case_hr.dat refers to the
      functions where they are. Returns None if they cannot be read; the
      caller chooses the fallback. Spin-polarised runs: first channel.
    '''
    fwout   = self.fwoutaccess[0]
    pattern = re.compile(r'WF centre and spread\s+\d+\s+\(([^,]+),([^,]+),([^)]+)\)')
    centres = []
    try:
      with open(str(fwout), 'r') as wout:
        lines = wout.readlines()
      final = max(i for i, line in enumerate(lines) if 'Final State' in line)
      for line in lines[final+1:]:
        match = pattern.search(line)
        if match is None:
          break
        centres.append([float(x) for x in match.groups()])
    except (IOError, OSError, ValueError):
      centres = []

    if len(centres) != self.nproj:
      logger.debug('Found {} final Wannier centres in {}, expected {}.'.format(len(centres), fwout, self.nproj))
      return None

    logger.info('   Wannier centres read from {}'.format(fwout))
    cartesian = np.array(centres, dtype=np.float64) * self.lengthscale # Angstrom
    return cartesian @ np.linalg.inv(self.rvec) # rows of rvec = lattice vectors

  def _readHr(self):
    '''
      Retrieve all possible information from case_hr.dat*
      number of r-points
      r-point multiplicity
      and the full hopping matrix [nrp, projections, projections] complex128
    '''

    for filehr in self.fhraccess:
      logger.info("Reading: {}".format(filehr))
      with open(str(filehr),'r') as hr:
        hr.readline() # 'written on ...' line
        nproj = int(hr.readline())
        self.nrp = int(hr.readline())
        logger.info('   Number of rpoints: {}'.format(self.nrp))
        if (self.nproj != nproj):
          raise IOError('Inconsistent number of projections between case.nnkp anc case_hr.dat')

        self.rmultiplicity = []
        while (len(self.rmultiplicity) != self.nrp):
          line = hr.readline()
          mult = line.split() # I think this is save
          for imult in mult:
            self.rmultiplicity.append(imult)
        self.rmultiplicity = np.array(self.rmultiplicity, dtype=np.float64)

        self.hrlist = []
        self.rlist = []
        matrix = np.zeros((self.nrp,self.nproj,self.nproj), dtype=np.complex128)
        for ir in range(self.nrp):
          for ip in range(self.nproj**2):
            line = hr.readline()
            rx, ry, rz, p1, p2 = [int(line[0+i*5:5+i*5]) for i in range(5)]
            tr, tj = float(line[25:37]), float(line[37:])
            matrix[ir,p1-1,p2-1] = tr + 1j * tj
          self.rlist.append([rx,ry,rz])
        self.hrlist.append(matrix) # one spin .. so we can loop and append
        self.rlist = np.array(self.rlist, dtype=np.float64)

        if hr.readline() != "": # exactly at the EOF
          raise IOError('Wannier90 {} is not at the EOF after reading'.format(str(filehr)))



class wannier90hamiltonian(ElectronicStructure):
  '''
  Wannier90 H(k) file
  '''

  def __init__(self, hk_file, charge):
    '''
    Constructor from wannier90 hk file
    We enforce one spin here for the time being
    Calculation of intra/intra band optical elements are left for someone else (:
    '''
    raise NotImplementedError("Interface to Wannier90 H(k) Hamiltonianos not yet fully implemented")
    super(hamiltonian_wannier90, self).__init__()
    self.charge = charge

    ''' read hamiltonian and save parameters '''
    hk, klist, nbands = hamiltonian_wannier90.read_wannier90(hk_file)
    self.hk  = hk
    self.nkp = hk.shape[0]
    self.kpoints = klist
    self.energyBandMax = nbands

    ''' diagonalize hamiltonian and save the eigenvalues in hkdiag'''
    self.hkdiag, _ = np.linalg.eigh(hk)

    ''' parameter for reducible grids and unpolarized spin calculations '''
    self.spins = 1
    self.vol   = 1
    self.multiplicity = np.ones((self.nkp,), dtype=int)
    self.weights = 2 * np.ones((self.nkp,), dtype=int) / float(self.nkp)
    self.weightsum = 2

    self.optic       = True
    self.opticalfull = False
    self.opticdiag   = True

    self.opticalBandMin = 0 # convention (see structure/dft.py) -- gets corrected in output
    self.opticalBandMax = self.energyBandMax

    # self.energies       = [self.hk[:,np.arange(self.energyBandMax),np.arange(self.energyBandMax)].real] # dummy
    self.energies       = [self.hkdiag[:,:].real] # should be correct
    self.velocities     = [np.zeros((self.nkp, self.energyBandMax, 3), dtype=np.float64)]
    self.curvatures     = [np.zeros((self.nkp, self.energyBandMax, 6), dtype=np.float64)]
    self.opticalMoments = [np.zeros((self.nkp, self.energyBandMax, 6), dtype=np.float64)]
    self.opticalDiag    = [np.zeros((self.nkp, self.energyBandMax, 6), dtype=np.float64)]
    self.BopticalDiag   = [np.zeros((self.nkp, self.energyBandMax, 3, 3, 3), dtype=np.float64)]

    self._calcFermiLevel()

  """
  Code adapted from https://github.com/w2dynamics/w2dynamics
  GNU General Public License Version 3
  """
  @staticmethod
  def read_wannier90(hk_file):
    """
    Reads a Hamiltonian f$ H_{bb'}(k) f$ from a text file.
    """

    with open(hk_file,'r') as hkdata:
      def nextline():
        line = hkdata.readline()
        return line[:line.find('#')].split()

      # parse header
      header = nextline()
      if header[0] == 'VERSION':
        warn("Version 2 headers are obsolete (specify in input file!)")
        nkpoints, natoms = map(int, nextline())
        lines = np.array([nextline() for _ in range(natoms)], int)
        nbands = np.sum(lines[:,:2])
        del lines, natoms
      elif len(header) != 3:
        warn("Version 1 headers are obsolete (specify in input file!)")
        header = list(map(int, header))
        nkpoints = header[0]
        nbands = header[1] * (header[2] + header[3])
      else:
        nkpoints, nbands, _ = map(int, header)
      del header

      hk = np.fromfile(hkdata, sep=" ") # shape: nkp nbands, nspins, nbands, nspins

    nspins = 1 # enforced here
    hk = hk.reshape(-1, 3 + 2 * nbands**2 * nspins**2)
    kpoints_file = hk.shape[0]
    if kpoints_file > nkpoints:
      print("truncating Hk points")
    elif kpoints_file < nkpoints:
      raise ValueError("problem! %d < %d" % (kpoints_file, nkpoints))
    kpoints = hk[:nkpoints, :3]

    hk = hk[:nkpoints, 3:].reshape(nkpoints, nbands, nbands, 2)
    hk = hk[...,0] + 1j * hk[...,1]
    print("Hamiltonian shape: {}".format(hk.shape))
    if not np.allclose(hk, hk.transpose(0,2,1).conj()):
      print("Hermiticity violation detected in Hk file")
    print("Hermiticity check of Hamiltonian successful.")

    return hk, kpoints, nbands

class hamiltonian_matrix(ElectronicStructure):
  '''
  Class to describe arbitrary square matrix Hamiltonian
  '''

  def __init__(self, hk, vk, ck, charge):
    '''
    Constructor from arbitrary input arrays
    We enforce one spin here for the time being
    Calculation of intra/intra band optical elements are left for someone else (:

    hk shape [nkp, nband, nband]
    vk shape [nkp, nband, nband, 3] ## x y z
    ck shape [nkp, nband, nband, 6] ## xx yy zz xy xz yz
    '''
    super(hamiltonian_wannier90, self).__init__()
    self.charge = charge
    self.nkp = hk.shape[0]
    self.energyBandMax = hk.shape[1]

    self.kpoints = klist

    self.spins = 1
    self.vol   = 1
    self.multiplicity = np.ones((self.nkp,), dtype=int)
    self.weights = 2 * np.ones((self.nkp,), dtype=int) / float(self.nkp)
    self.weightsum = 2

    self.optic       = True
    self.opticalfull = False # flag for inter band
    self.opticdiag   = True # flag for intra band

    self.opticalBandMin = 0 # convention (see structure/dft.py) -- gets corrected in output
    self.opticalBandMax = self.energyBandMax

    self.energies       = [hk[:,np.arange(nbands),np.arange(nbands)].real] # dummy
    self.velocities     = [np.zeros((self.nkp, self.energyBandMax, 3), dtype=np.float64)]
    self.curvatures     = [np.zeros((self.nkp, self.energyBandMax, 6), dtype=np.float64)]
    self.opticalMoments = [np.zeros((self.nkp, self.energyBandMax, 6), dtype=np.float64)]
    self.opticalDiag    = [np.zeros((self.nkp, self.energyBandMax, 6), dtype=np.float64)]
    self.BopticalDiag   = [np.zeros((self.nkp, self.energyBandMax, 3, 3, 3), dtype=np.float64)]

    self._calcFermiLevel()

  def outputData(self, fname):
    '''
    Output the loaded data
    '''
    h5output(fname, self, self, peierls=True)
