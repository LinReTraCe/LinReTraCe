#! /usr/bin/env python

from __future__ import print_function, division, absolute_import
import xml.etree.ElementTree as et
import os
import glob
import sys
import abc
import logging
logger = logging.getLogger(__name__)

if sys.version_info >= (3, 4):
  ABC = abc.ABC
else:
  ABC = abc.ABCMeta('ABC', (), {})

import numpy as np
import ase.spacegroup
import spglib

from structure.auxiliary import progressBar
from structure.es        import ElectronicStructure
from structure           import units

class DftCalculation(ElectronicStructure, ABC):
  '''
  Abstract Base Class for a generic DFTCalculation.
  Only the methods readData and truncateBands should be called in the main program.
  Everything else should be internal routines not to be accessed by the user.
  These methods are all denoted with a leading underline.
  '''

  def __init__(self):
    super(DftCalculation, self).__init__()
    self.version    = None      # DFT version as string
    self.aseobject  = None      # ase Atoms object
    self.spacegroup = None      # ase Spacegroup object

  @abc.abstractmethod
  def readData(self):
    '''
    Abstract method which is always called when reading in the data
    for all kinds of DFT calculations.
    '''
    pass

  def _extractASEinformation(self):
    '''
    Use the aseobject, saved in self.aseobject and extract information
    which is relevant to us.
    '''

    self.vol = self.aseobject.cell.volume # volume of unit cell
    logger.info('Extracting ASE information:')
    logger.info('  unit cell volume [Ang^3] : {}'.format(self.vol))

    ''' This object resembles a 3x3 array whose [i, j]-th element is the jth Cartesian coordinate of the ith unit vector. '''
    self.kvec = self.aseobject.cell.reciprocal()[()]
    self.kvec *= 2*np.pi # since it is not included in the method according to documentation
    self.rvec = self.aseobject.cell[()]
    logger.debug('  real space lattice [Ang]    (rows) :\n{}'.format(self.rvec))
    logger.debug('  reciprocal lattice [Ang^-1] (rows) :\n{}'.format(self.kvec))
    logger.debug('  recip.T @ real / (2pi)=\n{}'.format(self.kvec.T @ self.rvec / 2. / np.pi))

    ''' Space group and point-group rotations from spglib, for the cell as
        given. The rotations act on fractional coordinates of this cell
        (x' = R x); every consumer applies them to fractional k-points as
        k' = R^T k, which is the correct action for a lattice rotation.
        Rotations rebuilt from the space-group number
        (ase.spacegroup.Spacegroup) refer to the conventional cell of the
        standard setting instead and are wrong for e.g. primitive
        rhombohedral or rotated cells (RESOLVED_ISSUES KI-R32); they remain only
        as a fallback when spglib finds no symmetry. '''
    rotations = None
    try:
      cell = (self.aseobject.get_cell()[:],
              self.aseobject.get_scaled_positions(),
              self.aseobject.get_atomic_numbers())
      dataset = spglib.get_symmetry_dataset(cell, symprec=1e-5)
      try:
        self.spacegroup = int(dataset.number)        # spglib >= 2.5 object
        rotations       = np.asarray(dataset.rotations)
      except AttributeError:
        self.spacegroup = int(dataset['number'])     # older dict interface
        rotations       = np.asarray(dataset['rotations'])
      # centred cells list every rotation once per centring translation
      rotations = np.unique(rotations, axis=0)
      logger.info('  Space group: {}'.format(self.spacegroup))
    except:
      logger.critical('\n\nCould not determine spacegroup via ASE.\nPlease provide it:')
      inputmethod = input if sys.version_info >= (3, 0) else raw_input
      try:
        spacegroup = inputmethod('Spacegroup [1-230]: ')
        logger.info('')
        self.spacegroup = int(spacegroup)
      except Exception as e:
        raise IOError('Input invalid.')
    if rotations is None:
      logger.warning('  Symmetry operations rebuilt from the space-group number: '
                     'valid only for cells in the standard setting (KI-R32).')
      rotations = ase.spacegroup.Spacegroup(self.spacegroup).get_rotations()
      self.symop_primitive = False # conventional, needs _computePrimitiveSymmetries
    else:
      self.symop_primitive = True  # already in the basis of this cell
    self.symop_ase    = rotations.astype(np.float64)
    self.invsymop_ase = np.linalg.inv(self.symop_ase)
    self.nsym_ase  = self.symop_ase.shape[0]
    logger.info('  Symmetry operations (spglib): {}'.format(self.nsym_ase))
    logger.debug('  Symmetry matrices:\n{}'.format(self.symop_ase))

    self._detectOrthogonality()
    logger.info('  Orthogonal crystal structure: {}'.format(str(self.ortho)))

  def _detectOrthogonality(self):
    '''
    Create list of symmetry groups which are orthogonal (cubic, tetragonal, orthorhombic).
    cubic:        195 - 230
    tetragonal:   75 - 142
    orthorhombic: 16 - 74
    Check if our extracted spacegroup is in this range of nubmers.
    '''

    orthogroups = list(range(16,143))
    orthogroups += list(range(195,231))
    self.ortho = (self.spacegroup in orthogroups)
