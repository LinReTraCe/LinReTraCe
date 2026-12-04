#!/bin/env python
'''
Irreducible Monkhorst-Pack meshes from spglib, shared by ltb and lwann.

Conventions
-----------
* lattice  : (3,3) real-space lattice vectors as rows [Ang].
* kpoints  : fractional coordinates of the reciprocal lattice.
* symop    : point-group rotations as returned by spglib (acting on
             fractional real-space coordinates, x' = R x).  The star of an
             irreducible k-point is k_red = R^T k_irr (einsum 'nji,bj->bni').
'''

from __future__ import print_function, division, absolute_import
import logging
logger = logging.getLogger(__name__)

import numpy as np


def _filterRotations(rotations, dims):
  '''
    Keep the rotations that leave the inactive dimensions (nk_i = 1) alone,
    drop duplicates, and truncate rotations of non-standardised cells.
    Returns (symop, non_standard).
  '''
  non_standard = False
  symop = []
  for ii in np.arange(rotations.shape[0]):
    isym = rotations[ii]

    ''' Truncate if we detect a non-standardized unit cell.
        I avoid redefining the unit cell, so the user knows what is happening
        If the truncation results in a matrix without proper determinant raise an Exception.'''
    if abs(np.linalg.det(isym)) != 1:
      non_standard = True
      isym[isym>1] = 0
      isym[isym<(-1)] = 0
      if abs(np.linalg.det(isym)) != 1:
        raise ValueError('Non-stanardized unit cell resulted in matrix with invalid determinant')

    ''' Filter out the symmetries corresponding to dimensions not in use (deactivated via nk_i = 1) '''
    to_add = True
    for i, dim in enumerate(dims):
      if dim: continue
      for j in range(3):
        if i==j:
          if isym[i,j] != 1: to_add = False
        else:
          if isym[j,i] != 0: to_add = False
          if isym[i,j] != 0: to_add = False # redundant I think

    ''' avoid duplicates '''
    for jsym in symop:
      if np.allclose(isym,jsym):
        to_add = False

    if to_add:
      symop.append(isym)

  return np.array(symop), non_standard


def canonicalizeKpoints(kpoints, symop, kgrid, is_shift):
  '''
    Replace each irreducible representative by the symmetry-equivalent grid
    point of its own star with the lexicographically smallest address.
    Confines the representatives to the primitive reciprocal cell as one
    connected wedge; physics-neutral (see Model._canonicalizeIrreducibleKpoints).
    kpoints is modified in place. Returns the number of moved points.
  '''
  kgrid = np.asarray(kgrid, dtype=int)
  shift = np.asarray(is_shift, dtype=np.float64) / 2.0

  nmoved = 0
  for ik in range(kpoints.shape[0]):
    ''' full star of the representative; modulo maps into [0,1) '''
    images = np.einsum('nji,j->ni', symop, kpoints[ik,:]) % 1.0
    ''' integer grid addresses; discard images off the (possibly shifted) grid '''
    addr   = images * kgrid[None,:].astype(np.float64) - shift[None,:]
    addr_r = np.rint(addr)
    ongrid = np.all(np.abs(addr - addr_r) < 1e-6, axis=1)
    addr_i = addr_r[ongrid,:].astype(int) % kgrid[None,:]
    ''' lexicographically smallest address (kx first) = first-visit convention '''
    first  = np.lexsort((addr_i[:,2], addr_i[:,1], addr_i[:,0]))[0]
    knew   = (addr_i[first,:].astype(np.float64) + shift) / kgrid.astype(np.float64)
    if not np.allclose(knew, kpoints[ik,:]):
      nmoved += 1
    kpoints[ik,:] = knew

  if nmoved:
    logger.info('   Canonicalized {} irreducible k-point representative(s) into the primitive reciprocal cell.'.format(nmoved))
  return nmoved


def irreducibleMesh(lattice, positions, numbers, kgrid, is_shift, dims, canonicalize=True):
  '''
    Irreducible k-points, multiplicities and point-group operations of a
    regular (optionally shifted) grid.

    Parameters
    ----------
    lattice   : (3,3) real-space lattice vectors as rows
    positions : (natoms,3) fractional atomic positions
    numbers   : (natoms,) integer species labels
    kgrid     : (3,) number of k-points per direction
    is_shift  : (3,) spglib shift flags (0 or 1: half a grid spacing)
    dims      : (3,) bool, active dimensions
    canonicalize : map the representatives into one connected wedge

    Returns
    -------
    dict with kpoints (nkp,3), multiplicity (nkp,), symop (nsym,3,3),
    spacegroup (str), non_standard (bool)
  '''
  import spglib

  kgrid = np.asarray(kgrid, dtype=int)
  cell  = (lattice, positions, numbers)

  spacegroup = spglib.get_spacegroup(cell, symprec=1e-5)
  logger.info('Spglib: Detected spacegroup {}'.format(spacegroup))

  logger.info('   Generating irreducible kpoints.')
  mapping, grid = spglib.get_ir_reciprocal_mesh(kgrid, cell, is_shift=is_shift)
  unique, counts = np.unique(mapping, return_counts=True)
  logger.info('   Generated irreducible kmesh with {} irreducible kpoints.'.format(len(unique)))
  multiplicity = np.array(counts, dtype=int)
  kpoints = grid[unique]
  kpoints = (kpoints + np.asarray(is_shift).astype(np.float64)/2.) / kgrid[None,:].astype(np.float64)
  logger.debug('kpoints:\n{}'.format(kpoints))

  ''' get (momentum) symmetry and reduce unnecessary ones
      NOTE: spglib provides directly the momentum symmetry matrices
      the transformation in _computeMomentumSymmetries()
      does not change these symmetry matrices in any of my tested cases '''
  symmetry = spglib.get_symmetry(cell, symprec=1e-5)
  symop, non_standard = _filterRotations(symmetry['rotations'], dims)

  if non_standard:
    logger.critical('\n\n   Detected non-standardized unit cell. Continuing by truncating rotations.' + \
                    '\n   Validity of generated data can not be guaranteed.\n')
  logger.info('   Found {} applicable symmetry operations.'.format(symop.shape[0]))
  logger.debug('Symmetry operations: \n{}'.format(symop))

  ''' spglib chooses representatives in a zero-centered address convention:
      some may lie outside the primitive reciprocal cell (b1,b2,b3) and the
      set may split into disjoint clusters. Map each representative onto the
      symmetry-equivalent grid point with lexicographically smallest address
      -> one connected wedge confined to the primitive cell. '''
  if canonicalize:
    canonicalizeKpoints(kpoints, symop, kgrid, is_shift)
    logger.debug('canonicalized kpoints:\n{}'.format(kpoints))

  return dict(kpoints=kpoints, multiplicity=multiplicity, symop=symop,
              spacegroup=spacegroup, non_standard=non_standard)


def starsOnGrid(kpoints, symop, kgrid, is_shift, tol=1e-6):
  '''
    True if every star image R^T k of every k-point is a point of the
    (shifted) grid, i.e. the grid is invariant under all operations.
  '''
  kgrid  = np.asarray(kgrid, dtype=np.float64)
  shift  = np.asarray(is_shift, dtype=np.float64) / 2.0
  images = np.einsum('nji,bj->bni', symop, kpoints) % 1.0
  addr   = images * kgrid[None,None,:] - shift[None,None,:]
  return bool(np.all(np.abs(addr - np.rint(addr)) < tol))


def pointGroup(lattice, positions, numbers, dims):
  '''
    Point-group operations of the structure (spglib), filtered for the
    active dimensions as in irreducibleMesh.
  '''
  import spglib
  symmetry = spglib.get_symmetry((lattice, positions, numbers), symprec=1e-5)
  symop, non_standard = _filterRotations(symmetry['rotations'], dims)
  if non_standard:
    raise ValueError('Non-standardised unit cell: point-group operations are not integer matrices in this basis.')
  return symop
