#!/bin/env python
'''
Reader for the Wannier90 input file case.win and the atom table of case.wout.

Wannier90 input syntax (user guide, "Input file"): keywords are
case-insensitive; a keyword and its value are separated by '=', ':' or
blanks; '!' and '#' start a comment; blocks are enclosed in
'begin <name>' / 'end <name>'.
'''

from __future__ import print_function, division, absolute_import
import re
import logging
logger = logging.getLogger(__name__)

import numpy as np

from structure import units

_KEYVALUE = re.compile(r'^([A-Za-z_][A-Za-z0-9_]*)\s*(?:[=:]\s*|\s+)(.*)$')


def _stripComment(line):
  for c in ('!', '#'):
    i = line.find(c)
    if i >= 0:
      line = line[:i]
  return line.strip()


def readWin(fname):
  '''
    Parse case.win.

    Returns (keywords, blocks): keywords maps the lower-case keyword to its
    value string; blocks maps the lower-case block name to its list of
    non-empty, comment-free lines.  Only the first occurrence of a keyword is
    kept (Wannier90 itself rejects duplicates).
  '''
  keywords = {}
  blocks   = {}
  block    = None
  with open(str(fname), 'r') as f:
    for raw in f:
      line = _stripComment(raw)
      if not line:
        continue
      low = line.lower().split()
      if low[0] == 'begin' and len(low) > 1:
        block = low[1]
        blocks[block] = []
        continue
      if low[0] == 'end' and len(low) > 1:
        block = None
        continue
      if block is not None:
        blocks[block].append(line)
        continue
      match = _KEYVALUE.match(line)
      if match is None:
        continue
      key = match.group(1).lower()
      if key in keywords:
        logger.warning('{}: keyword {} given twice; using the first value.'.format(fname, key))
        continue
      keywords[key] = match.group(2).strip()
  return keywords, blocks


def _lengthUnit(lines):
  '''
    Optional first line 'bohr' or 'ang' of a block. Returns (scale to Ang, remaining lines).
  '''
  if lines and lines[0].split()[0].lower() in ('bohr', 'ang'):
    unit = lines[0].split()[0].lower()
    return (units.bohr2angstrom if unit == 'bohr' else 1.0), lines[1:]
  return 1.0, lines


def winLattice(blocks):
  '''
    unit_cell_cart as (3,3) rows [Ang], or None.
  '''
  if 'unit_cell_cart' not in blocks:
    return None
  scale, lines = _lengthUnit(blocks['unit_cell_cart'])
  if len(lines) != 3:
    raise IOError('case.win: unit_cell_cart must hold three lattice vectors.')
  return scale * np.array([[float(x) for x in l.split()[:3]] for l in lines])


def winAtoms(blocks, lattice):
  '''
    Atoms from atoms_frac or atoms_cart: (labels, fractional positions), or None.
    lattice (rows, Ang) converts Cartesian positions.
  '''
  if 'atoms_frac' in blocks:
    lines = blocks['atoms_frac']
    labels = [l.split()[0].lower() for l in lines]
    frac   = np.array([[float(x) for x in l.split()[1:4]] for l in lines])
    return labels, frac
  if 'atoms_cart' in blocks:
    scale, lines = _lengthUnit(blocks['atoms_cart'])
    labels = [l.split()[0].lower() for l in lines]
    cart   = scale * np.array([[float(x) for x in l.split()[1:4]] for l in lines])
    return labels, cart @ np.linalg.inv(lattice)
  return None


def woutAtoms(fname):
  '''
    Atom table of case.wout ('Site  Fractional Coordinate ...'):
    (labels, fractional positions), or None.  Labels are lower-case since
    Wannier90 v4 and capitalised before; both are accepted.
  '''
  labels, frac = [], []
  intable = False
  with open(str(fname), 'r') as f:
    for line in f:
      if 'Site' in line and 'Fractional Coordinate' in line:
        intable = True
        labels, frac = [], []
        continue
      if not intable:
        continue
      if line.lstrip().startswith('*') and labels:
        intable = False
        continue
      if not line.lstrip().startswith('|'):
        continue
      fields = line.replace('|', ' ').split()
      if len(fields) < 5:
        continue
      try:
        pos = [float(x) for x in fields[2:5]]
      except ValueError:
        continue
      labels.append(fields[0].lower())
      frac.append(pos)
  if not labels:
    return None
  return labels, np.array(frac)


def speciesNumbers(labels):
  '''
    Integer species from labels, in order of first appearance. Labels, not
    atomic numbers, distinguish atoms: Fe1 and Fe2 are different species.
  '''
  table = {}
  return np.array([table.setdefault(l, len(table)+1) for l in labels], dtype=int)
