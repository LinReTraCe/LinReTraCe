#! /usr/bin/env python

from __future__ import print_function, division, absolute_import
import math

rydberg2eV    = 13.605662285137
hartree2eV    = 2*rydberg2eV
# Exact inverse of hartree2eV.  Used when handing energies to BoltzTraP2,
# which works in Hartree, so that the eV -> Ha -> eV round trip is the
# identity rather than accurate to ~1e-7 (see KI-R41).
eV2hartree    = 1.0/hartree2eV
bohr2angstrom = 0.529177
hbarJs        = 1.054571817e-34
hbareVs       = 6.582119569e-16
mekg          = 9.10938356e-31
echargeC      = 1.6021766208e-19

# Boltzmann constant in eV / K, CODATA 2018 (exact since the 2019 SI:
# 1.380649e-23 J/K / 1.602176634e-19 C).  Single definition on the Python
# side: import it, do not copy it.  The Fortran parameter kB in
# src_linretrace/params.f90 carries the same value;
# testsuite/tests/test_constants.py enforces both.  All internal energies
# are in eV, hence beta = 1 / (kB_eV * T[K]) in eV^-1.
kB_eV         = 8.617333262e-5

w2kmom        = (1/bohr2angstrom * 1e20 * hbarJs * hbareVs / mekg) ** 2

if __name__ == '__main__':
  print(w2kmom)
