"""
tests/test_dft_symmetry.py
==========================
Symmetry operations of DFT calculations (``structure/dft.py``), KI-R32.

The operations are taken from spglib for the cell as given. Every consumer
applies them to fractional k-points as k' = S^T k (``wannier.py``,
``boltztrap.py``). Checks, for cells of several lattice types, settings and
orientations:

1. Every operation is a symmetry of the lattice (preserves the reciprocal
   metric under k' = S^T k), and the set is closed under multiplication.
2. A crystal-specific function of k -- a sum of cos(2 pi k.d) over
   interatomic vectors d, which carries the point group of the crystal, not
   merely of its lattice -- is invariant under every operation.
3. For comparison, the previous route (operations rebuilt from the
   space-group number, then ``_computePrimitiveSymmetries``) is evaluated with
   the same criteria; it fails for primitive rhombohedral and for rotated
   cells.
4. End to end, with BoltzTraP2 (skipped if not installed): a VASP-like
   calculation on an irreducible mesh is interpolated onto a new mesh. The
   Brillouin-zone sum of the band-diagonal optical elements over the
   irreducible output mesh (symmetrised, weighted by multiplicity) must equal
   the plain sum over the full mesh evaluated without any symmetry.

Run from the linretrace package root::

    python testsuite/tests/test_dft_symmetry.py
"""

from __future__ import annotations

import logging
import os
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import ase.io                     # noqa: E402
import ase.spacegroup             # noqa: E402
import spglib                     # noqa: E402
from ase.build import bulk        # noqa: E402

FAILED = []
logging.disable(logging.CRITICAL)
warnings.filterwarnings('ignore')


def check(cond, msg):
    print(('  ok    ' if cond else '  FAIL  ') + msg)
    if not cond:
        FAILED.append(msg)


def structures():
    rotated = bulk('Cu', 'fcc', a=3.61)
    rotated.rotate(30, 'z', rotate_cell=True)
    rhombo = ase.spacegroup.crystal('Bi', [(0, 0, 0.2339)], spacegroup=166,
                                    cellpar=[4.546, 4.546, 11.86, 90, 90, 120], primitive_cell=True)
    rhombo_rot = rhombo.copy()
    rhombo_rot.rotate(17, 'x', rotate_cell=True)
    return {
        'fcc Cu, primitive':                bulk('Cu', 'fcc', a=3.61),
        'fcc Cu, conventional':             bulk('Cu', 'fcc', a=3.61, cubic=True),
        'diamond Si, primitive':            bulk('Si', 'diamond', a=5.43),
        'hcp Mg':                           bulk('Mg', 'hcp', a=3.21, c=5.21),
        'wurtzite GaN (polar, no inversion)': bulk('GaN', 'wurtzite', a=3.19, c=5.19),
        'bct Sn (I4/mmm), primitive':       ase.spacegroup.crystal('Sn', [(0, 0, 0)], spacegroup=139,
                                                                   cellpar=[3.2, 3.2, 5.8, 90, 90, 90],
                                                                   primitive_cell=True),
        'monoclinic C2/m, primitive':       ase.spacegroup.crystal('Ga', [(0, 0, 0)], spacegroup=12,
                                                                   cellpar=[5.0, 3.4, 4.6, 90, 104, 90],
                                                                   primitive_cell=True),
        'rhombohedral Bi (R-3m), primitive': rhombo,
        'rhombohedral Bi, rotated cell':    rhombo_rot,
        'fcc Cu, primitive, rotated cell':  rotated,
    }


class _Probe:
    """Bare attribute holder for _computePrimitiveSymmetries (old route)."""


def old_route(calc):
    from structure.es import ElectronicStructure
    probe = _Probe()
    probe.kvec = calc.kvec
    probe.symop = ase.spacegroup.Spacegroup(calc.spacegroup).get_rotations().astype(float)
    ElectronicStructure._computePrimitiveSymmetries(probe)
    return probe.symop


def crystal_function(atoms, kfrac, cutoff=7.0):
    """sum_{i,j,R} Z_i Z_j w(|d|) cos(2 pi k.d), d = R + tau_j - tau_i (fractional).
    Invariant under the crystal point group (with time reversal)."""
    A = atoms.get_cell()[:]
    tau = atoms.get_scaled_positions()
    z = atoms.get_atomic_numbers().astype(float)
    n = int(np.ceil(cutoff / min(np.linalg.norm(A, axis=1)))) + 1
    grid = np.array([(a, b, c) for a in range(-n, n+1) for b in range(-n, n+1) for c in range(-n, n+1)], float)
    total = np.zeros(len(kfrac))
    for i in range(len(tau)):
        for j in range(len(tau)):
            d = grid + tau[j] - tau[i]
            r = np.linalg.norm(d @ A, axis=1)
            sel = (r > 1e-8) & (r < cutoff)
            w = z[i] * z[j] * np.exp(-r[sel])
            total += np.cos(2*np.pi * kfrac @ d[sel].T) @ w
    return total


def assess(ops, kvec, atoms, kfrac, f0):
    g = kvec @ kvec.T
    valid = sum(np.allclose(s @ g @ s.T, g, atol=1e-8) for s in ops)
    keys = {tuple(np.rint(s).astype(int).ravel()) for s in ops}
    closed = all(tuple(np.rint(a @ b).astype(int).ravel()) in keys for a in ops for b in ops)
    worst = max(np.abs(crystal_function(atoms, kfrac @ s) - f0).max() for s in ops)  # k' = S^T k
    return valid, closed, worst / np.abs(f0).max()


def make_calc(atoms, workdir):
    """A VaspCalculation built through its real constructor; ase.io.read is
    redirected to the given structure (no vasprun.xml content needed)."""
    from structure.vasp import VaspCalculation
    fake = Path(workdir) / 'vasprun.xml'
    fake.write_text('<modeling/>\n')
    original = ase.io.read
    ase.io.read = lambda *args, **kwargs: atoms.copy()
    try:
        return VaspCalculation(str(workdir))
    finally:
        ase.io.read = original


def test_operations(workdir):
    print('symmetry operations of VaspCalculation (spglib) vs the previous route')
    rng = np.random.default_rng(0)
    kfrac = rng.uniform(-0.5, 0.5, (25, 3))
    for name, atoms in structures().items():
        calc = make_calc(atoms, workdir)
        f0 = crystal_function(atoms, kfrac)
        valid, closed, dev = assess(calc.symop, calc.kvec, atoms, kfrac, f0)
        check(valid == calc.nsym and closed and dev < 1e-10,
              '{:36s} {:2d} ops: lattice {:2d}/{:2d}, closed {}, crystal invariance {:.0e}'.format(
                  name, calc.nsym, valid, calc.nsym, closed, dev))
        old = old_route(calc)
        ovalid, oclosed, odev = assess(old, calc.kvec, atoms, kfrac, f0)
        print('        previous route: lattice {:2d}/{:2d}, crystal invariance {:.0e}'.format(
            ovalid, len(old), odev))


def test_interpolation(workdir):
    print('end to end: BoltzTraP2 on an irreducible VASP-like mesh')
    try:
        from structure.boltztrap import BoltztrapInterpolation
    except ImportError:
        print('  skip  BoltzTraP2 not installed')
        return
    nk, mesh = (8, 8, 8), [9, 9, 9]
    cases = structures()
    for name in ('rhombohedral Bi (R-3m), primitive', 'fcc Cu, primitive, rotated cell',
                 'hcp Mg', 'wurtzite GaN (polar, no inversion)'):
        atoms = cases[name]
        cell = (atoms.get_cell()[:], atoms.get_scaled_positions(), atoms.get_atomic_numbers())
        mapping, grid = spglib.get_ir_reciprocal_mesh(nk, cell, is_shift=[0, 0, 0])
        irr, mult = np.unique(mapping, return_counts=True)
        kpts = grid[irr] / np.array(nk, float)

        def build(symop):
            calc = make_calc(atoms, workdir)
            f = crystal_function(atoms, kpts)
            f = (f - f.mean()) / np.abs(f).max()
            calc.energies = [np.stack([f - 1.0, 0.6*f, 1.2*f + 0.8], axis=1)]
            calc.kpoints, calc.nkp = kpts, len(kpts)
            calc.multiplicity = mult
            calc.weights = 2.0 * mult / mult.sum()
            calc.weightsum, calc.spins, calc.charge, calc.mu = 2, 1, 2.0, 0.0
            calc.nkx, calc.nky, calc.nkz = nk
            calc.irreducible, calc.kshift = True, False
            calc.energyBandMax = 3
            calc.opticalBandMin, calc.opticalBandMax = 0, 3
            if symop is not None:
                calc.symop = np.asarray(symop, float)
                calc.invsymop = np.linalg.inv(calc.symop)
                calc.nsym = len(calc.symop)
            return calc

        def bz_sum(calc):
            interp = BoltztrapInterpolation(calc)
            interp.interpolate(3, mesh)
            m = interp.opticalDiag[0][..., :3]
            return np.einsum('k,kbd->d', interp.multiplicity.astype(float), m), interp.multiplicity

        new, mnew = bz_sum(build(None))                    # spglib operations
        full, mfull = bz_sum(build(np.eye(3)[None]))       # no symmetry: full mesh
        ref = build(None)
        old, _ = bz_sum(build(old_route(ref)))             # previous route
        rel = lambda a: np.abs(a - full).max() / np.abs(full).max()
        check(mnew.sum() == np.prod(mesh) and len(mfull) == np.prod(mesh) and rel(new) < 1e-8,
              '{:36s} irreducible {:3d} of {} points: BZ sum vs full mesh {:.1e}  (previous route {:.1e})'.format(
                  name, len(mnew), np.prod(mesh), rel(new), rel(old)))


def main():
    with tempfile.TemporaryDirectory() as workdir:
        test_operations(workdir)
        test_interpolation(workdir)
    print()
    if FAILED:
        print('{} check(s) failed.'.format(len(FAILED)))
        return 1
    print('All tests passed.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
