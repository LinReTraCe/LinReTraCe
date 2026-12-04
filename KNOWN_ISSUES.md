# Known issues, observations and deferred work

Register of defects, latent hazards and performance opportunities that have
been *identified* but not (yet) resolved. The purpose is to make sure nothing
found during development is lost simply because attention moved elsewhere.

Each entry is written to be actionable on its own: what the symptom is, where
in the tree it lives, why it happens, how it was observed, and what a fix would
have to do. Someone picking up an entry cold should not need to re-derive the
analysis.

**Conventions**

- Entries are numbered `KI-nn` (issues) and `PERF-nn` (performance work) and are
  never renumbered or deleted; resolved entries move to
  [Resolved](#resolved) with the commit or patch that closed them.
- *Severity*: **high** = wrong physical results possible; **medium** = wrong
  results only in a restricted regime, or a hazard that is currently latent;
  **low** = cosmetic, ergonomic, or hygiene.
- *Confidence*: whether the diagnosis is confirmed by a reproducer or is still
  a reading of the code.

Last updated: 2026-12-04 (patch scat-06).

---

## Open issues

### KI-01 — Eigenvector phase makes off-diagonal `momentsBfield` gauge dependent

| | |
|---|---|
| Severity | **high** (raised 2026-08-08) |
| Confidence | confirmed (two reproducers below); consumption confirmed in `response.F90` |
| Location | `structure/wannier.py:computeHamiltonian`, `structure/tb.py:_computeHk` |
| Affects | `/kPoint/*/momentsBfield` (inter-band only) -> `L11B`/`L12B`/`L22B` inter-band contributions, i.e. runs with `BFieldMode` **and** full B moments |
| Not affected | energies, `moments`, `momentsDiagonalBfield`, and every band-diagonal magnetic quantity |

**Symptom.** Band off-diagonal B-field moments change when the k-point batch
size changes, even though the physics does not. Diagonal elements, energies and
`moments` are unaffected.

**Cause.** `np.linalg.eigh` fixes eigenvectors only up to a phase
`U_n -> e^{i phi_n} U_n` (a sign, for real symmetric input). LAPACK does not
guarantee a particular choice, and the choice can depend on the batch size or
the LAPACK build. Matrix elements in the band basis inherit the phase:

- `moments`: `(v^i_nm)^* v^j_nm` — the phases cancel, gauge invariant.
- `momentsBfield`: `eps_cij (v^a_nm)^* v^i_nm c^bj_nm` — three factors carrying
  the *same* pair `(n,m)`, so one factor of `e^{i(phi_m - phi_n)}` survives.
  Gauge dependent for `n != m`; invariant for `n == m`.

This is pre-existing and independent of the k-blocking introduced in patch 05 —
blocking merely made it visible, because it changes the batch handed to LAPACK.

**Escalation: on the symmetrising path the magnitude is arbitrary too.**
The optical / B-field moments of an irreducible k-point are the average over
its star, `M_sym = (1/nsym) sum_S M(S k)`. Each term carries its *own*,
independently arbitrary phase `e^{i(phi_m(Sk) - phi_n(Sk))}`. Summing complex
numbers with mutually random phases does not merely rotate the result — it
changes its modulus. So for `n != m` the star-averaged `momentsBfield` is not
gauge covariant, it is simply not well defined.

Measured by running the *same* input through the pre- and post-patch-08
symmetrising code (which differ only in the batch shape handed to `eigh`, and
therefore only in the phases LAPACK returns), 584 k-points, `nsym = 48`:

```
|Bopt| off-diagonal, scale        : 9.35e-03
|Bopt| off-diagonal, deviation    : 2.73e-03   (29 % relative)
|Bopt| band-diagonal, deviation   : 8.33e-17   (exact)
```

418 of 584 k-points are affected, with band gaps from 0.16 to 3.0 eV — this is
not a degenerate-subspace effect. The band-diagonal elements, `moments`, and
the energies are all unaffected, so this is confined to
`momentsBfield[n != m]`.

Note the consequence for reproducibility: those numbers can change with the
LAPACK build, the NumPy version, or the block size, with no warning.

**Reproducer.**

```python
h_a = run(kblock=None)   # single pass over 64 k-points
h_b = run(kblock=1)
np.abs(np.abs(h_a.velocities[0]) - np.abs(h_b.velocities[0])).max()   # 2.2e-16
h_b.velocities[0][6,0,1,:] / h_a.velocities[0][6,0,1,:]
#   -> -1.0 + 1.1e-17j   (|ratio| == 1: a pure phase, here a sign flip)
```

The band gap at that k-point is 0.8 eV, so this is *not* a degenerate-subspace
ambiguity — it is the ordinary U(1) freedom of a non-degenerate eigenvector.

**Is it used? Yes, and linearly.** (`src_linretrace/response.F90`, read
2026-08-08; nothing in the Fortran core was changed.)

The inter-band magnetic response is accumulated as

```fortran
if (algo%lBfield .and. edisp%lBFullMoments) then
  do idir1=1,3 ; do idir2=1,3 ; do idir3=1,3
    resp%sB_full(idir3,idir2,idir1,iband1,is,info%ik) = &
    resp%sB_full(idir3,idir2,idir1,iband1,is,info%ik) + calc_sigmaB &
                 * edisp%MBopt(idir3,idir2,idir1,iband2,iband1,is,info%ik)
```

inside the `iband1`/`iband2` double loop, i.e.

    sB_full[..., n] = sum_m  K(eps_n, eps_m, Gamma_n, Gamma_m) * MBopt[..., m, n]

`calc_sigmaB` (and `calc_alphaB`, `calc_xiB`) are built only from band
energies, quasi-particle weights and scattering rates -- all gauge invariant --
and enter as a **linear** coefficient. So each term in the sum over `m` carries
its own arbitrary factor `e^{i(phi_m - phi_n)}`, the phases do not cancel, and
the sum is arbitrary. `L11B`, `L12B`, `L22B` inter-band contributions inherit
this directly.

Contrast the non-magnetic response a few lines above, which uses
`edisp%Mopt(idir,iband2,iband1)`. `Mopt` is `v_a^*[n,m] v_b[n,m]` -- bilinear
in the *same* ordered pair -- so the phases cancel inside each element and
`resp%s_full` is gauge invariant. The band-diagonal magnetic path
(`MBoptDiag`, `n == m`) is likewise invariant and is the one that is
unconditionally required (`if (algo%lBfield .and. .not. edisp%lBIntraMoments)
call stop_with_message`). Only the optional `lBFullMoments` path is affected.

**Structural observation (hypothesis, not a claim).** The moment is built as

    MBopt[n,m] ~ eps_zij  v_a^*[n,m]  v_i[n,m]  c_yj[n,m]

-- three factors all carrying the *same* ordered band pair `(n,m)`, hence a net
`e^{i(phi_m - phi_n)}`. A quantity built from band-basis matrix elements is
gauge invariant iff its band indices form closed loops: `v^*[n,m] v[m,n]`
(two-index loop, as in `Mopt`), or `v[n,m] v[m,l] c[l,n]` (three-index loop).
The present expression is not of either form, which suggests the trilinear
object should contract over an intermediate band index rather than repeat the
pair. That is consistent with the expectation that the correct multi-orbital
expression is gauge invariant -- and with the possibility that terms are
missing: for `n != m` the plain curvature matrix element `c = d2H/dk dk`
rotated into the band basis is not the gauge-covariant derivative of the
inter-band velocity, which additionally involves the Berry connection
`A[n,m] = i <u_n | d_k u_m>`. This is exactly the kind of term a careful
derivation of the response at finite vector potential and finite `q` with
orbital indices would settle.

**A cheap consistency test for any candidate expression.** Apply a random
diagonal phase `U -> U diag(e^{i phi_n})` after `eigh` and recompute. The
correct expression must be invariant to machine precision. The current one is
not: see the 29 % magnitude shift above, which arose merely from changing the
batch shape handed to LAPACK.

**Open questions before fixing.**

1. Settle the derivation first. Gauge-fixing the eigenvectors would make the
   present numbers *reproducible* without making them *right*, and would
   therefore mask the problem rather than solve it. If a gauge convention is
   introduced anyway -- and it is worth having for bitwise reproducibility
   across LAPACK/NumPy versions -- it should be introduced together with a
   note that it does not validate `lBFullMoments` output.
2. If a fix is needed, the standard remedy is a gauge fixing convention applied
   right after `eigh`, e.g. rotate each eigenvector so that its
   largest-modulus component is real and positive. That is cheap
   (`O(nkp * nproj^2)`), deterministic, and would also make output bitwise
   reproducible across NumPy/LAPACK versions — a desirable property in its own
   right. It must be applied identically in `tb.py` and `wannier.py`.
3. Note that a *global* gauge fixing does not make inter-band quantities
   physically meaningful if they are not gauge invariant to begin with; it only
   makes them reproducible.

---

### KI-02 — `momentsBfield` is written per k-point as an individual HDF5 dataset

| | |
|---|---|
| Severity | low (correctness) / high (practical) |
| Confidence | confirmed |
| Location | `structure/inout.py:h5output` |
| Blocked by | the Fortran reader (`src_linretrace/input.f90`) |

**Symptom.** Writing dominates the runtime of a refined-mesh generator run. On
a 2-orbital test at 5056 k-points: compute 0.23 s, output **3.23 s**. The cost
scales with the number of k-points and is essentially independent of `nproj`,
i.e. it is per-group overhead rather than data volume.

**Cause.** When `opticfull` / `bopticfull` are set, `h5output` creates one
dataset per k-point:

```python
for ikp in range(escalc.nkp):
    h5out[prefix+'kPoint/{:010}/moments'.format(ikp+1)] = ...
```

For an adaptively refined mesh with 1e5–1e6 k-points this is 1e5–1e6 group and
dataset creations.

**Why it is not fixed.** The obvious remedy — a single chunked
`(nkp, nbands, nbands, ndir)` dataset — changes the file layout and would
require a matching change in the Fortran reader. The Fortran core is currently
held fixed by policy.

**Workaround in place.** `--intraonly` skips the per-k-point datasets entirely
(output 3.23 s -> 0.02 s on the same case), at the cost of discarding
inter-band elements. Since patch epw-04, `--bfield-intraonly` keeps the
inter-band optical elements and skips only `momentsBfield`, which halves the
number of per-k-point datasets and removes the largest of them (see PERF-R3).

**If it is ever revisited.** A backwards-compatible route exists: write the
batched dataset *in addition*, mark it with an attribute, and have the reader
prefer it when present. Old files keep working, new files are fast.

---

### KI-03 — `structure/wannier.py:readData` refuses irreducible Wannier90 grids

| | |
|---|---|
| Severity | low |
| Confidence | confirmed (explicit `raise`) |
| Location | `structure/wannier.py:readData` |

`readData` raises `IOError('Irreducible momentum grids not implemented')`
whenever `nkx*nky*nkz != nkp`. Only the `--wien2k` path produces an irreducible
Wannier mesh.

Consequence for the refinement: `lwann refine` gains the symmetrisation
machinery of patch 06, but in the normal path there is nothing to symmetrise,
because the coarse mesh is always the full BZ. The k-point saving from
symmetry — the main reason the machinery exists — is therefore only available
to `ltb` and to `--wien2k`-derived Wannier runs.

Lifting this would mean deriving the symmetry operations for a Wannier90 mesh
(spglib on the `.win` unit cell, as `ltb` does) and folding the grid, which is
a self-contained piece of work.

---

### KI-04 — A custom (refined) mesh silently breaks any grid-indexed code path

| | |
|---|---|
| Severity | medium (latent) |
| Confidence | confirmed by inspection |
| Location | `structure/wannier_disorder.py` (out-of-tree), any future grid-indexed consumer |

`setCustomKmesh` sets `nkx = nky = nkz = 1` by convention, because a refined
mesh has no regular grid spacing. Code that reconstructs a grid address from
k-points will then compute nonsense rather than fail:

```python
shape = (self.nkx, self.nky, self.nkz)          # (1,1,1) for a custom mesh
lin   = _mesh_index_map(self.kpoints, shape)    # every k-point maps to index 0
```

The disorder extension does exactly this (`computeDisorder`, and the Cooperon
`_mesh_idx` helper). It is not distributed with the public branch, so nothing in
the repository currently trips over it, but the hazard is real for anyone
combining the two.

**Hook already in place.** `Wannier90Calculation.customMesh` (and
`TightBinding.customMesh`) is set to `True` by `setCustomKmesh`. Any grid-indexed
routine should begin with

```python
if getattr(self, 'customMesh', False):
    raise NotImplementedError('<routine> requires a regular k-grid; '
                              'this object carries a custom/refined mesh.')
```

---

### KI-05 — `structure/units.py` is not the single source of truth for constants

| | |
|---|---|
| Severity | low |
| Confidence | confirmed |
| Location | see table |

The Boltzmann constant is defined independently in five places, with three
different values:

| location | value |
|---|---|
| `src_linretrace/params.f90` | `8.6173324e-5` |
| `scattering/dmftrenormalization.py` | `8.61733034e-5` |
| `scattering/fullscattering.py` | `8.61733034e-5` |
| `scripts/selfconsistent_chemicalpotential.py` | `8.61733034e-5` |
| `postproc/output.py` (`_kB_eV`) | `8.617333262e-5` |

Patch 01 added `kB_eV = 8.61733034e-5` to `structure/units.py` and used it in
`structure/meshrefine.py`, but did not touch the existing local definitions
(they are in working code). The differences are ~1e-8 relative and therefore
harmless numerically; the hazard is that a *sixth* copy gets added, or that one
is edited and the others are not. The origin of this class of bug was a missing
constant, not a wrong one — see [Resolved](#resolved), KI-R1.

KI-R9 is the same failure mode on the Fortran side, one severity level up: a
constant that was typed rather than derived, and typed wrongly. Both argue for
deriving constants from a single definition wherever the arithmetic allows it.

Suggested cleanup: import `kB_eV` from `structure.units` everywhere on the
Python side and adopt the CODATA-2018 value `8.617333262e-5` consistently. The
Fortran parameter should be aligned in the same pass, but that is a Fortran-core
change.

---

### KI-06 — `momentsBfield` and `velocities` are not populated on the irreducible path

| | |
|---|---|
| Severity | low |
| Confidence | confirmed by inspection |
| Location | `structure/wannier.py:computeHamiltonian`, irreducible branch |

The irreducible branch appends `energies`, `opticalMoments` and
`BopticalMoments` but never `velocities` / `curvatures`; the reducible branch
appends all five. Nothing in `h5output` needs the raw velocities, so this is
currently invisible, but it makes the two branches non-interchangeable for any
consumer that reaches for `calc.velocities` (e.g. a future post-processing
routine, or `structure/wannier_dmft.py` if it is ever extended). Worth either
populating them for symmetry or documenting the asymmetry at the call site.

---

### KI-07 — Coarse-mesh dimensionality cannot be inferred, only inherited

| | |
|---|---|
| Severity | low (mitigated) |
| Confidence | confirmed |
| Location | `structure/es.py:_defineDimensionsFromKpoints` |

`ndim` / `dims` are properties of the *physical setup*, not of the k-mesh. A
layered system can carry a fully three-dimensional k-mesh while the Wannier
projection is effectively two-dimensional (e.g. a single planar `d_x2-y2`
orbital in a cuprate). Inferring the dimensions from the spread of the k-points
would report 3 in that case.

Patch 04 made the generators inherit `.unitcell/dims` from the coarse HDF5, so
the refined file always reproduces whatever the parent run decided. The
k-point inference survives only as a fallback for files that predate the
`dims` dataset, and is documented as unable to handle this case. The entry is
kept open as a reminder that the fallback is a trap if it is ever promoted back
to the default.

---

### KI-08 — Reflection branch is three orders less accurate than the direct branch

| | |
|---|---|
| Severity | low (unreachable in practice) |
| Confidence | confirmed |
| Location | `src_linretrace/digamma/psi_fast.F90`, and the same in the CERNLIB originals |

Measured worst relative error over K = 0..4 against `mpmath` references, in
real quad arithmetic:

```
Re z > 0 (every LinReTraCe argument) : 9.81e-34   (~5 x quad eps)
Re z < 0 (reflection branch)         : 1.13e-31   at K = 4, z = (-2.3, 1.1)
```

The loss comes from the reflection formula itself, where `cot(pi u)` cancels;
it is not a property of the recurrence or the series. The old routine has the
same behaviour and is worse (3.8e-30 at the same point), so `psi_fast` is a
~90x improvement there rather than a regression.

Unreachable in LinReTraCe: every argument is
`z = 1/2 + beta/2pi (Gamma + i Z (E - mu))`, so `Re z >= 1/2 > 0` always. The
branch exists only so the module is a drop-in for the general routine.

Recorded so that nobody re-measures it and concludes the module is broken. If
the branch is ever needed, the fix is to evaluate `cot(pi u)` in a form that
does not cancel near the poles, not to touch the series.

---

### KI-09 — The CERNLIB digamma archive is now dead weight

| | |
|---|---|
| Severity | low |
| Confidence | confirmed |
| Location | `src_linretrace/digamma/`, `src_linretrace/Makefile` |

After patch 11 there are no live calls to `wpsipg` or `wpsipghp`: all 23
remaining references are commented out under `! --- deprecated CERNLIB path`
banners, kept so the old behaviour can be restored by uncommenting. The
archive `cern_digamma.a` is still built and linked for that reason.

Retirement checklist, for when the new path has been exercised on production
runs:

1. Delete the commented blocks in `fermi.f90`, `response.F90`, `root.F90`
   (7 call sites; `git log` will preserve them).
2. Drop `wpsipg.o` and `wpsipg_hp.o` from `cern_digamma.a`. Check first
   whether `cpsipg.f` -- the CERNLIB single-precision wrapper, which calls
   `WPSIPG` -- is referenced by anything; if not, the whole archive and the
   `abend/lenocc/mtlprt/mtlset` support files go with it.
3. Remove `DIGAMMA` from `src_linretrace/Makefile` and the `$(DIGAMMA)`
   prerequisite from the `all` target.
4. `kmax_double` / `kmax_quad` in `digamma/Makefile` disappear with it. The
   new module has no preprocessor knobs at all -- the expansion order is a
   run-time decision (see PERF-R2).

Note that `psi_fast.o` is built by the *parent* Makefile with `$(FC)`, not by
the archive: it is a Fortran module, and `.mod` files are not portable between
compilers, while `digamma/Makefile` builds with `$(FCDG)`.

---

### KI-10 — `psi_fast` duplicates its implementation across kinds

| | |
|---|---|
| Severity | low (hygiene) |
| Confidence | confirmed |
| Location | `src_linretrace/digamma/psi_fast.F90` |

`psi_range_qp` / `psi_range_dp`, `psi0_imag_qp` / `psi0_imag_dp` and their
wrappers are line-for-line the same algorithm with a different kind
parameter, which is the same double/quad duplication the old `.F77` pair had
-- moved, not solved. It is at least now confined to one file, and the
coefficient table is shared (`CD = real(CQ, dp)`), so the two kinds cannot
drift apart numerically.

Unifying would mean either a preprocessor include of the body (back to a
`cpp` pass, which the module deliberately avoids) or parameterised derived
types, which gfortran supports only partially. Worth revisiting when the rest
of the double/quad split in the core is addressed; not worth doing on its own.

---

### KI-11 — Exactly degenerate bands give gauge-dependent `momentsDiagonal`, and a spurious gap

| | |
|---|---|
| Severity | medium (restricted regime: exact band degeneracies on the mesh) |
| Confidence | confirmed by reproducer |
| Location | `structure/tb.py:_computeHk`, `structure/wannier.py:computeHamiltonian` |

Sibling of KI-01, on the band-*diagonal* elements this time, and it does not
need the B-field path. Where two bands are exactly degenerate at a mesh point,
`eigh` returns an arbitrary basis inside the degenerate subspace, and
`|v_nn|^2` is not invariant under that rotation.

Graphene at `K = (2/3, 1/3, 0)` on a mesh whose divisions are a multiple of 3:

```
ltb   (H(K) truncated to exactly 0 by the |h|<1e-14 clamp) : momentsDiagonal = 0
lwann (same model round-tripped through hr.dat, H(K) ~ 1e-8): momentsDiagonal = (0.1875, 0.5625, 0)
```

The 1e-8 asymmetry in `hr.dat` lifts the degeneracy numerically and rotates the
eigenvectors into the physically meaningful basis, which is arguably the
*better* answer — the `ltb` value of zero is an artifact of the clamp. The same
1e-8 also opens a fake `7.3e-08 eV` gap, so `.bands/bandgap/gapped` flips to
`True` and `linretrace` switches root method. On a 12x12x1 coarse graphene mesh
the two files give `L11_xx` of 2.1e+02 and 1.4e+07 respectively.

Refinement masks the symptom, because subdivided points no longer sit exactly on
`K`; it does not fix it. A proper fix needs degenerate-subspace handling
(diagonalise the velocity operator within each degenerate block) rather than
relying on the numerical noise to do it. Until then: prefer meshes that avoid
placing points exactly on a Dirac/Weyl node, or refine.

---

### KI-12 — Refined-wedge star average is a different quadrature on non-orthogonal lattices

| | |
|---|---|
| Severity | low (documentation / expectation, not a wrong result) |
| Confidence | confirmed by reproducer |
| Location | `structure/es.py:_setCustomSymmetries` (docstring corrected in patch 13) |

The star average `M_sym(k) = (1/nsym) sum_S M(S k)` is **exact** on a regular
grid: the wedge sum reproduces the full-BZ sum to machine precision for any
lattice. The docstring further claimed it is exact on a *refined* wedge, via

```
sum_c (w_p/n^3) M_sym(k_c) = w_p * <M> over the union of the image cells
```

That collapse needs `{S k_c}` to be again the sub-cell centres of the image
cell `S.(parent cell)`, i.e. the `n x n x n` sub-tiling of a cell must be
invariant under the point group. True when the operations only permute and flip
the fractional axes (cubic / tetragonal / orthorhombic — KI-R3 was validated on
a cubic model). False for hexagonal, where a 60 degree rotation carries the
parallelogram patch of children onto a sheared one, so the union of the images
is not the refined reducible grid.

Graphene, 8x8x1 subdivided by 3, `sum_k w_k |v_xx|^2`:

```
refined reducible : 1.167906   (identical to the plain 24x24 grid)
refined wedge     : 1.169197   (0.11% apart)
converged 192x192 : 1.172925   (both ~0.4% away)
```

Both routes carry correct weights, exact group-averaged moments and conserved
total weight, and both converge to the same integral — they sample different
points. Nothing needs fixing in the code; what needed fixing was the claim.
The practical consequence is for *testing*: a refined wedge and the refined
reducible mesh it descends from must not be compared bitwise on a
non-orthogonal lattice. `testsuite/tests/test_refined_mesh_flags.py` asserts
machine precision on the coarse grid and only quadrature-level agreement after
refinement.

If bitwise agreement between the two routes is ever wanted, the subdivision
would have to be performed in a basis in which the point group acts by
permutation — or the children generated as the union over the star and then
re-reduced, which costs the whole point of working in the wedge.

---

### KI-13 — The refinement metric is necessary but not sufficient for transport convergence

| | |
|---|---|
| Severity | **high** (refinement can make the observable worse than its own coarse parent) |
| Confidence | confirmed by reproducer, on three lattices |
| Location | `structure/meshrefine.py:compute_error`, `select_refinement_panels` |

The sum-rule metric is a pure **energy-axis** criterion: it asks whether the set
of sampled band energies can integrate `df/da`. It never sees where in the
Brillouin zone those energies came from, so two meshes with identical energy
sets score identically however differently they sample k-space. Resolving the
kernel in energy is necessary for the transport integral to be accurate; it is
not sufficient.

This entry was previously rated *medium* and suspected of being an artefact of
a temperature/scale mismatch. Measurement (patch 20 session) shows the opposite:
the scale mismatch is real but secondary, and the blind spot is worse than
documented. Three independent symptoms, in increasing order of severity.

**1. The blind spot is specific to adaptive meshes.** On a *uniform* mesh the
energy axis and the k-space sampling are locked together, and the metric is a
good proxy — it tracks the transport error monotonically:

```
uniform cubic     nkp    metric(300K,10meV)   L11 error
8^3                35          0.2806            +145%
16^3              165          0.0326           +21.6%
24^3              455          0.0080            +8.2%
32^3              969          0.0050            +1.8%
44^3             2300          0.0043            +0.2%
56^3             4495          0.0043            +0.0%
```

Graphene behaves the same way (0.1866 / 0.0708 / 0.0245 / 0.0098 against
+142 / +22 / +3.3 / +0.6%). Adaptivity is what decouples the two, and only
then does the metric stop being informative. This is why
`scripts/kmesh_refinement.py:qualify_parent_mesh` trusts the metric for regular
grids and explicitly declines to trust it otherwise.

**2. At comparable metric, the transport error spans an order of magnitude.**
Graphene, `T = 300 K`, `gamma = 0.01 eV`, total `L11`, converged reference
`1.5432e+06`:

```
mesh                        nkp   metric(300K)      L11        error
uniform 48x48 irr           217      0.1866      3.7434e+06   +142%
adaptive <- 48 (iter 6)     441      0.0078      1.3525e+06   -12.3%
adaptive <- 48 (iter 7)     833      0.0037      1.3566e+06   -12.1%
adaptive <- 96             1201      0.0045      1.4294e+06    -7.4%
adaptive <- 192            3441      0.0044      1.5099e+06    -2.2%
adaptive <- 300            8011      0.0026      1.5281e+06    -1.0%
uniform 300x300 irr        7651      0.0098      1.5532e+06    +0.6%
```

The `adaptive <- 48` and `adaptive <- 192` meshes score 0.0078 and 0.0044 while
being 12.3% and 2.2% off. The uniform 300 mesh scores *worse* (0.0098) than
either and is 0.6% off. **The metric does not order the meshes by accuracy.**

Tightening the metric does not help: driving `error_tol` from 5e-3 to 5e-5 on
the graphene adaptive mesh saturates at 993 k-points and returns `1.3568e+06`,
i.e. it moves the observable by 0.02% while the deficit stays at 12%. The
residual is fixed by the *parent* mesh, not by refinement effort. The deviation
is likewise insensitive to `--defect_fraction` (0.9 / 0.99 / 0.999 give
-12.3 / -12.3 / -12.1%), so it is not a selection-tuning artefact.

**3. On an extended Fermi surface, refinement makes the observable WORSE than
its coarse parent.** Simple cubic at half filling, `T = 300 K`,
`gamma = 0.01 eV`, reference `2.0281e+07` (48^3 and 72^3 agree to 0.1%):

```
mesh                        nkp        L11         error
uniform 16^3 (the parent)   165     2.4655e+07    +21.6%
cascade   <- 16^3          1881     1.5493e+07    -23.6%
narrow-only <- 16^3        3675     1.4219e+07    -29.9%
uniform 44^3               2300     2.0332e+07     +0.2%
uniform 56^3               4495     2.0287e+07     +0.0%
```

Refining 165 -> 3675 k-points moves the result from +22% to -30%, and a plain
uniform mesh of comparable size is two orders of magnitude more accurate. The
same sign appears on the square lattice (16^2 parent +53.6%, narrow-only
-21.3%, cascade -16.4%).

The reason is structural: with a `(d-1)`-dimensional Fermi surface, band
energies near `mu` are dense *for free* — thousands of k-points already supply
them — so the energy-axis criterion is satisfied almost immediately while the
k-space sampling of the shell remains grossly inhomogeneous. The blind spot is
widest exactly where the Fermi surface is largest. Graphene's point node is the
easy case, and it is the case the method was tuned on.

**4. For an extended Fermi surface the narrow corner does not converge at
all.** Refining cubic to `(1 K, 1 meV)` from four different parents:

```
parent     nkp        L11(1K, 1meV)
8^3       7835         1.0966e+08
16^3      3675         5.0645e+07
24^3      4199         1.1800e+08
32^3      2477         7.7313e+07
```

A factor 2.3 of scatter, non-monotonic, no limit in sight. By contrast graphene
converges cleanly at its own corner (4.3182 / 4.3877 / 4.4279 / 4.4293 e+05
from parents 48 / 96 / 192 / 300, settling on 4.429e+05, with the 441-point
mesh only -2.5% off). So "the method works at the corner it was refined for"
holds for a point node and fails for a Fermi surface.

**What is not wrong.** The k-point weights and optical elements are exact on
every mesh tested: `sum_k w_k |v_xx|^2` is 2.000000 on all uniform meshes and
1.999995 on the adaptive ones. The error is entirely in how weight is
distributed *in energy*, not in the weights themselves. An earlier reading of
this entry blamed the weights; that reading is wrong.

**A fourth face of the same blindness: the metric is not monotone in density.**
Commensurability between the grid and the band structure makes individual
meshes lucky, so a coarser mesh can score better than a finer one — graphene at
`(500 K, 1 meV)` gives 0.0414 at n=48 and 0.0738 at n=66. "The metric improved"
and "the mesh improved" are therefore not the same statement, which is the same
gap as above seen from a different angle. See KI-R19 for the consequences and
the workaround.

**Not to be confused with the band-range floor.** Part of the metric is
untouchable by refinement for an unrelated and entirely benign reason: kernel
weight lying beyond the band range (KI-R20). That part is understood, reported
separately, and excluded from the convergence test. The blind spot described
here is about the *refinable* part being an unreliable proxy for transport
accuracy, and is not addressed by that split.

**Mitigation shipped (patches 20, 21).** None of this is fixed, but it is no
longer silent:

- `--T_max` / `--gamma_max` run the refinement as a cascade over kernel widths,
  widest first, and the closing summary re-evaluates the final mesh at every
  rung so residual inadequacy at wide kernels is printed rather than implied.
  This improved graphene from -12.3% to -12.1% and cubic from -29.9% to -23.6%:
  visibility, not a cure.
- `qualify_parent_mesh` refuses a starting mesh that is too coarse at the widest
  kernel, with a concrete recommended `nk`, because that error is not
  recoverable by refining.
- `ltb inspect-mesh` / `lwann inspect-mesh` report density and axis proportions
  independently, the latter because the metric is blind to mesh anisotropy too:
  it ranks a 32x32 mesh above a 64x8 one that is 250x more accurate at matched
  cost, since anisotropy is a k-space property and the metric lives on the
  energy axis.

**Guidance until this is fixed.** Converge a *uniform* mesh at the widest kernel
of the planned sweep — cheap, and the metric is a valid proxy there — and use
refinement only to reach the narrow corner that no uniform mesh can afford (the
metric at 1 meV is still 0.267 on a 3001^2 graphene grid and falls as `1/n`).
Refinement is a low-temperature tool layered on a high-temperature-converged
parent, not a substitute for one. On an extended Fermi surface, prefer a finer
uniform mesh outright.

A weighted metric would be the natural remedy, but there is no exact sum rule to
anchor it: the weighted sum converges to `int DOS(e) K(e) de`, not to 1. The
options worth exploring are a self-consistency criterion (compare the transport
integral on the current mesh against the same integral on a once-more-refined
mesh) or Richardson extrapolation in the mesh density. Note that
`momentsDiagonal` is a single contiguous dataset, so a weighted criterion is
cheap to evaluate — it does not pay the per-k-point read penalty of KI-02.

---

### KI-14 — `lwann` has no check that the Hamiltonian respects the cell symmetry

| | |
|---|---|
| Severity | medium (wrong results, but only for hand-built low-symmetry input) |
| Confidence | confirmed by reading the code; the ltb analogue is confirmed by reproducer |
| Location | `structure/wannier.py`; cf. `structure/tb.py:_checkSymmetriesTightbinding` |

`ltb` verifies that the intra-orbital hoppings map onto themselves under the
point group spglib derives from the *structure*, and since patch 21 it raises
rather than warns when they do not (see KI-R17). `lwann` has no equivalent
check.

For genuine Wannier90 output this is a near-non-issue: the Hamiltonian was
derived from the same structure spglib is reading, so the two symmetries agree
by construction. The hazard is a hand-assembled or edited `_hr.dat`, or a model
written in Wannier format, whose hoppings are less symmetric than the cell. The
irreducible reduction would then fold k-points onto a star the band structure
does not possess. On the ltb side the same situation produced a 32% error in
`L11` on a test model before the check was escalated.

A hopping-pattern check like ltb's needs the orbital representation matrices
`D(g)`, which are real work for p/d manifolds. A cheaper representation-free
alternative is to sample a few hundred k-points and compare the *sorted*
eigenvalue spectrum at `k` and `g.k`: gauge-invariant, independent of orbital
count, and it tests exactly the property the reduction relies on,
`E_n(g k) = E_n(k)`. Cost scales as `norb^3`, so it would be reasonable as a
default up to a few orbitals and opt-in above. The same sampling could check
`M(g k) = g M(k) g^T` for the star average at negligible extra cost.

Partial mitigation exists: `structure/meshrefine.py:axis_anisotropy` warns when
symmetrising the measured axis anisotropy changes it by more than 10%, which is
the symptom of a stored point group that overstates the Hamiltonian's.

---

### KI-15 — Generalised Peierls correction uses projection centres, not Wannier centres

| | |
|---|---|
| Severity | medium (inter-band elements only) |
| Confidence | reading of the code; size not measured |
| Location | `structure/wannier.py:_readNnkp`, `computeHamiltonian` (`ri_minus_rj`) |
| Affects | inter-band `moments` and `momentsBfield` of `lwann` |
| Not affected | energies, band-diagonal elements (the correction commutes out of them) |

The correction term `-i (rho_l - rho_l') H_ll'(k)` needs the positions of the
Wannier functions. When `case.nnkp` carries projections, `lwann` uses the
*projection* centres, i.e. the initial guess. After disentanglement or for
hybrid / bond-centred functions the converged Wannier centres can move away
from it, and the inter-band elements inherit the difference.

Since patch epw-03 the final centres are read from the 'Final State' block of
`case.wout` when `case.nnkp` has no centres (SCDM). **Mitigated by patch
epw-04:** `--wout-centres` (also for `lwann refine`) uses them in the
projection case too and logs the largest distance between a Wannier centre and
its projection centre. The default is unchanged, so existing results stay
reproducible. Open question: whether the default should switch, or warn above
some distance.

---

### KI-16 — Number of stored optical components decided by an absolute 1e-6 threshold

| | |
|---|---|
| Severity | low |
| Confidence | confirmed (observed in `test_lwann_projections.py`) |
| Location | `structure/wannier.py:computeHamiltonian`, end ("truncate possible unnecessary data") |

For non-orthogonal cells `lwann` keeps the three imaginary components (9
instead of 6) as soon as any one exceeds 1e-6 in absolute value, whatever the
scale of the moments. Rounding the Wannier centres to the 6 decimals printed by
`.wout` (relative change 1e-7) was enough to flip the layout of a model with
moments of order 1e2. The extra components are then negligible and the
transport results unchanged, but the file layout depends on noise. A relative
threshold would make it stable.

---

### KI-17 — Band curvature of `lwann` / `ltb` omits the inter-band term (Hall)

| | |
|---|---|
| Severity | **high** for magnetic-field quantities of multi-band models |
| Confidence | confirmed for the expression (two-band reproducer); its use in `lwann` and `ltb` by reading the code |
| Location | `structure/wannier.py:computeHamiltonian`, `structure/tb.py:_computeHk` (`curmat[:, n, n]`) |
| Affects | `momentsDiagonalBfield`, hence `L11B`, `L12B`, `L22B`: Hall, Nernst, magnetoresistance |
| Not affected | zero-field transport; single-band models; `ldft --interp` (true derivatives of the BoltzTraP2 fit) |

The band-diagonal B-field moment needs the band curvature d²ε_n/dk_i dk_j.
`lwann` and `ltb` take the band-diagonal element of the rotated second
derivative, ⟨n|∂_i∂_j H|n⟩. Second-order perturbation theory gives

    d²ε_n/dk_i dk_j = ⟨n|∂_i∂_j H|n⟩ + Σ_{m≠n} (v^i_nm v^j_mn + v^j_nm v^i_mn) / (ε_n − ε_m)

and the sum is missing. Near an avoided crossing it dominates. Two-band model
H = [[cos k, Δ], [Δ, −cos k]], Δ = 0.2, at k = 1.521:

```
<n|H''|n>  = +0.0121    d2e/dk2 (finite difference) = -4.5422
```

wrong in size and sign. A semimetal with band touchings near the Fermi level
sits in exactly this regime.

**For a fix.** The sum closes the band loop n→m→n and is therefore gauge
invariant (unlike the inter-band B-field moments of KI-01). Two points need
care: (1) `hvk` carries the generalised Peierls correction (the derivative in
the convention with orbital positions) while `hck` does not; the formula needs
both derivatives in the same convention, i.e. the matching second-order
correction terms −i[ρ_i, ∂_j H] − i[ρ_j, ∂_i H] − [ρ_i, [ρ_j, H]] added to `hck`,
or both taken without correction (the curvature is convention independent);
(2) exactly degenerate pairs must be excluded from the sum (cf. KI-11).

---

### KI-18 — Dependency lower bounds are not tested

Resolved by patch epw-07, see KI-R33.

---

### KI-19 — Symmetry operations from the space-group number are in the standard setting

Resolved by patch epw-06, see KI-R32.

---

### KI-20 — The kernel exits with status 0 when it stops on an error

| | |
|---|---|
| Severity | low (ergonomic; matters for scripted workflows) |
| Confidence | confirmed |
| Location | `src_linretrace/auxiliary.F90:stop_with_message` (plain `stop`) |

`linretrace` with `BFieldMode = T` on an energy file without B-field elements
prints "Bfield optical elements required for Bfield quantities", writes no
output, and returns exit status 0. Every check that ends in
`stop_with_message` behaves the same, so a batch script or workflow manager
cannot tell a failed run from a successful one except by the missing output
file. `error stop` (Fortran 2008) instead of `stop` would return a non-zero
status; the MPI branch already aborts with -1.

---

### KI-21 — `lwann` ignores `case_wsvec.dat` (Wannier90 `use_ws_distance`)

| | |
|---|---|
| Severity | low (consistency with other Wannier90 consumers) |
| Confidence | confirmed (by reading; not yet quantified) |
| Location | `structure/wannier.py:_readHr`, `structure/es.py:_ftHamiltonian` |

Since version 3.0, Wannier90 interpolates with `use_ws_distance = .true.` by
default: each hopping H(R) is split over the equivalent lattice vectors listed
in `case_wsvec.dat`. `lwann` uses `case_hr.dat` alone, i.e. the plain
Fourier sum. Its bands can therefore differ slightly from Wannier90's own band
plot. EPW interpolates with its own Wigner-Seitz vectors; with
`use_ws = .false.` (its default) it agrees with `lwann`: 0.01 meV on the
Ta2PdSe6 test run. `lepw convert` compares every EPW energy with the energy
file and stops on a mismatch, so an inconsistent setting cannot pass
unnoticed. Fix: read `case_wsvec.dat` when present and apply the same
splitting.

---

## Performance opportunities (identified, not implemented)

### PERF-02 — The generator re-reads and re-evaluates everything each iteration

| | |
|---|---|
| Expected gain | approaches the ratio (new points)/(total points) after a few iterations |
| Location | `structure/generators/*.py`, `structure/meshgenerator.py` |

Each refinement iteration constructs a fresh `TightBinding` /
`Wannier90Calculation`, re-parses the hopping file, and evaluates the model on
the **entire** mesh — including the k-points that were already evaluated in the
previous iteration and were not touched by the subdivision. After a few
iterations most of the mesh is unchanged, so most of the work is repeated.

**The mesh is purely additive.** With the enforced odd `refinement_factor`
the central child of a subdivided parent sits exactly on the parent, so every
parent coordinate survives; only its weight and `cell_delta` shrink. Verified
on a 4-parent test mesh: 4 parents in, 56 points out, **52 added, 0 removed**.
Since the per-k physics (energies, velocities, curvatures, moments) depends
only on the coordinate, every surviving row could be copied verbatim rather
than recomputed.

**What makes it non-trivial is bookkeeping, not physics** -- and *not*
symmetry: the star average at a k-point depends only on that k-point,
`symop` and `h(r)`, so a reused row stays valid on the symmetrised path too.
The obstacles are:

1. **Row indices are permuted.** `refine_kmesh` concatenates survivors and
   children and then calls `_merge_duplicates_with_tolerance`, which uses
   `np.unique` on rounded coordinates and therefore returns a
   lexicographically sorted mesh. A parent at row 0 came back at row 13 in the
   test above. An incremental generator needs an explicit
   `old_row -> new_row` map, which the refinement would have to return.
2. **The generator writes a fresh file from a fresh calculation object.**
   Reusing rows means reading the parent HDF5 back and splicing `energies`,
   `velocities`, `curvatures`, `moments` and `momentsBfield` into the new
   arrays -- and `momentsBfield` is stored as one dataset per k-point
   (KI-02), so the splice is `nkp` reads.
3. **Global quantities must still be recomputed** -- `_calcFermiLevel`, the
   gap detection, and the `opticalMoments[...,6:]` truncation test all look at
   the whole mesh. These are cheap, but they have to run after the splice, not
   before.
4. **`refinement_factor` must stay odd** for the additive property to hold.
   It is currently forced odd, but an incremental generator would depend on
   that invariant rather than merely benefit from it, so it should be asserted
   explicitly.

A fix therefore means extending the `MeshGenerator` protocol with an optional
`generate_incremental(new_points, new_weights, row_map, parent_hdf5,
output_path)` and having `refine_kmesh` return the row map. Worth doing now
that PERF-R1 is closed; the two touch the same code.

Cheaper intermediate step with most of the benefit for large Wannier models:
keep the calculation object alive across iterations (resetting the accumulator
lists) so the `_hr.dat` parse and the FT prefactor setup happen once.

### PERF-03 — A compiled / OpenMP kernel for the symmetrised path

| | |
|---|---|
| Expected gain | modest on top of PERF-R1 |
| Location | new |

`--openmp` currently only exports `OMP_NUM_THREADS` and friends before NumPy is
imported (`scripts/ltb/openmp_utils.py`), i.e. it is BLAS/LAPACK threading and
nothing else. There is no OpenMP anywhere in the refinement or in the
generators' own loops.

Now that PERF-R1 has vectorised the star expansion, the remaining hot spot is a
batch of small `eigh` calls plus a few `einsum` contractions, which BLAS
already threads. On the Fortran side, PERF-R2 removed the polygamma
bottleneck, so the same caution applies there: profile before assuming the
kernel is still where the time goes. A dedicated compiled kernel would only be worth it if
profiling after PERF-R1 still shows the per-k work dominating. Do not start
here.

### PERF-06 — `structure/tb.py` reducible branch is still unblocked

| | |
|---|---|
| Expected gain | memory only |
| Location | `structure/tb.py:_computeHk`, reducible branch |

The Wannier reducible branch was blocked in patch 05 and the symmetrising
branches of both files in patch 08, but the tight-binding *reducible* branch
still allocates `hk`, `hvk`, `hck` at full `(nkp, nbands, nbands[, 3/6])`.
For tight-binding models `nbands` is usually small enough that this does not
bite, which is why it was left alone; the blocking pattern from the other
three branches transfers directly if it ever does.

### PERF-07 — The chemical-potential search may dominate the polygamma budget

| | |
|---|---|
| Expected gain | unknown until measured; potentially large |
| Location | `src_linretrace/root.F90`, `occ_digamma_D/_Q` and the Ridders driver |

`occ_digamma` evaluates `psi_0` over `nband_max` (all bands, not the
`nbopt_min:nbopt_max` optical range) times `nkp`, **twice per Ridders
iteration**, with `maxiter` = 200 in the quad branch. `calc_polygamma`
evaluates `psi_1..psi_3` over `nbopt` times `nkp` **once**. The ratio of
evaluations is roughly

    2 * n_iter * nband_max / (3 * nbopt)

which for `nband_max = 20`, `nbopt = 10` and 20 iterations is ~27x more work
in the search than in the response.

**Measure before acting.** `niitact` is already printed per temperature step
next to `pot%MM`, and `timings(4)` already isolates polygamma evaluation from
`timings(5)`/`timings(6)`. Those two numbers settle whether this is the hot
spot at all.

If it is, the candidate is Newton rather than Ridders: the derivative is
analytic and already implemented as `polygamma2psi1` in `fermi.f90`,

    dn/dmu = (beta / 2 pi^2) * sum_k w_k * Z * Re psi_1(z)

so ~5 iterations instead of ~20, and `psi_range_*(z, 0, 1, psi)` returns both
orders from a single recurrence pass. Keep bisection as the fallback for the
`lT0 .and. muFermi` staircase case, where the existing comment correctly notes
that secant-type updates are ill-conditioned.

### PERF-04 — `openmp_utils` lives under `scripts/ltb/` but is generator-agnostic

| | |
|---|---|
| Expected gain | none (hygiene) |
| Location | `scripts/ltb/openmp_utils.py` |

`scripts/lwann/refine_kmesh.py` imports it from the `ltb` package. It should
move to `scripts/openmp_utils.py` with a re-export shim left behind, as part of
the planned refactor of the refinement into a fully input-agnostic module.

### PERF-05 — `detect_refinement_scale` probe grid is larger than it needs to be

**Superseded by patch 19 (KI-R14):** `detect_refinement_scale` no longer drives
the refinement; selection goes through `select_refinement_panels`, which needs
no probe grid at all. The function is retained only for callers that still
import it. Entry kept for provenance.

| | |
|---|---|
| Expected gain | small, already largely realised |
| Location | `structure/meshrefine.py` |

Patch 02 reduced the probe grid from 110k+10k to 12k+4k points, replaced the
element-wise `mpmath.polygamma` loop with a vectorised recurrence + asymptotic
series (~280x), and cached the analytic kernel across iterations. The function
now costs ~20–30 ms per iteration, so further tuning is not worth it unless the
probe grid is ever put back in the inner loop.

Retained here only to record the reasoning: the metric needs `max|defect|` and
its half-level set, both of which are resolved to well under a percent at the
reduced sizes.

---

## Resolved

Kept for provenance; do not renumber.

### KI-R1 — Boltzmann constant missing from the refinement metric

*Closed by patch 01.* `structure/meshrefine.py` used `beta = 1.0/temperature`
with the temperature documented and validated in Kelvin while all energies are
in eV. `beta` was therefore too small by `1/kB ~ 1.16e4`, i.e. the df/da kernel
was evaluated at a temperature four orders of magnitude too high. Fixed by
adding `kB_eV` to `structure/units.py` and routing both `digamma_im` and
`df_da` through a `_beta()` helper. See KI-05 for the remaining duplication.

### KI-R2 — Refined meshes reported `ndim = 0`

*Closed by patch 03/04.* Generators construct their calculation object with
`nkx = nky = nkz = 1`, so `_defineDimensions` reported `ndim = 0` and
`dims = [F,F,F]`. That propagated into `.unitcell/ndim`, where `linretrace`
warns about reduced dimensions and `postproc` takes its `ndim == 0` branch —
zeroing the off-diagonal Onsager elements and skipping the tensor inversion.
Every refined file produced before patch 03 carries wrong dimensionality
metadata and should be regenerated. See KI-07 for the residual caveat.

### KI-R3 — Irreducible meshes lost the optical-element symmetrisation

*Closed by patch 06.* `_computeHk` symmetrises the optical moments over the
star of each k-point only on its `irreducible` branch. The generators built
their calculation object with `irreducible=False`, so a refined wedge went
through the reducible branch: raw `v_i v_j` at wedge points, whose weighted sum
is not the BZ average. Cubic single-band model at 8x8x8:

```
irreducible run, symmetrised     : [0.2500  0.2500  0.2500]
same wedge via setCustomKmesh    : [0.2148  0.3203  0.2148]   <- wrong
reducible reference              : [0.2500  0.2500  0.2500]
```

Band energies are symmetry invariant, so the refinement error metric converged
normally and the failure was silent. Fixed by passing `.unitcell/symop` from
the coarse HDF5 into `setCustomKmesh`, which then selects the symmetrising
path. Validated: a refined *irreducible* mesh of 113 k-points and the
corresponding refined *reducible* mesh of 2280 k-points now agree to eight
decimal places.

**Follow-up:** the mechanism used to select that path — setting
`self.irreducible = True` in `_setCustomSymmetries` — also flipped
`.kmesh/irreducible` in the output file, which on the Fortran side means
something entirely different and broke the weights. See KI-R11.

### KI-R4 — Weight redistribution mixed inequivalent parents

*Closed by patch 01.* `refine_kmesh` pooled all removed parent weights and
redistributed them uniformly over all children of all parents. Total weight was
conserved, but weight was transferred between parents whenever their weights
differed — the generic case for an irreducible mesh, where the weight encodes
the star multiplicity. Replaced by a per-parent split `w_parent / n_children`.

### KI-R5 — Plain `lwann` crashed on every invocation

*Closed by patch 03.* The `--disorder` argparse block is commented out in the
public branch (the extension is not distributed) while `main()` still branches
on `args.disorder`, giving
`'Namespace' object has no attribute 'disorder'`. Fixed with
`parser.set_defaults(disorder=None)`, which is a no-op when the option is
re-enabled in a branch that ships the extension.

### KI-R6 — Log-spaced probe grid degenerated for `mu != 0`

*Closed by patch 02.* `detect_refinement_scale` built its mu-centred grid as
`geomspace(|mu|, |mu| + window)`. That is only genuinely logarithmic for
`mu ~ 0`: for `mu = 0.83, window = 0.1` the ratio is 1.12 and the "log" grid
degenerated into a second uniform grid, leaving the kernel peak unresolved.
Replaced by geometric spacing of the *offsets* from mu.

### KI-R7 — `structure.generators` was not a declared package

*Closed by patch 03.* `setup.py` did not list `structure.generators`, so
`LtbGenerator` was missing from any pip-installed build and `ltb refine` only
worked from a source checkout.

### KI-R8 — Wannier reducible branch stored a guaranteed-zero imaginary part

*Closed by patch 08.* For non-orthogonal lattices `opticalMoments` carries nine
components: six real `Re(v_a^* v_b)` and three imaginary parts of the
*off-diagonal* Cartesian pairs. `structure/tb.py` writes
`vk2[...,3:].imag` (components xy, xz, yz) in both of its branches, and so does
the irreducible branch of `structure/wannier.py` — but the reducible branch of
`structure/wannier.py` wrote `vel2[...,:3].imag`, i.e. the imaginary part of
`v_x^* v_x, v_y^* v_y, v_z^* v_z`, which is identically zero by construction.

Two consequences: the imaginary off-diagonal elements were silently lost, and
the truncation test that follows (`if not np.any(abs(opticalMoments[...,6:]) >
1e-6): truncate`) then *always* fired, dropping columns 6:9 entirely. Affected
`lwann` runs on non-orthogonal lattices only; orthogonal cells take the
three-component path and were never affected.

### KI-R9 — Wrong Bernoulli coefficient in the CERNLIB quad table

*Closed by patch 10/11.* `wpsipg_hp.F77` hard-codes all 80 series
coefficients `C(i,K)` as 30-digit literals. One is wrong:

```
C(13,0):  file  5.4827583333...Q+3
          exact 5.4827583333...Q+4      (B_26 / 26)      <- factor of ten
```

Every other entry checks out against `B_2i (2i+K-1)!/(2i)!`.

`K = 0` is `psi_0`, i.e. `occ_digamma`, i.e. the chemical-potential search.
The index 13 is only reached when `kmax >= 13`, so the **double** build
(`kmax_double = 7`) is unaffected and the **quad** build
(`kmax_quad = 16`) is. Measured worst relative error over K = 0..4 against
`mpmath` references, in real quad arithmetic:

```
wpsipghp (old)   3.41e-27
psi_fast (new)   9.81e-34        (quad eps = 1.93e-34)
```

with the discrepancy concentrated exactly where predicted -- `K = 0` at small
`|Im z|`:

```
z = (0.5, 0.0001)  K=0    old 2.8e-27    new 9.8e-34
z = (3.7, 0.02  )  K=0    old 3.4e-27    new 1.7e-34
```

So the quad branch has been running the chemical-potential search four digits
short of what it advertises.

`psi_fast.F90` does not transcribe the table. It stores 16 Bernoulli numbers
as exact integer numerator/denominator pairs and builds the K dependence from
exact small integers, because the factorial ratio is one
(`1/(2i)`, `1`, `2i+1`, `(2i+1)(2i+2)`, `(2i+1)(2i+2)(2i+3)`). Every number a
reader must check is now a Bernoulli numerator they can look up.

**Consequence for reproducibility:** quad results will not be bit-identical to
previous runs. The converged `mu` shifts at the ~1e-27 level -- unobservable,
but not zero.

### KI-R10 — Quad branch did not deliver quad precision

*Closed by patch 10/11.* Independently of KI-R9, the recurrence target and
the series order were mismatched. `wpsipg_hp` walks the argument up to
`Re V ~ 15` and then evaluates a 16-term Bernoulli series. Measured worst
case over K = 0..4 at `Re z = 1/2`, `Im z -> 0`:

```
walk to Re V ~ 15 (the old setting) : 4.3e-29
walk to |V|  = 22                   : 6.4e-37
walk to |V|  = 28                    : 2.1e-40
```

against a quad epsilon of 1.9e-34. The old code paid for 16 terms and then
stopped the walk too early to use them, losing ~5 digits precisely at
`E = mu` -- the one place where the quad branch exists to help.

`psi_fast` walks to `|V| = 28`, chosen as the smallest target at which an
argument that just fails the gate and one that just passes it both land within
4 x epsilon (`|V| = 28`, no walk, 16 terms: 2.2e-34). The double branch walks
to `|V| = 12` with a 9-term series, which is both more accurate and two steps
cheaper than the old `Re V ~ 15` with 7 terms.

### KI-R11 — `.kmesh/irreducible` conflated "wedge" with "regular grid", destroying refined-mesh weights

*Closed by patch 13 (Python) and patch 14 (Fortran).* **Severity: high — wrong
physical results, silently.**

`.kmesh/irreducible` has exactly one consumer in `linretrace`, and it is not
about symmetry at all. `input.f90` reads `/.kmesh/weights` only when the flag is
`.false.`, and `main.F90` otherwise reconstructs the weights in quad precision as

```fortran
nkred = kmesh%nkx*kmesh%nky*kmesh%nkz
kmesh%weightQ(ik) = kmesh%multiplicity(ik) * kmesh%weightsum / real(nkred,16)
```

The flag is therefore a promise that *the weights are reconstructible from the
grid dimensions*, which is true only for a regular Monkhorst-Pack grid.

The KI-R3 fix made `_setCustomSymmetries` set `self.irreducible = True` in
order to select the symmetrising branch of `_computeHk`. `h5output` writes that
same attribute, so every refined wedge went out flagged `irreducible = True`
while carrying the custom-mesh convention `nkx = nky = nkz = 1` and
`multiplicity = 1`. `linretrace` then discarded the (correct) `/.kmesh/weights`
and assigned `weightQ = weightsum` to **every** k-point.

Graphene, `templates/graphene.tbdata`, 12x12x1 coarse, three refinement steps,
`T = 300 K`, `gamma = 0.01 eV`, `L11` intra:

```
                          nkp        mu [eV]      L11_xx        L11_yy
reducible refined         192     2.5e-15      1.0939e+06    1.2040e+06
irreducible refined        43    -2.95        6.1484e+07    6.1484e+07   <- wrong
irreducible refined (fix)  43     2.5e-15     1.1490e+06    1.1490e+06
reducible 300x300       90000     6.3e-13     1.3772e+06    1.3772e+06
```

The total weight was `nkp * weightsum` instead of `weightsum`, so `L11` came out
a factor `nkp` too large and the chemical-potential search collapsed to the
bottom of the band. Reducible refined meshes were unaffected, which is why the
two routes disagreed.

**Python fix (patch 13).** The two meanings are now separate attributes:
`self.irreducible` keeps the grid-reconstructability meaning and is always
`False` for a custom mesh; the new `self.symmetrize` selects the star-averaging
code path. `h5output` writes `.kmesh/symmetrized` so that a continuation run
(`ltb refine refined_iter_N.hdf5 ...`) still picks up `symop`, and raises if
`irreducible` is set while `sum(multiplicity) != nkx*nky*nkz`.

**Fortran fix (patch 14).** `/.kmesh/weights` is now read unconditionally, and
the quad reconstruction is guarded by the same consistency condition
(`kmesh%uniformgrid`). Files written by the unpatched Python are therefore
rescued rather than silently mis-integrated. Verified: the legacy 43-point file
above reproduces the patched result bit for bit under the patched binary.

**Validation.** The symmetrised wedge equals the direction-average of the
reducible refinement of the same underlying mesh to 2e-11 relative:

```
refined reducible  (208 pts):  (L11_xx + L11_yy)/2 = 1181844.8306559924
refined irreducible (51 pts):   L11_xx = L11_yy    = 1181844.8306336943
```

Regular (ir)reducible grids are bit-identical before and after both patches.

### KI-R12 — `minimal_weight` was 1.0 for every custom mesh

*Closed by patch 14.* `input.f90` derived

```fortran
kmesh%minimal_weight = minval(kmesh%multiplicity) / real(kmesh%nkx*kmesh%nky*kmesh%nkz,8)
```

which for the custom-mesh convention collapses to `1/1 = 1.0`. It is the exit
criterion of the bisection in `find_mu_DFT` (`root.F90:128-129`), so with
`ElectronOccupation`, a `Bandgap` scissor, or scattering-file band shifts the
search returned after a single step, with an occupation deviation of up to one
full electron and a correspondingly arbitrary `mu_dft` and gap classification.
This affected **reducible** refined meshes too. Replaced by
`minval(inputweight) / weightsum`, which is algebraically identical for a
regular grid and correct for an adaptive one.

### KI-R13 — `.structure/weights` in the output file was uniform for adaptive meshes

*Closed by patch 14.* `output.F90` wrote `multiplicity / nkp`, which is uniform
for any custom mesh — exactly the adaptive weighting thrown away — and was
normalized inconsistently between reducible (sum = 1) and irreducible
(sum = nkx*nky*nkz/nkp) grids. `postproc/output.py` feeds this array to
`calcDOS`, so DOS/NOS plots made from the *output* file disagreed with the same
plots made from the *energy* file, which uses `.kmesh/weights`. Now written as
`kmesh%inputweight`, i.e. summing to `weightsum` in every case, so the NOS
saturates at the electron count. **Note:** this changes the normalization of
`.structure/weights` for regular grids as well; anything downstream that
re-normalized the old array should be checked.

### KI-R14 — Refinement metric was a signed sum and could rise on a finer mesh

*Closed by patch 19.* **Severity: medium — no wrong results, but the loop could
not converge and reported a false regression.**

`compute_error` returned `|1 - int df/da|` over the sampled band axis, i.e. the
absolute value of the SIGNED sum of per-panel trapezoid defects. The trapezoid
rule underestimates a concave integrand and overestimates a convex one, and
`df/da` is a peak: concave over its top, convex in both tails. The two
contributions therefore always carry opposite signs, in every system. When they
are of comparable size, an iterate whose peak defect cancels part of the tail
defect scores better than the strictly finer mesh that follows it.

Graphene 48x48x1 irreducible, `gamma = 1 meV`, `T = 1 K`:

```
nE        signed |sum d_i|    sum |d_i|
475            0.04480         0.04501
587            0.02301         0.04242   <- signed dips (cancellation)
1435           0.02966         0.03135   <- signed rebounds, L1 keeps falling
714051         0.00644         0.00665
```

The plateau detector read the 587 -> 1435 step as a **-28.89% regression** and
stopped. Refinement only adds k-points, so iteration 6 contained every point of
iteration 5 and was strictly the better sampling.

A second, independent defect made the target unreachable anyway.
`detect_refinement_scale` flagged energies by the POINTWISE interpolation defect
`|analytic - interpolated|` and converted their spread into a mu-centred radius.
The kernel amplitude is `1/(pi*gamma)` at mu against `gamma/(pi*eps^2)` in the
tails, a ratio of `(eps/gamma)^2`, so the peak always outranks the tails however
coarse the tails are. The window collapsed onto its `2*kernel_width` floor from
iteration 4 while the residual sat between 0.01 and 0.1 eV. Panel-resolved
budget at 714051 energies: peak `+0.00011`, tails `+0.00654`. The metric fell as
`N^-0.26`; with `--plateau_tol 0` the run reached only 0.0064 at 357217
k-points. Forcing the window open to its 0.1 eV ceiling did hit the target, but
needed 521905 k-points.

**Fix.** Both halves now use the same quantity, the per-panel quadrature defect
`d_i = trapezoid_i - exact_i` with `exact_i` from 5-point Gauss-Legendre:

* `compute_error` returns `sum|d_i| + |1 - sum exact_i|` (discretisation plus
  truncation of the sampled range). Monotone under refinement.
* `select_refinement_panels` marks panels by `|d_i|` until they account for
  `--defect_fraction` (0.9) of the total; `hotspot_mask_from_panels` selects the
  k-points bracketing them. Whole panels rather than a radius, so reaching a bad
  tail panel no longer drags in every k-point closer to mu.

Because `|sum d_i| <= sum|d_i|`, the metric is conservative: nothing previously
converged becomes unconverged. Runs that used to pass through cancellation now
need more iterations.

**Result.** Graphene, default settings, irreducible start:

```
start        iterations   final k-points   error
24x24x1           7            357         0.00112
48x48x1           6            425         0.00207
```

against *never converging* before. Controls unaffected: simple cubic 8^3
(gamma=1e-3, T=10K) converges in 3 iterations, cubic 16^3 (gamma=1e-2, T=300K)
in 1, square 16^2 in 2, and the `lwann refine` route in 7.

Rejected along the way: estimating `d_i` by the embedded rule
`(4/3)|trap_h - trap_h/2|`. It is 6x cheaper but collapses exactly where it is
needed, on a coarse mesh whose panels are wider than the kernel — 20.3 against a
true 39.7 on the graphene start. The kernel is closed-form, so Gauss-Legendre is
the right tool; 5 nodes is converged to four figures (0.006653 vs 0.006652 at 20
nodes) and costs 2.6 s at 714k panels.

### KI-R15 — Interband was documented as on by default and coded as off

*Closed by patch 16.* `config.f90:133` set `algo%lInterbandQuantities = .false.`
while `documentation/configspec:16` had always said `Interband = (default = T)`.
A hand-written config omitting the key silently produced an intraband-only run.
`lconfig` writes the key explicitly, so interactive users were unaffected.
Default is now `.true.`; the new `algo%lInterbandExplicit` (set from the
`bool_find` return) distinguishes an explicit request — missing full optical
elements remain a hard error — from the default being on, where main.F90 now
deactivates interband with a warning instead of aborting on `--intraonly` files.

### KI-R16 — `--energy_window` help text described a ceiling as the window

*Closed by patch 18.* `ltb refine --help` said "Energy window around mu for
hotspot detection. Default: 0.1", which reads as though 0.1 is the window in
force. It is a ceiling: the window used was
`min(energy_window, max(floor, reach))` and sat at its `2*kernel_width` floor
for most of a run. `lwann` already said "Ceiling for"; both now spell out the
formula and point at the per-iteration log line. (Patch 19 replaced the radius
mechanism entirely — see KI-R14 — but `energy_window` survives as the guard
against band-edge van Hove defects.)

### KI-R17 — Intra-orbital symmetry check had an inert orbital filter, and only warned

*Closed by patch 21.* Two defects in
`structure/tb.py:_checkSymmetriesTightbinding`.

First, the orbital filter never fired:

```python
band2_1  = int(self.tbdata[itb1][3]) - 1   # itb1 -- should be itb2
band2_2  = int(self.tbdata[itb1][4]) - 1   # itb1 -- should be itb2
if band1_1 != band2_1 or band2_2 != band2_2: continue   # name vs itself
```

Both identifiers were read from `itb1`, so `band2_1` was trivially equal to
`band1_1`, and `band2_2 != band2_2` is always false. A hopping belonging to
orbital pair `(a,a)` could therefore be matched against an entry from a
*different* orbital pair that happened to share an r-vector and a hopping
value, making the check too permissive on multi-orbital models — it could
report `True` on genuinely broken symmetry. Single-orbital models were
unaffected, which is why it went unnoticed.

Second, a failed check only warned and then built the irreducible mesh anyway.
On a test model whose hoppings broke the C4 symmetry of its cubic cell, that
produced `L11 = 2.886e+07` against the correct reducible-grid value of
`3.816e+07` — a 32% error that does not close with mesh density, because the
reduction folds each wedge point onto a star the band structure does not
possess. The check now raises on irreducible grids; `--red` remains the
documented escape and still works.

(For the record: the warning was working correctly and had been printing all
along. It was missed during the patch-20 investigation because the diagnostic
runs grepped stdout down to k-point counts.)

### KI-R18 — Density recommendation assumed the metric falls as 1/n

*Closed by patches 23 and 24.* `recommend_density` extrapolated the required
mesh as `error / target`, i.e. assuming `metric ~ 1/n`. The metric falls
considerably faster over the useful range — local slopes of 2.3 for graphene
and 3.1 for cubic — so the recommendation was badly inflated: it asked for
768x768 where 420x420 reaches the target.

Patch 23 measured the local slope by decimation. Patch 24 replaced that with a
fixed exponent equal to the active dimension count and a fitted amplitude,
after the measured-slope version proved unstable (see KI-R19).

Decimation is the enabling trick and costs nothing: keeping the k-points of a
regular mesh whose fractional coordinates also lie on a coarser grid reproduces
the coarser mesh's energy set *exactly*, verified to machine precision against
separately generated 24x24, 16x16 and 12x12 graphene meshes. Symmetry
operations are integer matrices in fractional coordinates, so the star of a
coarse-grid point stays on the coarse grid, which makes this valid on an
irreducible wedge; and only the band axis is needed, not the weights.

---

### KI-R19 — Density recommendation was anchored on a single mesh's metric

*Closed by patch 24.* The metric is **not monotone in mesh density**.
Commensurability between the grid and the band structure makes individual
meshes lucky or unlucky. Graphene at `(500 K, 1 meV)`:

```
n =  32   0.58212
n =  48   0.04135     <-- lucky
n =  66   0.07377     <-- finer, yet WORSE
n =  96   0.04733
n = 132   0.02305
n = 264   0.00435     <-- where the target is really met
```

Extrapolating from the raw value at one anchor inherits that anchor's luck:
anchored on `n = 48` the recommendation was 132, anchored on `n = 132` it was
480, for a true answer near 264. The fix fixes the exponent at the active
dimension count and fits only the amplitude, as a geometric mean of
`e_i * n_i**d` over every available decimation. Comparing the three estimators
against known crossings:

```
estimator                        range        within-corner spread
raw value at one anchor       0.32 - 1.33            4.1x
fitted slope and amplitude    0.75 - 1.73            1.8x
fixed p = d, fitted amplitude 0.78 - 1.32            1.4x
```

Note the non-monotonicity is real structure, not noise: a mesh can be genuinely
better than a finer one when it sits favourably relative to a band feature. So
"the metric improved" and "the mesh improved" are not the same statement — a
close relative of KI-13.

---

### KI-R20 — Convergence was judged on a metric component no mesh can reduce

*Closed by patches 27 and 29.* The metric is a sum of a per-panel trapezoid
defect and a truncation term `|1 - sum exact_i|`, and only the first responds
to k-points. The second is kernel weight lying beyond the band range: `df/da`
integrates to one over infinite energy while the bands span a finite interval.
Once the mesh resolves the band edges it stops falling.

```
mesh (orthorhombic, 1.2 eV band)   nkp    metric    sum|d|   |1-exact|
32x16                              153   0.02185   0.01117    0.01068
76x40                              819   0.01100   0.00032    0.01068
240x48                            3025   0.01073   0.00005    0.01068
320x64                            5313   0.01070   0.00002    0.01068
```

With the default 5e-3 tolerance applied to the *total*, no mesh of this system
could ever converge. `refine` reported a mesh whose refinable defect was
0.001106 — transport error +0.19%, i.e. converged — as a failure, blaming the
initial mesh. Both `refine` and `inspect-mesh` now judge the refinable part and
report the floor separately.

This also explains the cubic saturation at ~0.0043 recorded earlier as an
unexplained floor: it is exactly that model's truncation term. Graphene's is
only 0.0002, which is why the problem went unnoticed there.

Caveat recorded during the fix: the floor is only *asymptotically*
mesh-independent. On graphene it runs 0.0480, 0.0050, 0.00012, 0.00021 for
n = 12, 24, 48, 96 and is settled from about n = 96; on a very coarse mesh the
band edges are unresolved and a measured floor is a lower bound.

**`--energy_window` does not affect the floor.** That parameter enters hotspot
selection only, never `compute_error` or `panel_defects`. An earlier draft of
this fix advised widening it; that advice was wrong and is contradicted by
direct measurement (floor 0.010676 at windows of 0.1, 0.3, 1.0 and 3.0 eV).
Nothing reduces the floor except a different model: it is set by the bandwidth
relative to the kernel width. The dead `--energy_window` flag was removed from
`inspect-mesh`, where it had been accepted, documented, and inert.

---

### KI-R21 — `inspect-mesh` output was misleading in four ways

*Closed by patches 25 and 26.* Reported together because they surfaced from one
user session on a 2D graphene mesh.

- `--target` defaulted to `None`, so the verdict and the recommendation — the
  most useful output — were silently omitted unless the user knew to ask. It now
  defaults to 5e-3, matching `refine`'s `--error_tol` and `--parent_tol`, with
  `--target 0` to suppress the verdict.
- The rationale for rounding the axis ratio up printed even on an isotropic
  mesh, where the suggestion is 1:1:1 and there is nothing to act on.
- "falling as n^-2.00" claimed a measurement that patch 24 had replaced with an
  assumed exponent and a fitted amplitude.
- `--debug` produced no additional output; it now prints the decimation table
  the estimate is built from.

Layout was also changed: inactive dimensions are named (`kz inactive: 1
division`) instead of appearing as a bare `1` in the ratio, which invited the
reading that a 2D system had a meaningful third component; and the verdict and
recommendation moved to the end of the block, where the actionable line is
visible.

---

### KI-R22 — `lscat` / `lscat_template`: crash, silent overwrite, two diverging copies

*Closed by patch epw-01.* Four defects in the scattering-template tooling:

- `lscat_template` called `sys.path.insert` without `import sys` and stopped
  with `NameError` on its first statement.
- `lscat` wrote `lscat_template` into the working directory on *every*
  invocation, `--help` included, overwriting an existing (edited) copy without
  asking. Now `--help` writes nothing, and an existing file is kept unless
  `--force` is given.
- `lscat` wrote its own embedded copy of the template, which had drifted from
  the shipped file (no `sys.path` line, no temperature-list example). The
  embedded string is now byte-identical to `lscat_template`;
  `testsuite/tests/test_fullscattering.py` fails if the two diverge again. The
  embedded copy is kept because `setup.py` installs `lscat` but not the
  template file.
- The example functions in `lscat` (`main_tempmode`, ...) used `np` without
  importing numpy. They are never called, but copied code failed.

### KI-R23 — `FullScattering`: no explicit temperature axis, wrong logarithmic μ grid, blocking prompt

*Closed by patch epw-01.*

- **Temperature axis.** Only linear or logarithmic grids could be defined,
  but external self-energies (EPW, DMFT) come on their own temperature list.
  New `defineTemperatureList(temps)` takes the list verbatim. It must be
  finite, positive and strictly increasing: linretrace steps through the axis
  from the last entry to the first and extrapolates μ from consecutive steps
  (`main.F90`), so repeated or unsorted temperatures would break both the
  ordering of the scattering array and the extrapolation.
- **Logarithmic μ grid (severity medium).** With `mlog=True, muabs=False`,
  `defineChemicalPotentials` shifted `self.mumin/mumax` by the DFT chemical
  potential but built the grid from the *unshifted* arguments. The written
  `muAxis` therefore omitted the offset whenever `mudft != 0`. The grid now
  spans the shifted endpoints, which is what the kernel does for its own
  MuMode grid. Linear grids and `muabs=True` were unaffected.
- **Blocking prompt.** `createOutput` asked interactively before overwriting,
  which hangs unattended scripts. New argument `overwrite`: `None` (default)
  keeps the prompt, `True`/`False` decide without asking.
- The Boltzmann constant now comes from `structure.units.kB_eV` instead of
  two local literals (same value; cf. KI-05).

---

### KI-R24 — `lwann` rescaled Angstrom data when `.wout` reported Bohr

*Closed by patch epw-02.* Severity **high** for affected runs: wrong absolute
transport coefficients, no warning.

`_readWout` took `length_unit` from `case.wout` and `_readNnkp` multiplied the
real lattice by it (0.529 for Bohr), divided the reciprocal lattice by it, and
then multiplied the volume, already computed from the rescaled lattice, by its
cube a second time. But Wannier90 writes `case.nnkp` in Angstrom and inverse
Angstrom whatever `length_unit` is (`kmesh_write` applies no conversion;
`length_unit` only affects `.wout`), and `case_hr.dat` holds no lengths.

Measured on a three-orbital model, `.wout` in Bohr against Ang: volume ×0.0220
(= 0.529^6), `momentsDiagonal` ×0.280 (= 0.529^2), hence conductivities
×12.75 (= 0.529^-4). Energies were unaffected, so nothing looked wrong until
absolute values were compared. Runs with the default `length_unit = Ang` were
never affected.

Fix: no lengths are rescaled. `_readWout` still reads the unit, for the log
only. `testsuite/tests/test_lwann_units.py` checks that the Ang and Bohr
variants give bitwise identical output and that `lwann` agrees with `ltb` on
the same model (volume, reciprocal lattice, energies, band-diagonal moments).

### KI-R25 — `wannier_export` wrote `recip_lattice` without 2π

*Closed by patch epw-02.* Severity low. The exporter wrote `tb.kvec / 2π`, on
the stated assumption that Wannier90 stores b/2π. Wannier90 stores b with the
2π (b_i · a_j = 2π δ_ij). Files exported from `ltb` models therefore carried a
`.unitcell/kvec` 2π too small after `lwann`. That scaled the absolute "RMS dE
per fractional step" printed by `inspect-mesh` and the `linspect`
Brillouin-zone plot; the mesh-ratio suggestions, built from ratios, were
unaffected. The exporter now writes `tb.kvec` unchanged, and
`test_wannier_export.py` checks b_i · a_j = 2π δ_ij.

---

### KI-R26 — `lwann` hung on spin-orbit `.nnkp` files and rejected SCDM ones

*Closed by patch epw-03.* Wannier90 writes one of three projection blocks
(`kmesh_write`): `projections` (2 lines per projection),
`spinor_projections` (3 lines, spinor Wannier functions, no plain block), or,
for SCDM, an empty `projections` block plus `auto_projections` (count only,
no centres).

- **Hang.** Every block was located with
  `while not readline().startswith('begin ...')`, which never ends at the end
  of the file. Spin-orbit files (no `begin projections`) and any `.nnkp`
  missing a block made `lwann` run forever. A helper `_seekNnkpBlock` now
  raises `IOError` naming the missing block.
- **Spin-orbit.** `spinor_projections` is read (3 lines per projection). Since
  every band then holds one electron, `weightsum = 1` is set with a warning if
  `--soc` was not given; before, a forgotten `--soc` would have doubled all
  occupations silently. The charge bound in `readData` now reads electrons per
  band × bands × spin channels instead of `2 × bands`.
- **SCDM.** The empty `projections` block gave `nproj = 0` and failed with a
  misleading "inconsistent number of projections". `auto_projections` is now
  read, and the centres for the generalised Peierls correction come from the
  'Final State' block of `case.wout` (Cartesian, in its `length_unit`). If none
  are found they are zero, with a warning: inter-band elements then lack the
  correction, band-diagonal ones are unaffected.

`testsuite/tests/test_lwann_projections.py` checks a spin-doubled model written
with `spinor_projections` against the plain model (same μ, every band twice,
same band-diagonal elements), SCDM centres in Ang and Bohr against the plain
run (inter-band elements to 2e-7), and that broken files raise instead of
hanging. On the previous code it times out or fails in six places. See KI-15
for the projection-centre case.

---

### KI-R27 — `lwann --intraonly` saved no memory

*Closed by patch epw-04.* The memory-saving path of `computeHamiltonian`
(`intraonly=True`: band-diagonal arrays only) was reached from `lwann refine`
but not from plain `lwann`: its three `computeHamiltonian` calls (standard,
`--dmft`, `--disorder`) did not pass the flag, and only `outputData` trimmed
the arrays before writing. The file was correct, but the peak memory was that
of the full run: 788 MB for a 16-orbital model on a 16^3 mesh, the same as
without `--intraonly`, now 171 MB. All three calls now pass it.

---

### KI-R28 — `ldft --mesh` produced no new mesh, and interpolation errors were hidden

*Closed by patches bt-01 and bt-02 (September 2026).* Severity medium.

- On NumPy ≥ 2.0, `BoltztrapInterpolation._generate_mesh` called the removed
  `np.product` (both call sites on the `--mesh` path). `ldft` caught the
  `AttributeError` and continued with a generic warning, so the output file
  silently kept the original k-mesh. Now `np.prod`.
- The `except` clause in `ldft` discarded the exception text: memory errors,
  version problems and the above all looked alike. The message is now logged,
  with a traceback under `--debug`, and a requested `--mesh` that was not
  applied is reported.
- `--mesh` without `--interp` was accepted and ignored; it is now an error, as
  is `--optic --mesh` (checked before the fit).
- `--abs` raised `AttributeError` (`args.truncate`; the argparse destination is
  `trunc`).

### KI-R29 — `_symmetrize` stored v_x·v_y in the xz slot

*Closed by patch bt-02.* Severity medium. In `BoltztrapInterpolation._symmetrize`
the index list `vk[:,:,[0,1,2,1,1,2]]` should read `[0,1,2,1,2,2]`, as at every
other site in the tree. Only the six-component branch (non-orthogonal cells) is
affected, and for most crystal systems the point group forces the off-diagonal
components to vanish anyway: on rhombohedral a-As the xy and xz slots were
bitwise identical but both ~1e-15, matching Wien2k's `symmat`. Wrong numbers
arise for monoclinic and triclinic cells, or Cartesian frames rotated relative
to the symmetry axes.

### KI-R30 — BoltzTraP2 interface hygiene

*Closed by patches bt-01 and bt-03.*

- `DFTData` contained verbatim copies of four BoltzTraP2 methods, two with
  latent `NameError`s (`BoltzTraP2.misc`, `collections`, `functools` not
  imported). It now inherits from `BoltzTraP2.dft.DFTData` and overrides the
  constructor only, so container and consumer (`fite.fitde3D`) stay in step
  across releases. The dependency is four symbols; `check_btp2_version()` warns
  outside the tested range.
- Energies went eV → Ha with the literal `0.0367492929` (implying 27.211408 eV)
  and back with `units.hartree2eV` (27.211325 eV): a relative error of 3.1e-6
  even at the DFT k-points. `units.eV2hartree = 1/hartree2eV` makes the round
  trip exact.
- Dead imports and an unused `gen_bt2_metadata` call removed; `np.bool`
  (removed in NumPy 1.24, reinstated in 2.0) replaced by `bool` in
  `scripts/symmetrize_tightbinding.py`.
- Console noise removed: BoltzTraP2's pyfftw notice (stderr, at import; no FFT
  is used on this path) and the ASE `get_spacegroup` FutureWarning (see KI-19).
- `ldft --help` rewritten: `--interp NSTARS` is the star-function multiplier
  and refines no mesh; an epilog lists what every flag combination produces.

### KI-R31 — Interpolation errors were invisible on the parent mesh

*Closed by patch bt-02.* `fite.fitde3D` is an exact interpolant: it reproduces
the DFT energies at the parent k-points to machine precision whatever the mesh
density, so a badly under-resolved calculation looked perfect from the inside.
`BoltztrapInterpolation.validate()` now refits on 80% of the parent points and
reports the error at the withheld ones for states within 1 eV of μ, warning
when it exceeds k_BT at 300 K (`ldft --novalidate` skips it). Wien2k, 20^3
parent mesh, `--interp 3`:

| system | hold-out rms | independent band path rms |
|---|---|---|
| SrVO3 (metal) | 0.008–0.010 eV | 0.005 eV |
| a-As (semimetal) | 0.34–0.36 eV | 0.29 eV |

The estimate is conservative by 1.2–2×. On a-As the error near μ is of the
order of the band overlap, and finer output meshes (`--mesh`) cannot repair it.

---

### KI-R32 — VASP symmetry operations were wrong for rhombohedral and rotated cells (was KI-19)

*Closed by patch epw-06.* Severity **high**: wrong results, no warning.

For VASP calculations the rotations were rebuilt from the space-group number,
`ase.spacegroup.Spacegroup(number).get_rotations()`, which refers to the
conventional cell of the standard setting, and then passed through
`_computePrimitiveSymmetries` (`kvec · S · kvec⁻¹`). That conversion is
correct only when the conventional fractional basis coincides with the
Cartesian axes. Fraction of the operations that are lattice symmetries
afterwards:

| cell | previous route | spglib |
|---|---|---|
| cubic, hexagonal, tetragonal, orthorhombic, monoclinic in standard orientation (primitive fcc / bcc / bct included) | all | all |
| primitive rhombohedral (Bi, As, Sb, Bi₂Se₃) | 2 of 12 | 12 of 12 |
| cell rotated away from the standard axes | 12 of 48 (fcc) | 48 of 48 |

Consumers: the VASP reader (`symop`) and the VASP branch of
`BoltztrapInterpolation`, which also asked interactively for the space group
and rebuilt the operations from it (blocking unattended runs). With an
irreducible VASP mesh and `ldft --interp`, the star expansion of `--mesh` and
the star average of the optical elements used non-symmetries: the
Brillouin-zone sum of the band-diagonal optical elements was off by a factor
of 4.1 (rhombohedral Bi) and 2.2 (rotated fcc) against the full mesh. Wien2k
was not affected: it reads its operations from `case.struct` and compares only
the count.

Fix: `DftCalculation._extractASEinformation` takes the rotations from
`spglib.get_symmetry_dataset(cell).rotations` (duplicates from centring
translations removed). They act on fractional coordinates of the cell as given,
and every consumer applies them to k as k' = Sᵀk, which is the correct action
of a lattice rotation, so no conversion is applied (`symop_primitive`). The
space-group-number route remains only as a fallback, with a warning, when
spglib finds no symmetry. The interactive prompt in `boltztrap.py` is gone.

`testsuite/tests/test_dft_symmetry.py` checks ten cells (several lattice types,
polar wurtzite, rotated and primitive cells): operations are lattice
symmetries, form a group and leave a crystal-specific function of k invariant
(1e-16); end to end with BoltzTraP2, the irreducible-mesh sum equals the
full-mesh sum to 1e-15. Wien2k `ldft --interp` output (SrVO3, a-As) is bitwise
unchanged.

---

### KI-R33 — Dependency bounds were not tested (was KI-18)

*Closed by patch epw-07.* `setup.py` declared floors nobody ran: `scipy>=1.10`,
`h5py>=2.7`, `matplotlib>=2.2`, `ase>=3.17`, `spglib>=1.16`, no Python minimum,
and for the `interpolation` extra `BoltzTraP2>=25.11`, of which only 26.3.1 had
been run.

Determined in fresh virtual environments: on Python 3.12 the oldest release of
each compiled package with an installable wheel was taken (nothing older
installs without compiling), and `ase` was bisected over its releases (≤ 3.21
imports `distutils`, removed in Python 3.12). The whole Python suite then
passes with exactly this set, on Python 3.10, 3.11 and 3.12:

| package | floor | upper bound |
|---|---|---|
| Python | 3.10 | — |
| numpy | 1.26.0 | < 3 |
| scipy | 1.11.2 | < 2 |
| h5py | 3.10.0 | < 4 |
| matplotlib | 3.7.3 | < 4 |
| ase | 3.22.0 | < 4 |
| spglib | 2.4.0 | < 3 |
| BoltzTraP2 (extra) | 26.3 | < 27 |

The newest releases pass on Python 3.12, 3.13 and 3.14. BoltzTraP2 25.11.1
does not build without a system-wide spglib C library (`spglib.h`); 26.3.1
bundles it, builds in a plain virtual environment and passes with all other
packages at their floors, NumPy 1.26.0 included. `BTP2_TESTED_MIN` in
`structure/boltztrap.py` follows.

New: `testsuite/run_python_tests.sh` runs every Python test and fails if any
does; `testsuite/constraints-oldest.txt` pins the floors
(`pip install -c testsuite/constraints-oldest.txt -e .`). The bisection found
one test using `np.trapezoid` (NumPy ≥ 2.0 only); it now falls back to
`np.trapz`. A new `test_plot_smoke.py` covers the matplotlib-based plotting,
which no test touched before (`lprint` needs kernel output and is still not
covered); it found KI-R34.

`test_openmp` measures thread scaling, which depends on the machine and its
load. A shortfall there is reported as `WARN` by the runner and does not fail
the suite (an advisory test).

### KI-R34 — `ltb run -p` crashed when plotting the density of states

*Closed by patch epw-07.* `scripts/ltb/run.py` and the standalone `ltb-run`
called `tb.calcDOS(...)`, a method that no longer exists: the calculation lives
in `structure.dos.calcDOS(energies, weights, ...)`, which `postproc` already
uses. `-p` drew the band plot and then stopped with `AttributeError`. Both
call sites now compute DOS and number of states per spin on one common energy
window (25% margin, as the former `windowsize=1.5`). Checked on graphene at
half filling: N(μ) = 2.000 electrons, N → 4 at the top of the window.

---

### KI-R35 — `lwann` took the Fermi energy from `case.win` only, else 0 eV without warning

*Closed by patch epw-09.* Without `--charge`, `lwann` counts the electrons in
the Wannier bands at the Fermi energy and rounds to an integer. The Fermi
energy came from `fermi_energy` in `case.win`; if absent, 0 eV was used with
an info message only. Plane-wave codes put the Fermi level at several eV, so
the electron count, and with it the chemical potential, was silently wrong.
Wannier90 does not need `fermi_energy`, so a `case.win` generated by another
code (EPW, for instance) need not contain it.

New `--fermi-energy EV` (overrides `case.win`; refused together with
`--charge`). Without any of the three, a warning is issued. Also fixed: a
missing `case.nnkp`, which defines the seed name, was reported as
"Could not detect Wannier90 calculation" (now names the file and how to
create it) or as a missing `case_hr.dat`; `IOerror` (a `NameError`) for empty
input files; `if args.charge:` treated `--charge 0` as absent.
`test_lwann_fermi.py` covers all cases.

---

### KI-R36 — ScatteringText: Z check read outside the local k range under MPI

*Closed by patch scat-01.* Severity **high** for MPI runs with a
`ScatteringText` file: wrong results, no warning. Serial runs were unaffected.

The truncation check `Z > 1` in `main.F90` tested `sct%zqp(1,1,is)`. The array
is distributed over k (`ikstr:ikend`), so on every rank but the first the index
lay outside the local range and the test read undefined memory. Depending on
that value the rank reset its Z to 1. With Z = 0.9 − 10⁻⁴ T on 3 ranks the
metal test case gave μ off by up to 2 meV, conductivity by 5% and L12 by up to
22%. The check now tests the scalar input `sct%zqptext(iStep,is)`. MPI and
serial runs agree to 10⁻¹⁴ (`testsuite/kernel/kernel_consistency.py`,
`mpi_ranks`).

### KI-R37 — Double-precision k weights misplaced μ in a gap at low temperature

*Closed by patch scat-02.* Severity medium: undoped gapped systems on a
full-zone (reducible) or refined mesh, below about `gap × 300` K with
`FermiOccupation = T`. Symmetry-reduced regular meshes were unaffected.

μ is fixed by a quad-precision charge count, N − Σ_k w_k f(ε_k − μ). Exact
quad weights `multiplicity × weightsum / (nkx nky nkz)` were used for
irreducible meshes only; all other meshes used the double-precision file
weights. For a 10³ full-zone mesh Σw = 2 + 10⁻¹⁵, an offset of 10⁻¹⁵ electrons
in the charge count, against a root-finding tolerance of 5 × 10⁻¹⁹. At 20 K and
a 0.23 eV gap the intrinsic carrier number is ~10⁻³² per cell, so μ settled
where thermal holes cancelled the offset: −0.182 eV instead of −0.120 eV
(mid-gap). The low-T refinement, which balances electrons and holes directly
and is immune to the offset, was skipped because its entry guard
(|n − p| < 10⁻¹⁸) failed, without a message. With in-gap Lorentzian tails the
conductivity depends on the position of μ: σ(20 K) came out above σ(45 K).

Fix (`main.F90`, `root.F90`):

- Exact rational weights for every regular grid, reducible or not, after a
  check against the file weights (relative 10⁻¹²); on disagreement a warning
  and the rescaled file weights.
- Refined / custom meshes: file weights rescaled in quad to sum to `weightsum`
  exactly. The remaining per-weight errors (~10⁻¹⁶) rescale n and p alike and
  do not shift μ.
- A warning with T, μ and n − p whenever the low-T refinement is skipped,
  fails, or its result is rejected.

μ(20 K) is now −0.119999995 eV, within 5 × 10⁻¹⁰ eV of an independent
log-space solution of n = p (`kernel_consistency.py`, `kweights`). Other
results change by at most 10⁻¹¹ (relative) on full-zone meshes, except where μ
was previously misplaced. `lwann` writes full-zone meshes, so this affected the
Wannier and EPW routes for gapped systems.

Related: `.quantities/carrier` is the net charge with respect to neutrality.
In an undoped TempMode run μ is chosen to make it zero, so the stored value is
the residual of the root search and carries no physical information; the
`lprint` description now says so. The thermally activated densities are in
`.quantities/electrons` and `.quantities/holes`.

### KI-R38 — Scattering-coefficient checks: `size()` of unallocated arrays, wrong temporary shape

*Closed by patch scat-03.* Two defects in the spin-consistency block of
`read_preproc_energy` (`input.f90`), visible only with runtime checks
(`-fcheck=all`); optimised builds ran into undefined behaviour instead.

- With `ScatteringText` the coefficient arrays are never allocated, but
  `size(sct%gamcoeff, dim=2)` was evaluated: Fortran does not short-circuit
  `.and.`, so `edisp%ispin == 2 .and. size(...)` calls `size` for one spin too.
  Checked builds stopped with "Allocatable argument 'sct' is not allocated" on
  every ScatteringText run. The tests are now guarded by `allocated()`.
- Spreading spin-independent `QuasiParticleCoefficients` or
  `EnergyCoefficients` onto two spins copied them through a temporary of shape
  `(n2shape(2), n2shape(2))` instead of `(n2shape(1), n2shape(2))`. With more
  than one coefficient on a spin-polarised system this wrote past the
  temporary (checked builds: "Array bound mismatch").

`testsuite/kernel` now contains a spin-polarised metal (rigid exchange
splitting of the metal model) with Up/Dn scattering, two-term Z and energy
coefficients, and MuMode; all cases also run under `-fcheck=all`.

### KI-R39 — Fixed chemical potentials: temperatures unchecked, sources silently overridden

*Closed by patch scat-05.* Severity medium: wrong μ assigned without a message.

- `OldMuText` read (T, μ) pairs but compared only the number of lines with the
  temperature grid; the temperature column was discarded. `OldMuHdf5` compared
  only the array length. μ values of another run, or in another order, were
  used silently. Both now stop unless every temperature agrees with the grid of
  the run (relative 10⁻⁶, absolute 10⁻⁶ K near T = 0).
- `ConstantMu`, `OldMuHdf5` and `OldMuText` could be given together; the last
  one parsed won without a message. At most one source of a fixed μ is now
  accepted, together with the new `MuFromScatteringFile`.
- `OldMuText` reported a missing file as "ScatteringText Input file cannot be
  opened".

New in the same patch: `[TempMode] MuFromScatteringFile = T` takes μ(T) from
`.quantities/muAxis` of the scattering file. `FullScattering` sets it with
`defineChemicalPotentialList` and marks it with `.quantities/muExplicit`; the
kernel warns if the flag is absent or false (the axis then holds the
energy-file μ at every temperature). `lepw convert` stores the Fermi energy of
the EPW run, or `--mu` / `--mu-text`.

### KI-R40 — Up/Dn coefficient lists of different lengths read an uninitialised variable

*Closed by patch scat-06.* With `UpScatteringCoefficients` /
`DnScatteringCoefficients` (or the QuasiParticle pair) where the Dn list is
longer, `read_config` sized the array with `nshape(1)`, a variable never set on
that path: undefined array size, out-of-bounds writes. The
`EnergyCoefficients` Up/Dn branch in addition kept a temporary allocated, so
the next read stopped with "already allocated". The coefficient lists are now
sized by the longer of the two; Up/Dn energy, DOS and Fermi-liquid
coefficients share one parser (`find_spin_coefficients`).

Also in patch scat-06: `EnergyCoefficients` start at the power 0
(`e_0 + e_1 |w| + ...`, previously `e_1 |w| + e_2 |w|^2 + ...`) and are valid
in every scattering mode. The keyword had not been used for published data.

---

### PERF-R3 — Inter-band optics without inter-band B-field arrays (`--bfield-intraonly`)

*Closed by patch epw-04.* `lwann` held per k-point and band pair: velocities
and curvatures (144 bytes), optical moments (24 or 72) and B-field moments
(432). The velocities and curvatures are read by no consumer of the class, and
the inter-band B-field moments are both the largest term and, for `n != m`,
not trustworthy (KI-01). `--intraonly` drops them, but also the inter-band
optical elements.

New `--bfield-intraonly` (`lwann`, `lwann refine`; `bfield_intraonly` in
`computeHamiltonian`, `outputData`, `WannGenerator`) keeps the full optical
elements and computes only band-diagonal B-field elements, on both the
reducible and the symmetrising branch. Under it, and under `--intraonly`, only
band-diagonal velocities and curvatures are stored. The output memory model in
`_resolveKblock` accounts for each term separately.

Random 16-orbital model, 16^3 mesh, orthogonal cell:

| mode | peak memory | wall time | file |
|---|---|---|---|
| default | 788 MB | 3.3 s | 516 MB |
| `--bfield-intraonly` | 201 MB | 1.6 s | 62 MB |
| `--intraonly` | 171 MB | 1.1 s | 31 MB |

Output per k-point for 16 functions drops from 154 kB to 15 kB (orthogonal
cell; 28 kB with the 9 non-orthogonal components). `test_lwann_bfield.py`
checks that energies, band-diagonal and full inter-band optical elements are
bitwise identical to the default run, band-diagonal B-field elements equal to
1e-13, on both branches.

---

### PERF-R5 — Zero-field runs without any B-field arrays (`--no-bfield`)

*Closed by patch epw-10.* Even `--intraonly` computed the curvature
Hamiltonian (6 Fourier transforms per k-point against 1 + 3 for energies and
velocities) and stored band-diagonal curvatures and B-field elements (528
bytes per band and k-point), which conductivity, Seebeck coefficient and
thermal conductivity never use.

New `--no-bfield` (`lwann`, `lwann refine`; `nobfield` in
`computeHamiltonian` and `WannGenerator`) skips all of it on both branches and
writes no B-field datasets; `linretrace` then runs with `BFieldMode = F` and
refuses `BFieldMode = T` with a message (see KI-20 for its exit status). It
combines with `--intraonly` and excludes `--bfield-intraonly`. Output per
k-point: 24 nw² + 56 nw bytes with inter-band optics (orthogonal cell; 72 nw²
otherwise), 80 nw bytes with `--intraonly`.

Random 16-orbital model, 16^3 mesh, orthogonal cell (cf. PERF-R3):

| mode | peak memory | wall time | file |
|---|---|---|---|
| `--bfield-intraonly` | 203 MB | 1.5 s | 62 MB |
| `--no-bfield` | 162 MB | 1.0 s | 33 MB |
| `--intraonly` | 173 MB | 0.9 s | 31 MB |
| `--intraonly --no-bfield` | 117 MB | 0.7 s | 2.3 MB |

About 100 MB of each peak is the Python interpreter and libraries.
`test_lwann_bfield.py` checks that all optical elements are bitwise identical
to the default run, on both branches, and, when `bin/linretrace` is built,
that the zero-field kernel output is bitwise identical too.

---

### PERF-R4 — `ldft --interp --mesh` ran out of memory on dense meshes

*Closed by patch bt-02.* `fite.getBands` allocates all phase factors and their
derivatives at once: measured 271 bytes per (equivalence class × k-point),
with the number of equivalence classes set by the parent mesh and `--interp`.
a-As with a 20^3 parent (2533 classes) on a 40^3 target (5761 irreducible
points) needed 3.8 GB and was killed. `getBands_chunked` evaluates in chunks
sized to `BTP2_MEMORY_BUDGET_GB` (2 GB); the same run then took 2.8 GB, and the
results are bitwise independent of the chunk size (checked from 1 to 286
chunks). `_symmetrize` was vectorised and chunked the same way.

---

### PERF-R1 — Symmetrising branch was a Python loop over k-points

*Closed by patch 08.* See the patch notes: batching the star expansion plus
replacing the `einsum(optimize=True)` contractions with explicit BLAS calls
took a 512-k-point, 12-orbital, `nsym = 48` model from 36.5 s to 7.0 s.
Retained as a record of *why* the contractions are written out by hand: NumPy's
`einsum` re-plans per call, and its chosen paths made runtime and memory
non-monotonic in the batch size (33 s at `kblock=1`, 52 s at `kblock=2`, 7 s at
`kblock=8`, out-of-memory kill at `kblock=512`). Do not "simplify" them back
into `einsum`.

### PERF-R2 — Polygamma evaluation was several times slower than necessary

*Closed by patch 10/11.* Four independent problems in the CERNLIB routines, in
descending order of effect:

1. **The recurrence was entered on `|Re z|`, not `|z|`.** Every LinReTraCe
   argument has `Re z = 1/2 + beta*Gamma/2pi`, never near the threshold of 15,
   so the 14-step walk always ran -- but the step only increments the *real*
   part, so for a state with `|Im z| = 185` (a 1 eV band energy at 10 K) it
   moved `|V|` from 185.0007 to 185.6. Fourteen quad-precision complex
   divisions for nothing. Fraction of evaluations for which the walk was pure
   waste, `E - mu` over +-3 eV:

   | T | `|z| >= 28` |
   |---|---|
   | 1 K | 99.5 % |
   | 10 K | 94.6 % |
   | 100 K | 45.9 % |
   | 300 K | ~0 % |

2. **Three separate calls for K = 1,2,3 on the same argument.**
   `calc_polygamma` looped `do ipg = 1,3`, and each call redid the reduction
   and recomputed `1/V**(K+1)` from scratch: 45 complex divisions where 15
   divisions plus a few multiplies suffice. In quad this is disproportionate
   -- measured on this hardware, a complex division is ~625 ns against ~184 ns
   for a multiply, both software-emulated by libquadmath.

3. **The expansion order was a compile-time constant** (`-D kmax=`), which
   also controlled *which* `DATA` statements existed through a nest of `#if`
   blocks. `psi_fast` always defines all 16 coefficients and picks the Horner
   start index at run time from `|V|`; at T = 1 K most states need 5-6 terms
   rather than 16. No preprocessor symbols remain.

4. **`occ_digamma` uses only `aimag(psi_0)`**, and `psi_0` is the one order
   needing a complex logarithm -- ~2046 ns in quad, against ~663 ns for the
   `atan2` that yields the imaginary part alone. `psi0_imag_*` replaces it.

Measured in real Fortran quad, `E - mu` over +-3 eV, `Gamma` = 1 meV:

| | psi_1..psi_3 old -> new | psi_0 old -> new |
|---|---|---|
| 1 K | 41.3 -> 7.4 us (5.5x) | 13.2 -> 3.6 us (3.7x) |
| 10 K | 43.3 -> 10.2 us (4.3x) | 14.6 -> 4.8 us (3.0x) |
| 100 K | 44.3 -> 22.7 us (2.0x) | 14.4 -> 9.4 us (1.5x) |
| 300 K | 44.0 -> 37.1 us (1.2x) | 14.6 -> 14.3 us (1.0x) |

The gain grows as temperature falls and as the relevant `E - mu` window
widens -- which is where the quad branch matters, and the direction the
topological transport kernels are heading, since terms proportional to the
Fermi function have no `df/dw` cutoff.

