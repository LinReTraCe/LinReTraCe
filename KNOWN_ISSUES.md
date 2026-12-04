# Known issues, observations and deferred work

Register of defects, latent hazards and performance opportunities that have
been *identified* but not (yet) resolved. The purpose is to make sure nothing
found during development is lost simply because attention moved elsewhere.

Each entry is written to be actionable on its own: what the symptom is, where
in the tree it lives, why it happens, how it was observed, and what a fix would
have to do. Someone picking up an entry cold should not need to re-derive the
analysis.

**Conventions**

- Open entries are numbered `KI-nn` (issues) and `PERF-nn` (performance work).
  A resolved entry moves to [RESOLVED_ISSUES.md](RESOLVED_ISSUES.md) under the
  next free number `KI-Rnn` / `PERF-Rnn`, with the patch that closed it; those
  numbers are permanent. Open entries may be renumbered in a cleanup.
- *Severity*: **high** = wrong physical results possible; **medium** = wrong
  results only in a restricted regime, or a hazard that is currently latent;
  **low** = cosmetic, ergonomic, or hygiene.
- *Confidence*: whether the diagnosis is confirmed by a reproducer or is still
  a reading of the code.

Last updated: 2026-12-04 (patch scat-12).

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

### KI-03 — `lwann` cannot write an irreducible mesh without Wien2k files

| | |
|---|---|
| Severity | low (missing feature; no wrong results) |
| Confidence | confirmed (code reading; prototype measurements below) |
| Location | `lwann` (CLI), `structure/wannier.py:readData`, `expandKmesh`; cf. `structure/tb.py:_setupKmesh` |
| Related | KI-14 (symmetry of the Wannier Hamiltonian), KI-12, KI-24 |

**What exists.** The irreducible machinery of `lwann` is complete:
`computeHamiltonian` expands every irreducible point into its star
(`k_red = P^T k_irr`, same convention as `ltb`), diagonalises all star members,
takes the energies from the representative and group-averages `moments` and
`momentsBfield`. `lwann refine` inherits it through `.unitcell/symop`.

**What is missing.** The point-group operations. They come only from
`case.struct` on the `--wien2k` path (`_readWien2kStruct`, mesh from
`case.klist`). The normal path (`--kmesh` or the `case.nnkp` mesh) is always
reducible with `nsym = 1`. Neither `lwann` nor `lepw` calls spglib;
`ltb` (`_setupKmesh`) and `structure/dft.py` do.

The `raise IOError('Irreducible momentum grids not implemented')` in
`readData` is not the obstacle. It tests the `case.nnkp` mesh, and Wannier90
always writes the full Monkhorst–Pack grid there, so it can only fire on a
malformed file.

**Benefit of a fix.** `lwann` itself saves nothing: the star branch
diagonalises every star member. The saving is downstream, by about `nsym`
(48 for Si: 29 instead of 512 points at 8³): size of the energy file, run time
of the kernel, and the number of k-points handed to EPW (`lepw kpoints`) or
evaluated for DMFT self-energies.

**Limitation: the Wannier Hamiltonian is not exactly symmetric.** The
reduction assumes `E_n(Sk) = E_n(k)`. Interpolated Wannier bands satisfy this
on the Wannier90 mesh but not in between (KI-14). Prototype on the Si tutorial
(Wannier90 v4.0.4, `tutorial03`, 4×4×4 Wannier90 mesh, spglib on `.win`,
existing `setCustomKmesh(..., symop)` path):

| `case_hr.dat` | max star spread of E, 16³ | Fermi-window `Σ w f' v²`, irreducible vs. full mesh |
|---|---|---|
| plain (`lwann` default) | 0.67 eV | 5–9 % |
| `use_ws_distance` + `write_ndegen_applied` | 0.25 eV | 3 % |
| on the 4×4×4 Wannier90 mesh points only | 1.6 meV | — |

This is a tutorial-quality Wannierisation (coarse mesh, 50 iterations).
Production runs are better, and symmetry-adapted Wannier functions
(`site_symmetry = .true.`, Quantum ESPRESSO only) make the Hamiltonian
symmetric by construction. The irreducible route must therefore stay opt-in
and must measure the symmetry breaking on every run.

**Scope of a fix.**

1. *Structure from `case.win`.* Parse `unit_cell_cart` (optional `bohr`/`ang`
   line) and `atoms_frac` / `atoms_cart` case-insensitively, with `!`/`#`
   comments and `=`/`:`/blank separators (fixes KI-24 on the way). Species are
   the labels mapped to integers, not atomic numbers, so `Fe1`/`Fe2` stay
   distinct (needed for collinear antiferromagnets). Fallback: the atom table of
   `case.wout` (lower-case labels since Wannier90 v4). Check the lattice against
   `real_lattice` of `case.nnkp`.
2. *One spglib helper for `ltb` and `lwann`.* Move the spglib block of
   `tb.py:_setupKmesh` (irreducible mesh, rotation filter for inactive
   dimensions, de-duplication, truncation of non-standard cells) and
   `Model._canonicalizeIrreducibleKpoints` into a shared function. `ltb`
   output must stay bitwise identical. Copying instead avoids touching `ltb`
   at the price of two versions.
3. *CLI.* `lwann --irreducible` (with `--kmesh`, or on the `case.nnkp` mesh),
   exclusive with `--wien2k`. Sets `irreducible = True`, `multiplicity`,
   `weights`, `symop`; the star branch does the rest. Default unchanged
   (reducible). Replace the dead `raise` with a message that `case.nnkp` must
   hold a full grid.
4. *Symmetry diagnostic (closes KI-14 for this path).* The star branch already
   holds `E_n(Sk)` for every star member (`red_ek`). Report the maximum and the
   weight-averaged star spread; stop above a tolerance (`--sym-tol`, default of
   order 10 meV) with a pointer to the reducible mesh, `use_ws_distance` +
   `write_ndegen_applied` (KI-19), or a denser Wannier90 mesh. The same check
   catches magnetic or hand-built Hamiltonians whose symmetry is lower than the
   structure's.
5. *`lepw kpoints`.* Write the k-point weights from `.kmesh/weights`
   (normalised to 1) instead of `1/nk`, so that EPW's fine-grid Fermi level is
   right for an irreducible energy file.
6. *Tests.* Synthetic symmetric Wannier set (cubic and hexagonal): irreducible
   equals reducible to machine precision for the BZ sums of `energies`,
   `momentsDiagonal` and `moments`; a symmetry-broken copy must trip the
   diagnostic; `ltb` regression after step 2; `.win` parser cases (KI-24);
   `lepw kpoints` weights.

Spin-orbit coupling without magnetism needs nothing extra. Time reversal is
used for the folding as in `ltb` (`is_time_reversal = True`); for magnetic
spin-orbit runs the diagnostic of step 4 is the safeguard.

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
| Severity | medium (irreducible Wannier meshes only: `--wien2k`, and KI-03 once fixed) |
| Confidence | confirmed: no check in the code; symmetry breaking measured on Wannier90 output (KI-03); the ltb analogue is confirmed by reproducer |
| Location | `structure/wannier.py`; cf. `structure/tb.py:_checkSymmetriesTightbinding` |

`ltb` verifies that the intra-orbital hoppings map onto themselves under the
point group spglib derives from the *structure*, and since patch 21 it raises
rather than warns when they do not (see KI-R17). `lwann` has no equivalent
check.

Genuine Wannier90 output is not exempt. Maximally localised Wannier functions
are not symmetry-adapted in general, and the interpolated bands are symmetric
only on the Wannier90 mesh. On the Si tutorial (4×4×4 Wannier90 mesh) the
star spread `max |E_n(Sk) - E_n(k)|` between mesh points is 0.25 eV with the
Wigner–Seitz correction and 0.67 eV without it; Fermi-window sums of `v²` on an
irreducible mesh differ from the full mesh by 3–9 % (numbers in KI-03). Further
hazards are a hand-assembled or edited `_hr.dat`, a model written in Wannier
format, or a magnetic system whose labels in the structure do not distinguish
the sublattices. The irreducible reduction then folds k-points onto a star the
band structure does not possess. On the ltb side the same situation produced a
32% error in `L11` on a test model before the check was escalated.

Today this reaches `lwann` only through `--wien2k` and `lwann refine` of such a
file. The scope of KI-03 includes the check below for the irreducible path,
where it costs nothing.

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

**Size measured (2026-12-04).** Si tutorial (Wannier90 v4.0.4, `tutorial03`,
sp3 projections on the atoms), 8×8×8 mesh: one Wannier function converges
3.1 Å away from its projection centre, and the inter-band `moments` change by
93 % (relative L1 norm) between the two choices. Band-diagonal elements agree
to 2e-13. Two arguments for switching the default to the final centres when
`case.wout` is present: they are the centres of the functions that
`case_hr.dat` describes, and Wannier90's Wigner–Seitz correction
(`use_ws_distance`, KI-19) chooses its lattice shifts with the same final
centres.

Beyond the Peierls form: `case_r.dat` (`write_rmn`) holds the full position
matrix elements, and since Wannier90 v4.0.3 `transl_inv_full` writes them
consistently with `write_ndegen_applied`. Velocities from `∂_k H + i[H, A]`
would remove the approximation altogether; this is a feature, not part of this
entry.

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

### KI-18 — The kernel exits with status 0 when it stops on an error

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

### KI-19 — `lwann` ignores `case_wsvec.dat` (Wannier90 `use_ws_distance`)

| | |
|---|---|
| Severity | medium (band energies between Wannier90 mesh points) |
| Confidence | confirmed and quantified (Wannier90 v4.0.4, 2026-12-04) |
| Location | `structure/wannier.py:_readHr`, `structure/es.py:_ftHamiltonian` |

Since version 3.0, Wannier90 interpolates with `use_ws_distance = .true.` by
default: each hopping H(R) is split over the equivalent lattice vectors listed
in `case_wsvec.dat`. `lwann` uses `case_hr.dat` alone, i.e. the plain
Fourier sum. Its bands can therefore differ slightly from Wannier90's own band
plot. EPW interpolates with its own Wigner-Seitz vectors; with
`use_ws = .false.` (its default) it agrees with `lwann`: 0.01 meV on the
Ta2PdSe6 test run. `lepw convert` compares every EPW energy with the energy
file and stops on a mismatch, so an inconsistent setting cannot pass
unnoticed.

**Size.** Si tutorial (4×4×4 Wannier90 mesh) evaluated on an 8×8×8 mesh:
`lwann` bands differ from Wannier90's Wigner–Seitz-corrected interpolation by
up to 0.38 eV. On the Wannier90 mesh itself both agree.

**Route without code changes (Wannier90 ≥ 4.0.3).** With
`use_ws_distance = .true.` and `write_ndegen_applied = .true.` Wannier90
writes `case_hr.dat` on the expanded lattice-vector list with all degeneracies
set to 1; a plain Fourier sum then reproduces the corrected bands. `lwann`
reads this file unchanged and agrees with Wannier90's interpolation to 4e-6 eV
(the six decimals of the file). Velocities follow, because the Peierls factor
uses the shifted lattice vectors. The bands then match EPW only with EPW's
`use_ws = .true.`; `lepw convert` checks this.

**Fix for older Wannier90 versions.** Read `case_wsvec.dat` when present and
split each hopping over its listed vectors, in the energies and in the
velocity prefactor `R + τ_n - τ_m`. The file must be ignored when its header
reads `write_ndegen_applied=.true.`: Wannier90 still writes it then, but the
shifts are already contained in `case_hr.dat`, and applying them again is
wrong. The header of `case_hr.dat` carries no such flag. Until then, warn when
`case_wsvec.dat` exists without that flag.

---

### KI-20 — Physical constants other than k_B: mixed CODATA vintages, two copies

| | |
|---|---|
| Severity | low (relative effects 1e-8 to 1e-5) |
| Confidence | confirmed (by reading) |
| Location | `structure/units.py`, `src_linretrace/params.f90` |

After KI-R41 the Boltzmann constant has one value. The other constants still
mix CODATA 2010, 2014 and 2018 and are defined separately in Python and
Fortran:

| constant | Python `structure/units.py` | Fortran `params.f90` | CODATA 2018 |
|---|---|---|---|
| elementary charge | `1.6021766208e-19` (2014) | `1.6021766208d-19` (2014) | `1.602176634e-19` (exact) |
| ħ [eV s] | `6.582119569e-16` (2018) | `4.135667516d-15/2π` (2010) | `6.582119569e-16` |
| ħ [J s] | `1.054571817e-34` (2018) | `6.62607d-34/2π` (6 digits, unused) | `1.054571817e-34` |
| electron mass | `9.10938356e-31` (2014) | — | `9.1093837015e-31` |
| Bohr radius [Å] | `0.529177` (6 digits) | — | `0.529177210903` |
| Rydberg [eV] | `13.605662285137` | — | `13.605693122994` |

The kernel's conductivity prefactor `e/(V ħ)` uses the Fortran pair (about
4e-8 relative from CODATA 2018). The Rydberg and Bohr values convert Wien2k
and BoltzTraP2 data; they should match the conversion those codes use
internally rather than CODATA, which needs checking before any change (the
Bohr value enters the volume to the third power, about 1e-6). Fix: CODATA-2018
values where the source code does not dictate otherwise, and a test as for
k_B (`testsuite/tests/test_constants.py`) that the Python and Fortran copies of
e and ħ agree.

Wannier90 v4 uses CODATA 2022 by default (v3.1: 2006 or 2010). This does not
reach LinReTraCe: `case.nnkp` is already in Å, and the Bohr radius differs
between these vintages by a few parts in 1e9.

---

### KI-23 — Chemical potential at T = 0 with impurity levels: undetermined (Fermi) or extrapolated (digamma)

| | |
|---|---|
| Severity | low–medium (T = 0 only; μ off by up to a few meV, depends on the temperature grid) |
| Confidence | confirmed |
| Location | `src_linretrace/root.F90:find_mu` (T = 0 branch), `occ_impurity_D/Q` |

Impurity levels enter the charge balance without broadening, also with
digamma occupation (`occ_impurity` uses the Fermi form, a step at T = 0). The
balance N(μ) is then a staircase at T = 0. Two cases go wrong, one per
occupation mode. Test: two-band semiconductor, conduction band bottom
E_c = −0.00338 eV, donor level E_d = E_c − 20 meV (2e19 cm⁻³), Γ = 1 meV.

| case | grid 0, 2, 4 K | grid 0, 20, 40 K | T → 0⁺ limit |
|---|---|---|---|
| donors, Fermi | −0.005607 | −0.005954 | −0.013381 (midpoint E_d, E_c) |
| donors, digamma | −0.023375 | −0.022449 | −0.023381 (E_d) |
| half compensated, Fermi | −0.023381 | −0.023381 | −0.023381 (E_d) |
| half compensated, digamma | −0.023382 | −0.023380 | −0.023381 (E_d) |

- **Fermi, charge on a plateau** (donors only): every μ between E_d and E_c
  gives the right charge; the bisection returns some point of the plateau, set
  by the μ of the previous temperature. The code comment in `find_mu`
  acknowledges this. The mid-gap rule and the level filling of KI-R42 do not
  apply with impurities.
- **Digamma, charge inside an impurity step** (donors only): the bands are
  smooth, so there is no plateau, but their Lorentzian tails require part of
  the donors to be ionised, and that charge lies inside the donor step. No μ
  satisfies the balance; the search aborts after 201 steps and μ is
  extrapolated linearly from the previous temperatures ("mu determination
  aborted, using dMu/dT").
- Compensated samples work in both modes: the root lies at the step, and the
  search converges onto it.

Fix: treat the T = 0 charge balance as one staircase over band and impurity
levels and take the T → 0⁺ limit. On a plateau (Fermi only): μ at the
midpoint of the bounding levels, generalising the mid-gap rule. Inside a step
(both modes): μ at the level, and the level filled fractionally (Mfermilevel
for a band level; fractional ionisation, with the degeneracy factor of
`gfermi_T0`, for an impurity level). An alternative for digamma occupation is
to broaden impurity levels like the bands, which would need a width for them.
Test against the finite-T limit, as above.

---

### KI-24 — `case.win` parser: `fermi_energy` read wrongly or not at all

| | |
|---|---|
| Severity | medium (silently wrong electron count when `--charge` is not given) |
| Confidence | confirmed (reproduced 2026-12-04) |
| Location | `structure/wannier.py:_readWin` |

`_readWin` takes the first line that starts with `fermi_energy` and converts
its last token. Wannier90 keywords are case-insensitive, accept `=`, `:` or
blanks as separator, and allow `!`/`#` comments. Observed:

| line in `case.win` | result |
|---|---|
| `fermi_energy=6.2` | `ValueError`, `lwann` stops |
| `fermi_energy = 6.2 ! eV` | `ValueError`, `lwann` stops |
| `Fermi_Energy = 6.2` | not found; 0 eV assumed with a log message |
| `fermi_energy_min = 0.0` before `fermi_energy = 6.2` | 0.0 eV used, no warning |

The last case is the harmful one: `fermi_energy_min/max/step` are postw90
keywords and sit naturally next to `fermi_energy`. Fix: a small `case.win`
reader (keyword regex, comment stripping, blocks), shared with the structure
parser of KI-03. Test: the four lines above.

---

## Performance opportunities (identified, not implemented)

### PERF-01 — The generator re-reads and re-evaluates everything each iteration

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

---

### PERF-02 — A compiled / OpenMP kernel for the symmetrised path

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

---

### PERF-03 — `structure/tb.py` reducible branch is still unblocked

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

---

### PERF-04 — The chemical-potential search may dominate the polygamma budget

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

---

### PERF-05 — `openmp_utils` lives under `scripts/ltb/` but is generator-agnostic

| | |
|---|---|
| Expected gain | none (hygiene) |
| Location | `scripts/ltb/openmp_utils.py` |

`scripts/lwann/refine_kmesh.py` imports it from the `ltb` package. It should
move to `scripts/openmp_utils.py` with a re-export shim left behind, as part of
the planned refactor of the refinement into a fully input-agnostic module.

---

### PERF-06 — `detect_refinement_scale` probe grid is larger than it needs to be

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
