# Resolved issues

Defects and performance work from [KNOWN_ISSUES.md](KNOWN_ISSUES.md) that have
been closed, with the patch that closed them and the evidence. Kept for
provenance: the numbers `KI-Rnn` and `PERF-Rnn` are permanent and cited in
tests and code comments. New entries get the next free number.

Last updated: 2026-12-05 (patch scat-15).

---

## Issues

### KI-R1 — Boltzmann constant missing from the refinement metric

*Closed by patch 01.* `structure/meshrefine.py` used `beta = 1.0/temperature`
with the temperature documented and validated in Kelvin while all energies are
in eV. `beta` was therefore too small by `1/kB ~ 1.16e4`, i.e. the df/da kernel
was evaluated at a temperature four orders of magnitude too high. Fixed by
adding `kB_eV` to `structure/units.py` and routing both `digamma_im` and
`df_da` through a `_beta()` helper. See KI-R41 for the remaining duplication.

---

### KI-R2 — Refined meshes reported `ndim = 0`

*Closed by patch 03/04.* Generators construct their calculation object with
`nkx = nky = nkz = 1`, so `_defineDimensions` reported `ndim = 0` and
`dims = [F,F,F]`. That propagated into `.unitcell/ndim`, where `linretrace`
warns about reduced dimensions and `postproc` takes its `ndim == 0` branch —
zeroing the off-diagonal Onsager elements and skipping the tensor inversion.
Every refined file produced before patch 03 carries wrong dimensionality
metadata and should be regenerated. See KI-07 for the residual caveat.

---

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

---

### KI-R4 — Weight redistribution mixed inequivalent parents

*Closed by patch 01.* `refine_kmesh` pooled all removed parent weights and
redistributed them uniformly over all children of all parents. Total weight was
conserved, but weight was transferred between parents whenever their weights
differed — the generic case for an irreducible mesh, where the weight encodes
the star multiplicity. Replaced by a per-parent split `w_parent / n_children`.

---

### KI-R5 — Plain `lwann` crashed on every invocation

*Closed by patch 03.* The `--disorder` argparse block is commented out in the
public branch (the extension is not distributed) while `main()` still branches
on `args.disorder`, giving
`'Namespace' object has no attribute 'disorder'`. Fixed with
`parser.set_defaults(disorder=None)`, which is a no-op when the option is
re-enabled in a branch that ships the extension.

---

### KI-R6 — Log-spaced probe grid degenerated for `mu != 0`

*Closed by patch 02.* `detect_refinement_scale` built its mu-centred grid as
`geomspace(|mu|, |mu| + window)`. That is only genuinely logarithmic for
`mu ~ 0`: for `mu = 0.83, window = 0.1` the ratio is 1.12 and the "log" grid
degenerated into a second uniform grid, leaving the kernel peak unresolved.
Replaced by geometric spacing of the *offsets* from mu.

---

### KI-R7 — `structure.generators` was not a declared package

*Closed by patch 03.* `setup.py` did not list `structure.generators`, so
`LtbGenerator` was missing from any pip-installed build and `ltb refine` only
worked from a source checkout.

---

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

---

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

---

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

---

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

---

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

---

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

---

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

---

### KI-R15 — Interband was documented as on by default and coded as off

*Closed by patch 16.* `config.f90:133` set `algo%lInterbandQuantities = .false.`
while `documentation/configspec:16` had always said `Interband = (default = T)`.
A hand-written config omitting the key silently produced an intraband-only run.
`lconfig` writes the key explicitly, so interactive users were unaffected.
Default is now `.true.`; the new `algo%lInterbandExplicit` (set from the
`bool_find` return) distinguishes an explicit request — missing full optical
elements remain a hard error — from the default being on, where main.F90 now
deactivates interband with a warning instead of aborting on `--intraonly` files.

---

### KI-R16 — `--energy_window` help text described a ceiling as the window

*Closed by patch 18.* `ltb refine --help` said "Energy window around mu for
hotspot detection. Default: 0.1", which reads as though 0.1 is the window in
force. It is a ceiling: the window used was
`min(energy_window, max(floor, reach))` and sat at its `2*kernel_width` floor
for most of a run. `lwann` already said "Ceiling for"; both now spell out the
formula and point at the per-iteration log line. (Patch 19 replaced the radius
mechanism entirely — see KI-R14 — but `energy_window` survives as the guard
against band-edge van Hove defects.)

---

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

---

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

---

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
  two local literals (same value; cf. KI-R41).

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

---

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

---

### KI-R29 — `_symmetrize` stored v_x·v_y in the xz slot

*Closed by patch bt-02.* Severity medium. In `BoltztrapInterpolation._symmetrize`
the index list `vk[:,:,[0,1,2,1,1,2]]` should read `[0,1,2,1,2,2]`, as at every
other site in the tree. Only the six-component branch (non-orthogonal cells) is
affected, and for most crystal systems the point group forces the off-diagonal
components to vanish anyway: on rhombohedral a-As the xy and xz slots were
bitwise identical but both ~1e-15, matching Wien2k's `symmat`. Wrong numbers
arise for monoclinic and triclinic cells, or Cartesian frames rotated relative
to the symmetry axes.

---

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
  is used on this path) and the ASE `get_spacegroup` FutureWarning (see KI-R32).
- `ldft --help` rewritten: `--interp NSTARS` is the star-function multiplier
  and refines no mesh; an epilog lists what every flag combination produces.

---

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

### KI-R32 — VASP symmetry operations were wrong for rhombohedral and rotated cells (formerly an open issue)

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

### KI-R33 — Dependency bounds were not tested (formerly an open issue)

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

---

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

---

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

---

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

---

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

---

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

### KI-R41 — Boltzmann constant defined in several places with three values (was KI-05)

*Closed by patch scat-08.* Severity low. k_B was defined independently in
the Fortran kernel (`8.6173324e-5`, CODATA 2010), in `structure/units.py`,
`scripts/selfconsistent_chemicalpotential.py`, `structure/w2dyn.py` and
`structure/wannier_dmft.py` (`8.61733034e-5`), and in `postproc/output.py`
(`8.617333262e-5`), plus literals in four test files. The values differed by
about 1e-7 relative; the hazard was a further copy, or one edited and the
others not (cf. KI-R1, KI-R9).

`structure.units.kB_eV` is now the only Python definition, with the CODATA
2018 value `8.617333262e-5` eV/K (exact since the 2019 SI: 1.380649e-23 J/K
over 1.602176634e-19 C); every other module and test imports it. The Fortran
parameter `kB` carries the same value. `testsuite/tests/test_constants.py`
checks the CODATA value, the equality of the Python and Fortran definitions,
and that no other file in the repository defines the constant.

Effect on results: the kernel's k_B changed by 1.0e-7 relative. Transport
coefficients and μ change by about 1e-6 relative to each dataset's scale, at
most 2e-4 in near-cancelling quantities (B-field and Boltzmann L12 at low T);
μ by up to 8e-9 eV. The T = 0 occupation of a metal flipped by one k-point
weight (KI-R42). The other constants are KI-20.

---

### KI-R42 — Occupation reported at T = 0 for a metal was one k-point weight off N (was KI-21)

*Closed by patch scat-09.* Severity low (output only). At T = 0 with Fermi
statistics on a discrete mesh the electron count is a staircase in μ; the
demanded number N usually lies inside a step, i.e. inside the level at the
Fermi energy. The bisection converged onto that level, and
`.quantities/occupation` and `carrier` reported the plateau on whichever side
the last bits of μ fell: 0.8079 or 0.7801 for N = 0.8 on the 12³ test metal.

The level at the Fermi energy is now filled fractionally, as in the T → 0
limit of the Fermi function at charge neutrality:
f_F = (N − W_below)/W_level, with W_below the weight of the states below the
level and W_level that of the level (states within 1e-10 eV of μ: one
eigenvalue with its symmetry copies and degenerate partners). The new module
`Mfermilevel` (`src_linretrace/fermilevel.F90`) finds the level after the
T = 0 bisection and stores f_F and the tolerance in `info%fT0` / `info%tolT0`;
the T = 0 occupation kernels use them through `fermi_T0_level`. Their defaults
(1/2, 0) reproduce the previous Heaviside function, and they are reset at every
step. μ itself is unchanged, so transport and all other outputs are bitwise
identical. It applies to metals and to doped band structures; undoped gapped
systems keep μ at mid-gap, and impurity levels at T = 0 are not treated (KI-23). The
kernel prints the level and its filling.

`kernel_consistency.py` (`fermi_level_T0`): occupation = N (+ doping) to 1e-13
for metals, a spin-polarised metal and a doped semiconductor; the printed
filling equals (N − W_below)/W_level; with N exactly on a plateau boundary no
level is filled. The electron/hole counts at T = 0 followed in KI-R43.

---

### KI-R43 — Activated electrons and holes at T = 0 ignored the filling of the Fermi level (was KI-22)

*Closed by patch scat-11.* Severity low (output only at T = 0). The Fermi
variants of the auxiliary outputs, `calc_elecholes_fermi` and
`calc_total_energy_fermi`, evaluated T = 0 with β = 1e50 instead of the step
function. The surrogate counts the level at the Fermi energy, filled with f_F
by the occupation since KI-R42, as empty or full, so `.quantities/electrons`
and `holes` jumped at T = 0: holes 0 instead of 0.00787 per cell on the test
metal, electrons 0.002 instead of 0.003 per cell on a semiconductor doped with
0.003. Both routines now have a T = 0 branch with `fermi_T0_level` and the
filling and tolerance of the step (`info%fT0`, `info%tolT0`). The total energy
was not affected (each state is weighted with its energy relative to μ, which
vanishes for the level); its branch retires the surrogate for the Fermi
variants. The digamma variants keep it: they are smooth at T = 0 for Γ > 0.

`kernel_consistency.py` (`fermi_level_T0/limit_*`): electrons and holes at
T = 0 equal those at 1 K to 1e-17, the total energy equals the linear
extrapolation from 1 and 2 K to 4e-13 eV, for the metal and the doped
semiconductor. Other outputs are bitwise unchanged.

---

### KI-R44 — `lwann` could not write an irreducible mesh without Wien2k files (was KI-03)

*Closed by patch scat-13.* Severity low (missing feature). The star expansion
of `computeHamiltonian` existed, but the point-group operations came only from
`case.struct` (`--wien2k`); the normal path was always reducible.

`lwann --irreducible` (with `--kmesh`, or on the `case.nnkp` mesh) now derives
them with spglib. The structure is read from `unit_cell_cart` and
`atoms_frac` / `atoms_cart` of `case.win`, else from the atom table of
`case.wout`; atom labels, not atomic numbers, define the species, so `Fe1` and
`Fe2` stay distinct. The lattice of `case.win` must agree with `case.nnkp`.
The spglib block of `ltb` moved to `structure/irreducible.py` and serves both
programs; `ltb` output is bitwise unchanged (ten templates and a kernel
test model compared) and `lwann` produces the same k-points and
multiplicities as `ltb`. A grid that is not invariant under the point group,
or a non-standardised cell, is refused. `lepw kpoints` now writes the k-point
weights of the energy file instead of `1/nk`, which matters for EPW's
fine-grid Fermi level on an irreducible mesh. `--irreducible` is not combined
with `--dmft` or `--disorder` (untested).

The reduction saves nothing inside `lwann` (every star member is
diagonalised); the gain is the size of the energy file, the kernel run time and
the number of k-points for EPW or DMFT, up to the number of operations.

Test: `testsuite/tests/test_lwann_irreducible.py` (fcc and graphene exported
to Wannier90 format: Brillouin-zone sums of energies, `momentsDiagonal` and
the band-traced `moments` equal the reducible run to machine precision; grid refusal;
`lepw kpoints` weights).

---

### KI-R45 — `lwann` had no check that the Hamiltonian respects the cell symmetry (was KI-14)

*Closed by patch scat-13.* Severity medium (irreducible Wannier meshes). The
reduction assumes `E_n(Sk) = E_n(k)`. Interpolated Wannier bands satisfy this
on the Wannier90 k-mesh only: on the Si tutorial of Wannier90 v4.0.4 (4×4×4)
the deviation between mesh points reaches 0.67 eV with the plain `case_hr.dat`
and 0.25 eV with the Wigner–Seitz correction, unchanged by converging the
Wannierisation; Fermi-window sums of `v²` on an irreducible mesh then differ
from the full mesh by 3–9 %. Hand-built or magnetic Hamiltonians can have a
lower symmetry than the structure as well.

The symmetrising branch already diagonalises every star member; it now
records `max_S |E_n(Sk) - E_n(k)|` per k-point and band. `outputData` reports
the largest value for states within `--sym-window` (default 1 eV) of the
Fermi level and stops above `--sym-tol` (default 10 meV) on every symmetrised
mesh (`--irreducible`, `--wien2k`, `lwann refine` of a wedge). The message
lists the remedies in order of impact: a denser Wannier90 k-mesh, with the
largest hopping beyond the inscribed radius of the Wannier90 supercell as
indicator (distance between the Wannier centres, `|R + τ_n - τ_m|`; half the
shortest supercell vector as radius);
`use_ws_distance` with `write_ndegen_applied` (omitted when `case_wsvec.dat`
shows both); a frozen window covering the transport range; symmetry-adapted
Wannier functions. `--check-symmetry [N]` samples N random k-points and their
stars on any mesh and warns. `--sym-tol inf` disables the stop.

Test: `testsuite/tests/test_lwann_irreducible.py` (graphene with one hopping
changed: stop, override, warning on the reducible mesh; symmetric models
pass silently).

---

### KI-R46 — `case.win` parser read `fermi_energy` wrongly or not at all (was KI-24)

*Closed by patch scat-13.* Severity medium (silently wrong electron count
without `--charge`). `_readWin` took the first line starting with
`fermi_energy` and converted its last token: `fermi_energy=6.2` and trailing
comments stopped `lwann`, `Fermi_Energy` was not found, and a preceding
`fermi_energy_min` (postw90) was used as the Fermi level without warning.
`structure/w90input.py` now reads `case.win` with the Wannier90 syntax:
case-insensitive keywords, `=`, `:` or blanks as separator, `!` and `#`
comments, blocks, Fortran `d` exponents. Test: the cases above in
`testsuite/tests/test_lwann_irreducible.py`.

---

## Performance work

### PERF-R1 — Symmetrising branch was a Python loop over k-points

*Closed by patch 08.* See the patch notes: batching the star expansion plus
replacing the `einsum(optimize=True)` contractions with explicit BLAS calls
took a 512-k-point, 12-orbital, `nsym = 48` model from 36.5 s to 7.0 s.
Retained as a record of *why* the contractions are written out by hand: NumPy's
`einsum` re-plans per call, and its chosen paths made runtime and memory
non-monotonic in the batch size (33 s at `kblock=1`, 52 s at `kblock=2`, 7 s at
`kblock=8`, out-of-memory kill at `kblock=512`). Do not "simplify" them back
into `einsum`.

---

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

### PERF-R5 — Zero-field runs without any B-field arrays (`--no-bfield`)

*Closed by patch epw-10.* Even `--intraonly` computed the curvature
Hamiltonian (6 Fourier transforms per k-point against 1 + 3 for energies and
velocities) and stored band-diagonal curvatures and B-field elements (528
bytes per band and k-point), which conductivity, Seebeck coefficient and
thermal conductivity never use.

New `--no-bfield` (`lwann`, `lwann refine`; `nobfield` in
`computeHamiltonian` and `WannGenerator`) skips all of it on both branches and
writes no B-field datasets; `linretrace` then runs with `BFieldMode = F` and
refuses `BFieldMode = T` with a message (see KI-18 for its exit status). It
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
