# LinReTraCe test suite

Four test groups. `make test` runs all of them and prints a summary. Each
group, and each test within a group, can also be run on its own.

| Group | What it tests | Needs | Run |
|---|---|---|---|
| validate | compiler double and quad precision, HDF5 library and version | `make_include` | `make test-validate` |
| python | Python interfaces, mesh generation, scattering tools | Python environment | `make test-python` |
| kernel | Fortran kernel: internal consistency of the transport calculation | `bin/linretrace` | `make test-kernel` |
| si | end to end: Wien2k silicon → `ldft` → kernel → reference values | BoltzTraP2, Si data | `make test-si` |

A group whose prerequisite is missing is reported as SKIP, not as a failure.
`make test-list` prints this overview.

## Running

From the repository root, in the activated Python environment:

```
make test                                   # all groups
testsuite/run_all_tests.sh kernel si        # selected groups
make test-python PATTERN="lwann units"      # Python tests whose name contains a pattern
make test-kernel MPIBIN=/path/to/mpi/linretrace MPIRUN="mpirun -np 3"
make test-si-plot                           # silicon test, then plot the results
make test-clean                             # remove test output
```

Variables: `PYTHON` (interpreter, default `python3`), `BIN` (kernel binary,
default `bin/linretrace`), `MPIBIN` and `MPIRUN` (MPI build and launcher; both
are needed to enable the MPI check), `WORK` (scratch folder of the kernel
checks, default `/tmp/lrtc_kernel_consistency`), `STORE` (kernel regression
reference, default `/tmp/lrtc_kernel_reference`).

Exit status of every runner: 0 pass, 1 fail, 77 skipped.

## validate

`testsuite/validation`, built with the compiler and flags of `make_include`.

- `01_test_precision.f90`: double and quad precision kinds are available.
- `02_test_hdf5.f90`: the HDF5 Fortran interface opens, the library version is
  at least 1.12, a file with logical and complex datasets is written and read.

## python

`testsuite/run_python_tests.sh` runs every `testsuite/tests/test_*.py` and
fails if any fails. Each file also runs on its own:
`python3 testsuite/tests/test_lwann_units.py`.

| File | Scope |
|---|---|
| `test_constants.py` | one Boltzmann constant: CODATA 2018, equal in Python and Fortran, no other copy in the repository |
| `test_dft_symmetry.py` | symmetry operations of DFT calculations (`structure/dft.py`) |
| `test_fullscattering.py` | `scattering/fullscattering.py` and `lscat_template` |
| `test_kernel_cascade.py` | refinement cascade: kernel-width ladder, tolerances, output size |
| `test_lepw.py` | `lepw`: EPW self-energies to scattering file, rate statistics |
| `test_lwann_bfield.py` | `lwann --bfield-intraonly`, `--intraonly`, `--no-bfield`, `--wout-centres`; uses the kernel if built |
| `test_lwann_fermi.py` | electron count in `lwann`: `--charge`, `--fermi-energy`, `case.win` |
| `test_lwann_irreducible.py` | `lwann --irreducible` vs. reducible and `ltb`, symmetry check of the interpolated bands, `case.win` reader, `lepw kpoints` weights |
| `test_lwann_projections.py` | projection blocks of `seedname.nnkp` (plain, spinor, SCDM) |
| `test_lwann_units.py` | length units of the Wannier90 interface |
| `test_mesh_anisotropy.py` | k-mesh anisotropy estimator and parent-mesh qualifier |
| `test_openmp.py` | OpenMP / BLAS thread scaling; advisory: reports WARN, never fails |
| `test_plot_smoke.py` | matplotlib-based plotting |
| `test_refined_mesh_flags.py` | `.kmesh/irreducible` and weights of refined meshes |
| `test_refinement_metric.py` | refinement metric and hotspot selection |
| `test_wannier_export.py` | round trip of `structure/wannier_export.py` |

`make test-openmp` runs `test_openmp.py` alone.

## kernel

`testsuite/kernel`. Inputs are generated on the fly from two tight-binding
models in `testsuite/kernel/models`: a particle-hole asymmetric one-band metal
(irreducible 12³ mesh) and a two-band semiconductor with a 0.23 eV gap
(full-zone 10³ mesh, inter-band elements). A spin-polarised metal is derived
from the first by a rigid exchange splitting. Scattering files and text files
are written with `FullScattering`.

### Consistency checks

`kernel_consistency.py` compares pairs of runs that must agree by
construction. No stored reference is needed.

| Check | Agreement required |
|---|---|
| `mpi_ranks` | serial and MPI build, every case of the catalogue (needs `MPIBIN`, `MPIRUN`) |
| `mode_equivalence` | constant Γ and Z given as polynomial, ScatteringText and ScatteringFile |
| `mumode_vs_constmu` | TempMode with `ConstantMu` and MuMode at the same T and μ |
| `fermi_vs_digamma` | μ from Fermi and digamma occupation at small Γ |
| `kweights` | regular mesh flagged as custom mesh; fallback warning for inconsistent weights; low-T μ of the semiconductor against an independent solver |
| `mu_sources` | μ from the scattering file (`MuFromScatteringFile`) equals `OldMuText` with the same values; `OldMuHdf5` reproduces its source run; conflicting or mismatched μ sources are refused |
| `zero_terms_are_inert` | `ScatteringDOS`, `FermiLiquid` and `EnergyCoefficients` set to zero reproduce the run without them bitwise (polynomial, text, file, MuMode; bare and physical) |
| `bare_equals_physical_at_Z1` | `EnergyReference` bare and physical agree bitwise for Z = 1, no band shifts and μ = μ0 |
| `dos_matches_python` | kernel DOS grid and every Γ_nk (`Debug: WriteScattering`) against an independent evaluation with untruncated kernels |
| `dos_normalisation` | the broadened DOS integrates to the number of bands per spin channel (unpolarised, spin-polarised) |
| `dos_uniform_Z_identity` | for uniform Z, physical D at width η equals bare D at width η/Z |
| `fermi_liquid_equivalence` | `FermiLiquid = A` equals `ScatteringCoefficients` 0 0 A(πk_B)² plus `EnergyCoefficients` 0 0 A |
| `mu_gamma_selfconsistent` | digamma occupation with μ-dependent terms: the final μ is charge neutral for the final Γ |
| `additive_terms_mode_equivalence` | the new terms on constant Γ and Z give identical results in polynomial, text and file mode |
| `default_eta` | default broadening halves when the mesh doubles; fallback on custom meshes; same value serial and MPI |
| `new_keyword_errors` | invalid or inconsistent new keywords are refused |
| `fermi_level_T0` | T = 0, Fermi statistics: the level at the Fermi energy is filled fractionally; occupation = N (+ doping) for metals, spin-polarised and doped systems; electrons, holes and total energy at T = 0 are the T → 0 limit; nothing changes on a plateau boundary |

Single checks: `python3 testsuite/kernel/kernel_consistency.py --binary bin/linretrace --checks kweights`.

### Regression against a stored reference

`kernel_regression.py` runs the case catalogue of `kernel_cases.py`: metal,
semiconductor and spin-polarised metal at low (including T = 0) and high
temperature; Fermi and digamma occupation; polynomial, ScatteringText,
ScatteringFile (k- and band-dependent Γ, Z and band shifts), MuMode,
`ConstantMu` and `OldMuText`; doping and impurity levels; B-field quantities;
the additive terms (`EnergyCoefficients`, `FermiLiquid`, `ScatteringDOS`) with
both energy references in every mode.

The reference is not part of the repository. It is produced by the binary
before a change and compared bitwise against the binary after it:

```
make test-kernel-reference            # old binary
# apply the change, rebuild
make test-kernel-compare              # new binary
```

Cases whose semantics change on purpose are marked `changes-by-design` and
reported as DIFF without failing. After an intended change, store a new
reference.

## si

`testsuite/tests/run_si_test.sh` interpolates the Wien2k silicon calculation in
`testsuite/tests/Si` with BoltzTraP2 (`ldft --interp 3`), runs the kernel with
`testsuite/tests/config.lrtc` and compares conductivity and Seebeck coefficient
with `Si_output_comparison.hdf5` (relative tolerance 1e-4, `diff.py`).
`--plot` (or `make test-si-plot`) plots both with `lprint`.
