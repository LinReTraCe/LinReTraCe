# LinReTraCe
<!-- [<img src="https://github.com/LinReTraCe/LinReTraCe/blob/release/documentation/logo.png?raw=true" width="196" height="196">](https://sites.google.com/view/tomczak-group/projects/linretrace) -->

The [Linear Response Transport Centre](https://sites.google.com/view/tomczak-group/projects/linretrace) (LinReTraCe) is a package for the simulation of transport properties driven by carriers with finite lifetimes. The underlying theory, described in [PRB:105.085139](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.105.085139) ([arxiv:2112.07604](https://arxiv.org/abs/2112.07604)), establishes a comprehensive and thermodynamically consistent phenomenology capable of reproducing qualitatively correct full temperature profiles in metals as well as semiconductors. A comprehensive code documentation including implementation details, benchmarks, and test cases is described in [SciPostPhysCodeb.16](https://scipost.org/10.21468/SciPostPhysCodeb.16)
and a step-by-step installation guide is available in the [guide](https://github.com/LinReTraCe/LinReTraCe/blob/release/documentation/guide.pdf).

The code package provides several interfaces to common electronic structure codes, including [Wien2K](http://susi.theochem.tuwien.ac.at), [VASP](https://vasp.at), as well as maximally localized Wannier functions from [Wannier90](http://www.wannier.org). The DFT input can also be supplied with the band interpolation scheme of [BoltzTraP2](https://gitlab.com/sousaw/BoltzTraP2).

Moreover, we provide an interface to create general tight-binding models, as well as a Python3 interface where source-agnostic data can be supplied via specifically shaped arrays.

## Changes in the develop branch

- **Scattering rates**: energy-dependent terms that add to every scattering mode: a rate proportional to the density of states (`ScatteringDOS`), a Fermi-liquid term (`FermiLiquid`) and a power series in the energy (`EnergyCoefficients`), referenced to the bare or the quasi-particle energies (`EnergyReference`). See [Scattering rates in the config file](#scattering-rates-in-the-config-file).
- **Chemical potential**: taken from the scattering file with `MuFromScatteringFile`; fixed values from `OldMuText` / `OldMuHdf5` are checked against the temperature grid.
- **EPW interface** `lepw`: k-point list for EPW, conversion of the electron self-energy into a scattering file with consistency checks, and rate statistics.
- **Wannier90 interface** `lwann`: spin-orbit and SCDM Wannierisations, `--fermi-energy`, `--wout-centres`, memory-saving modes for dense meshes (`--bfield-intraonly`, `--no-bfield`), and irreducible meshes (`--irreducible`) with a symmetry check of the interpolated bands. Output of Wannier90 v4.0 is read unchanged.
- **Accuracy**: exact quad-precision k-point weights for every regular grid, which fixes the chemical potential of gapped systems at low temperature on full-zone meshes.
- **Tests**: `make test` runs all test groups, including regression and consistency checks of the Fortran kernel ([testsuite/README.md](testsuite/README.md)).

## Prerequisites

At its core, LinReTraCe is a highly efficient and scalable MPI parallalized Fortran code for the calculation of accurate, artefact-free transport coefficients of, both, realistic electronic structures as well as models and with high precision down to lowest temperatures. All the surrounding interfaces and tools are written in modern Python3.
In order to obtain all required and optional packages for the running of the pre- and postprocessing at its full functionality, simply install the dependencies via [pip](https://pypi.org/project/pip/). To avoid package incompatibilities with global installations, we highly recommend the usage of local environments. In the root folder of linretrace use

`python -m venv pylrtc`

`source pylrtc/bin/activate`

`pip install -e .`

If you want to include the BoltzTraP2 features also use

`pip install cmake packaging pyfftw boltztrap2`

The interface is tested with BoltzTraP2 releases from 26.3 up to (excluding) 27; `pip install -e .[interpolation]` installs a release in that range, and `ldft` warns when the installed one lies outside it. Older releases build only against a system-wide spglib C library. `pyfftw` is optional: the interpolation used by `ldft` evaluates the band fit directly and performs no FFT.

To return to your standard environment, simply use

`deactivate`

Python 3.10 or newer is required. The Python test suite runs with `make test-python` (or `testsuite/run_python_tests.sh`) in the activated environment. `testsuite/constraints-oldest.txt` pins the oldest supported versions of the dependencies (the lower bounds in `setup.py`); installing with `pip install -c testsuite/constraints-oldest.txt -e .` into a fresh environment reproduces that set.

## Compilation

The Fortran part of LinReTraCe requires a full [HDF5](https://www.hdfgroup.org/solutions/hdf5/) installation (`version >=1.12.1`) whose underlying HDF5 library calls are handled with an [HDF5 wrapper](https://github.com/linretrace/hdf5_wrapper) written by one of us. At the wrapper's page, an installation guide and test code for the HDF5 library is provided, if needed (Please note that one needs to register at the HDF5 site to download the tar ball). To maximize the scalabilty of the code, we recommend making use of the MPI implementation.

To obtain the LinReTraCe source, clone this repository:

`git clone https://github.com/linretrace/linretrace`

To compile the code, a special `make_include` file needs to be saved in the main linretrace folder. An examplary configuration that enables MPI looks as follows
```
FC       = mpiifort       # Main Fortran compiler
FCDG     = ifort          # Fortran Compiler for the Special functions
FFLAGS   = -O3
FPPFLAGS = -DMPI
HDF5     = -I/opt/hdf5-1.13.1_icc/include
HDF5    += -L/opt/hdf5-1.13.1_icc/lib -lhdf5_fortran -lhdf5hl_fortran
```
A single core configuration looks as
```
FC       = gfortran
FCDG     = gfortran
FFLAGS   = -O3
HDF5     = -I/opt/hdf5-1.13.1_gcc/include
HDF5    += -L/opt/hdf5-1.13.1_gcc/lib -lhdf5_fortran -lhdf5hl_fortran
```
The configuration can be checked via `make validate` and the compilation is done with `make linretrace`, creating the `bin` subfolder in which the binary `linretrace` will be moved into.
An overview of validation, compilation, and testsuite is displayed via `make`. `make test` runs all test groups (validation, Python, Fortran kernel, end-to-end silicon); `make test-list` and [testsuite/README.md](testsuite/README.md) describe how to run them individually.
Known defects and planned work are listed in [KNOWN_ISSUES.md](KNOWN_ISSUES.md); closed ones, with the evidence, in [RESOLVED_ISSUES.md](RESOLVED_ISSUES.md).

## Workflow
![LinReTraCe workflow](https://github.com/LinReTraCe/LinReTraCe/blob/release/documentation/flowchart.png?raw=true "LinReTraCe workflow")

### Energy file
The center point of LinReTraCe's input is the energy file, where all the necessary band energies as well as optical elements (among other auxiliary data) are stored. In order to prepare this file one of the following interfaces can be used:

**WIEN2k** and **VASP** are interfaced with `ldft`:

`ldft <wien2k folder> --optic --output wien2k_structure.hdf5`

`ldft <vasp folder> --interp --output vasp_structure.hdf5`

In the WIEN2k example we make use of the dipole matrix elements from the optic subpackage (`x optic`) whereas in the VASP example we interface the BoltzTraP2 band interpolation scheme via `--interp`. There the Peierls approximation is used based on optical elements consisting of band velocities and curvatures. For a full description, see the code publication and `ldft --help`.

`--interp NSTARS` sets the number of star functions per DFT k-point, i.e. the flexibility of the fit; it does not refine any mesh. `--mesh nkx nky nkz` evaluates the fit on a new mesh and requires `--interp`. After the fit, a hold-out validation refits on 80% of the DFT k-points, reports the energy error near the chemical potential at the withheld ones, and warns when it exceeds k_BT at 300 K: the DFT mesh is then too coarse, and a denser `--mesh` cannot compensate (skip with `--novalidate`). `--optic --interp` combines DFT dipole elements at zero field with interpolated band curvatures for magnetic-field quantities; `--optic --mesh` is rejected, since the dipole elements exist only on the DFT mesh.

**Wannier90** is interfaced with `lwann`:

`lwann <wannier90 folder> --output wannier90_structure.hdf5`

Please note that we provide the possibility to expand the reducible grid with `--kmesh nkx nky nkz` as well as sub-interface generic WIEN2k momemtum grids if the required `case.struct` and `case.klist` files are provided:
`lwann <wannier90 folder> --wien2k --output wannier90_wien2k.hdf5`

`--irreducible` writes only the irreducible wedge of the mesh (`--kmesh`, else the mesh of `case.nnkp`), which reduces the energy file, the kernel run time and the k-points for EPW or DMFT by up to the number of point-group operations. The point group is determined by spglib from `unit_cell_cart` and `atoms_frac` / `atoms_cart` in `case.win` (else from the atom table of `case.wout`); atoms with different labels, e.g. `Fe1` and `Fe2`, count as different species.

The reduction assumes that the interpolated bands have the symmetry of the structure. Wannier-interpolated bands are exact on the Wannier90 k-mesh only; in between, the interpolation error differs between symmetry-equivalent points. On every symmetrised mesh `lwann` therefore measures the largest deviation `|E_n(Sk) - E_n(k)|` over the star of each k-point, for states within `--sym-window` (default 1 eV) of the Fermi level, and stops above `--sym-tol` (default 10 meV) with a list of remedies: a denser Wannier90 k-mesh (`mp_grid`), `use_ws_distance = .true.` with `write_ndegen_applied = .true.` (Wannier90 >= 4.0.3), a frozen window covering the transport range, or symmetry-adapted Wannier functions. `--check-symmetry [N]` runs the same check at N random k-points for any mesh and warns. With `use_ws_distance` and `write_ndegen_applied`, `case_hr.dat` contains the Wigner-Seitz correction, and `lwann` reproduces the band interpolation of Wannier90.

The required Wannier90 files are `case.nnkp`, `case_hr.dat`, and optionally `case.wout` and `case.win`. The seed name is taken from `case.nnkp`. Without `--charge`, the number of electrons is determined at the Fermi energy, given by `--fermi-energy` or by `fermi_energy` in `case.win`, and rounded to an integer; the Fermi energy need not be exact. Spinor Wannier functions (`spinor_projections`, spin-orbit coupling) are detected automatically; for SCDM projections (`auto_projections`) the orbital positions are taken from the final Wannier centres in `case.wout`, and `--soc` must be given if the functions are spinors. `--wout-centres` uses those final centres in place of the projection centres in general; they enter the inter-band elements through the generalised Peierls correction. To limit memory on dense meshes, `--bfield-intraonly` keeps the full (inter-band) optical elements but only the band-diagonal magnetic-field elements, and `--intraonly` keeps band-diagonal elements only. `--no-bfield` computes no magnetic-field elements at all: enough for conductivity, Seebeck coefficient and thermal conductivity (`BFieldMode = F`), not for Hall, Nernst or magnetoresistance; it combines with `--intraonly`.

General **tight-binding models** are created with `ltb`. Simply provide a text file with the corresponding hopping parameters, atomic positions and lattice vectors and execute:

`ltb tb_file nkx nky nkz charge --output model.hdf5`

The tight binding file has a Wannier90 inspired format:
```
begin hopping
#  a1 a2 a3    orb1 orb2  hopping.real [hopping.imag]
   0  0  0     1    1     0.3  # on site energy
  +1  0  0     1    1     1.0  # nearest neighbor hopping
   0 +1  0     1    1     1.0
  -1  0  0     1    1     1.0
   0 -1  0     1    1     1.0
end hopping

begin atoms
#  sort rx ry rz
   1    0  0  0     # fractional lattice vector coordinates
end atoms

begin real_lattice
#  x   y   z
   5   0   0       # a1 lattice vector in units of Angstroem
   0   5   0       # a2
   0   0   1       # a3
end real_lattice
```
Please note that we use the convention employed by the strongly correlated electron systems community, where a positive hopping leads a reduction of the energy, i.e.

$$ H(\mathbf{k}) = -\sum_\mathbf{R} e^{i\mathbf{k}\cdot\mathbf{R}} (1-2\delta_{\mathbf{R},\mathbf{0}}\delta_{l,l'}) H_{ll'}(\mathbf{R}) $$

If instead one wants to provide energies and optical elements that cannot be created with the above tools we provide a **generic interface** `linterface` that contains the class `StructureFromArrays` that supports the load-in of the necessary data (multiplicity, energies, optical elements, ...).

### Adaptive k-mesh refinement

Transport coefficients are integrals over a kernel of half-width
$\max(k_BT,\Gamma)$ centred on the chemical potential. When that width is
small compared with the band dispersion, a uniform mesh dense enough to
resolve it is wasteful almost everywhere else. `ltb refine` and `lwann refine`
grow a non-uniform mesh instead, subdividing only where the integration
actually fails:

`ltb refine coarse.hdf5 tb_file <mu> <gamma_min> <T_min> [options]`

`lwann refine coarse.hdf5 <wannier90 folder> <mu> <gamma_min> <T_min> [options]`

`gamma_min` and `T_min` are the *narrow corner* of the sweep you intend to run
afterwards: the smallest scattering rate and the lowest temperature, which
together set the narrowest kernel the mesh will have to resolve. Note that
$\Gamma$ floors the width — at $T = 10$ K, $k_BT = 0.86$ meV, so a run at
$\Gamma = 10$ meV is Lorentzian-dominated at both ends of a 10–300 K sweep and
the kernel width spans only a factor 2.6.

Each iteration diagonalises the model on the current mesh, measures how well
the sampled band energies integrate $\partial f/\partial \varepsilon$, marks
the energy intervals carrying the quadrature error, and subdivides the
k-points that bracket them by `--refinement_factor` (3) per active axis. Cell
widths are carried in `/.kmesh/cell_deltas` so that weights stay exact and a
run can be continued from any `refined_iter_N.hdf5`.

Irreducible coarse meshes are supported and are the cheaper route: the wedge
is kept, and the optical elements are averaged over the star of every k-point.
Refined meshes are written with `.kmesh/irreducible = False` (they are not
regular grids, so their weights come from `.kmesh/weights`) plus a
`.kmesh/symmetrized` marker so continuation runs keep symmetrising.

#### Read this before relying on a refined mesh

**Refinement cannot repair a starting mesh that is too coarse at the widest
kernel of your sweep.** The accuracy there is set by the parent and is not
recoverable afterwards, because at the narrow corner those energy intervals
carry no selectable quadrature defect. Measured on graphene, tightening
`--error_tol` by a factor 100 moved the 300 K result by 0.02%, while changing
the parent from 48x48 to 300x300 moved it from -12.3% to -1.0%.

**On an extended Fermi surface, refinement can make the observable worse than
its own coarse parent.** Simple cubic at half filling, 300 K, $\Gamma = 10$ meV,
against a converged reference of `2.0281e+07`: the 16^3 parent (165 k-points)
gives +21.6%, refining it to 3675 k-points gives **-29.9%**, and a plain
uniform 44^3 mesh (2300 k-points) gives +0.2%. The metric is an energy-axis
criterion, and with a two-dimensional Fermi surface the energy axis near $\mu$
is dense for free while the k-space sampling of the shell stays inhomogeneous.

So the recommended workflow is:

1. Converge a **uniform** mesh at the *widest* kernel of the planned sweep.
   This is cheap and the metric is a valid proxy on a regular grid, where it
   tracks the transport error monotonically.
2. Refine from that mesh only to reach the **narrow** corner, which is the one
   no uniform mesh can afford (the metric at 1 meV is still 0.267 on a
   3001x3001 graphene grid and falls only as $1/n$).

Refinement is a low-temperature tool layered on a high-temperature-converged
parent, not a substitute for one. Where the Fermi surface is extended, a finer
uniform mesh is often simply better. See KI-13 in `KNOWN_ISSUES.md` for the
full measurements.

#### Declaring the wide corner: the cascade

`--T_max` and `--gamma_max` declare the *widest* corner of the sweep. The
refinement then runs once per rung of a logarithmic ladder of kernel widths,
**widest first**, so that the wide stage places k-points across the whole
$\pm W_\mathrm{max}$ shell while it is still cheap and those points become the
parents the narrow stages subdivide. Taking the maximum over the ladder inside
a single loop would not do this: on a coarse mesh the narrow-kernel defect
dominates, so the maximum is always the narrow entry.

```
ltb refine coarse.hdf5 model.tb 0.0 1e-3 10 --T_max 300 --gamma_max 0.01
```

Without these flags the behaviour is unchanged and the mesh is certified at the
narrow corner only. With them, the starting mesh is first **qualified** at the
wide corner and the run refuses with a recommended `nk` if it is too coarse
(`--parent_tol`, default `--error_tol`; `--skip_parent_check` to bypass). A
badly proportioned mesh is warned about but never refused, since the ratio
estimate from a coarse mesh may be unreliable — `inspect-mesh` is the place to
follow that up. The closing summary re-evaluates the final mesh at every rung,
so residual inadequacy at wide kernels is printed rather than implied.

`--error_tol` applies to the **refinable** component of the metric, not the
total (see "Inspecting a mesh" below). On systems where the band-range floor is
negligible the two agree to three digits; on narrow-band systems the floor can
exceed the tolerance outright, and testing the total there would ask the loop to
move something no mesh can move. Hotspot selection has always acted on the
refinable part, so this keeps the stopping criterion and the selection criterion
in agreement.

Other options: `--ladder_ratio` (3, matching `--refinement_factor`),
`--ladder_max_stages` (6), `--stage_tol_exponent` (0, i.e. the same tolerance
at every width — this grades the mesh self-similarly, which is what the
metric's $(h/W)^2$ scaling asks for), and `--max_output_size` (e.g. `4GB`),
which predicts the next file from the current bytes-per-k-point *before* the
generator runs and stops, keeping the last mesh that fitted.

#### Inspecting a mesh

`ltb inspect-mesh` and `lwann inspect-mesh` report what a mesh can resolve at
one kernel width:

```
ltb inspect-mesh mesh.hdf5 --T 300 --gamma 0.01
```

Give the **widest** corner of the planned sweep — a mesh adequate at 1 meV can
be useless at 26 meV, and the wide corner is the one a starting mesh must get
right because refinement cannot repair it afterwards. When gamma is temperature
dependent, pass its maximum over the sweep: that can only over-estimate the
kernel width, never under-estimate it.

`--target` defaults to `5e-3`, the same default as `refine`'s `--error_tol` and
`--parent_tol`, so the two commands agree on what "converged" means. Pass
`--target 0` to report the metric without a verdict, and `--debug` to see the
decimation table the estimate is built from. Exit code 2 means "below target",
for scripting.

The command answers two questions that need two different criteria.

**Density**, judged by the sum-rule metric, with a recommended `nk` when it
falls short. The metric is reported as two numbers, because only one of them
responds to k-points:

```
  sum-rule metric at this width: 0.010997
     refinable by a finer mesh: 0.000321
     mesh-independent floor:    0.010676
```

The floor is kernel weight lying beyond the band range: $\partial f/\partial
\varepsilon$ integrates to one over infinite energy, but the bands span a
finite interval, and the missing tail weight cannot be recovered by any mesh.
It is fixed by the bandwidth relative to the kernel width — 0.0107 for a 1.2 eV
band against 0.0002 for graphene's 6 eV — and **no setting reduces it**. On a
narrow-band system it can exceed the target outright, so convergence is judged
on the refinable part alone. `refine` uses the same split, which is also what
its hotspot selection has always acted on.

**Axis proportions**, judged separately by the band-diagonal velocity tensor,
because the metric is blind to them — it ranks a 32x32 mesh above a 64x8 one
that is 250x more accurate at the same cost. Mesh anisotropy is a k-space
property while the metric lives on the energy axis.

The proportions matter more than they look. On an orthorhombic model with
$t_x/t_y = 5$, at matched cost: 1:1 gives +12.3%, 2:1 +2.1%, 4.6:1 +0.50%, and
8:1 +0.004%. Note this is **not** the usual DFT rule $n_i \propto |b_i|$: in a
tight-binding model the hoppings are given per lattice vector, so stretching a
cell axis does not flatten the band along it. What matters is the energy
variation per fractional step, which is what `inspect-mesh` measures. The
reported ratio is a lower bound and is rounded up in the suggestion; the
plateau is broad, so over-shooting is close to free.

When a mesh is both too coarse and badly proportioned, two meshes are
suggested — one preserving the current proportions, one at the suggested ratio.
They carry the **same** number of k-points: the metric falls as $n^{-d}$, i.e.
inversely with the total count however it is shared between axes, so the ratio
does not reduce the count needed. What it buys is transport accuracy.

#### How the recommended density is estimated

The metric is assumed to fall as $n^{-d}$ with $d$ the number of active
dimensions, and only the amplitude is fitted, as a geometric mean over
decimations of the mesh in hand. Decimating a regular mesh — keeping the
k-points that also lie on a coarser grid — reproduces the coarser mesh's energy
set exactly, so the coarse end of the curve costs nothing to measure.

Two things make this less obvious than it looks, and both are worth knowing
when reading a recommendation:

- **The exponent is assumed, not fitted.** Measured local slopes are 2.3 in 2D
  and 3.1 in 3D, so $p = d$ slightly under-estimates and therefore errs towards
  a denser mesh. Fitting the slope instead is markedly worse, for the next
  reason.
- **The metric is not monotone in density.** Commensurability between the grid
  and the band structure makes individual meshes lucky. Graphene at
  (500 K, 1 meV) scores 0.0414 at $n = 48$ but 0.0738 at $n = 66$ — finer, yet
  worse — with the target really met near $n = 264$. An estimate anchored on a
  single mesh inherits its luck; averaging the amplitude over several densities
  is what removes it.

The result is good to roughly 30% on the cases measured, and a mesh landing
marginally short needs a second pass. `inspect-mesh` on a trial mesh confirms in
seconds and is the reliable route.

See `documentation/adaptive_kmesh.tex` for the algorithm and `ltb refine
--help` for all options.

### Scattering File
Arbitrary (momentum, band, and spin dependent) scattering rates (quasi particle weights and energy shifts) are supported through a custom HDF5 scattering file. The workflow to create a custom file follows
- Copy `lscat_template` from the installation folder into your working directory, or run `lscat`, which writes it there (an existing copy is only replaced with `--force`).
- Insert the linretrace folder into the system path.
- Reference to correct energy file.
- Define calculation axis ($\mu$ or $T$-scan). An arbitrary, strictly increasing temperature list, e.g. that of an external self-energy calculation, is set with `defineTemperatureList`.
- Optionally: the chemical potential at each temperature, e.g. the Fermi level of the self-energy calculation, with `defineChemicalPotentialList`. The kernel uses it with `MuFromScatteringFile = T`.
- Define scattering rates as numpy array.
Optionally: Define quasi particle weights and/or band shifts.
- Execute script to generate LRTC scattering file.

Simplistic temperature dependencies (polynomial) on the other hand can be generated via the config file, see [below](#scattering-rates-in-the-config-file).

**EPW** electron self-energies are converted with `lepw`. The k-points of the energy file are passed to EPW as `filkf` list, so that EPW evaluates the self-energy on exactly these points:

`lepw kpoints energy.hdf5 -o kfine.dat`

The list holds whatever the energy file holds, weighted with its k-point weights. An energy file written with `lwann --irreducible` therefore gives the irreducible wedge, and EPW evaluates the self-energy only there; no `lepw` option is involved. `lepw convert` and the kernel then work on the same reduced mesh.

After the EPW run (`elecselfen = .true.`, `filkf = 'kfine.dat'`, `iverbosity = 1`; same Wannier Hamiltonian as the energy file):

`lepw convert energy.hdf5 --linewidth 'linewidth.elself.*K' --epw-out epw.out -o scattering.hdf5`

Γ is |Im Σ| (a half-width), converted from meV to eV. The EPW energies are checked against the energy file (`--etol`, default 1 meV) and the k-point coordinates in the EPW output against those of the energy file. States outside the Fermi window `fsthick` get the largest Γ of that temperature (`--filler-scale` to vary it), and Γ is bounded below by `--floor`. `--z` takes the quasi-particle weight of states inside the window from the EPW output (Z = 1 otherwise); values above 1 stop the conversion unless `--z-clip` is given. The Fermi energy of the EPW run is stored as chemical potential of every temperature (`--mu` for another value, `--mu-text` for a table of T and μ); `MuFromScatteringFile = T` makes the kernel use it instead of determining μ itself.

`lepw analyse energy.hdf5 scattering.hdf5 --window -0.1 0 --window 0 0.1 -o stats.dat`

prints, per temperature, the Fermi-surface average of Γ (weight -df/dε at the chemical potential μ(T) of the electron count), separately for states above and below μ, with standard deviation, minimum and maximum; the transport-equivalent constant Γ per direction, which reproduces the Boltzmann conductivity σ_aa of the full rate and is the baseline for comparing the Seebeck coefficient with a constant rate; and k-weighted statistics in energy windows relative to μ(T). States that `lepw convert` filled are excluded. It works for any scattering file on the k-points of the energy file.

A constant rate on top of a scattering file, e.g. for impurity scattering, is set in the configuration file with `ScatteringOffset` (eV); a temperature polynomial with `ScatteringCoefficients`; energy-dependent terms as described next.

### Scattering rates in the config file

The scattering rate Γ and the quasi-particle weight Z come from one of four sources, set in `[TempMode][[Scattering]]` or `[MuMode][[Scattering]]`:

| Source | Keywords | Dependence |
|---|---|---|
| polynomial | `ScatteringCoefficients`, `QuasiParticleCoefficients` | $\Gamma(T) = \sum_i c_i T^i$, $Z(T) = \sum_i z_i T^i$ |
| text file | `ScatteringText` | any $\Gamma(T)$, $Z(T)$ from a table |
| scattering file | `ScatteringFile` | per band, k-point and spin; optional band shifts |
| MuMode | `ScatteringRate`, `QuasiParticleWeight` | constant |

Energy-dependent terms add to any of them:

$$ \Gamma_{n\mathbf{k}} = Z_{n\mathbf{k}} \Big[ \Gamma_0 + \sum_j e_j |\omega_{n\mathbf{k}}|^j + A\big(\omega_{n\mathbf{k}}^2 + (\pi k_B T)^2\big) + g(T)\, D(\omega_{n\mathbf{k}}) \Big] $$

- `EnergyCoefficients = e_0 e_1 e_2 ...`: power series in $|\omega|$, starting at power 0.
- `FermiLiquid = A` [1/eV]: Fermi-liquid scattering.
- `ScatteringDOS = g_0 g_1 ...` [eV² K⁻ⁱ]: a rate proportional to the density of states at the energy of the state, as from elastic scattering off point-like impurities in Born approximation ($g$ constant) or electron–phonon scattering above the Debye temperature ($g \propto T$). $g(T) = \sum_i g_i T^i$.
- `EnergyReference = bare` (default): $\omega_{n\mathbf{k}} = \varepsilon_{n\mathbf{k}} - \mu_0$, with $\mu_0$ the charge-neutral chemical potential of the bands. These terms do not change with temperature through $\mu$.
- `EnergyReference = physical`: $\omega_{n\mathbf{k}} = Z_{n\mathbf{k}}(\varepsilon_{n\mathbf{k}} + s_{n\mathbf{k}} - \mu(T))$, the quasi-particle energy including band shifts, and the density of states is weighted with Z. With `FermiOccupation = F` the chemical potential depends on Γ, and μ and Γ are iterated to self-consistency.

The density of states is per eV, unit cell and spin channel, broadened with a Lorentzian (default) or Gaussian of width `ScatteringDOSBroadening` (`ScatteringDOSKernel`). Without a width, LinReTraCe derives one from the k-mesh, the typical energy step between neighbouring k-points near $\mu_0$, and prints it. Spin-resolved variants (`UpScatteringDOS`, `DnEnergyCoefficients`, ...) exist for spin-polarised systems. At start-up the formula in use is printed with the active terms only; `[Debug] WriteScattering` writes Γ and Z of every state to the output file.

The chemical potential is determined by charge neutrality unless one of `ConstantMu`, `OldMuText`, `OldMuHdf5` or `MuFromScatteringFile` fixes it (`[TempMode]`, at most one).

Example: phonon-limited rate from a scattering file, plus impurity scattering proportional to the density of states, at the chemical potential of the EPW run:
```
[TempMode]
MuFromScatteringFile = T
[[Scattering]]
ScatteringFile  = scattering.hdf5
ScatteringDOS   = 0.002      # g [eV^2]: Gamma_imp = g D(omega)
```
All keywords are described in `documentation/configspec`.
### Config File
LinReTraCe itself is configured via a free format configuration file. `lconfig` provides a minimal starting point through interactive questioning; it does not cover the energy-dependent scattering terms or the fixed chemical potentials above. Its main purpose is to define which quantities should be calculated at which precision in addition to mode-specific sub configurations. The temperature mode, e.g. further supports impurity levels, impurity bands, and homogeneous doping. For a full description see `documentation/configspec`.
### LinReTraCe
Running your `LinReTraCe` installation is done either via
`mpirun -np <cores> bin/linretrace config.lrtc`
or
`bin/linretrace config.lrtc`
where `config.lrtc` is the config file from the previous subsection.

### Output File
The generated output is an HDF5 file, whose tree structure is documented in [paper]. To interface this file in an effortless way we provide `lprint`, capable of plotting/printing all the available transport coefficients.

`lprint <LRTCoutput file> list`
lists all the available datasets, which then can be retrieved by providing the corresponding key and, optionally, directional arguments:

`lprint -p <LRTCoutput file> s-intra xx yy`
plots, e.g., the xx and yy components of the intra-band Seebeck tensor

`lprint -p <LRTCoutput file> rh-intra xyz`
plots the Hall coefficient in the xy-plane (magnetic-field in z-direction)
## License
This project is licensed under the GNU General Public License v3 which can be found in **LICENSE**.


## Authors
Matthias Pickem\*, Emanuele Maggio, Jan M. Tomczak\*

\* Corresponding authors:

matthias [dot] pickem [at] gmail [dot] com

tomczak [dot] jm [at] gmail [dot] com

## Acknowledgements
[LinReTraCe](https://sites.google.com/view/tomczak-group/projects/linretrace) was funded by the Austrian Science Fund (FWF) through project [P 30213](https://pf.fwf.ac.at/de/wissenschaft-konkret/project-finder/40827).
