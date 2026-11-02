# RAMSES-DDE — dynamical dark-energy backgrounds in RAMSES

This is a research modification of [RAMSES](https://bitbucket.org/rteyssie/ramses), the adaptive mesh refinement code developed by Romain Teyssier and contributors. It adds background-expansion implementations for **ΛCDM, constant-\(w\) dark energy (wCDM), CPL, and a Chebyshev-based equation of state** used in our large-scale structure study.

⚠️ **Review before publishing as a validated scientific release:** the provided Chebyshev solver appears to use a high-redshift transition inconsistent with the paper (`amin=0.01961` implies `zmax≈50`, while the paper describes `zmax=3.5`). The high-redshift density normalization also needs checking. See `RELEASE_NOTES.md`.

This distribution is provided as a **candidate research-code release**, not a numerically validated reference release. The original Friedmann integrators and simulation algorithms from the supplied research tree have been preserved. The changes here consolidate cosmology input into the main namelist and remove build and local run artefacts.

## Build

For a typical GNU/MPI build (requires MPI Fortran compiler):

```bash
cd bin
make MPI=1 COMPILER=GNU
cd ..
```

Without MPI, for local compilation/testing:

```bash
cd bin
make MPI=0 COMPILER=GNU
cd ..
```

RAMSES is normally built from `bin/`, and the binary will be `bin/ramses3d` for the default `NDIM=3` configuration. See upstream documentation in `doc/` for additional dependencies and build modes.

## Input: a single `.nml` file

The **same** file passed as the RAMSES command-line argument must now include `&COSMO_PARAMS`. No extra `cosmo_type.nml` file is required.

```fortran
&COSMO_PARAMS
 cosmology_type = 'CPL'
 w0 = -0.863d0
 wa = -1.474d0
/
```

Supported `cosmology_type` values are `LCDM`, `WCDM`, `CPL`, `CHEBYSHEV`; model names are case insensitive. `WCDM` requires `w0` (constant equation-of-state parameter); `CPL` uses `w(a)=w0+wa*(1-a)`; `CHEBYSHEV` requires `C0`, `C1`, `C2`, `C3`, and `amin` (matching the original solver's interface). Example configuration files are in [`examples/`](examples/). The example coefficients are rounded values from our paper, not a full reproduction recipe; all numerical settings and the correct initial conditions must be supplied.

Use:

```bash
./bin/ramses3d examples/cosmo_cpl.nml
```

**Before running**, replace `REPLACE_WITH_MUSIC_IC_DIRECTORY` in each example with the path to the corresponding MUSIC/Grafic initial conditions. The ICs are *not* included. The cosmological parameters read by RAMSES from the Grafic IC header must match the selected cosmological model and its initial conditions. Merely switching `&COSMO_PARAMS` without using matching ICs does **not** reproduce our study. In this RAMSES branch, dark energy affects the *homogeneous expansion only*; dark-energy perturbations are not explicitly evolved.

**Scope:** the added dark-energy solvers are CPL (also used for ΛCDM and constant-w cases) and Chebyshev only. The experimental TANH and SCALON branches and their input parameters have been removed. The ΛCDM and wCDM input examples remain because they use the unchanged CPL integrator (w0=-1, wa=0 and wa=0 respectively).

## Scientific reference

Peña et al. (2026), *Signatures of Extended Dark-Energy Parametrisations in Structure Formation under Background Constraints*, **MNRAS**. Verify the final published DOI, volume and page details before adding a permanent bibliographic entry or citation file.

## Tests

With `bin/ramses3d` compiled, run `python3 tests/test_dde_namelist.py`. This checks only namelist parsing and missing-input handling; it does **not** evolve a cosmological simulation.

## What changed in this packaging pass

- `amr/init_time.f90`: read `&COSMO_PARAMS` from the primary RAMSES namelist, add explicit model labels, validate critical Chebyshev inputs, retain the existing Friedmann solvers.
- `examples/`: examples using `C0`–`C3` and `amin` (not the obsolete `chebyshev_C0` names).
- Removed experimental TANH/SCALON code, dispatch branches and configuration parameters, along with generated binaries/objects, legacy backup copies, private paths and old logs. Left the upstream numerical source and unit tests in place.
- Added [`RELEASE_NOTES.md`](RELEASE_NOTES.md) with outstanding verification items.

## Attribution and licensing

RAMSES is developed by **Romain Teyssier and collaborators**. The original RAMSES copyright and CeCILL notices are retained in [`doc/license.txt`](doc/license.txt) and copied to [`LICENSE`](LICENSE). This modification is not an official upstream RAMSES release. Refer to the upstream repository and license for reuse conditions; original authorship and licensing remain in effect.
