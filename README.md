# RAMSES-DDE

This repository contains modifications to [RAMSES](https://bitbucket.org/rteyssie/ramses) that allow us to study structure formation with different dark-energy expansion histories. We developed these modifications as part of our work on dynamical dark energy and its effects on the matter distribution and dark matter haloes.

The code supports four cosmological models: ΛCDM, wCDM, the Chevallier–Polarski–Linder (CPL) parametrisation, and a dark-energy equation of state based on Chebyshev polynomials. The changes affect the background expansion, \(H(a)\). Dark energy is treated as homogeneous, so its perturbations are not evolved separately.

The methods and cosmological models are described in our paper:

**Peña, G. A., Amante, M. H., Chagoya, J., Barrera-Hinojosa, C., Ortiz, C., & Candlish, G. (2026).** [*Signatures of extended dark energy parametrizations in structure formation under background constraints*](https://doi.org/10.1093/mnras/stag535). *Monthly Notices of the Royal Astronomical Society*, **548**(2), stag535. [arXiv:2603.06805](https://arxiv.org/abs/2603.06805).

## Compiling

A standard three-dimensional build with GNU Fortran and MPI can be made from the `bin/` directory:

```bash
cd bin
make MPI=1 COMPILER=GNU
```

For a local build without MPI, use:

```bash
cd bin
make MPI=0 COMPILER=GNU
```

The default executable is `bin/ramses3d`. For other compilation options and dependencies, see the RAMSES documentation in `doc/`.

## Choosing a cosmological model

The cosmological model is selected in the main RAMSES `.nml` file using the `&COSMO_PARAMS` section. For example, for CPL:

```fortran
&COSMO_PARAMS
 cosmology_type = 'CPL'
 w0 = -0.863d0
 wa = -1.474d0
/
```

The available model names are `LCDM`, `WCDM`, `CPL`, and `CHEBYSHEV` (case-insensitive). For wCDM, set `w0`; for CPL, set `w0` and `wa`, with \(w(a)=w_0+w_a(1-a)\). For Chebyshev, provide `C0`, `C1`, `C2`, `C3`, and `amin`.

Example input files for all four models are available in [`examples/`](examples/). They illustrate the required settings but are not complete reproduction configurations for the paper.

To run an example after compilation:

```bash
./bin/ramses3d examples/cosmo_cpl.nml
```

Before running, replace `REPLACE_WITH_MUSIC_IC_DIRECTORY` in the example file with the path to your own MUSIC/Grafic initial conditions. Initial conditions are **not** included in this repository. The parameters in the initial-condition headers must be consistent with the selected cosmology. Changing only `cosmology_type` does not produce a consistent simulation of a different cosmological model.

## Tests and current limitations

The repository includes a small test for reading the cosmological input parameters:

```bash
python3 tests/test_dde_namelist.py
```

Run it after compiling `bin/ramses3d`. These tests check input handling; they do not validate the numerical evolution or reproduce the simulations in the paper.

**The public Chebyshev implementation still needs numerical checks.** In particular, the supplied example uses `amin = 0.01961`, corresponding to \(z \simeq 50\) in the solver, whereas the parametrisation in the paper uses a transition at \(z=3.5\). The high-redshift density normalisation also needs to be checked. These questions concern the code in this repository and do not establish an error in the published simulations. See [`RELEASE_NOTES.md`](RELEASE_NOTES.md) for details. Until these checks are complete, please do not treat this repository as a validated reproduction of the paper's results.

## Credits and licence

[RAMSES](https://bitbucket.org/rteyssie/ramses) was developed by Romain Teyssier and collaborators. This repository is a research modification, not an official RAMSES release. The original copyright and CeCILL licence notices are retained in [`LICENSE`](LICENSE) and [`doc/license.txt`](doc/license.txt).
