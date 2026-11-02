# Candidate release notes and verification boundaries

## Scope of changes

This package was prepared from a supplied RAMSES research tree on 2026-11-02. There is no trustworthy upstream commit/hash or build provenance stored in the provided archive; **do not claim that this tree matches a specific upstream RAMSES release/commit** until it has been compared.

- No scientific change is intended to the Chebyshev or CPL Friedmann integrators. The experimental transition integrator is removed entirely.
- The configuration file `cosmo_type.nml` has been replaced with `&COSMO_PARAMS` in the *main* `.nml` file.
- For cosmological runs, this section is mandatory to prevent a silent wrong-model run. For non-cosmological test runs, no extra section is required.
- Supported model names are `LCDM`, `WCDM`, `CPL`, `CHEBYSHEV` only. The experimental `SCALON` and `TANH` implementations, associated module and namelist inputs have been removed. The CPL solver is used without alteration for LCDM/WCDM/CPL.
- Obsolete example names `chebyshev_C0...` and `chebyshev_amin` were not names accepted by the original reader; new examples use the reader's names `C0..C3`, `amin`.

## Important unresolved Chebyshev consistency questions

These are observations about **the supplied research source**, not changes introduced by this packaging pass:

- `cosmology/ChebyshevDE.f90` defines `zmax = (1/amin) - 1`. With the provided `amin = 0.01961`, this is about **z = 50**, whereas the associated paper defines the switch of the Chebyshev equation-of-state parametrization at **zmax = 3.5**. The constants in `As`, `Ds`, `BD` also appear specialized to the latter convention. Verify that `amin` is really intended as the switch parameter, and confirm whether the public source matches the source used to generate the paper's runs.
- `O_vac_C` returns `O_vac_0 * (...)` in its low-redshift branch but `1 + (...)` in its high-redshift branch, without an explicit `O_vac_0` factor. This may imply an inconsistent normalization of the effective vacuum density. Verify against an independent H(z) calculation before changing the source.
- The Chebyshev branch also takes `sqrt(abs(...))` for `dadtau` and reuses a vacuum-energy evaluation at `axp_tau` for the physical-time update at `axp_t`; the impact of these numerical choices should be tested rather than silently "fixed" in a release.

These issues do **not** by themselves establish that the published simulations were wrong: the source tree used for those runs and numerical comparisons have not been checked. **Do not advertise this exact package as a validated reproduction of the paper yet.**

## Before calling this code scientifically validated

1. **Build** with the user's actual MPI/compiler and numerical settings, and test all cosmology branches with matching input files.
2. Independently compare tabulated H(a), a(t), and a(tau) to background predictions, especially at high redshift; also compare particle growth and a sample power spectrum against the original research run.
3. Recheck behavior and resolution at the Chebyshev matching point (`amin`), against the baseline and CPL cases.
4. The provided code calculates the FLRW lookup table from Omega matter/vacuum values loaded from the initial condition header, not directly from `COSMO_PARAMS`; verify consistency of the IC data with the cosmological expansion parameters.
5. Investigate physical caveats that pre-date this packaging pass (e.g. the treatment of radiation, initial growth-factor assumptions, and the CPL/Chebyshev model boundaries) before extending the scientific claims.
6. Confirm the upstream base version, complete CeCILL licensing requirements and the exact final MNRAS bibliographic record before tagging a public release.

Build success is **not** evidence of cosmological/physical correctness. Users must validate IC consistency and numerical results independently.

## Verification performed for this candidate

- GNU Fortran 3-D non-MPI build completed successfully after removal of the transition module (initial `-O3` objects and remaining `-O0` objects, linked successfully).
- `python3 tests/test_dde_namelist.py`: 10/10 input-parser smoke tests passed with deliberately absent Grafic initial conditions, including rejection of TANH, SCALON and their obsolete input parameters.
- No full cosmological integration, MPI build, numerical-background comparison or power-spectrum comparison has been performed.
