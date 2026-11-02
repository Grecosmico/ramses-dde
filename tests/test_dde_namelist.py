#!/usr/bin/env python3
"""Input-reader smoke tests ONLY: no ICs, no physical/numerical validation.

Run from the repository root:
  python3 tests/test_dde_namelist.py

Requires bin/ramses3d already built (e.g. cd bin && make MPI=0).
"""
import pathlib
import subprocess
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
EXE = ROOT / 'bin' / 'ramses3d'
EXAMPLES = ROOT / 'examples'


def case(name: str, nml: str, expected: str) -> None:
    with tempfile.TemporaryDirectory(prefix='ramses_dde_test_') as tmp:
        inp = pathlib.Path(tmp, 'config.nml')
        inp.write_text(nml)
        p = subprocess.run([str(EXE), str(inp)], cwd=tmp,
                           text=True, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=30)
        if expected not in p.stdout:
            raise AssertionError(
                f'{name}: expected {expected!r} in output; returned {p.returncode}\n'
                + p.stdout[-1200:]
            )
    print(f'[PASS] {name}')


def minimal(nml: str) -> str:
    return (nml
            .replace('levelmin=7', 'levelmin=1')
            .replace('levelmax=14', 'levelmax=1')
            .replace('ngridmax=9000000', 'ngridmax=1000')
            .replace('npartmax=3000000', 'npartmax=1000')
            .replace('nsubcycle=1,1,2', 'nsubcycle=1')
            .replace("initfile(1)='REPLACE_WITH_MUSIC_IC_DIRECTORY/level_007'",
                     "initfile(1)='MISSING_IC_TEST'"))


def main() -> None:
    if not EXE.is_file():
        raise SystemExit('Build bin/ramses3d first (cd bin && make MPI=0).')
    for model in ('lcdm', 'wcdm', 'cpl', 'chebyshev'):
        original = (EXAMPLES / f'cosmo_{model}.nml').read_text()
        # Reaching IC-header lookup is proof that the parser accepted the model.
        case(model, minimal(original), f'Cosmology model: {model.upper()}')

    valid = minimal((EXAMPLES / 'cosmo_cpl.nml').read_text())
    case('missing COSMO_PARAMS', valid[:valid.index('&COSMO_PARAMS')],
         'ERROR: Missing or invalid &COSMO_PARAMS')
    case('missing CPL wa', valid.replace(' wa = -1.474d0', ' ! wa missing'),
         'ERROR: CPL requires both w0 and wa.')
    case('obsolete Chebyshev name',
         minimal((EXAMPLES / 'cosmo_chebyshev.nml').read_text())
         .replace(' C0 = 1.809d0', ' chebyshev_C0 = 1.809d0'),
         'ERROR: Missing or invalid &COSMO_PARAMS')
    # Removed experimental models must no longer be accepted.
    for removed in ('TANH', 'SCALON'):
        case(f'reject {removed}',
             valid.replace('cosmology_type = "CPL"', f'cosmology_type = "{removed}"'),
             f'ERROR: Unsupported cosmology_type: {removed}')
    case('reject obsolete transition parameter',
         valid.replace(' wa = -1.474d0', ' wa = -1.474d0\n z_dagger = 2.0d0'),
         'ERROR: Missing or invalid &COSMO_PARAMS')
    print('Input parser smoke tests passed (no numerical simulation performed).')


if __name__ == '__main__':
    main()
