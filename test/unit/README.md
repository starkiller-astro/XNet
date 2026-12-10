# Component tests

Run the component suite from the repository root with:

```bash
make -C test/unit
```

The default uses the GNU optimized configuration. A bounds-checking run is:

```bash
make -C test/unit clean test CMODE=DEBUG
```

Generated files, test objects, and test executables are written below the
ignored `test/unit/build/` directory. The suite also builds a production
`xnet` executable at `build/unit-opt/bin/xnet` (or `unit-debug`) for the
generated-network smoke test.

## What is checked

The direct Fortran tests compile selected production routines with small test
modules that supply only the state needed by those routines. They check:

- safe exponentiation, abundance normalization, and output suffix formatting;
- scalar and vector trajectory interpolation, including inactive zones;
- scalar and vector abundance moments;
- neutrino-history interpolation at knots, endpoints, and outside the supplied
  time range;
- screened and unscreened NSE software behavior on a compact eight-species
  input, including mass, charge, finite composition, repeatability, and solver
  counters;
- STARKILLER and Bahcall EOS interfaces; and
- ASCII model-input success, missing-file status, and malformed input.

The screening component check can also be run alone:

```bash
make -C test/unit screening-test
make -C test/unit screening-test CMODE=DEBUG
```

It calls production `screening_initialize` and `screening` with controlled plasma
inputs. Triple-alpha, p+alpha+alpha, and n+p+alpha strong-screening exponents
are compared with sequential two-reactant screening, whose intermediate
Coulomb free energies cancel. This implements the N-body relation in
[Kushnir, Waxman & Chugunov (2019), equation (8)](https://arxiv.org/html/1805.08788#S2)
within XNet's existing linear-mixing prescription. Reactant permutations check
slot independence, including a neutral reactant. At fixed electron background,
the test EOS sets `gammae = 0.5/T9` and `lambda0` proportional to `T9**(-1.5)`;
central temperature differences check the returned strong derivative per GK.
The difference step is `epsilon**(1/3)` and its comparison bound is
`5e-9*max(1,abs(derivative))`, allowing truncation and cancellation in double
precision. Algebraic comparisons use `128*epsilon*max(1,abs(expected))`.
These are component-check bounds, not changes to scientific acceptance limits.

Both `hi>=hs` choices are exercised at and around lambda 2, 2.15, 4.85, and 5
for all three tuples, including both transition interiors. The expected
strong value comes from the sequential pairs. Separate finite-difference checks
cover all three blend intervals (also lambda 0.1–0.125), both sides of their
endpoints, pure regimes, equal intermediate/strong components and constant
blend weights. The polynomial component functions use central differences in
smooth intervals and second-order one-sided differences at the joins, matching
the branch selected by `<=` without requiring a smooth derivative at a join.

The production screening path is also differentiated numerically for two-,
three- and four-reactant inputs at each transition interior. Its controlled EOS
includes zero and nonzero electron-response derivatives; the latter sets
`ztilde = T9**0.2` and the corresponding intermediate moment and derivative.
These finite differences use steps `1e-5`, `3e-6` and `1e-6` GK and the same
`5e-9*max(1,abs(derivative))` bound. Each blend derivative check fails before
the weight derivative is included. These synthetic checks do not establish
physical validity across the fit's regimes or replace complete CPU and
accelerator calculations.

The compact NSE checks exercise software behavior and basic physical
invariants. The NSE screening check calls the legacy `nse_screen` directly
(`iscrn = 1`, `use_CP98 = .false.`); the test copy of `xnet_nse` exposes
`nse_screen`, `hnse` and `use_CP98` for this purpose. The test EOS returns
settable `ztilde`, `zinter`, `lambda0` and `gammae`, chosen so that `lambda12`
for proton capture on Z = 10 sits at and around 0.1, 0.125, 2, 2.15, 4.85 and 5
and in each transition interior, with `hi` at 0.8, 1.0 and 1.25 times `hs`.
Each accumulated `hnse(Z)` is compared with an independent sum over captures
on Z = 1 to 27, whose weak, intermediate and strong exponents use the direct
Graboske charge factor and DeWitt–Slattery free energies and the transitions of
the rate-side `screen_blend`. The bound is `1e-12*(1+abs(expected))`. An
unscreened control checks `hnse = 0`. These checks compare the blend and the
accumulation; they do not test NSE convergence or physical accuracy.

The CP98 check calls `nse_screen_CP98` with `rhonse` chosen so that the
electron coupling `Gamma_e` is 1e-3, 1e-2, 0.1 and 0.5 (ion coupling from 1e-3
to 130). Each `hnse(Z) = Z*f(Gamma_e) - f(Gamma_e*Z**(5/3))`, Z = 2 to 28,
is compared with an independent evaluation of the Chabrier & Potekhin (1998)
free energy, Eq. (28), with `A3 = -sqrt(3)/2 - A1/sqrt(A2)`, within a relative
`1e-10`. At `Gamma_e` = 1e-6 and 1e-5 each `hnse(Z)` must agree with the
Debye–Hückel limit `Gamma_e**(3/2)*(Z**(5/2) - Z)/sqrt(3)` to a relative
`Gamma_e*Z**(5/3) + 1e-5`; the first term bounds the next order of the
expansion and the second the cancellation in direct evaluation (up to about
2e-7 at `Gamma_e = 1e-6`). The production logarithm loses about
`eps/Gamma**(3/2)` relative precision, which is why the `1e-10` comparison
starts at `Gamma_e = 1e-3`. An unscreened
control checks `hnse = 0`.

A separate executable loads the retained 489-species `torch489`
network and three independently calculated complete compositions under
`test/nse_validation/`, then calls the production `nse_initialize` and
`nse_solve` routines. The scientific formulation, exact inputs, acceptance
limits, reproduction steps, and finite-network limitations are documented in
`test/nse_validation/README.md`.

The test programs use shared module state, so Test Drive runs them serially.
This restriction applies only to the test process; production sources are
compiled with the selected OpenMP options.

## Independent NSE comparison

The `nse_scientific_validation_tests` executable loads the retained
489-species `torch489` network and three complete compositions under
`test/nse_validation/`, then calls the production `nse_initialize` and
`nse_solve` routines directly. The scientific formulation, retained inputs,
acceptance limits, reproduction steps, and finite-network limitations are
documented in `test/nse_validation/README.md`.

## Sparse matrix and solver interfaces

The sparse-data checks exercise the production `xnet_sparse` reader directly.
They cover the persisted `sparse_ind` dimensions, one-based ordered CRS
topology, required diagonal entries, reaction maps, malformed and truncated
records, and the self-heating CRS augmentation and remapping.

The sparse solver checks compare dense, MA48 coordinate, standalone PARDISO,
and oneMKL PARDISO compressed-row representations produced from the same small
reaction network. Test-only solver routines record calls and solve a known
system with the bundled NETLIB code. These checks cover XNet's matrix
construction, controls, status handling, and result association; they do not
qualify the external solver libraries. Standalone PARDISO remains unsupported
for production builds.

`make -C test/unit sparse-lifecycle-openmp-test` runs one-, two-, and four-worker
setup/finalize checks with solver doubles. For oneMKL PARDISO, it also checks
that every worker receives allocated CRS and permutation arrays with the
initial contents and distinct storage, and that temporary index changes on
one worker leave the other workers' arrays unchanged. The checks repeat after
finalization and reinitialization. A last oneMKL PARDISO check finalizes with
workers that have no solver storage, as when the OpenMP runtime replaces
worker threads after a region with a smaller team; only the handles of
workers with storage are released. They do not exercise real oneMKL calls.

Real-library checks are available when the external software is installed:

```text
make -C test/unit clean real-ma48-test HSL_MA48_SOURCE=/approved/path/MA48.f
make -C test/unit clean real-pardiso-mkl-test LAPACK_VER=MKL
```

The first requires maintainer-licensed HSL source outside the repository; the
second requires an initialized oneMKL environment. Commands and evidence
requirements are under `test/qualification/sparse_backends/`.

`make -C test/unit real-pardiso-mkl-openmp-test LAPACK_VER=MKL` is a separate
opt-in real-library check with one, two, and four fixed workers and two slots
per worker, with and without self-heating. Every slot has a different matrix.
It checks the same residual limits, factor reuse for a new right-hand side, changed
matrix refactorization, and teardown/reinitialization. It links no solver
doubles. This target requires the real oneMKL installation; the local doubles
checks do not establish that it passes.

## Network preprocessing

The preprocessing checks use the synthetic public fixture under
`fixtures/preprocess/`. They compare direct `net_preprocess` results with the
stand-alone `net_setup` program and verify:

- nuclear and reaction translation;
- weak and reverse flags;
- repeated-participant multiplicities and recomputed Q values;
- reaction matching and sparse matrix indices;
- the generated files read by XNet; and
- nonzero status for truncated or inconsistent inputs.

The checks compare the contents interpreted by the readers rather than raw
compiler-dependent sequential-unformatted bytes. Temporary copies are mutated
to exercise failure paths; tracked network data are not changed.

The generated-file checks cover:

| File | Check |
| --- | --- |
| `nuc_data` | Species, nuclear values, temperature grid, partition functions, and spins loaded by the production nuclear-data reader. |
| `nets3`, `nets4` | Reactions, indices, participants, and multiplicities loaded by the production reaction reader. |
| `match_data` | Participants, signs, Q values, weak flags, and reverse associations loaded by the production match reader. |
| `sparse_ind` | Compressed-row indices and reaction-to-entry maps loaded by the PARDISO sparse-data reader. |
| `ab_blank` | Species order and zero abundances. |
| `match_read` | Participants, descriptors, endpoint coordinates, scales, and record order. |
| `matr_shape` | Trial right-hand side, coordinates, and values reconstructed from the sparse reaction maps. |
| `net_desc` | Description, dimensions, chapter ranges, non-REACLIB counts, and sparse widths. |
| `net_diag` | Q corrections, matched-reaction diagnostics, and sparse-row diagnostics. |

The PARDISO entry points are test stubs because these checks exercise only the
production sparse-file reader. They do not test a PARDISO solve.

## `build_net` and generated-network readers

`fixtures/build_net/README.md` describes the five-species network assembled
from small generated mass, partition-function, REACLIB, and weak-rate inputs.
The inputs also contain an unrequested species and a reaction with an
unavailable participant, allowing the checks to verify selection behavior.
No private neutrino data are used.

The runner builds identical positive cases twice and compares their parsed
contents. Its mass catalog includes a valid selected mass with a `#` in an
unrelated field, an unselected unavailable mass, a selected unavailable mass,
and a malformed row containing `#`; these distinguish an unavailable required
mass field from other uses of the character. It also checks a configuration
without weak rates and requires nonzero status for duplicate, blank,
unavailable, malformed, missing, or truncated inputs. Mutated generated files
exercise:

- reaction participants, species order, masses, and Q values;
- `sunet`/`netwinv` count and order mismatches, including the last species;
- `nets4` count and species-order mismatches; and
- malformed or inconsistent `match_data` reaction counts.

The accepted output is passed through the real `net_setup` program and the
production nuclear, reaction, match, and sparse-data readers. A short
one-zone production `xnet` run then checks that the generated network is
usable. The run requires normal target-time completion and final counters; it
is an interoperability smoke test, not a stored scientific endpoint.

## EOS checks

The STARKILLER (including its thermodynamics adapter) and Bahcall
implementations are compiled separately against the same component tests.
The checks cover initialization, finite thermodynamic
outputs, and expected failure for a missing Helmholtz table. The STARKILLER
fixtures include values from the retained Timmes reference driver; the fixture
README records how they were generated. These checks do not change the EOS
equations, interpolation, constants, or table interpretation.

## Test Drive dependency

The suite vendors the single-file Test Drive v0.5.0 release at commit
`fd66b4bca683c5fa5d92536075734f0792824d37`:

- `vendor/test-drive/testdrive.F90`, SHA-256
  `e8765129ba304f28c4bcfc20860cb49e0046e76527e4c240eeb54a5fea22837d`;
- `vendor/test-drive/LICENSE-MIT`, SHA-256
  `d34e0235cb56e251ea1c23f9c803857267d083459aeedcd06b538c0335d69e46`.

Test Drive permits redistribution under Apache-2.0 or MIT terms; XNet retains
the MIT license beside the source. Normal build and test execution makes no
network request. To update the dependency, review an upstream release, replace
the source and license, update the version, commit, and hashes above, then run
both optimized and debug component tests.

Test Drive v0.6.0 was evaluated with GNU Fortran 16.1.0 but test-suite
construction aborted with `SIGABRT`; no root cause is claimed here.

## Limits

These tests cover the GNU serial CPU configuration and small synthetic inputs.
They do not qualify MPI, accelerators, optional external sparse solvers, other
compilers, production nuclear-data quality, or long scientific calculations.
Passing the suite demonstrates the named component and interoperability
behavior only.

## FFN table edges

Run `make -C test/unit ffn-test` (or append `CMODE=DEBUG` for bounds and
floating-point traps). The check links production FFN, Fermi-integral,
conditions, and controls modules. Six synthetic reactions exercise ordinary
tables, electron/positron logft entries, beta-only logft, and rate/loss cutoffs.
Bilinear log tables with a temperature-density mixed term give analytic
values and temperature slopes. The coordinate cross-product includes every
knot and points just inside/outside it, both outer edges, and all corners;
a second active lane remains interior and an inactive middle lane checks a
partial batch. Calls alternate the optional mask and the default active mask.

The checks require held table values outside `T9 = 0.01..100` and
`log10(rho*Ye) = 1..11`, zero table temperature slopes strictly outside,
and the adjacent interior slope at an endpoint. Logft capture phase space and
its derivative are compared with production `effphase` at the actual state;
this checks their composition with the held table factors, not independent
scientific validation of the phase-space approximation. Analytic interpolation
checks allow `512*epsilon` relative error for values
and `512*epsilon*max(1,abs(expected))` for logarithmic derivatives. Central
differences of the ordinary log rate use step `epsilon**(1/3)*T9` and absolute
error `1e-7` per GK away from knots. These bounds describe this synthetic test
and do not change the regression suite's references or tolerances.

Separate checks compare each channel's phase and temperature derivative at the
direct Timmes Fe-56 state with independent energy-space quadrature, using a
relative tolerance of `1e-10`. A synthetic negative total electron chemical
potential checks the sign of both channels. The prescribed-temperature SN231
tests in `test/regression/test_logft_capture.py` also compare rates and
temperature derivatives, including finite differences along the live EOS path.

The executable also accepts `bounds-density` and `bounds-temperature` to
isolate the original upper-index overruns under `CMODE=DEBUG`.

## NSE index safety

`make -C test/unit CMODE=DEBUG nse-index-test` checks the full independent NSE
network, CNO, and subsets without heavy nuclei, He4/Si28, common Fe/Ni nuclei,
or bound nuclei. Each network is initialized, solved, and finalized twice.
The tests check finite normalized mass fractions and charge at three Ye values,
repeatability, valid public indices, and finite chemical-potential guesses from
all six heuristics. Before each direct guess, the composition is cleared; the
missing-He4/Si28 heuristics must put positive mass at the closest available Z/A
for the query, rather than pass solely because a fixed seed is finite.
The test copy of the module additionally makes `nse_guess` public (and, for the
screening checks above, `nse_screen`, `nse_screen_CP98`, `hnse`, `use_CP98`,
`rhonse`, `t9nse` and `yense`); the production
interface is unchanged. These checks establish software behavior
for restricted networks, not independent scientific accuracy of their NSE states.
The existing independent NSE validation supplies the ordinary-network comparison.

Run the same index checks with host worker scratch enabled in a separate directory:

```sh
OMP_NUM_THREADS=2 OMP_DYNAMIC=FALSE make -C test/unit CMODE=DEBUG \
    OPENMP_MODE=ON BUILD_DIR=build/nse-debug-omp nse-index-test
```

The output records the number of workers that executed the checks.
