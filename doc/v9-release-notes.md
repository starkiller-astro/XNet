# XNet v9 release notes

XNet v9 adds a Fortran library, `libxnet`, through which applications such as
CHIMERA and Flash-X call XNet without using its internal modules. Standalone
runs now read a validated namelist, `controls.nml`, instead of the positional
`control` file, and the build moved to the repository root. Backward Euler
and BDF integration, CPU OpenMP batches, CUDA/OpenACC and HIP/OpenMP-target
execution remain available within the limits below.

The [v9 validation record](https://github.com/jaharris87/XNet/issues/132#issuecomment-7284252984)
lists the checked source versions, configurations and remaining limits.
Release publication is tracked in [issue #126](https://github.com/jaharris87/XNet/issues/126).

## v9.0.1

v9.0.1 corrects three screening defects and allows CPU library builds with
the MA48 and oneMKL PARDISO sparse solvers. Public interfaces and input
formats are unchanged. The release is tracked in
[issue #254](https://github.com/jaharris87/XNet/issues/254).

- **Screening blend temperature derivatives**
  ([#251](https://github.com/jaharris87/XNet/issues/251)). Between weak,
  intermediate and strong screening, `dh/dT9` omitted the temperature
  derivative of the blend weight. This changes the temperature column of the
  Jacobian, and therefore self-heating trajectories and step and Newton
  iteration counts, on CPU and GPU. In the regression cases, final mass
  fractions change by up to 3.2e-4 and T9 by up to 6.3e-4 (SN160 with BDF);
  the heat_alpha, heat_sn160, bdf_sn160 and batch_alpha references were
  updated.
  Runs with prescribed temperature are unchanged.
- **NSE intermediate-to-strong blend**
  ([#252](https://github.com/jaharris87/XNet/issues/252)). `nse_screen`
  blended in the reverse direction for proton captures whose weak-screening
  parameter λ is between 2 and 5 and whose intermediate value is below the
  strong value. In converged sampled SN160 states the final solution used
  this branch only at T9 30-40 and ρ ≥ 1e12 g/cm³, where some Ge and Ga mass
  fractions changed by up to 14.3%.
- **CP98 NSE coefficient**
  ([#253](https://github.com/jaharris87/XNet/issues/253)). `A3` now follows
  Chabrier & Potekhin (1998), `-sqrt(3)/2 - A1/sqrt(A2)`; it was
  `-2*sqrt(3) - A1/sqrt(A2)`, which gave four times the Debye-Hückel limit.
  NSE first solves with CP98 screening; that composition starts the XNet
  screening iteration, and the CP98 solution is returned if the XNet
  screening solves fail. In the regression cases only iteration counts and
  trace species change. In sampled SN160 states, mass fractions above 1e-6
  change by up to 3% at T9 3-5 and ρ 1e10-1e11 g/cm³, and by up to 0.6% at
  T9 4-10 and ρ 1e8-1e10. These differences come mostly from where the XNet
  screening iteration starts and stops
  ([#220](https://github.com/jaharris87/XNet/issues/220)), not from the
  screened equilibrium: at T9 3-5, v9.0 often returned a solution whose
  screening was evaluated once on the initial guess, and v9.0.1 returns the
  converged iteration; at T9 4-10 the difference disappears when the
  iteration is run to convergence.
- **CPU sparse-solver libraries**
  ([#257](https://github.com/jaharris87/XNet/issues/257)). `make libxnet`
  accepts `MATRIX_SOLVER=MA48` and `PARDISO_MKL` with MPI and GPU off; see
  [CPU sparse solvers](library-api.md#cpu-sparse-solvers). oneMKL PARDISO
  finalization no longer crashes when a smaller application OpenMP team ran
  between initialization and finalization (observed with libgomp).

v9.0.1 was checked with serial and CPU OpenMP builds: GNU Fortran 16.2 on
macOS arm64, and oneMKL 2026.1 PARDISO with GNU Fortran 11.4 on Linux x86_64.
GPU builds of `xnet` and `libxnet` were compiled but not run: CUDA/OpenACC
with NVHPC 26.5 and CUDA 13.2 on Perlmutter, and HIP/OpenMP target with
CCE 21.0.4 and ROCm 7.0.2 on Frontier, and with the v9.0 stack (CCE 20.0.0,
ROCm 6.4.2). The ROCm 7.0.2 build used hipfort 7.0.2 built with CCE 21.0.4;
with the OLCF hipfort 7.0.2 module, linking `xnet` fails on the undefined
`rocblas_dgemm_kernel_name`. MPI and application builds were not rerun for
v9.0.1. The sections below
describe v9.0, including its checked configurations; the Known limits list
is current for v9.0.1.

## Upgrading standalone runs

- **Build from the repository root.** `source/Makefile` is gone. `make -j`
  builds `build/GNU-OPT/bin/xnet`; other configurations get their own
  directory, for example `make CMODE=DEBUG -j` builds in `build/GNU-DEBUG/`.
  The solver is chosen with `MATRIX_SOLVER` (for example
  `make MATRIX_SOLVER=MA48 MA48_DIR=...`) rather than `xnet_MA48`-style
  targets, and the old `test_*` Make targets are replaced by the
  [pytest regression suite](../test/regression/README.md). See the
  [build guide](development/build-and-test.md).
- **Convert `control` to `controls.nml`.** XNet no longer reads `control`.
  `python3 tools/convert_control.py control -o controls.nml` converts an
  assembled v8 file. Array controls (`inab_files`, `thermo_files`,
  `output_nuclei`) need one explicit index per entry. Controls files can
  include other controls files to layer local changes over a base. See
  [running standalone XNet](running-xnet.md).
- **Update scripts that read `net_diag`.** The controls echoed at the top of
  each `net_diag` file are now a complete, re-readable `&xnet_controls`
  block instead of v8's `control` layout.

## Changes after v9.0.1

- **MPI library builds**
  ([#256](https://github.com/jaharris87/XNet/issues/256)). CPU and GPU
  `make libxnet` accept `MPI_MODE=ON`. Rank 0 then checks, optionally preprocesses and
  reads the network and Starkiller EOS table and broadcasts them, so other
  ranks no longer open these files. `xnet_initialize` and `xnet_finalize`
  become collective over `MPI_COMM_WORLD` and must be called on every rank
  together; the application initializes and finalizes MPI, and XNet leaves it
  initialized. Burns and NSE queries remain rank-local. Callers that run
  rank-0 preprocessing between barriers must call initialization on every
  rank instead. In GPU builds each rank selects its own device, and a GPU
  setup failure on one rank fails initialization on every rank; see
  [MPI builds](library-api.md#mpi-builds). `MPI_MODE=OFF` libraries are
  unchanged.

## Coupling an application

Build the library with `make -j libxnet` and compile and link against the
exported `xnet-config.mk`. The [library API guide](library-api.md)
starts with a complete CPU example.

| Operation | Procedure |
| --- | --- |
| Load one network and prepare reusable workspace | `xnet_initialize` |
| Evolve a batch of zones at constant density | `xnet_burn_batch` |
| Compute an NSE composition | `xnet_nse_composition` |
| Release XNet storage | `xnet_finalize` |

The application keeps its species mapping, batch loop, MPI, EOS tables and
energy policy. Burns take mass fractions in the order returned in
`network%names` and temperature in K. In CPU OpenMP builds each thread of one
fixed application team may call XNet for its own batch; GPU calls are
serialized on the selected device and may use arrays the application has
already mapped. Applications may supply their own stream and library handles,
and their own EOS through `EOS=EXTERNAL`.

Every call returns a status. Integrator failure and the step limit
(statuses 4 and 5) require the application to shut down. Some errors still
stop the process inside XNet; see
[status and shutdown](library-api.md#status-and-shutdown).

Callers of the v9 development prototypes must rebuild; the
[development-caller list](library-api.md#updating-a-development-caller)
covers `gpu_context`, four-component zone IDs, `timing%evolve`, EOS procedure
names and prefixed vendor modules.

## Changes that affect results

- Three-reactant strong screening now includes the free-energy contribution
  of the middle reactant, within the existing screening model
  ([#175](https://github.com/jaharris87/XNet/pull/175)).
- Reported and returned Ye is computed from the accepted composition,
  including weak-reaction changes, instead of from an earlier Newton iterate
  ([#182](https://github.com/jaharris87/XNet/pull/182)). Ye values in older
  reference outputs can differ even where compositions agree.
- A timestep chosen to land on the requested stop time keeps that endpoint
  exactly; reduced or rejected retries recompute their endpoints. Previously
  the selected endpoint could be reconstructed one rounding step short
  ([#209](https://github.com/jaharris87/XNet/pull/209)).
- CPU threads now have separate work arrays indexed by local batch position.
  This changes floating-point details in some comparisons; see
  [#204](https://github.com/jaharris87/XNet/pull/204).
- The reaction flux in the first (time zero) record of a standalone history
  is now zero; previously it could hold the final flux of an earlier batch.
- FFN interpolation now holds table values at both temperature and density
  edges instead of extrapolating or reading past the tables. Logft capture
  phase space still uses the actual thermodynamic state; see
  [weak-rate table limits](running-xnet.md#weak-rate-table-limits)
  ([#225](https://github.com/jaharris87/XNet/pull/225)).
- NSE initial guesses use available species selected for the query Ye when
  reference nuclei are absent, avoiding invalid species indices
  ([#228](https://github.com/jaharris87/XNet/pull/228)).
- Library burns and NSE queries reject supplied Ye outside `(0,1]`. Burns
  also require positive electron content in the composition, including any
  auxiliary reservoir. Standalone abundance input rejects zero-electron
  compositions before normalization
  ([#231](https://github.com/jaharris87/XNet/pull/231)).
- GPU diagnostics now perform low-temperature warning I/O on the host and
  refresh host copies for failure dumps and dense-factorization diagnostics.
  Device-resident loss output no longer writes the caller's host mirror
  ([#227](https://github.com/jaharris87/XNet/pull/227)).

## Checked configurations

| Configuration | Checked with |
| --- | --- |
| Serial, MPI and CPU OpenMP | GNU Fortran 16.2.0 on macOS arm64, Open MPI 5.0.10 |
| CUDA/OpenACC | NVHPC 26.5, CUDA 13.2, one A100 (Perlmutter) |
| HIP/OpenMP target | CCE 20.0.0, ROCm 6.4.2, hipfort 6.4.2, one MI250X (Frontier) |
| CPU OpenMP on Perlmutter | NVHPC 26.5 with LibSci, using `OMP_STACKSIZE=16M` ([workaround](development/build-and-test.md#perlmutter-nvidia-cpu-openmp-stack-workaround)) |

These checks apply to the listed configurations and source versions. See the
build guide for separate optional sparse-backend records. The checks ran at
the source versions named in the
[build guide](development/build-and-test.md#platform-status) and the
[component record](https://github.com/jaharris87/XNet/pull/204#issuecomment-7017135890),
which also give the inputs and results. CHIMERA and Flash-X results,
including native EOS and energy handling, are in
[#130](https://github.com/jaharris87/XNet/issues/130); CHIMERA uses its SFHo
tabulated EOS; its deprecated non-tabular EOS integration is outside v9
scope. Public library GPU checks do not establish application GPU
execution. The original CHIMERA Frontier CPU FFN failure remains unresolved;
the related public FFN repair in [#164](https://github.com/jaharris87/XNet/issues/164)
does not establish its cause. Cost measurements are in
[#131](https://github.com/jaharris87/XNet/issues/131); v9 sets no speedup
requirement.

## Known limits

- The library supports one initialized network per process. CPU library
  builds use the dense, MA48 or oneMKL PARDISO solver (added in v9.0.1,
  [#257](https://github.com/jaharris87/XNet/issues/257)), with `MPI_MODE=OFF`
  or, after v9.0.1, `MPI_MODE=ON`
  ([#256](https://github.com/jaharris87/XNet/issues/256)); GPU library builds
  use the dense solver, with `MPI_MODE=OFF` or, after v9.0.1, `MPI_MODE=ON`.
  It does not support incident-neutrino histories. Concurrent GPU host calls
  and more than one device per process are neither supported nor checked.
- OpenMP-target GPU builds require `OPENMP_MODE=OFF`, also for standalone
  programs.
- The shared COMMON-block `EOS=HELMHOLTZ` provider requires
  `OPENMP_MODE=OFF`; Make rejects it with host OpenMP enabled
  ([#229](https://github.com/jaharris87/XNet/pull/229)).
- Open questions: instantaneous energy-generation output
  ([#62](https://github.com/jaharris87/XNet/issues/62)), a check of finite,
  nonnegative per-call timings that failed once in a CPU OpenMP run
  ([#178](https://github.com/jaharris87/XNet/issues/178)), a four-thread
  NVIDIA CPU timeout and LibSci fault
  ([#192](https://github.com/jaharris87/XNet/issues/192)), and oneMKL PARDISO
  failures with several OpenMP threads
  ([#193](https://github.com/jaharris87/XNet/issues/193)).
- Planned after v9.0: arbitrary `sunet` species ordering
  ([#186](https://github.com/jaharris87/XNet/issues/186)), GPU sparse solvers
  and fTimer timers.
