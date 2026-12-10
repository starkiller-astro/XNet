# External library tests

## Serial CPU checks

Build the production archive and network preprocessor, then compile and run
the callers through the build's exported compiler/link settings:

```sh
make BUILD_NAME=library-test -j libxnet net_setup xnet
make -C test/library XNET_CONFIG=../../build/library-test/xnet-config.mk test
```

Use a different caller `BUILD_DIR` when checking another production
configuration, for example `BUILD_DIR=build-debug` for a debug archive.

Choose the remaining checks by execution model:

| Check | Instructions and scope |
| --- | --- |
| Serial CPU | [Requirements](#requirements-and-runner-output), [coverage](#serial-coverage), [histories and diagnostics](#histories-preprocessing-and-diagnostics), [resource models](#host-only-gpu-resource-models), [API comparisons](#api-and-direct-call-comparisons) and [failures](#reported-numerical-failures). |
| Application OpenMP | [Serial calls between application regions](#application-openmp-around-serial-calls) or [concurrent CPU batch calls](#application-openmp-batch-calls), including overlap and worker-storage checks. |
| MPI | [Collective initialization, rank-0 file access and rank results](#mpi-library-builds) with an `MPI_MODE=ON` archive. |
| Native GPU | [Build, prepare inputs and run the consumer](#gpu-consumer); [per-call output and application host teams](#per-call-gpu-output-and-application-host-teams). |
| Hosted CI | [GNU workflow coverage and log limits](#hosted-ci). |

The normal `test` target also extracts `Program quickstart` from the Fortran
fence in the [library guide](../../doc/library-api.md), compiles it
with `xnet-config.mk`, and runs it with copies of the four documented alpha
ASCII inputs. Missing, duplicate or incomplete examples fail selection. Its
owned runs and process log are under `BUILD_DIR/quickstart-runs/`; the guide's
source is the only implementation of the example. Run just this check with
`make -C test/library XNET_CONFIG=... quickstart-test`.

### Requirements and runner output

Python 3 is required; there are no additional Python packages. The production
Starkiller EOS table must be present at its normal repository path. The tests
use the real dense serial CPU archive and selected EOS; the numerical callers
provide no replacement solver, EOS, or provider routines. The first configuration is
GNU Fortran with `EOS=STARKILLER`, `MATRIX_SOLVER=dense`, and MPI, OpenMP, and
GPU disabled. Other configurations require their own evidence.

The same targets run with an `MATRIX_SOLVER=MA48` or `PARDISO_MKL` archive.
The Makefile reads the solver from the build's `config.txt` and then skips
the diagnostic and worker-storage probes, which inspect the dense solver's
Jacobian arrays; the overlap test requires a dense library. Sparse worker
cleanup, including workers that never burned, is checked with solver doubles
by `make -C test/unit CMODE=DEBUG sparse-lifecycle-openmp-test`. A
`PARDISO_MKL` archive built without `LAPACK_VER=MKL` has no `xnet` program,
so `test` cannot run; `quickstart-test`, `all` and `host-batch-openmp-test`
can, with the application's oneMKL link line passed as `XNET_LIBS='...'` on
the `make -C test/library` command line.

The batch runner preserves failed-command output and records a timeout with
`returncode: null` and `timeout_seconds`, without claiming a program exit
status. Its focused runner checks use the regression suite's pytest dependency:
`python3 -m pytest -q test/library/test_host_batch_runner.py`.

### Serial coverage

Input-validation checks include nonfinite values, primary/auxiliary error
precedence, and the first invalid active zone. The native GPU consumer also
checks resident auxiliary NaNs and primary errors preceding auxiliary NaNs
while keeping their host mirrors valid.

### Application OpenMP around serial calls

An opt-in application OpenMP check runs real SN160 burns, NSE queries and two
initialization/finalization cycles between application parallel regions. It
checks actual two- and four-thread teams and verifies that XNet preserves the
application's thread settings. With GNU, deliberately enable OpenMP compiler
processing while keeping XNet host threading off:

```sh
make BUILD_NAME=library-host-omp OPENMP_MODE=OFF EXTRA_FLAGS=-fopenmp -j libxnet net_setup xnet
make -C test/library XNET_CONFIG=../../build/library-host-omp/xnet-config.mk \
  BUILD_DIR=build-host-omp host-openmp-test
```

`HOST_OPENMP_FLAGS` defaults to `-fopenmp` for the application caller; supply
the compiler's equivalent flag for other compilers. This check is CPU-only
evidence, not accelerator qualification or concurrent API-call support.

### Histories, preprocessing and diagnostics

The normal `test` target also runs `output_consumer.F90` and
`preprocess_consumer.F90`. Runtime preprocessing uses isolated copies of ASCII
inputs, compares generated binary files with `net_setup`, and checks missing
files, duplicate initialization, and repeated initialization with different
networks. Time-series tests compare all binary timestep records against direct
`full_net` output and check ASCII columns, species lookup, physical results,
counters, masks, repeated and short calls, separate filenames across
initialization lifetimes, checked open failures, no clobbering, and closed
partial histories after reported numerical failures. Unknown output species reject
initialization; the checks cover cleanup and successful initialization after correction,
including a simulated GPU cleanup failure. These are CPU software
and same-source numerical comparisons; they do not qualify GPU output or an
independent scientific reference.

`make -C test/library XNET_CONFIG=... stop-time-test` runs the focused timestep
checks included in the CPU `test` target. They reproduce a saved binary64
stop-time undershoot and distinguish a selected final interval from a one-ulp
shorter interval. The checks cover initial BE/BDF acceptance, active masks,
constant steps, thermodynamic feature/variation reductions, BE retries and its
derivative-based fallback, and BDF NR/error retries, retry-state clearing and
Nordsieck scaling.
The test recompiles the production BDF source with its `Private` declarations
removed in an isolated module directory so it can inspect trial/history state;
it uses the real alpha network, rates, EOS and dense solver. The existing BDF
divide/multiply timestep rounding remains unchanged, including constructed
one-ulp changes in either direction. These are software checks, not new
scientific reference results or accelerator qualification.

`make -C test/library XNET_CONFIG=... diagnostic-test` checks the weak-rate
switch on a mixed active mask, two low-temperature warnings, LU matrix and
status diagnostics, and the pre-step abundance written by the standalone
failure handler. The runner expects the final failure exit status 1 and
checks the generated abundance and thermodynamic files. It exposes only that
private handler in a copy with distinct module and source names, so production
API calls use the archive module and GPU kernel names do not collide. This
check is included in the CPU `test` target. It can also use a dense GPU archive;
GPU builds assert device execution and poison host matrix and abundance
mirrors before diagnostic reads. Native accelerator compilation and execution
must be recorded separately from CPU results. The hardware GPU consumer also
checks the host loss mirror before updating resident results, including
all-inactive and rejected-input calls.

### Host-only GPU resource models

A separate host-only cleanup test recompiles the production API with a
test GPU resource module in an isolated build subdirectory. It uses real
CPU workspaces and finalizers, but injects two GPU cleanup failures. It
checks that finalization retries only GPU cleanup, blocks new work while
cleanup is pending, and permits initialization after cleanup succeeds. It also
injects resource initialization failures before workspace creation, checks that
pending rollback blocks initialize, burn and
NSE calls, and checks that cleanup retries leave never-created workspaces alone.
A malformed-controls case fails before resource initialization.
This checks API bookkeeping, not GPU execution or recovery from a real
device failure. The replacement module is never used by the normal callers
or native GPU tests.

The CPU suite also compiles the production GPU resource module and CUDA/HIP
bindings in separate module directories, using a C model for vendor calls and
minimal host-only hipfort declarations. Cases check repeated solver,
BLAS and stream destruction errors, partial successful cleanup, rejection of
reinitialization during cleanup, no repeated successful destruction, and
preservation of borrowed resources. The HIP `both` case also checks that
successful rocBLAS cleanup clears its solver alias while preserving a separate
borrowed solver when hipBLAS cleanup fails. Failed initialization cases cover
stream and handle creation, handle association, successful rollback, finite and
persistent destructor failures, retries, and reinitialization after cleanup.
They also check borrowed resources and mismatched supplied streams rejected
before any owned allocation. These tests require a C compiler
(`CC`) and exercise resource bookkeeping, not device execution or recovery from real
GPU faults. The fake interfaces provide no numerical implementation and are
not linked into normal consumers. MAGMA's void destructor is outside the
failure-injection scope.

The `readiness` case calls `gpu_check_device` before initialization, after
successful initialization, and after finalization in the CUDA, HIP, and
OpenACC models. It checks the returned status and diagnostic directly.

The OpenACC model calls the production initializer and OpenACC wrapper with
host-only runtime declarations. It checks nonnegative queue IDs, both named
special async values, invalid negative IDs, borrowed resources and cleanup.
Its default special values match NVIDIA's ordering. To check the reverse
ordering, use a separate `BUILD_DIR` and set
`XNET_CPP='cpp -DTEST_SWAP_ACC_SPECIALS'` when running `gpu-finalize-test`.

### API and direct-call comparisons

`api_consumer.F90` imports only `xnet_api`, standard intrinsic modules, and a
test fixture that contains no XNet imports. It links against `libxnet.a` and
the exported external libraries; no loose production objects are linked.
`legacy_reference.F90` is a separate process linked to the same archive. It
manually initializes the preexisting module state and calls `full_net`
directly. It does not use the public API or its setup/allocation helpers.
It starts the thermodynamic-history index at one, as the current
`t9rhofind`/`timestep` routines require for a two-point history. Starting at
zero would allow `timestep` to read element zero of a one-based history.
For fixed-temperature calls, both callers preserve the host's temperature
in kelvin rather than round-trip it through the internal GK representation.

The runner copies the public `Data_alpha` and `Data_SN160` inputs, preprocesses
those copies with `net_setup`, and stages an EOS-table symlink. All generated
data, diagnostics, and logs remain in a new directory under `build/runs/`.
Repeated runs preserve prior output. Tracked networks and references are not
modified.

The physical input is C/O at density `1e7 g/cm^3`, temperature `1.7` through
`1.85 GK`, and duration `0.1 s` per call. These conditions and integration
controls follow the maintained self-heating cases; the synthetic exact
composition avoids the rounding in historical molar-abundance files. The
first calls have `X(c12)=X(o16)=0.475` and a fixed auxiliary reservoir with
`X=0.05`, `A=56`, `Z=26`. Their input Ye includes that reservoir. A separate
call omits all auxiliary arguments and uses `X(c12)=X(o16)=0.5`, `Ye=0.5`.

Five cases exercise alpha BE with and without self-heating, alpha BDF without
self-heating, and SN160 BE/BDF with self-heating and weak-reaction neutrino
loss. Each runs a four-lane mask containing a hole, repeats the burn using
its outputs, calls a short three-lane batch, and calls an all-inactive batch.
It then omits optional auxiliaries. Every call uses a four-component
`[i,j,k,block]` diagnostic location; three- and five-component arrays are
rejected by the validation checks. Positive and zero restart
hints are supplied. The public caller finalizes twice, checks burns outside
the initialized lifetime, reinitializes, and repeats its first burn.

The comparison includes every species mass fraction, temperature in kelvin,
Ye, integrated neutrino loss in erg/g, the returned `tdel_old` in seconds, and
the five solver counters. The optional `max_steps_taken` result must equal
the direct `full_net` `kstep`, including zero for an all-inactive batch.
Selected rejected calls and all four numerical-failure cases must clear a
nonzero step-count sentinel. The reinitialized burn omits the new optional
argument to exercise an existing successful source call. Unsupported library
configurations are rejected by Make rather than compiling API stubs.
The same serial archive and equivalent arithmetic
are expected to produce identical binary64 values; text output has enough
decimal digits for those values to round-trip. This compares wrapper
behavior with existing `full_net`; it is not an independent scientific
reference. No existing tolerances or reference values are changed. Timing
values are checked for finite nonnegative values, not compared across
processes. Inactive caller state must remain unchanged and its loss/counters
must be zero. Metadata names and order are compared with the staged `sunet`;
all A/Z and energy values are compared with the legacy nuclear-data arrays.

Successful active lanes also compare returned Ye with
`(sum(X*Z/A) + aux_x*aux_z/aux_a)/(sum(X) + aux_x)`, using public network
metadata and the submitted auxiliary inputs. Calls without auxiliary arguments
omit those terms. The arithmetic bound is
`8*(species_count+2)*epsilon(binary64)*max(abs(Ye),abs(expected_Ye))`;
it allows rounding in the composition sums and conversions, not integration
error. This check uses no EOS routine or same-archive reference result.

Validation checks cover invalid controls, duplicate initialization, unsupported
neutrino capture histories, invalid extents, incomplete auxiliary
arguments, NaN/Inf input, negative fractions/restart hints, invalid Ye, and an
auxiliary reservoir with invalid A.

The SN160 callers also interleave scalar NSE queries with the burns. The
public caller supplies temperature in K; the direct caller uses the existing
solver's GK input. Conditions are `(rho,T9,Ye) = (1e6,8,.45), (1e7,9,.49),
(1e8,11,.55)`, following the maintained standalone NSE input. Every species
in the returned `A*ynse` vector must agree exactly with the direct call;
normalization and scientific reference results are not part of this check.
Repeated queries and reinitialization reproduce the first composition, its
saved copy remains unchanged, and subsequent burns still match the direct
path. Invalid scalar inputs, result extents and lifecycle order return the
specified status and zero the submitted output vector. NSE solver failures
retain their existing fatal behavior; this change adds no recovery claim.

### Reported numerical failures

`failure_consumer.F90` also imports only the public API. Four alpha cases
exercise BE/BDF integrator-reported failure and the outer `kstmx` limit. The
integrator cases use valid but deliberately stringent test controls: BE has
one Newton iteration with `iconvc=1`, `tolc=1e-30`; BDF uses `tolc=1e-100` and
absolute tolerance `yacc=1e-100`. Normal tests and production defaults are not
changed. The step-limit cases use `kstmx=1`. These use the real integrators,
not injected failure flags or replacement solvers.

Each failure call uses a short batch with inactive holes, checks the returned
reason and original `[i,j,k,block]` location for active zone two, and requires
attempted counters and finite completed timing. The process ends after the
host receives the fatal error, without inspecting physical results or making
another library call. The runner requires no successful final output or
standalone failure files from the API. Separate standalone processes exercise
the same failure-control choices, must exit nonzero on the evolution-failure
path (not initialization/input failure), and must retain the existing
`ab_fail_001_001_001` / `th_fail_001_001_001` filenames. Logs record direct exit
status. The integrator-failure cases must show failed internal retries, while
the step-limit cases must not report integrator failure.

Checked validation and host-reported fatal burns do not provide application
retry, rollback, failed-instance reuse, or successful-lane continuation.
Reader/provider/allocation failures, singular solves, arbitrary nonfinite
arithmetic, concurrent instances, MPI, OpenMP, GPU and performance remain
outside these tests' claims.

## Application OpenMP batch calls

The separate `host-batch-openmp-test` target puts `xnet_burn_batch` calls inside
an application `parallel do` over logical batches. Build a CPU OpenMP archive
and use a separate caller directory:

```sh
make BUILD_NAME=library-batch-omp OPENMP_MODE=ON -j libxnet net_setup
make -C test/library XNET_CONFIG=../../build/library-batch-omp/xnet-config.mk \
  BUILD_DIR=build-batch-omp host-batch-openmp-test
```

For Perlmutter NVIDIA/LibSci dense CPU checks, select `PE_ENV=NVIDIA` and
`LAPACK_VER=LIBSCI` for the archive and `HOST_OPENMP_FLAGS=-mp=multicore` for
the caller. Set the tested workaround in the launch environment before
running the target inside the approved compute allocation:

```sh
export OMP_STACKSIZE=16M
```

The [Perlmutter stack guidance](../../doc/development/build-and-test.md#perlmutter-nvidia-cpu-openmp-stack-workaround)
records the tested NVHPC/CPE/LibSci versions, the separate initial-thread
process-stack limit and pending current-candidate checks. `16M` is a tested
workaround value, not a measured minimum or a global default.

The runner checks actual teams of two and four workers with dynamic teams
disabled and no nested execution. Every worker makes repeated batch calls;
logical inputs and reference results do not depend on worker assignment.
Selected alpha BE/BDF and SN160 BE/BDF cases cover full, holed, short,
all-inactive, and tail-only batches, restart hints, self-heating, and weak
neutrino loss. SN160 uses screening and concurrent scalar NSE queries before
and after the burns. Complete compositions, temperatures, Ye, restart steps,
losses, counters, and `max_steps_taken` must equal serial calls to the same
archive. One SN160 BDF case also compares every binary timestep record and
ASCII history. Timings must be finite and nonnegative; speedup is not tested.

Each worker's fatal-failure probe checks its local lane and original zone IDs,
then the process terminates without using failed physical outputs or reusing
the instance. Separate topology probes reject dynamic, nested, and changed-size
teams, check unchanged caller state and cleared diagnostic outputs, restore
application settings, and check successful finalization and reinitialization.
The runner records actual worker owners, commands, direct status, compiler
settings, source hashes, and output hashes under the caller's
`BUILD_DIR/host-batch-runs/`. Differences report affected fields and magnitudes;
no new numerical tolerances are supplied. These are CPU same-source checks;
GPU host-worker concurrency and performance require separate evidence.

The optional `host-batch-openmp-overlap-test` target also checks simultaneous
entry into evolution at two and four workers, without a speedup threshold:

```sh
make -C test/library XNET_CONFIG=../../build/library-batch-omp/xnet-config.mk \
  BUILD_DIR=build-batch-omp host-batch-openmp-overlap-test
```

This focused check reuses the unchanged application caller with alpha BDF
self-heating and no NSE queries or time-series output. A test-only EOS
replacement keeps each worker's first parallel evaluation live until all
workers arrive. The calculation calls the same bundled EOS. A ten-second
watchdog bounds a missing-overlap failure; elapsed time does not establish a
pass. Serial calls outside a team remain valid with `OMP_NUM_THREADS=4`.

The target also compiles a copied API object with a critical region around the
single CPU `full_net` call. Both worker counts must reject that control for
missing overlap, rather than an unrelated failure or process timeout. All six
consumer processes must produce complete physical results equal to the ordinary
serial caller, including the rejected controls. Replacement objects precede
the unchanged archive at link time and write modules in separate test
directories. No production instrumentation or new EOS selection is used.
The runner saves direct statuses, partial timeout/error logs, configuration,
and input/output hashes under `BUILD_DIR/overlap-runs/`. The existing
`host-batch-openmp-test` remains necessary for BE, SN160, screened NSE,
histories, failures, and topology checks. The overlap target requires a CPU
OpenMP dense archive with the bundled Starkiller EOS.

The CPU `host-batch-openmp-test` also runs `worker_storage_consumer` on alpha
and SN160 with capacities 4/16 and one/two/four workers. It inspects production
array shapes, non-zone lower bounds, distinct worker addresses, shared nuclear
tables, dense matrix/RHS/pivot strides and host pointer arrays. Worker canaries,
a short call, idle workers and repeated initialize/finalize lifetimes check
storage isolation and release. This checks CPU ownership, not native device
mapping, allocator/RSS costs or performance.

## MPI library builds

`mpi-test` runs `mpi_consumer`, an application that initializes MPI, calls
XNet on every rank with the SN160 network, and finalizes MPI after
`xnet_finalize`. It requires an `MPI_MODE=ON` archive. To compare with the
`MPI_MODE=OFF` library, build a reference caller against an OFF archive with
the MPI wrapper and pass it as `MPI_REFERENCE`:

```sh
make BUILD_NAME=library-mpi MPI_MODE=ON -j libxnet
make BUILD_NAME=library-serial MPI_MODE=OFF -j libxnet
make -C test/library XNET_CONFIG=../../build/library-serial/xnet-config.mk \
  BUILD_DIR=build-serial MPI_FC=mpifort build-serial/mpi_consumer
make -C test/library XNET_CONFIG=../../build/library-mpi/xnet-config.mk \
  BUILD_DIR=build-mpi MPI_REFERENCE=$PWD/test/library/build-serial/mpi_consumer \
  MPIEXEC_FLAGS=--oversubscribe mpi-test
```

`MPIEXEC` (default `mpirun`), `MPIEXEC_FLAGS` and `MPI_RANKS` (default
`1 2 4`) select the launcher. The consumer moves rank 0 and the other ranks to
separate working directories, so each case controls which ranks can see the
relative `data_dir` and `helm_table.dat`. For each rank count the runner checks:

- shared preprocessed files: every rank initializes, burns two zones, queries
  NSE and finalizes, and its results equal the reference text;
- every rank passing `iprocess=1` with the ASCII inputs and EOS table visible
  only to rank 0: initialization succeeds on every rank and the results equal
  the reference, so no other rank opened or preprocessed a file;
- no network visible to rank 0: every rank returns the same status and
  message, within the runner's 120 s timeout;
- with a GPU archive and more than one rank, the last rank passes an invalid
  `gpu_context%device`: every rank returns `xnet_invalid`, the other ranks
  report `XNet call failed on MPI rank N`, and a following normal
  initialization succeeds on every rank with results equal to the reference.

Each rank also checks that an `MPI_Allreduce` on `MPI_COMM_WORLD` succeeds
after `xnet_finalize`. The reference is the one-rank result from the OFF
caller when `MPI_REFERENCE` is given, otherwise the one-rank preprocessing run.
CPU results must equal the reference text. GPU results are not bitwise
reproducible, so with a GPU archive status records stay exact and the burn and
NSE values use the [GPU consumer limits](#gpu-consumer):
temperature and Ye `rtol=1e-7`, neutrino loss `rtol=1e-6`, mass fractions
`1e-12` absolute plus `rtol=1e-7`; the restart timestep must be finite and
nonnegative and counters are not compared. The runner prints the largest
relative differences it found.
Rank outputs and launcher logs are under `BUILD_DIR/mpi-runs/`. Open MPI needs
`--oversubscribe` when the rank count exceeds the available cores. Under Slurm,
set `MPIEXEC=srun` and give each rank a GPU through `MPIEXEC_FLAGS`, for example
`MPIEXEC_FLAGS='--gpus-per-task=1'`.

## GPU consumer

`gpu_consumer.F90` is an opt-in hardware caller for the CUDA/cuBLAS and
HIP/ROCm dense archives. These checks require a real GPU; successful CPU tests,
preprocessing or compiler checks do not establish a GPU result.
The normal `test` target above remains the serial CPU suite. The
`gpu_consumer` target compiles and links the GPU caller without running it.

For example, with an installed NVHPC/CUDA environment, build from the
repository root:

```sh
make BUILD_NAME=library-gpu PE_ENV=NVHPC EOS=STARKILLER LAPACK_VER=NETLIB \
  MATRIX_SOLVER=dense MPI_MODE=OFF OPENMP_MODE=OFF GPU_MODE=ON \
  GPU_BACKEND=CUDA GPU_LAPACK_VER=CUBLAS OPENACC_MODE=ON OPENMP_OL_MODE=OFF \
  -j libxnet net_setup
make -C test/library XNET_CONFIG=../../build/library-gpu/xnet-config.mk \
  BUILD_DIR=build-gpu gpu_consumer
```

Supply `CUDA_DIR` when the build cannot locate the installed toolkit. For a
HIP/ROCm OpenMP target build, use the facility compiler and numerical
libraries, `GPU_BACKEND=HIP`, `GPU_LAPACK_VER=ROCM`, `OPENACC_MODE=OFF`, and
`OPENMP_OL_MODE=ON`, with the installed `HIPFORT_DIR` and `ROCM_DIR`. These
are build selections, not a claim that every compiler/library combination
works. Consult the current facility instructions for modules and placement.
These GPU recipes use `OPENMP_MODE=OFF`; the CPU worker-stack workaround
above is not a GPU device-stack setting.

The exported `XNET_CPPFLAGS` supplies `xnet_macros.fh`'s include directory and
the archive's actual accelerator definitions. The caller Makefile uses those
flags directly; no separate `GPU_DEFINES` setting is needed. The caller uses
the same compiler, modules and external libraries as the archive.

The input directories must contain the prepared `sunet`, `netwinv`, `nets3`,
`nets4`, and `match_data` files. The serial runner's `Data_alpha` and
`Data_SN160` copies can be reused on the same platform. Alternatively, prepare
fresh copies of those public fixtures with the selected build's `net_setup`:

```sh
xnet_root=$PWD
gpu_run=$(mktemp -d "${TMPDIR:-/tmp}/xnet-library-gpu.XXXXXX")
cp -R test/Data_alpha "$gpu_run/Data_alpha"
cp -R test/Data_SN160 "$gpu_run/Data_SN160"
for network in Data_alpha Data_SN160; do
  (
    cd "$gpu_run/$network"
    printf '%s\n' 'Public GPU embedding-library tests' | \
      "$xnet_root/build/library-gpu/bin/net_setup" > "$gpu_run/net_setup_$network.log" 2>&1
  )
done
ln -s "$xnet_root/tools/starkiller-helmholtz/helm_table.dat" "$gpu_run/helm_table.dat"
```

On a managed facility, run inside an approved compute allocation using its
launcher and GPU placement. The following are the executable arguments for
the five existing network/integrator/heating combinations; they do not
submit a job. The final integer chooses the application device, defaulting
to zero when omitted:

```sh
(
  set -e
  cd "$gpu_run"
  export OMP_NUM_THREADS=1
  export OMP_TARGET_OFFLOAD=MANDATORY
  "$xnet_root/test/library/build-gpu/gpu_consumer" Data_alpha 1 0 0 > alpha-be-heat0.log 2>&1
  "$xnet_root/test/library/build-gpu/gpu_consumer" Data_alpha 1 1 0 > alpha-be-heat1.log 2>&1
  "$xnet_root/test/library/build-gpu/gpu_consumer" Data_alpha 3 0 0 > alpha-bdf-heat0.log 2>&1
  "$xnet_root/test/library/build-gpu/gpu_consumer" Data_SN160 1 1 0 > SN160-be-heat1.log 2>&1
  "$xnet_root/test/library/build-gpu/gpu_consumer" Data_SN160 3 1 0 > SN160-bdf-heat1.log 2>&1
)
```

For an EOS Coulomb check, run both `api_consumer Data_alpha 1 1` and
`gpu_consumer Data_alpha 1 1 0` with `XNET_TEST_ICOULOMB=0` in the environment.
Compare the physical output for lanes 1, 3 and 4 of CPU `first` and GPU
`owned_device_first`. For this check, use the GPU path limits below and record
the maximum differences. Keep a default-on run to check that disabling the
correction changes the self-heating result.

Each process requires a real device region and checks that XNet preserves
the application's selected device. It initializes once with XNet-owned
resources, then again with an application-owned nonblocking stream and BLAS
handle. That second call is partial borrowing: XNet creates the other
selected library handles itself and releases only those it owns.
After borrowed-resource finalization, a vendor GEMM checks that the handle
and stream still work. The OpenACC case also checks the caller's queue
association and that the runtime-owned queue-one stream survives XNet-owned
handle cleanup.
An additional initialization/finalization check supplies only a solver
handle, leaves BLAS creation to XNet, and checks that the supplied solver
still uses the application stream afterward.

For each resource lifetime, the caller runs host-array and mapped-device
burns through first, repeated, short, inactive-hole, and all-inactive batches.
The first owned host-array sequence saves every phase's scientific inputs
and expected outputs. Each later compared call restores those saved inputs,
including the restart hint, on the side consumed by that API mode. Thus all
four owned/borrowed host/device paths compare outputs from identical inputs,
not from independently evolved prior outputs. Host-array restores do not
refresh the deliberately poisoned device mirrors.

A separate five-phase resident-device chain runs in each resource lifetime.
It maps the fixture once and uploads no scientific arrays or restart hints
between burns. Its subsequent calls consume its own device outputs, including
the returned restart hint. These different-history outputs are not compared
with the same-input reference. Their states, counters, steps, timings and
restart values are logged; `CONTINUATION_DELTA` reports the maximum absolute
changes in X, temperature, Ye and restart from each call's consumed inputs.
These changes are observations, not numerical-equivalence checks. The caller
runs 34 successful burns in total: 20 same-input phase calls, ten device-chain
calls, two short-allocation calls and two producer calls described below, plus
four invalid-input calls.

After the three phase sequences in each lifetime, a separate resident call
allocates and maps all nine scientific arrays with one lane while the XNet
workspace capacity remains four. It uses the fixture's first-lane inputs,
including nonzero auxiliary composition and the positive restart hint, then
poisons the host scientific inputs after mapping. Each result compares with
the existing first owned host-array burn under the limits below. The call
checks all returned physical fields, diagnostics and surviving caller mappings.
`GPU_SHORT_ALLOCATION` records the one-lane allocation and four-lane capacity;
the sole lane has zone ID `(101,7,11)`. This covers a genuinely short allocation;
the earlier short phase covers a three-lane section of four-lane allocations.
A passing run does not rule out accesses into physical allocator padding.

The phase sequences retain the inactive-state, short-tail, mask, counter,
accepted-step, status and ownership checks. The unused host or device scientific mirrors
deliberately disagree. After each host-array call, a device region checks
that its mirrors still contain the original poison, returning only a logical
result. Device outputs are read immediately after the API returns without
another stream wait, including in the persistent chains. Timings must be
finite and nonnegative; they are not compared across calls.

Every successful active GPU lane also uses the composition-based Ye check
above, including the resident chains, producer calls and one-lane allocations.
Auxiliary inputs are saved before poisoning the host arrays. The application
outer-batch OpenMP caller retains each batch's auxiliary inputs for the same
check. Inactive and unsubmitted lanes keep their state-preservation checks.

GPU physical-output comparisons allow for floating-point ordering differences
from atomic updates and reductions. Temperature and Ye use `rtol=1e-7` and
`abs(a-b) <= rtol*max(abs(a),abs(b))`; mass fractions use
`abs(a-b) <= 1e-12 + rtol*max(abs(a),abs(b))`. Integrated neutrino loss uses
the same relative formula with `rtol=1e-6`. Returned restart timesteps are
logged and checked for finite nonnegative values, without a cross-run
closeness requirement. Their input values are still identical for compared
calls, and inactive restart values must remain exactly unchanged. Counters
and accepted steps are checked and reported per call without requiring
identical adaptive work across burns. Inactive state, short-batch tails,
required zeros, status and resource ownership assertions remain exact.
These limits compare GPU API paths, not an independent scientific reference.
The CPU suite retains its bitwise comparisons; production controls, existing
references and other tolerances are unchanged.

Each lifetime also requires mapped quiet-NaN and positive-infinity densities
to return the finite-input diagnostic with zero counters, accepted steps, and timing.

Two additional borrowed-resource calls queue four 256-by-256 GEMMs followed
by a GEMM that replaces poisoned device density with the fixture density.
The first call synchronizes the stream before entering the API; the second
enters with the producer work queued and keeps all producer mappings alive
through the burn. Both compare with the normal first burn. No saved-input
restore adds a transfer or wait after producer submission. Submission is
asynchronous, but overlap with API entry depends on device scheduling. A
successful run alone does not demonstrate that removing the entry wait is
detected; record a missing-wait comparison separately when hardware permits it.

Logs contain raw metadata, states, counters, accepted step counts and timings,
plus `GPU_CONSUMER_CHECKS_COMPLETED` on completion. Keep these files outside
the checkout with the command, source revision, compiler/runtime versions,
and direct process status. The checks compare API paths on one backend;
they do not supply an independent scientific reference, CPU/GPU tolerance
policy, performance result, or validation of GPU numerical-failure reporting.
Existing CPU comparisons and failure policy are unchanged.

### Standalone GPU lifecycle probe

With a dense GPU archive built with `MPI_MODE=OFF`, build the separate
`gpu-lifecycle-probe` target using the same `XNET_CONFIG` as the GPU consumer.
CUDA/cuBLAS uses a Linux linker that supports `--wrap` to intercept only the
two batched LU calls in this executable. All uninjected calls reach cuBLAS.

```sh
make -C test/library XNET_CONFIG=../../build/library-gpu/xnet-config.mk \
  BUILD_DIR=build-gpu gpu-lifecycle-probe
python3 -B test/library/run_gpu_lifecycle_checks.py \
  --executable test/library/build-gpu/gpu_lifecycle_probe \
  --work-dir /path/to/new-results --cublas
```

Use Python 3.8 or newer. Supply `--launcher` with the required one-rank GPU
placement flags on a managed facility. Omit `--cublas` for HIP/ROCm.
The mapped control requires real device execution, zero factor and solve
`info`, and a finite relative residual at most `1e-12`, normalized by the
fixture's original right-hand side. The ROCm negative mapping case omits only
the device mapping for the factorization's `info` array.
The cuBLAS cases inject status 13 separately into factorization and solve.
Each fatal case checks direct process status and the diagnostic, and the
cuBLAS call trace confirms failed factorization never reaches the solve.

### Per-call GPU output and application host teams

The GPU consumer accepts optional `itsout` (0 or 2) and a requested host team
size after the existing device argument. Omitting both preserves the original
checks. With `itsout=2`, every successful active burn logs its input and file
sequence and checks that the API closed its binary/ASCII units. The same host,
resident, continued-device, short-allocation and borrowed-resource calls produce
28 separate call sets with 94 binary and 94 ASCII files; inactive and invalid
calls create none. The selected ASCII species are C12, O16 and Ni56.

On an approved compute allocation, run in a new directory with the selected
network and EOS table staged as for the existing GPU checks. Capture the direct
status even on failure, append it to the log, then inspect the complete outputs:

```sh
status=0
/path/to/gpu_consumer Data_SN160 1 1 0 2 > consumer.log 2>&1 || status=$?
printf '\nPROCESS_EXIT_STATUS %s\n' "$status" >> consumer.log
test "$status" -eq 0
python3 /path/to/test/library/check_gpu_output.py --run-dir . --log consumer.log
```

The checker reuses the CPU test's binary/ASCII format readers. It checks the
entire call/lane inventory and zone IDs, the short-allocation markers, all
record shapes and finite timestep vectors, local `0..0.1 s` histories, zero
initial flux, nonzero accepted flux, complete
initial/final compositions and thermodynamics against the same call, returned
penultimate timestep and integrated weak loss, and every ASCII row against its
binary record. It uses the GPU consumer's existing limits for mass fractions,
thermodynamics and weak loss. Separate adaptive GPU histories are not compared
record for record, and this is not an independent scientific reference.

To check application OpenMP around serialized GPU API calls, build a separate
caller directory with the compiler's host OpenMP flag, for example NVIDIA:

```sh
make -C test/library XNET_CONFIG=/path/to/gpu-build/xnet-config.mk \
  BUILD_DIR=/path/to/new-gpu-host-caller GPU_HOST_OPENMP_FLAGS=-mp=multicore gpu_consumer
```

The library still uses `OPENMP_MODE=OFF`. A sixth argument requests actual host
teams, for example `Data_SN160 1 1 0 2 4`. Pass the same requested value to the
checker with `--threads 4`. Each worker must perform integer work in real host
regions before initialization and after the existing immediate GPU-result
checks and finalization; all XNet calls remain outside those regions. Team
checks also confirm that the application maximum-thread setting is unchanged.
An explicitly requested multi-thread case fails when compiled without host
OpenMP. These optional checks do not change the default caller flags or claim
concurrent library entry, application GPU execution or performance.

## Hosted CI

Both hosted GNU workflows reuse their serial build for this suite and build a
separate GNU OPT dense/STARKILLER CPU `OPENMP_MODE=ON` archive for
`host-batch-openmp-test`. Their component job keeps the full OPT suite, then
runs the existing EOS and screening targets with `CMODE=DEBUG` in its separate
mode directory. MPI, device execution, private providers and facility checks
remain outside these jobs. Failure uploads add
only library logs and JSON summaries from the two CI caller directories,
capped at 1 MiB per file and 10 MiB overall, alongside the existing build logs.
