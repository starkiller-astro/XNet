# OpenMP async-queue ordering checks

These checks support the OpenMP-offload form of XNet's async-queue directives
([issue 65](https://github.com/jaharris87/XNet/issues/65)). They are not part of
the ordinary regression list and do not establish performance.

## What the code does

XNet's offload directives are written for one OpenACC async queue per host
thread, `gpu_queue`. In an OpenMP-offload build the same macros in
`source/xnet_macros.fh` become OpenMP target tasks that all use `gpu_queue` as
their dependence locator:

| Source macro | OpenACC | OpenMP offload |
| --- | --- | --- |
| `XASYNC(gpu_queue)` on a loop, update, enter data or exit data | `async(gpu_queue)` | `nowait depend(inout:gpu_queue)` |
| `XWAIT(gpu_queue)` on an update | `wait(gpu_queue)` | `depend(inout:gpu_queue)` (the update waits, then runs synchronously) |
| `!XDIR XWAIT_QUEUE(gpu_queue)` | `!$acc wait(gpu_queue)` | `!$omp taskwait depend(inout:gpu_queue)` |

Each OpenMP task therefore starts after the previous task on the queue, as on
an OpenACC queue. A target construct without `depend` would not wait for
earlier `nowait` tasks, so every target construct carries the dependence.
The standalone join waits for earlier sibling tasks on the same locator.
It leaves unrelated application tasks outside the queue dependence.

Vendor libraries run on XNet's own stream, which OpenMP tasks do not order.
With the HIP/ROCm backend, `source/xnet_linalg.F90` joins the OpenMP queue
before each hipBLAS or rocSOLVER call (in the wrappers, before the device
presence test) and the existing `stream_sync` after it. The batched LU
factorization leaves the stream unsynchronized; its factors are read only by
the batched solve on the same stream, which synchronizes, or after the
`idiag >= 6` synchronization in `jacobian_decomp`. OpenMP offload with the
cuBLAS or MAGMA backend configures but is untested: four of its wrappers have
no `taskwait`, and its batched paths have no `stream_sync`. (OpenACC builds put
the library on the queue's stream instead.) The OpenMP `interop` construct and
task `detach` were evaluated for this boundary on Frontier with CCE 21.0.4 (see
issue 65): `interop` returned the HIP default stream and gave no measured
benefit, and `detach` failed with one host thread.

`omp_target_is_present` and `omp_get_mapped_ptr` see an asynchronous enter data
only after its task has run, so `jacobian_initialize` waits before `dev_ptr`
and the wrappers wait before `device_is_present`.

In `xnet_api.F90`, loops with `XIF(on_device)` run on the host when the caller
passes host arrays. In OpenMP they are then deferred host target tasks, so the
routine waits on the queue in both cases before the host reads their results.
Every public `xnet_*` routine returns with XNet's target tasks complete.

Internal helpers that map automatic arrays or local pointer descriptors join
the queue after the release and before returning. For example, the two
`cross_sect` loops retain their task dependence, and the later join keeps
`t09`, `dt09`, `ene` and the local mask descriptor in scope through release.
The extra joins are specific to OpenMP offload.

## Commands

The runner preprocesses with the production C-preprocessor flags and builds a
small stand-alone probe. The directive inspection alone runs anywhere:

```bash
python3 test/qualification/omp_tasks/run_task_order_checks.py \
    --work-dir /tmp/xnet-task-order --skip-probe
```

Without `--skip-probe` the default compiler is `gfortran`, whose
OpenMP-offload ordering fails (see below), so the probe forms fail locally.
On an OpenMP-offload system, pass the build's compiler and offload flags, the
Cray preprocessing filter if the production build uses it, and a launcher.
For example, inside a Frontier allocation with the XNet CCE environment loaded:

```bash
python3 test/qualification/omp_tasks/run_task_order_checks.py \
    --work-dir "$RUN_DIR/task-order" --fc ftn --fflags "-O2 -fopenmp" \
    --cray-filter --launcher "srun -N1 -n1 -c7 --gpus-per-task=1 --gpu-bind=closest -t 3" \
    --threads 4 --delay 2000000 --generations 20 --require-offload
```

`--threads` sets `OMP_NUM_THREADS` for the probe runs and the runner checks the actual team size.
`--require-offload` enables `OMP_TARGET_OFFLOAD=MANDATORY` and checks the device observation. Choose `--delay` so each
probe loop takes clearly longer than a kernel launch on the device; the output
reports enqueue and join times summed over generations.

## What each check shows

**Directive inspection.** Every `source/*.F90` file is preprocessed for OpenMP
offload and for OpenACC with the same ROCm library backend (other backends are
not inspected). In the OpenMP output:

- every target construct must carry `depend(inout:gpu_queue)`;
- the `nowait` constructs must match the OpenACC `async(gpu_queue)` clauses one
  for one, the synchronous target updates must match the OpenACC updates with
  `wait(gpu_queue)`, and the taskwaits must match the OpenACC standalone waits
  plus the taskwaits written directly in the source;
- a scan of each routine, following `If`/`Else`/`Select Case` branches, loops
  and calls into routines in any source file, must find a `taskwait` (or a
  synchronous dependent target construct) on every path before each hipBLAS,
  rocBLAS or rocSOLVER call in `xnet_linalg.F90`, with no `nowait` construct in
  between; the unbatched `LUDecomp_GPU`, `LUBksub_GPU` and `LinearSolve_GPU`
  are exempt because their callers in `xnet_linalg.F90` wait first;
- the same scan must find `Call stream_sync` after each such library call
  before any later target construct (the batched LU factorization is exempt, as
  described above);
- every routine in `xnet_api.F90` must have waited for the target tasks it or
  its callees started before each `Return` and its end.

The OpenACC output must contain no OpenMP task clauses. The scratch controls
remove queue dependencies and waits, move waits behind branches or mapped
deallocations, and remove library stream synchronization. Separate checks
require the joins around the Jacobian mapping lookup, LU diagnostic transfer,
warning reduction, cross-section scratch release and two named deallocations.

The inspection checks source directives and the listed mutations. The
call scan does not model every stream join, including the post-call joins
in `LUDecomp`, `LUBksub` and `MatrixMatrixAdd`. Other limits include
unlisted host reads, mapped object lifetimes and vendor calls outside
`xnet_linalg.F90`. The compiler and runtime probes supply separate evidence.

**Runtime probe.** `task_order_probe.F90` uses the production macros. Each
generation writes a new tag into the input, runs a producer loop that delays
before writing each element and a consumer loop that reads each element before
its delay, joins, reads the output and reuses the arrays. A consumer that
starts early therefore reads the previous generation. `team` mode creates the
tasks inside a host parallel region so a host-fallback runtime can run them on
other threads; `direct` mode creates them outside any parallel region, as XNet
does in GPU builds.

| Form | What runs | Join | Role |
| --- | --- | --- | --- |
| `sync` | device loops, synchronous | none needed | reference |
| `queue` | device loops, `nowait depend(inout:q)` | update with `depend(inout:q)` | production |
| `queue_taskwait` | device loops, `nowait depend(inout:q)` | `taskwait`, then plain update | production |
| `queue_no_depend` | consumer `nowait` only | join both tasks before reading the result | negative control |
| `queue_no_join` | device loops, `nowait depend(inout:q)` | plain update | negative control |
| `host` | host arrays, device clause false, `nowait depend(inout:q)`; per-element delay divided by the 4096 elements | `taskwait` | production (`xnet_api` host path) |
| `host_no_join` | as `host` | none | negative control |
| `lifetime` | map an automatic array and a local mask pointer, run a delayed kernel, release mappings, then reuse the scope in a new call | queue join in the routine before return, then update in the caller | production |
| `lifetime_no_join` | as `lifetime` | only the caller's join | negative control |

Every production form must return the new generation everywhere with exit status zero. The runner checks positive work, result identity and stale counters. A negative
control counts only if its production form passed in the same mode; one that
still returns the correct generation was not detected on that compiler,
runtime and device, and the runner reports it as inconclusive.

## Compilers checked

GNU Fortran 16.2.0 (Homebrew, macOS arm64, host fallback) drops `depend`
clauses from combined constructs that begin with `target` (`target teams`,
`target teams distribute`, `target teams distribute parallel do simd`,
`target parallel do`); `-fdump-tree-original` shows a bare `target nowait`.
A standalone `target nowait depend(...)` keeps the clause. GNU Fortran
16.2.0 must be avoided for XNet OpenMP offload. The stock Make offload flag
is supplied for Cray Fortran. Make also accepts other compiler selections and
user-supplied flags, which do not establish compatibility.

The earlier Cray Fortran 21.0.4 / ROCm 7.0.2 Frontier run detected a missing
consumer dependence. The plain update in `queue_no_join` completed after the
consumer. In `host_no_join` the host tasks completed during enqueue. These
missing-join controls were inconclusive. The earlier lifetime result did not
show that work was still pending when the routine returned. The current
production lifetime form joins within the scope, and a separate control omits
that join.
