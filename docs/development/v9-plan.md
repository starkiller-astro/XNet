# XNet v9 development record

The maintainer accepted development `40c45556` as v9 on November 30, 2026.
The selected interface, application, measurement and audit work is complete;
the [final validation record](https://github.com/jaharris87/XNet/issues/132#issuecomment-7284252984)
preserves the checked sources, configurations and limits. Upstream integration
and release publication remain under [#126](https://github.com/jaharris87/XNet/issues/126).
The sequence below records the development work and its original measurement
sources; it is not a new test or measurement campaign.

XNet v9 should make the reaction network easier to use both as a standalone
program and from CHIMERA and Flash-X. The application-facing work should let
callers initialize the network once, submit repeated burns, obtain results,
and release XNet resources without reproducing the standalone driver or
manipulating solver workspace.

Preserve numerical behavior and CPU/GPU execution while doing this work.
Measure performance before and after the interface changes. No particular
speedup is required for the release. The finish line is a named candidate with
the required functionality checked, selected measurements reported, and
support, migration and remaining-defect notes ready for maintainer review.
No source freeze is assumed.

[Issue #126](https://github.com/jaharris87/XNet/issues/126) coordinates the
release. This page explains the sequence; the component issues record their
implementation requirements, results, and maintainer decisions.

## Release milestones

The starting CPU/GPU measurements use source and inputs from
`3825c705b26f11ea67f43d6098452a3d53379dfb`. Later development does not change
that comparison source. See [#126](https://github.com/jaharris87/XNet/issues/126)
for current implementation status.

| Work | Public implementation and records | Completed result / retained scope |
| --- | --- | --- |
| [#128: configuration](https://github.com/jaharris87/XNet/issues/128) | Merged controls, programmatic configuration and standalone namelists | Preserve configuration and input migration behavior |
| [#127](https://github.com/jaharris87/XNet/issues/127) / [#131 stage A](https://github.com/jaharris87/XNet/issues/131): starting measurements | Complete and accepted on both facilities; source and results below | Reuse these records; do not repeat stage A |
| [#129: application interface](https://github.com/jaharris87/XNet/issues/129) | Library/API, CPU batch calls, GPU resources, shared lifecycle and worker storage [#204](https://github.com/jaharris87/XNet/pull/204) are merged, together with the selected-stop correction [#209](https://github.com/jaharris87/XNet/pull/209) | Complete; retain the [component checks and numerical dispositions](https://github.com/jaharris87/XNet/pull/204#issuecomment-7017135890) |
| [#130: CHIMERA and Flash-X](https://github.com/jaharris87/XNet/issues/130) | Published comparisons and their source/configuration limits are recorded in the issue | Selected CPU and actual NVIDIA/OpenACC application cases with native EOS are complete and accepted; retain their energy-policy and resource-ownership limits |
| [#171](https://github.com/jaharris87/XNet/issues/171) / [#181](https://github.com/jaharris87/XNet/issues/181): numerical corrections | Screening #175 and accepted-composition Ye #182 are merged | Preserve their recorded numerical decisions and check affected behavior in the candidate |
| [#131 stage B](https://github.com/jaharris87/XNet/issues/131): application measurements | Six application workloads with one/two/four CPU workers | Complete and accepted; published tables retain repetitions, timer windows and numerical comparisons |
| [#132: candidate and release](https://github.com/jaharris87/XNet/issues/132) | Combined source, both facilities, documentation and audit follow-ups checked | Complete; maintainer accepted v9, with publication tracked in #126 |

The CPU results are in the
[#127 measurement summary](https://github.com/jaharris87/XNet/issues/127#issuecomment-6371001835).
They are combined with the completed network-size GPU measurements in
[#131's stage A summary](https://github.com/jaharris87/XNet/issues/131#issuecomment-6420424524),
which passed [independent review](https://github.com/jaharris87/XNet/issues/131#issuecomment-6420561047).
The earlier #149/#152 smoke tests remain separate execution checks, not the
source of those GPU timings. No additional stage A collection is planned.
The completed work follows four milestones in [#132](https://github.com/jaharris87/XNet/issues/132):
component handoff, application checks, stage B measurements and the candidate.
Complete applicable checks once and reuse them when the relevant source and
configuration are unchanged; a merge-commit hash alone does not require a
whole new collection.

## 1. Completed standalone CPU/GPU starting measurements

The maintainer accepted #127's reduced CPU collection and MA48 deferral and
authorized closure on 2026-10-23. The matched GPU collection is also complete
as stage A of #131; the resulting-code and application measurements are
the completed stage B collection. Keep both starting collections rather than
repeating them as additional smoke tests.

All selected CPU/GPU runs use source and inputs from development commit
`3825c705b26f11ea67f43d6098452a3d53379dfb` on both facilities, the
[maintainer-selected comparison source](https://github.com/jaharris87/XNet/issues/127#issuecomment-5938328100).
The older `86e867c2a64267a674ce4fbf6a3064af39e2f4e0` source is not the
source of these measurements. Its Perlmutter GPU failure and the separately
labeled adjusted-source success remain documented in #152/#155.

The completed cases are alpha, CCSN52, SN160 and ECSN350: 1024 zones,
T9=1.7, density 1.0e8 g cm^-3, equal C12/O16 mass fractions, Ye=0.5, weak
reactions and screening enabled, self-heating off, and a 10-second interval.
This is an early-burn test, not equilibrium or a coupled timestep.

CPU cases use batch size 1. GPU cases use one rank and one device, batch
size 16, with Frontier HIP/ROCm/OpenMP offload or Perlmutter CUDA/OpenACC.
Each has five measured processes after warm-up. Perlmutter ECSN350's five
measurements span two allocations, each with its own recorded warm-up.
The result does not establish an optimal batch size or isolate compiler,
directive or hardware effects.

The linked results include raw wall repetitions, Setup/Total/TimeStep and
available component timers, counters, numerical comparisons, compilers,
build settings, commands, CPU affinity and device visibility. All selected
processes and all 1024 zones passed the existing numerical comparisons.
Each process initializes XNet afresh; its burn timers do not measure an
already-initialized application call. Timers are nested, not additive.

MA48 was not configured for this CPU collection. A licensed-source location
was not established on either facility; this does not establish facility-wide
absence. Sparse measurement remains deferred by the maintainer. Never
redistribute HSL source.

The [compact CPU/GPU tables and raw repetitions](https://github.com/jaharris87/XNet/issues/131#issuecomment-6420424524)
and [review](https://github.com/jaharris87/XNet/issues/131#issuecomment-6420561047)
are the stage A record. Large operational files stay external. Further GPU
batch-size, ranks/GPU, OpenMP and self-heating sweeps are chosen for concrete
stage B questions, not required to finish these starting measurements.

## 2. Implement the application interface from real calls

#129 owns the XNet procedures, types, and conventional Make library target.
#130 owns the application adapters and representative integration checks.
Inspect both consumers before fixing the shared interface. The maintainer
selected CHIMERA to drive the first implementation, followed by Flash-X.

Start with the existing validated configuration and trace what the caller
needs at initialization, for each burn, and at finalization. Keep species
mapping, application layouts, and energy policy in the application adapter.
Use ordinary Fortran procedures and the existing compile-time provider
practices. Keep one XNet instance and document concurrency restrictions.

The dense serial CPU implementation follows the maintainer-approved
[initialize/burn/finalize direction](https://github.com/jaharris87/XNet/issues/129#issuecomment-6372794913):
constant-condition batches, temperature in K, XNet-order mass fractions,
active lanes, auxiliary composition, and the existing penultimate-timestep
meaning. Use CHIMERA table EOS for the first application integration; tests
with the standalone EOS do not establish that integration. The maintainer
[clarified the failure policy](https://github.com/jaharris87/XNet/issues/129#issuecomment-6374869197):
exhaustion after XNet's internal adaptive retries is fatal. The embedded API
must report it so the host can perform its own shutdown; standalone XNet keeps
its existing termination behavior. Application retry, rollback and
successful-lane continuation are not required. Fallback to surrogate or
alternative integration methods is possible later work, not part of this
implementation. Keep the first slice's existing fatal paths documented.
MPI/OpenMP and caller-owned GPU validation remain required before claiming
those modes.

Review detailed signatures and MPI/EOS/GPU ownership in the implementation.
Bring consequential changes to these decisions back to the maintainer;
private helper routines do not each need approval.

The merged CPU implementation builds a driver-free library, exercises
repeated burns through its public procedures, preserves reusable setup, and
compares results with the direct numerical path. Its build and calls are
documented in [Fortran library API](../library-api.md). The optional timestep result
used by Flash-X is merged in #162. CPU cases from both applications have run
through the API and passed independent review, within the limits below.
Continue standalone tests and focused independently reviewed PRs; an external
test caller does not replace required application checks.

[PR #164](https://github.com/jaharris87/XNet/pull/164) is merged. It adds GPU
resources and preserves the application-side CPU batch loop used by CHIMERA
and Flash-X. CPU `OPENMP_MODE=ON` lets each worker in a fixed, nonnested team
call XNet for its own batch bank; initialization and finalization remain
outside the team. External EOS routines must support concurrent evaluation.
GPU library builds use `OPENMP_MODE=OFF` and serialize
XNet calls; the application may use OpenMP elsewhere. The library uses dense
solves, one instance and library MPI off.

The GPU implementation uses one shared initializer/finalizer, vendor resources
with independent ownership and partial borrowing, and optional
`data_on_device` on the burn procedure. Merged
[#180](https://github.com/jaharris87/XNet/pull/180) makes the API/GPU lifecycle
easier to read, and merged [#188](https://github.com/jaharris87/XNet/pull/188)
does the same for the driver, controls and I/O. Selected native CPU/GPU library
checks pass at their recorded sources, including
[CCE CPU execution at `5f87e4f3`](https://github.com/jaharris87/XNet/pull/164#issuecomment-6662814762)
and [#180's HIP/OpenMP-target and CUDA/OpenACC checks at `4a455a2e`](https://github.com/jaharris87/XNet/pull/180#issuecomment-6748899829).
Compiler warnings remain open. Successful library tests and application links
do not establish application GPU execution, performance or release readiness.

The [screening correction #175](https://github.com/jaharris87/XNet/pull/175)
and [accepted-composition Ye correction #182](https://github.com/jaharris87/XNet/pull/182)
are merged. Their numerical comparisons and maintainer decisions remain tied
to the sources identified in those PRs. Further source changes are checked for
the behavior they affect; a prior comparison is not a new tolerance or a
release decision.

The selected-stop correction in [#209](https://github.com/jaharris87/XNet/pull/209)
preserves a chosen integration endpoint rather than reconstructing it from a
rounded subtraction and addition. Its endpoint, retry and numerical checks
belong to [#208](https://github.com/jaharris87/XNet/issues/208)/#209. The broader
energy-rate output question remains separate under
[#62](https://github.com/jaharris87/XNet/issues/62).

The [#190](https://github.com/jaharris87/XNet/pull/190) compile workaround for the
[NVIDIA CPU threaded-caller issue #183](https://github.com/jaharris87/XNet/issues/183)
and [#195](https://github.com/jaharris87/XNet/pull/195) caller-output flush are
merged. The latter's [native suite](https://github.com/jaharris87/XNet/pull/195#issuecomment-6786074563)
completed all 28 commands with `OMP_STACKSIZE=16M`. The maintainer
[selected that tested workaround for Perlmutter CPU OpenMP runs](https://github.com/jaharris87/XNet/issues/192#issuecomment-6805620878)
without requiring full crash root-cause proof before v9.0. The
[run guidance](build-and-test.md#perlmutter-nvidia-cpu-openmp-stack-workaround)
records its tested NVIDIA/LibSci configuration and separate process-stack
limit; `16M` is not a measured minimum or project-wide default.
Source-specific current-candidate checks are recorded in
[#204](https://github.com/jaharris87/XNet/pull/204); use those records for the
checked configurations rather than inferring coverage from this workaround.
The original timeout/LibSci fault, IEEE warnings and large affinity report
remain under [#192](https://github.com/jaharris87/XNet/issues/192);
GPU-library success does not cover the CPU caller or explain those failures.

The lifecycle and storage implementation has separate scopes. [#184](https://github.com/jaharris87/XNet/issues/184)
is implemented by merged [#191](https://github.com/jaharris87/XNet/pull/191):
common standalone/API initialization and cleanup stay in their existing
modules, including provider-specific Jacobian finalization. Its checks retain
the source and configuration limits stated in the PR. Real concurrent oneMKL
PARDISO exposed a separate failure under
[#193](https://github.com/jaharris87/XNet/issues/193). A
[hardware watchpoint](https://github.com/jaharris87/XNet/issues/193#issuecomment-6799611340)
identifies oneMKL writing a shared CSR row pointer in one observed call;
[PR #196](https://github.com/jaharris87/XNet/pull/196) gives each worker private
solver indices. Its [native checks and independent result reviews](https://github.com/jaharris87/XNet/pull/196#issuecomment-6801417552)
pass for GNU11.4/oneMKL2026.1 GNU LP64 with the sequential oneMKL layer,
including one/two/four-worker component checks and standalone BE/BDF histories.
These results do not expand support to other configurations.
The application library remains dense-only.
Standalone trajectories keep their interpolation
and integrator history rather than becoming repeated constant-condition burns.
Important v9 worker/zone-storage work in [#185](https://github.com/jaharris87/XNet/issues/185)
follows the lifecycle work. The maintainer
[selected per-worker plain allocations with conditional OpenMP THREADPRIVATE ownership](https://github.com/jaharris87/XNet/issues/185#issuecomment-6781708708);
the implementation and its source-specific compiler/runtime comparisons are
in [#204](https://github.com/jaharris87/XNet/pull/204). The completed component
checks and numerical dispositions are preserved in its handoff.
[#186](https://github.com/jaharris87/XNet/issues/186) requests arbitrary
species-order preparation and fill-in assessment. The maintainer
[deferred it until after v9.0](https://github.com/jaharris87/XNet/issues/186#issuecomment-6800308199);
it is not a v9.0 release requirement. It has no implementation candidate or
default-order change. Use #126 and the component
records for changing status and source-specific checks.

## 3. Validate both consumers and measure repeated use

[#130](https://github.com/jaharris87/XNet/issues/130) records the published
CHIMERA and Flash-X comparisons, source versions and maintainer decisions.
Use those records for current application status rather than treating a
historical result as a check of later code. The selected CPU workloads use
17/160/350 species and one/two/four workers. CHIMERA retains its supplied
inputs and native SFHo tabulated EOS; its deprecated non-tabular EOS mode is
outside this v9 integration. Flash-X retains its native thermodynamics and
uses public XNet ECSN350 for the selected 350-species case.

Actual application GPU execution was required and completed for the selected
NVIDIA/OpenACC integration; public HIP library checks do not establish HIP execution
of either private application. Compile/link success alone does not establish
application GPU completion.

The checks and their limits are recorded in #130 for species ordering, units,
normalization, masks and partial batches, prior timesteps, counters,
self-heating, neutrino losses and application energy responsibilities.
Check repeated initialization/use/
finalization and ownership. Test each GPU integration mode actually claimed;
standalone GPU success does not establish caller-owned GPU support. Multiple
host MPI ranks using a serial library do not establish MPI-enabled embedding.
Use #130's recorded results to distinguish checked restart, MPI, CPU worker
and GPU configurations from the modes still requiring validation. Decide
support and any named exceptions with the maintainer.

Both private CHIMERA facility failures remain unresolved and separate:
Frontier's CPU FFN interpolation failure and Perlmutter's CPU MPI/GTL startup
failure. Neither reached application GPU execution. The public FFN repair
does not establish the private failure's cause; Perlmutter's CPU launch
correction remains untested. See the
[application failure record](https://github.com/jaharris87/XNet/issues/130#issuecomment-6514006239)
and #130's current status. Public standalone/library success does not diagnose
either failure. New facility runs require approval of a concrete resource
request; earlier allocation approvals are consumed.

If access to an application or its workload is unavailable, report the
specific limitation and ask the maintainer how it affects release scope.
Do not invent a representative workload or waive a required consumer.

Stage B of #131 owns performance of the resulting implementation: reuse #127
and stage A inputs for before/after standalone comparisons, and measure
repeated calls from reviewed consumer samples. The maintainer selected six
workloads: CHIMERA and Flash-X Cellular, each with 17/160/350 species, starting
with one/two/four CPU workers. CHIMERA keeps its supplied inputs; Flash-X 350
uses public XNet ECSN350. Track collections and their numerical dispositions
in #131. Settle the relevant lifecycle/storage behavior and check the selected
source before interpreting its timings. Deferred #186 does not change the
selected workloads or their species ordering. Keep the completed starting
measurements and use the existing runner rather than restarting the abandoned
benchmark framework.

Separate one-time setup, per-call work, and batch evolution. Choose additional
OpenMP, GPU batch, ranks/GPU, MA48, and self-heating points to answer concrete
questions. The full documented matrix is not a Cartesian
product or an automatic requirement to run every configuration.

The merged `timing%evolve` field measures the interval inside `full_net`.
Time around `xnet_burn_batch` in the application for full-call cost, and record
one-time setup separately. Summed component durations from concurrent workers
are not workload elapsed time. The maintainer selects the stage B measurement
scope in #131; correctness-run durations are not substitutes for those
measurements.

The maintainer [approved five no-change dispositions for v9.0](https://github.com/jaharris87/XNet/issues/131#issuecomment-6692997969):
retain synchronous OpenMP offload, pivoted ROCm solves and dense GPU solving;
defer GPU sparse implementation and fTimer adoption, with follow-up patches
after v9.0. #65 remains open. Deferred work is not a prerequisite for the first
stage B timing series, and the decision supplies no performance result or
release acceptance.

Use measurements to decide whether a later optimization is worthwhile. A
proposed optimization, extra timing package, or provider layer needs a
demonstrated need. Keep unrelated investigations, including #138's late-time C/O question
and #139's optional HDF5 input support, separate unless the maintainer makes
one necessary for a real consumer.

## 4. Verify and document the release

#132 checks the assembled release candidate: component and numerical
regressions, applicable MPI/OpenMP behavior, configuration migration,
library/interface behavior, both integrations, and supported Frontier and
Perlmutter accelerator configurations. State unsupported combinations and
accepted limitations. Older successful runs do not automatically cover code
changed afterward. Bind the release checks to the assembled candidate,
executables, inputs and environments on both facilities, or obtain a named
maintainer-approved exception. Performance measurements do not replace these
correctness checks.

The final merged source and completed checks on both facilities are recorded
in [#132's handoff](https://github.com/jaharris87/XNet/issues/132#issuecomment-7284252984).
It preserves compiler warnings, historical failures and source-specific
comparison decisions. The maintainer accepted that source as v9; release
packaging does not relabel earlier application or performance runs.

The product documentation should explain how to build and run standalone
XNet, migrate inputs, link the library, call the public procedures, interpret
status/results, and respect ownership and platform limits. Keep measured
results and reproduction commands available alongside those claims.

The maintainer approves scientific/numerical policy, public interface and
support decisions, PR merges, and the final release. Use fresh-context review
as described in [the review playbook](review-playbook.md). Keep the release
plan in #126 and update it when a milestone completes or a decision changes;
avoid creating another hierarchy of planning issues.
