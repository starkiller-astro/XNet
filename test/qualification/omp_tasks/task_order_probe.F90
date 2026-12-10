!***************************************************************************************************
! Ordering probe for the XNet async-queue directive macros in OpenMP offload builds (issue 65).
!
! Each generation follows the pattern used throughout XNet: the host writes a generation-tagged
! input and sends it with an asynchronous update; a producer target loop is delayed by a fixed
! amount of arithmetic and then copies the input into a work array; a consumer target loop, also
! delayed, copies the work array into an output array; and the host joins the queue and reads the
! output. All asynchronous constructs use the production macros on one queue variable.
! Preprocessor variants:
!   (default)        join with a synchronous update that waits on the queue;
!   PROBE_TASKWAIT   join with the standalone queue wait, then a plain update;
!   PROBE_SYNC       no asynchronous clauses at all (reference);
!   PROBE_NO_DEPEND  negative control: the consumer is deferred without a dependence on the queue;
!   PROBE_NO_JOIN    negative control: plain update with no wait on the queue;
!   PROBE_HOST       host arrays with the device clause false (deferred host target tasks), joined
!                    with the standalone queue wait; with PROBE_NO_JOIN, the join is omitted;
!   PROBE_LIFETIME   a routine maps an automatic array and a local mask pointer, runs a delayed
!                    kernel and releases the mapping asynchronously, and returns; the caller then
!                    reuses the stack before it waits on the queue.
!
! Usage: task_order_probe {team|direct} [delay_iterations [generations]]
!   team   runs the generations inside a host parallel region (one thread creates the tasks), so a
!          host-fallback runtime can execute deferred target tasks on other threads;
!   direct creates the tasks outside any host parallel region, as XNet does in GPU builds.
!***************************************************************************************************
#include "xnet_macros.fh"

#if !defined(XNET_OMP_OL)
#error "task_order_probe requires OpenMP target offload macros"
#endif

#if defined(PROBE_SYNC)
#define PROBE_ASYNC
#define PROBE_CONSUMER
#define PROBE_JOIN
#elif defined(PROBE_NO_DEPEND)
#define PROBE_ASYNC        XASYNC(probe_queue)
#define PROBE_CONSUMER     nowait
#define PROBE_JOIN         XWAIT(probe_queue)
#elif defined(PROBE_NO_JOIN) || defined(PROBE_TASKWAIT)
#define PROBE_ASYNC        XASYNC(probe_queue)
#define PROBE_CONSUMER     XASYNC(probe_queue)
#define PROBE_JOIN
#else
#define PROBE_ASYNC        XASYNC(probe_queue)
#define PROBE_CONSUMER     XASYNC(probe_queue)
#define PROBE_JOIN         XWAIT(probe_queue)
#endif

Module task_order_probe_kernels
  Implicit None
  Integer, Parameter :: dp = Kind(1.0d0)
  Integer, Parameter :: n = 4096
  Integer :: probe_queue = 1 ! Queue variable, as gpu_queue in xnet_controls
  Real(dp) :: clobber_sum = 0.0_dp

Contains

  Subroutine run_generations(ngen, delay, input, work, output, sink, stale_generations, bad_elements, &
      & first_stale, enqueue_time, join_time)
    Use omp_lib, Only: omp_get_wtime
    Integer, Intent(in) :: ngen, delay
    Real(dp), Intent(inout) :: input(n), work(n), output(n), sink(n)
    Integer, Intent(out) :: stale_generations, bad_elements, first_stale
    Real(dp), Intent(out) :: enqueue_time, join_time

    Integer :: g, i, k, nbad
    Real(dp) :: x, y, t0, t1, t2

    stale_generations = 0
    bad_elements = 0
    first_stale = 0
    enqueue_time = 0.0_dp
    join_time = 0.0_dp

    Do g = 1, ngen

      ! The host writes the next generation; the previous join finished every read of input.
      input = Real(g,dp)
      t0 = omp_get_wtime()
      !XDIR XUPDATE PROBE_ASYNC &
      !XDIR XDEVICE(input)

      ! Producer: fixed arithmetic delay, then publish the generation in work.
      !XDIR XLOOP_OUTER(1) PROBE_ASYNC &
      !XDIR XPRIVATE(x) &
      !XDIR XPRESENT(input,work,sink)
      Do i = 1, n
        x = 1.0_dp + Real(i,dp)*1.0e-6_dp
        Do k = 1, delay
          x = sqrt(x + 1.0_dp)
        EndDo
        sink(i) = x
        work(i) = input(i)
      EndDo

      ! Consumer: read work first, then the same delay, then store the value read in a distinct
      ! output array. A consumer that starts before the producer finishes reads the old generation.
      !XDIR XLOOP_OUTER(1) PROBE_CONSUMER &
      !XDIR XPRIVATE(x,y) &
      !XDIR XPRESENT(work,output,sink)
      Do i = 1, n
        y = work(i)
        x = 1.0_dp + y*1.0e-6_dp
        Do k = 1, delay
          x = sqrt(x + 1.0_dp)
        EndDo
        sink(i) = sink(i) + x
        output(i) = y
      EndDo
      t1 = omp_get_wtime()

      ! Join and read the result.
#if defined(PROBE_NO_DEPEND)
      ! The control drops only the producer/consumer order. Finish both tasks before observation.
      !$omp taskwait
#elif defined(PROBE_TASKWAIT)
      !XDIR XWAIT_QUEUE(probe_queue)
#endif
      !XDIR XUPDATE PROBE_JOIN &
      !XDIR XHOST(output)
      t2 = omp_get_wtime()
      nbad = Count(output /= Real(g,dp))
      If ( nbad > 0 ) Then
        stale_generations = stale_generations + 1
        bad_elements = bad_elements + nbad
        If ( first_stale == 0 ) first_stale = g
      EndIf
      enqueue_time = enqueue_time + (t1 - t0)
      join_time = join_time + (t2 - t0)

      ! Keep the controls from carrying unfinished work into the next generation.
      !XDIR XWAIT_QUEUE(probe_queue)
    EndDo

    Return
  End Subroutine run_generations

  Subroutine run_host_generations(ngen, delay, input, work, output, sink, stale_generations, &
      & bad_elements, first_stale, enqueue_time, join_time)
    ! The same producer and consumer on host arrays with the device clause false, as in the
    ! xnet_api routines that accept host arrays. OpenMP runs them as deferred host target tasks,
    ! so the host must wait on the queue before it reads output. The loops run on the host, where
    ! the elements are not spread over a device, so the delay per element is divided by n.
    Use omp_lib, Only: omp_get_wtime
    Integer, Intent(in) :: ngen, delay
    Real(dp), Intent(inout) :: input(n), work(n), output(n), sink(n)
    Integer, Intent(out) :: stale_generations, bad_elements, first_stale
    Real(dp), Intent(out) :: enqueue_time, join_time

    Integer :: g, i, k, nbad, host_delay
    Real(dp) :: x, y, t0, t1, t2
    Logical :: use_device

    use_device = .false.
    host_delay = Max(1, delay / n)
    stale_generations = 0
    bad_elements = 0
    first_stale = 0
    enqueue_time = 0.0_dp
    join_time = 0.0_dp

    Do g = 1, ngen
      input = Real(g,dp)
      t0 = omp_get_wtime()

      !XDIR XLOOP_OUTER(1) XIF(use_device) XASYNC(probe_queue) &
      !XDIR XPRIVATE(x) &
      !XDIR XPRESENT(input,work,sink)
      Do i = 1, n
        x = 1.0_dp + Real(i,dp)*1.0e-6_dp
        Do k = 1, host_delay
          x = sqrt(x + 1.0_dp)
        EndDo
        sink(i) = x
        work(i) = input(i)
      EndDo

      !XDIR XLOOP_OUTER(1) XIF(use_device) XASYNC(probe_queue) &
      !XDIR XPRIVATE(x,y) &
      !XDIR XPRESENT(work,output,sink)
      Do i = 1, n
        y = work(i)
        x = 1.0_dp + y*1.0e-6_dp
        Do k = 1, host_delay
          x = sqrt(x + 1.0_dp)
        EndDo
        sink(i) = sink(i) + x
        output(i) = y
      EndDo
      t1 = omp_get_wtime()

#if !defined(PROBE_NO_JOIN)
      !XDIR XWAIT_QUEUE(probe_queue)
#endif
      t2 = omp_get_wtime()
      nbad = Count(output /= Real(g,dp))
      If ( nbad > 0 ) Then
        stale_generations = stale_generations + 1
        bad_elements = bad_elements + nbad
        If ( first_stale == 0 ) first_stale = g
      EndIf
      enqueue_time = enqueue_time + (t1 - t0)
      join_time = join_time + (t2 - t0)

      !XDIR XWAIT_QUEUE(probe_queue)
    EndDo

    Return
  End Subroutine run_host_generations

  Subroutine lifetime_stage(g, m, delay, output, mask_in)
    ! Map an automatic array and a local mask pointer, then finish their queued
    ! kernel and mapping release while both locals are still alive.
    Integer, Intent(in) :: g, m, delay
    Real(dp), Intent(inout) :: output(m)
    Logical, Intent(in), Target :: mask_in(m)

    Real(dp) :: scratch(m)
    Logical, Pointer :: mask(:)
    Integer :: i, k
    Real(dp) :: x

    mask => mask_in
    scratch = Real(g,dp)
    !XDIR XENTER_DATA XASYNC(probe_queue) &
    !XDIR XCOPYIN(scratch,mask)

    !XDIR XLOOP_OUTER(1) XASYNC(probe_queue) &
    !XDIR XPRIVATE(x) &
    !XDIR XPRESENT(scratch,mask,output)
    Do i = 1, m
      x = 1.0_dp + Real(i,dp)*1.0e-6_dp
      Do k = 1, delay
        x = sqrt(x + 1.0_dp)
      EndDo
      If ( mask(i) ) output(i) = scratch(i) + Merge(0.0_dp, 1.0_dp, x > 0.0_dp)
    EndDo

    !XDIR XEXIT_DATA XASYNC(probe_queue) &
    !XDIR XDELETE(scratch,mask)
#ifndef PROBE_NO_JOIN
    !XDIR XWAIT_QUEUE(probe_queue)
#endif
    Return
  End Subroutine lifetime_stage

  Subroutine lifetime_clobber(m, none_active)
    ! Reuse the returned routine's stack with different values and a pointer to an all-false mask.
    Integer, Intent(in) :: m
    Logical, Intent(in), Target :: none_active(m)

    Real(dp) :: scratch(m)
    Logical, Pointer :: mask(:)

    mask => none_active
    scratch = -7.0_dp
    clobber_sum = clobber_sum + Sum(scratch) + Count(mask)
    Return
  End Subroutine lifetime_clobber

  Subroutine run_lifetime_generations(ngen, delay, output, stale_generations, bad_elements, &
      & first_stale, enqueue_time, join_time)
    Use omp_lib, Only: omp_get_wtime
    Integer, Intent(in) :: ngen, delay
    Real(dp), Intent(inout) :: output(n)
    Integer, Intent(out) :: stale_generations, bad_elements, first_stale
    Real(dp), Intent(out) :: enqueue_time, join_time

    Logical, Target :: all_active(n), none_active(n)
    Integer :: g, nbad
    Real(dp) :: t0, t1, t2

    all_active = .true.
    none_active = .false.
    stale_generations = 0
    bad_elements = 0
    first_stale = 0
    enqueue_time = 0.0_dp
    join_time = 0.0_dp

    Do g = 1, ngen
      t0 = omp_get_wtime()
      Call lifetime_stage(g, n, delay, output, all_active)
      Call lifetime_clobber(n, none_active)
      t1 = omp_get_wtime()
      !XDIR XWAIT_QUEUE(probe_queue)
      !XDIR XUPDATE &
      !XDIR XHOST(output)
      t2 = omp_get_wtime()
      nbad = Count(output /= Real(g,dp))
      If ( nbad > 0 ) Then
        stale_generations = stale_generations + 1
        bad_elements = bad_elements + nbad
        If ( first_stale == 0 ) first_stale = g
      EndIf
      enqueue_time = enqueue_time + (t1 - t0)
      join_time = join_time + (t2 - t0)
    EndDo

    Return
  End Subroutine run_lifetime_generations

End Module task_order_probe_kernels

Program task_order_probe
  Use, Intrinsic :: iso_fortran_env, Only: output_unit
  Use omp_lib, Only: omp_get_num_threads, omp_get_num_devices, omp_get_default_device, &
    & omp_is_initial_device
  Use task_order_probe_kernels, Only: dp, n, run_generations, run_host_generations, &
    & run_lifetime_generations, clobber_sum
  Implicit None

#if defined(PROBE_SYNC)
  Character(*), Parameter :: form = 'sync'
#elif defined(PROBE_HOST)
  Character(*), Parameter :: form = 'host'
#elif defined(PROBE_LIFETIME)
  Character(*), Parameter :: form = 'lifetime'
#elif defined(PROBE_TASKWAIT)
  Character(*), Parameter :: form = 'queue_taskwait'
#else
  Character(*), Parameter :: form = 'queue'
#endif
#if defined(PROBE_NO_DEPEND)
  Character(*), Parameter :: control = 'no_depend'
#elif defined(PROBE_NO_JOIN)
  Character(*), Parameter :: control = 'no_join'
#else
  Character(*), Parameter :: control = 'none'
#endif
  Character(len=16) :: mode, argument
  Integer :: delay, ngen, stale_generations, bad_elements, first_stale, istat, host_threads
  Real(dp) :: input(n), work(n), output(n), sink(n)
  Real(dp) :: enqueue_time, join_time
  Logical :: offloaded

  mode = 'direct'
  delay = 20000
  ngen = 20
  If ( command_argument_count() >= 1 ) Call get_command_argument(1, mode)
  If ( command_argument_count() >= 2 ) Then
    Call get_command_argument(2, argument)
    Read(argument,*,iostat=istat) delay
    If ( istat /= 0 ) Stop 2
  EndIf
  If ( command_argument_count() >= 3 ) Then
    Call get_command_argument(3, argument)
    Read(argument,*,iostat=istat) ngen
    If ( istat /= 0 ) Stop 2
  EndIf
  If ( mode /= 'team' .and. mode /= 'direct' ) Stop 2
  If ( delay < 1 .or. ngen < 1 ) Stop 2

  offloaded = .false.
  !$omp target map(from:offloaded)
  offloaded = .not. omp_is_initial_device()
  !$omp end target

  input = 0.0_dp
  work = 0.0_dp
  output = -1.0_dp
  sink = 0.0_dp
  !XDIR XENTER_DATA &
  !XDIR XCOPYIN(input,work,output,sink)

  host_threads = 1
  If ( mode == 'team' ) Then
    !$omp parallel default(shared)
    !$omp single
    host_threads = omp_get_num_threads()
    Call run_form
    !$omp end single
    !$omp end parallel
  Else
    Call run_form
  EndIf

  !XDIR XUPDATE &
  !XDIR XHOST(sink)
  !XDIR XEXIT_DATA &
  !XDIR XDELETE(input,work,output,sink)

  Write(output_unit,"(a,2(1x,a))") 'XNET_TASK_PROBE form_control', form, control
  Write(output_unit,"(a,1x,a)") 'XNET_TASK_PROBE mode', Trim(mode)
  Write(output_unit,"(a,1x,i0)") 'XNET_TASK_PROBE host_threads', host_threads
  Write(output_unit,"(a,1x,i0)") 'XNET_TASK_PROBE num_devices', omp_get_num_devices()
  Write(output_unit,"(a,1x,i0)") 'XNET_TASK_PROBE default_device', omp_get_default_device()
  Write(output_unit,"(a,1x,l1)") 'XNET_TASK_PROBE offloaded', offloaded
  Write(output_unit,"(a,2(1x,i0))") 'XNET_TASK_PROBE delay_generations', delay, ngen
  Write(output_unit,"(a,2(1x,es12.5))") 'XNET_TASK_PROBE sink_clobber_sums', Sum(sink), clobber_sum
  Write(output_unit,"(a,2(1x,es12.5))") 'XNET_TASK_PROBE enqueue_join_seconds', enqueue_time, join_time
  Write(output_unit,"(a,3(1x,i0))") 'XNET_TASK_PROBE stale_generations_elements_first', &
    & stale_generations, bad_elements, first_stale
  If ( stale_generations == 0 ) Then
    Write(output_unit,"(a)") 'XNET_TASK_PROBE ordered PASS'
  Else
    Write(output_unit,"(a)") 'XNET_TASK_PROBE ordered FAIL'
    Stop 1
  EndIf

Contains

  Subroutine run_form
#if defined(PROBE_HOST)
    Call run_host_generations(ngen, delay, input, work, output, sink, stale_generations, &
      & bad_elements, first_stale, enqueue_time, join_time)
#elif defined(PROBE_LIFETIME)
    Call run_lifetime_generations(ngen, delay, output, stale_generations, bad_elements, &
      & first_stale, enqueue_time, join_time)
#else
    Call run_generations(ngen, delay, input, work, output, sink, stale_generations, bad_elements, &
      & first_stale, enqueue_time, join_time)
#endif
  End Subroutine run_form

End Program task_order_probe
