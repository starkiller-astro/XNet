!***************************************************************************************************
! xnet_evolve.F90
! Shared evolution initialization, finalization, and batch reaction-network evolution for XNet.
!
! Shared by the standalone driver (net.F90) and the embedded library API (xnet_api.F90).
! Initialization and finalization appear first; full_net advances active zones from tstart to
! tstop using Backward Euler (isolv = 1) or Gear BDF (isolv = 3), tracking nuclear energy
! generation and weak-reaction neutrino losses.
!
! Per-zone integration status its(izb):
!   -1  Inactive zone, or active zone that has already reached tstop(izb).
!    0  Active zone; current integration step converged.
!    1  Integrator failed to converge on the current step after internal retries.
!    2  Active zone halted after an integrator convergence failure (standalone path).
!
! Failure handling in full_net:
! - When optional ierr_out is present (library API): reports evolve_integrator_failure or
!   evolve_step_limit (and the batch index in failed_zone) to the caller without writing
!   failure dump files or terminating the process.
! - When ierr_out is omitted (standalone driver): writes failure diagnostics and ab_fail_*/th_fail_*
!   reproducer files before terminating via xnet_terminate.
!***************************************************************************************************

#include "xnet_macros.fh"

Module xnet_evolve
  Implicit None
  Private

  !-------------------------------------------------------------------------------------------------
  ! Public evolution completion status codes
  !-------------------------------------------------------------------------------------------------
  Integer, Parameter, Public :: evolve_success            = 0 ! All active zones reached tstop.
  Integer, Parameter, Public :: evolve_integrator_failure = 1 ! Integrator reported a convergence/timestep failure.
  Integer, Parameter, Public :: evolve_step_limit         = 2 ! Active zone exhausted kstmx steps before tstop.

  !-------------------------------------------------------------------------------------------------
  ! Private per-zone integrator status values (shared with solve_be and solve_bdf)
  !-------------------------------------------------------------------------------------------------
  Integer, Parameter :: zone_stopped     = -1 ! Inactive or at its stop time
  Integer, Parameter :: zone_converged   =  0 ! Current step succeeded
  Integer, Parameter :: zone_step_failed =  1 ! Integrator exhausted retries
  Integer, Parameter :: zone_failed      =  2 ! Failed zone removed from standalone solve

  !-------------------------------------------------------------------------------------------------
  ! Public procedures
  !-------------------------------------------------------------------------------------------------
  Public :: evolve_initialize
  Public :: evolve_finalize
  Public :: full_net

Contains

  !=================================================================================================
  ! Evolution Initialization and Finalization
  !
  ! The frontends first call network_data_initialize (reaction_data in xnet_data.F90). Standalone
  ! logs its data description before evolve_initialize reads Jacobian/matching data and prepares
  ! the evolution state. These calls run once per initialized instance, not once per batch.
  !
  ! evolve_finalize releases the solver and zone state, including the selected Jacobian provider.
  ! The frontends then call network_data_finalize and controls_finalize. Network tables and
  ! controls outlive the work arrays that use them; GPU resources remain available until all
  ! device mappings are removed.
  !=================================================================================================

  Subroutine evolve_initialize(data_dir,nhistory)
    !-----------------------------------------------------------------------------------------------
    ! Read Jacobian/matching data and initialize rates, EOS, integrator, NSE and reusable zone
    ! storage. Nuclear/reaction tables and controls must already be loaded. Each module maps its
    ! own arrays. Call outside parallel regions with the OpenMP team configured by the frontend.
    !
    ! data_dir    Directory containing the preprocessed network.
    ! nhistory    Allocated history points per zone: nhmx for standalone trajectories, or
    !             api_history_points (2) for constant-condition library burns.
    !-----------------------------------------------------------------------------------------------
    Use xnet_abundances, Only: abundances_initialize
    Use xnet_conditions, Only: conditions_initialize
    Use xnet_controls, Only: isolv
    Use xnet_eos, Only: eos_initialize
    Use xnet_flux, Only: flux_initialize
    Use xnet_integrate_be, Only: be_initialize
    Use xnet_integrate_bdf, Only: bdf_initialize
    Use xnet_jacobian, Only: jacobian_initialize
    Use xnet_match, Only: match_initialize
    Use xnet_nnu, Only: nnu_initialize
    Use xnet_nse, Only: nse_initialize
    Use xnet_screening, Only: screening_initialize
    Implicit None

    ! Input arguments
    Character(*), Intent(in) :: data_dir
    Integer, Intent(in) :: nhistory

    Call jacobian_initialize(data_dir)
    Call match_initialize(data_dir)
    Call screening_initialize
    Call flux_initialize
    Call eos_initialize
    If ( isolv == 1 ) Call be_initialize
    If ( isolv == 3 ) Call bdf_initialize
    Call nse_initialize
    Call abundances_initialize
    Call conditions_initialize(nhistory)
    Call nnu_initialize(nhistory)

    Return
  End Subroutine evolve_initialize

  Subroutine evolve_finalize
    !-----------------------------------------------------------------------------------------------
    ! Release integrator, NSE/EOS, Jacobian, rate-evaluation and zone work arrays. The selected
    ! Jacobian provider releases its own arrays and any library-owned factors. Loaded network
    ! tables remain for network_data_finalize; controls and GPU resources must remain available
    ! until both routines finish. Call outside parallel regions, after all threads finish, with
    ! the same OpenMP team used during initialization.
    !-----------------------------------------------------------------------------------------------
    Use xnet_abundances, Only: abundances_finalize
    Use xnet_conditions, Only: conditions_finalize
    Use xnet_eos, Only: eos_finalize
    Use xnet_flux, Only: flux_finalize
    Use xnet_integrate_be, Only: be_finalize
    Use xnet_integrate_bdf, Only: bdf_finalize
    Use xnet_jacobian, Only: jacobian_finalize
    Use xnet_match, Only: match_finalize
    Use xnet_nnu, Only: nnu_history_finalize
    Use xnet_nse, Only: nse_finalize
    Use xnet_screening, Only: screening_finalize
    Implicit None

    Call be_finalize
    Call bdf_finalize
    Call nse_finalize
    Call eos_finalize
    Call jacobian_finalize
    Call screening_finalize
    Call flux_finalize
    Call match_finalize
    Call nnu_history_finalize
    Call abundances_finalize
    Call conditions_finalize

    Return
  End Subroutine evolve_finalize

  !=================================================================================================
  ! Batch Reaction-Network Evolution
  !=================================================================================================

  Subroutine full_net(kstep,denu,ierr_out,failed_zone)
    !-----------------------------------------------------------------------------------------------
    ! Evolve the active zones of the current batch (lzactive) from tstart to tstop.
    ! The caller supplies the starting composition, thermodynamic state/history, active mask,
    ! and any output files required by itsout. On success, y, t, t9, rho and ye hold the final state.
    !
    ! kstep        Largest step count at which a zone finished (at least 1).
    ! denu         Time-integrated weak-reaction neutrino energy loss [erg/g] of each zone.
    ! ierr_out     Optional completion status; presence selects caller-handled failure.
    ! failed_zone  Optional batch index izb of the first reported failure, or zero.
    !
    ! Local energy arrays (per zone):
    !   enm       Current nuclear mass-excess energy [erg/g].
    !   en0       Initial mass-excess energy [erg/g].
    !   enold     Mass-excess energy before the current step [erg/g].
    !   enb       Binding energy [erg/g], required by benuc but otherwise unused here.
    !   delta_en  Change in mass-excess energy since the start [erg/g].
    !   edot      Nuclear energy generation rate, -(enm-enold)/tdel [erg/g/s].
    !   sqnu      Weak-reaction neutrino energy loss rate [erg/g/s].
    ! lzsolve marks zones still integrating; lzoutput also includes zones finishing this step.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny, nname, aa, benuc
    Use reaction_data, Only: enudot
    Use xnet_abundances, Only: yo, y, yt, ystart, ydot
    Use xnet_conditions, Only: t, to, tt, tdel, tdel_old, tdel_next, t9, t9o, t9t, t9dot, &
      & rho, rhoo, rhot, yeo, ye, yet, nt, nto, ntt, tstart, tstop, t9start, rhostart, yestart
    Use xnet_controls, Only: idiag, iheat, isolv, kstmx, kmon, ktot, lun_diag, lzactive, szbatch, nzbatchmx, &
      & gpu_queue
    Use xnet_integrate, Only: timestep
    Use xnet_integrate_be, Only: solve_be
    Use xnet_integrate_bdf, Only: solve_bdf
    Use xnet_output, Only: final_output, ts_output
    Use xnet_timers, Only: xnet_wtime, start_timer, stop_timer, timer_xnet
    Use xnet_types, Only: dp
    Implicit None

    ! Output arguments
    Integer, Intent(out) :: kstep
    Real(dp), Intent(out) :: denu(nzbatchmx)

    ! Optional output arguments (present for embedded API calls; omitted for standalone driver)
    Integer, Optional, Intent(out) :: ierr_out, failed_zone

    ! Local variables
    Real(dp) :: enm(nzbatchmx), enb(nzbatchmx)
    Real(dp) :: enold(nzbatchmx), en0(nzbatchmx)
    Real(dp) :: delta_en(nzbatchmx), edot(nzbatchmx)
    Real(dp) :: sqnu(nzbatchmx)
    Integer :: k, izb, izone
    Integer :: its(nzbatchmx), zone_final_step(nzbatchmx)
    Integer :: failure_status, failure_zone
    Logical :: lzsolve(nzbatchmx), lzoutput(nzbatchmx)

    start_timer = xnet_wtime()
    timer_xnet = timer_xnet - start_timer

    ! 1. Initialize per-zone masks, step statuses, and device scratch
    kstep          = 0
    failure_status = evolve_success
    failure_zone   = 0
    If ( present(ierr_out) )    ierr_out    = evolve_success
    If ( present(failed_zone) ) failed_zone = 0

    zone_final_step = 0
    lzsolve         = lzactive
    lzoutput        = lzsolve
    Do izb = 1, nzbatchmx
      If ( lzsolve(izb) ) Then
        its(izb) = zone_converged
      Else
        its(izb) = zone_stopped
      EndIf
    EndDo

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(its,zone_final_step,lzsolve,lzoutput) &
    !XDIR XCREATE(enm,enb,enold,en0,delta_en,edot,denu,sqnu)

    ! 2. Evaluate initial nuclear binding energy and initialize working state
    Call benuc(y,enb,enm)

    !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
    !XDIR XPRESENT(kmon,ktot,tdel,tdel_old,tdel_next,nt,nto,ntt) &
    !XDIR XPRESENT(t9,t9o,t9t,rho,rhoo,rhot,t,to,tt,ye,yeo,yet,y,yo,yt) &
    !XDIR XPRESENT(enm,enb,enold,en0,delta_en,edot,denu,sqnu)
    Do izb = 1, nzbatchmx
      tdel_old(izb)  = tdel(izb)
      tdel_next(izb) = tdel(izb)
      nto(izb)       = nt(izb)
      ntt(izb)       = nt(izb)
      to(izb)        = t(izb)
      tt(izb)        = t(izb)
      t9o(izb)       = t9(izb)
      t9t(izb)       = t9(izb)
      rhoo(izb)      = rho(izb)
      rhot(izb)      = rho(izb)
      yeo(izb)       = ye(izb)
      yet(izb)       = ye(izb)
      !XDIR XLOOP_INNER(1)
      Do k = 1, ny
        yo(k,izb) = y(k,izb)
        yt(k,izb) = y(k,izb)
      EndDo
      !XDIR XLOOP_INNER(1)
      Do k = 1, 5
        kmon(k,izb) = 0
        ktot(k,izb) = 0
      EndDo
      enb(izb)      = 0.0_dp
      enold(izb)    = 0.0_dp
      en0(izb)      = enm(izb)
      delta_en(izb) = 0.0_dp
      edot(izb)     = 0.0_dp
      denu(izb)     = 0.0_dp
      sqnu(izb)     = 0.0_dp
    EndDo

    ! 3. Write initial time-series snapshot (kstep = 0) and diagnostic start state
    Call ts_output(0,delta_en,edot,sqnu)
    If ( idiag >= 0 ) Then
      ! Device-resident API burns populate start arrays on the accelerator; refresh host before printing.
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(tstart,t9start,rhostart,yestart,ystart)
      Do izb = 1, nzbatchmx
        If ( lzactive(izb) ) Then
          izone = szbatch + izb - 1
          Write(lun_diag,"(a,2i6,4es14.7)") &
            & 'Start',izone,kstep,tstart(izb),t9start(izb),rhostart(izb),yestart(izb)
          Write(lun_diag,"(4(a5,es14.7,1x))") (nname(k),aa(k)*ystart(k,izb),k=1,ny)
        EndIf
      EndDo
    EndIf

    ! 4. Evolve active zones over at most kstmx outer integration steps
    Do kstep = 1, kstmx

      ! Estimate trial timestep for zones still solving
      Call timestep(kstep,mask_in = lzsolve)

      ! Advance one implicit step with the selected integrator
      Select Case (isolv)
      Case (3)
        Call solve_bdf(kstep,its)
      Case Default
        Call solve_be(kstep,its)
      End Select

      ! For API callers, halt the batch immediately if any active zone reported integrator failure
      If ( present(ierr_out) ) Then
        !XDIR XUPDATE XWAIT(gpu_queue) &
        !XDIR XHOST(its)
        Do izb = 1, nzbatchmx
          If ( lzactive(izb) .and. its(izb) > 0 ) Then
            failure_status = evolve_integrator_failure
            failure_zone   = izb
            Exit
          EndIf
        EndDo
        If ( failure_status /= evolve_success ) Exit
      EndIf

      ! Log per-step diagnostic summary when requested
      If ( idiag >= 1 ) Then
        !XDIR XUPDATE XWAIT(gpu_queue) &
        !XDIR XHOST(its,t,tdel,t9o,t9,t9dot,rho,ye,yo,y,ydot)
        Do izb = 1, nzbatchmx
          izone = szbatch + izb - 1
          If ( its(izb) == zone_converged ) Then
            Write(lun_diag,"(2(a,i5),5es14.7)") &
              & 'KStep ',kstep,' Zone ',izone,t(izb),tdel(izb),t9(izb),rho(izb),ye(izb)
            If ( idiag >= 3 ) Then
              Write(lun_diag,"(a8)") 'delta Y'
              Write(lun_diag,"(8x,a5,4es12.4)") &
                & (nname(k),y(k,izb),yo(k,izb),(y(k,izb)-yo(k,izb)),(tdel(izb)*ydot(k,izb)),k=1,ny)
              If ( iheat > 0 ) Write(lun_diag,"(8x,a5,4es12.4)") &
                & 'T9',t9(izb),t9o(izb),t9(izb)-t9o(izb),tdel(izb)*t9dot(izb)
            EndIf
          ElseIf ( its(izb) == zone_step_failed ) Then
            Write(lun_diag,"(a,2(i5,a))") 'KStep ',kstep,' Zone ',izone,' Inter!!!'
          EndIf
        EndDo
      EndIf

      ! Update per-zone solve and output masks for the completed step
      !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
      !XDIR XPRESENT(enm,enold) &
      !XDIR XPRESENT(its,t,tstop,zone_final_step,lzsolve,lzoutput)
      Do izb = 1, nzbatchmx
        If ( its(izb) == zone_converged ) Then
          enold(izb) = enm(izb)
          ! Zone reached stop time: still emit ts_output for this final step, then stop solving
          If ( t(izb) >= tstop(izb) ) Then
            zone_final_step(izb) = kstep
            its(izb)             = zone_stopped
            lzsolve(izb)         = .false.
          EndIf
        ElseIf ( its(izb) == zone_step_failed ) Then
          its(izb)      = zone_failed
          lzsolve(izb)  = .false.
          lzoutput(izb) = .false.
        ElseIf ( its(izb) < 0 ) Then
          lzsolve(izb)  = .false.
          lzoutput(izb) = .false.
        EndIf
      EndDo

      ! Compute nuclear energy release and weak-reaction neutrino energy loss for converged zones
      Call benuc(yt,enb,enm,mask_in = lzoutput)
      Call enudot(yt,sqnu,mask_in = lzoutput)

      !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
      !XDIR XPRESENT(lzoutput,enm,enold,en0,delta_en,edot,denu,sqnu,tdel)
      Do izb = 1, nzbatchmx
        If ( lzoutput(izb) ) Then
          delta_en(izb) = enm(izb) - en0(izb)
          edot(izb)     = -(enm(izb) - enold(izb)) / tdel(izb)
          denu(izb)     = denu(izb) + sqnu(izb) * tdel(izb)
        EndIf
      EndDo

      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(lzoutput,lzsolve)
      Call ts_output(kstep,delta_en,edot,sqnu,mask_in = lzoutput)

      ! Test if all zones have stopped
      If ( .not. any(lzsolve) ) Exit
    EndDo

    ! 5. Verify that all active zones reached tstop; report or dump any failure
    !XDIR XUPDATE XWAIT(gpu_queue) &
    !XDIR XHOST(its,zone_final_step,t,tdel)
    Do izb = 1, nzbatchmx
      If ( lzactive(izb) ) Then
        If ( t(izb) < tstop(izb) .or. its(izb) > 0 ) Then
          If ( present(ierr_out) ) Then
            If ( failure_status == evolve_success ) Then
              failure_status = evolve_step_limit
              failure_zone   = izb
            EndIf
            Exit
          EndIf
          Call terminate_on_zone_failure(izb)
        EndIf
      EndIf
    EndDo

    If ( present(ierr_out) )    ierr_out    = failure_status
    If ( present(failed_zone) ) failed_zone = failure_zone
    kstep = max(1,maxval(zone_final_step))

    ! 6. Release device scratch, stop evolution timer, and write final output
    !XDIR XEXIT_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYOUT(denu) &
    !XDIR XDELETE(enm,enb,enold,en0,delta_en,edot,sqnu) &
    !XDIR XDELETE(its,zone_final_step,lzsolve,lzoutput)
    !XDIR XWAIT_QUEUE(gpu_queue)

    stop_timer = xnet_wtime()
    timer_xnet = timer_xnet + stop_timer

    If ( failure_status == evolve_success ) Call final_output(kstep)

    Return
  End Subroutine full_net

  Subroutine terminate_on_zone_failure(izb)
    !-----------------------------------------------------------------------------------------------
    ! Standalone failure handler: report the unreached stop time for zone izb of the batch, write
    ! ab_fail_* and th_fail_* reproducer inputs, flush diagnostics, and terminate XNet.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny, nname
    Use xnet_abundances, Only: yo, xext
    Use xnet_conditions, Only: t, tdel, tstart, tstop, t9start, rhostart, yestart
    Use xnet_controls, Only: lun_diag, lun_stdout, szbatch, zone_id, gpu_queue
    Use xnet_output, Only: write_xnet_th, write_xnet_inab
    Use xnet_types, Only: dp
    Use xnet_util, Only: xnet_terminate
    Implicit None

    ! Input arguments
    Integer, Intent(in) :: izb

    ! Local variables
    Real(dp) :: yout(ny+1)
    Character(5) :: nname_out(ny+1)
    Character(128) :: ab_fname, th_fname
    Integer :: izone, nstep_est, ierr

    izone = szbatch + izb - 1
    Write(lun_stdout,"(a,i5,a,3(es12.4,a))") &
      & 'Zone ',izone,' Evolution stopped at time= ',t(izb),' with timestep= ',tdel(izb), &
      & ', stop time= ',tstop(izb),' not reached!'
    nstep_est = int(min((tstop(izb) - t(izb)) / tdel(izb), real(huge(nstep_est),dp)))
    Write(lun_stdout,"(a,i12,a)") 'Approximately ',nstep_est,' more steps needed'

    ! Preserve the pre-step dump convention, using the current device copy of yo.
    !XDIR XUPDATE XWAIT(gpu_queue) XHOST(yo)
    nname_out(1:ny) = nname(1:ny)
    nname_out(ny+1) = '  Aux'
    yout(1:ny)      = yo(:,izb)
    yout(ny+1)      = xext(izb)

    Write(ab_fname,"(3(a,i3.3))") 'ab_fail_',zone_id(1,izb),'_',zone_id(2,izb),'_',zone_id(3,izb)
    Call write_xnet_inab(ab_fname,ab_fname,nname_out,yout,ierr)

    Write(th_fname,"(3(a,i3.3))") 'th_fail_',zone_id(1,izb),'_',zone_id(2,izb),'_',zone_id(3,izb)
    Call write_xnet_th(th_fname,th_fname,tstart(izb),tstop(izb),t9start(izb),rhostart(izb),yestart(izb),ierr)

    Flush(lun_diag)
    Call xnet_terminate('[XNet] Evolution failed to converge')

    Return
  End Subroutine terminate_on_zone_failure

End Module xnet_evolve
