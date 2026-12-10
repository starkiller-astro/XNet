!***************************************************************************************************
! xnet_conditions.F90
! Thermodynamic state, timestep bookkeeping, trajectory history storage, and interpolation.
!
! Manages per-zone time, timestep, temperature (T9 [GK]), density (rho [g/cm^3]), electron
! fraction (Ye), EOS derivatives, and thermodynamic trajectory histories for each zone of the
! current batch. The standalone driver allocates full trajectories (nhistory = nhmx),
! whereas constant-condition library burns allocate two-point endpoint histories (nhistory = 2).
!***************************************************************************************************

#include "xnet_macros.fh"

Module xnet_conditions
  Use xnet_types, Only: dp
  Implicit None

  !-------------------------------------------------------------------------------------------------
  ! Current, trial, and previous time and thermodynamic state (nzbatchmx)
  !-------------------------------------------------------------------------------------------------
  Real(dp), Allocatable :: t(:)        ! Time at the beginning of the current timestep [s]
  Real(dp), Allocatable :: tt(:)       ! Trial time at the end of the current timestep [s]
  Real(dp), Allocatable :: to(:)       ! Time at the beginning of the previous timestep [s]
  Real(dp), Allocatable :: tdel(:)     ! Trial duration of the current timestep [s]
  Real(dp), Allocatable :: tdel_next(:) ! Integrator estimate of the next timestep duration [s]
  Real(dp), Allocatable :: tdel_old(:) ! Accepted duration of the previous timestep [s]

  Real(dp), Allocatable :: t9t(:), rhot(:), yet(:) ! Trial temperature [GK], density [g/cm^3], and Ye
  Real(dp), Allocatable :: t9(:),  rho(:),  ye(:)  ! Current temperature [GK], density [g/cm^3], and Ye
  Real(dp), Allocatable :: t9o(:), rhoo(:), yeo(:) ! Previous temperature [GK], density [g/cm^3], and Ye
  Real(dp), Allocatable :: t9dot(:)    ! Trial time derivative of temperature dT9/dt [GK/s]

  Real(dp), Allocatable :: cv(:)       ! Specific heat at constant volume [MeV/nucleon/GK]
  Real(dp), Allocatable :: etae(:)     ! Degeneracy parameter: electron chemical potential / k_B T
  Real(dp), Allocatable :: detaedt9(:) ! Temperature derivative d(etae)/dT9 [GK^-1]

  Integer, Allocatable :: nt(:)        ! Trajectory history index at current time
  Integer, Allocatable :: ntt(:)       ! Trajectory history index at trial time
  Integer, Allocatable :: nto(:)       ! Trajectory history index at previous time
  Integer, Allocatable :: ints(:)      ! Species index governing the current timestep
  Integer, Allocatable :: intso(:)     ! Species index governing the previous timestep

  !-------------------------------------------------------------------------------------------------
  ! Thermodynamic trajectory histories (nhistory, nzbatchmx)
  !-------------------------------------------------------------------------------------------------
  Integer, Parameter    :: nhmx = 50000 ! Maximum trajectory history points for standalone runs
  Integer, Allocatable  :: nh(:)        ! Number of populated trajectory points per zone
  Integer, Allocatable  :: nstart(:)    ! Starting trajectory index at tstart
  Real(dp), Allocatable :: tstart(:), tstop(:), tdelstart(:)
  Real(dp), Allocatable :: t9start(:), rhostart(:), yestart(:)
  Real(dp), Allocatable :: th(:,:), t9h(:,:), rhoh(:,:), yeh(:,:)

  Interface t9rhofind
    Module Procedure t9rhofind_scalar
    Module Procedure t9rhofind_vector
  End Interface t9rhofind

  !XOMP threadprivate(t,tt,to,tdel,tdel_next,tdel_old,t9t,rhot,yet,t9,rho,ye,t9o,rhoo,yeo,t9dot,cv,etae,detaedt9)
  !XOMP threadprivate(nt,ntt,nto,ints,intso,nh,nstart,tstart,tstop,tdelstart,t9start,rhostart,yestart,th,t9h,rhoh)
  !XOMP threadprivate(yeh)

Contains

  !=================================================================================================
  ! Allocation and Release
  !=================================================================================================

  Subroutine conditions_initialize(nhistory)
    !-----------------------------------------------------------------------------------------------
    ! Allocate and zero thermodynamic state and trajectory history arrays on each thread,
    ! then establish persistent device mappings.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: gpu_queue, nzbatchmx
    Implicit None

    ! Input arguments
    Integer, Intent(in) :: nhistory ! Allocated history points per zone

    !XOMP parallel default(shared)
    Allocate (tdel(nzbatchmx),tdel_next(nzbatchmx),tdel_old(nzbatchmx), &
      & t(nzbatchmx),tt(nzbatchmx),to(nzbatchmx), &
      & t9(nzbatchmx),t9t(nzbatchmx),t9o(nzbatchmx),t9dot(nzbatchmx), &
      & rho(nzbatchmx),rhot(nzbatchmx),rhoo(nzbatchmx), &
      & ye(nzbatchmx),yet(nzbatchmx),yeo(nzbatchmx), &
      & cv(nzbatchmx),etae(nzbatchmx),detaedt9(nzbatchmx), &
      & nt(nzbatchmx),ntt(nzbatchmx),nto(nzbatchmx),ints(nzbatchmx),intso(nzbatchmx))
    tdel      = 0.0_dp
    tdel_next = 0.0_dp
    tdel_old  = 0.0_dp
    t         = 0.0_dp
    tt        = 0.0_dp
    to        = 0.0_dp
    t9        = 0.0_dp
    t9t       = 0.0_dp
    t9o       = 0.0_dp
    t9dot     = 0.0_dp
    rho       = 0.0_dp
    rhot      = 0.0_dp
    rhoo      = 0.0_dp
    ye        = 0.0_dp
    yet       = 0.0_dp
    yeo       = 0.0_dp
    cv        = 0.0_dp
    etae      = 0.0_dp
    detaedt9  = 0.0_dp
    nt        = 0
    ntt       = 0
    nto       = 0
    ints      = 0
    intso     = 0

    Allocate (nstart(nzbatchmx),tstart(nzbatchmx),tstop(nzbatchmx),tdelstart(nzbatchmx), &
      & t9start(nzbatchmx),rhostart(nzbatchmx),yestart(nzbatchmx),nh(nzbatchmx), &
      & th(nhistory,nzbatchmx),t9h(nhistory,nzbatchmx), &
      & rhoh(nhistory,nzbatchmx),yeh(nhistory,nzbatchmx))
    nstart    = 0
    tstart    = 0.0_dp
    tstop     = 0.0_dp
    tdelstart = 0.0_dp
    t9start   = 0.0_dp
    rhostart  = 0.0_dp
    yestart   = 0.0_dp
    nh        = 0
    th        = 0.0_dp
    t9h       = 0.0_dp
    rhoh      = 0.0_dp
    yeh       = 0.0_dp

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(tdel,tdel_next,tdel_old,t,tt,to,t9,t9t,t9o,t9dot) &
    !XDIR XCOPYIN(rho,rhot,rhoo,ye,yet,yeo,cv,etae,detaedt9,nt,ntt,nto,ints,intso) &
    !XDIR XCOPYIN(tstart,tstop,tdelstart,nstart,t9start,rhostart,yestart) &
    !XDIR XCOPYIN(nh,th,t9h,rhoh,yeh)
    !XDIR XWAIT_QUEUE(gpu_queue)

    !XOMP end parallel

    Return
  End Subroutine conditions_initialize

  Subroutine conditions_finalize
    !-----------------------------------------------------------------------------------------------
    ! Release persistent device mappings before deallocating CPU condition and history arrays.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: gpu_queue
    Implicit None

    !XOMP parallel default(shared)
    If ( allocated(t) ) Then
      !XDIR XEXIT_DATA XASYNC(gpu_queue) &
      !XDIR XDELETE(tdel,tdel_next,tdel_old,t,tt,to,t9,t9t,t9o,t9dot) &
      !XDIR XDELETE(rho,rhot,rhoo,ye,yet,yeo,cv,etae,detaedt9,nt,ntt,nto,ints,intso) &
      !XDIR XDELETE(tstart,tstop,tdelstart,nstart,t9start,rhostart,yestart) &
      !XDIR XDELETE(nh,th,t9h,rhoh,yeh)
      !XDIR XWAIT_QUEUE(gpu_queue)
    EndIf
    If ( allocated(t) )         Deallocate (t)
    If ( allocated(tt) )        Deallocate (tt)
    If ( allocated(to) )        Deallocate (to)
    If ( allocated(tdel) )      Deallocate (tdel)
    If ( allocated(tdel_next) ) Deallocate (tdel_next)
    If ( allocated(tdel_old) )  Deallocate (tdel_old)
    If ( allocated(t9t) )       Deallocate (t9t)
    If ( allocated(rhot) )      Deallocate (rhot)
    If ( allocated(yet) )       Deallocate (yet)
    If ( allocated(t9) )        Deallocate (t9)
    If ( allocated(rho) )       Deallocate (rho)
    If ( allocated(ye) )        Deallocate (ye)
    If ( allocated(t9o) )       Deallocate (t9o)
    If ( allocated(rhoo) )      Deallocate (rhoo)
    If ( allocated(yeo) )       Deallocate (yeo)
    If ( allocated(t9dot) )     Deallocate (t9dot)
    If ( allocated(cv) )        Deallocate (cv)
    If ( allocated(etae) )      Deallocate (etae)
    If ( allocated(detaedt9) )  Deallocate (detaedt9)
    If ( allocated(nt) )        Deallocate (nt)
    If ( allocated(ntt) )       Deallocate (ntt)
    If ( allocated(nto) )       Deallocate (nto)
    If ( allocated(ints) )      Deallocate (ints)
    If ( allocated(intso) )     Deallocate (intso)
    If ( allocated(nh) )        Deallocate (nh)
    If ( allocated(nstart) )    Deallocate (nstart)
    If ( allocated(tstart) )    Deallocate (tstart)
    If ( allocated(tstop) )     Deallocate (tstop)
    If ( allocated(tdelstart) ) Deallocate (tdelstart)
    If ( allocated(t9start) )   Deallocate (t9start)
    If ( allocated(rhostart) )  Deallocate (rhostart)
    If ( allocated(yestart) )   Deallocate (yestart)
    If ( allocated(th) )        Deallocate (th)
    If ( allocated(t9h) )       Deallocate (t9h)
    If ( allocated(rhoh) )      Deallocate (rhoh)
    If ( allocated(yeh) )       Deallocate (yeh)

    !XOMP end parallel

    Return
  End Subroutine conditions_finalize

  !=================================================================================================
  ! Trajectory Interpolation
  !=================================================================================================

  Subroutine t9rhofind_scalar(kstep,tf,nf,t9f,rhof,ns,ts,t9s,rhos)
    !-----------------------------------------------------------------------------------------------
    ! Interpolate temperature t9f [GK] and density rhof [g/cm^3] at target time tf [s] from the
    ! trajectory history (ts, t9s, rhos) of length ns for a single zone, returning the bracketing
    ! upper trajectory index nf.
    !-----------------------------------------------------------------------------------------------
    Use, Intrinsic :: iso_fortran_env, Only: lun_stdout=>output_unit
    Use xnet_types, Only: dp
    Implicit None
    !XDIR XROUTINE_SEQ

    ! Input arguments
    Integer, Intent(in) :: kstep, ns
    Real(dp), Intent(in) :: tf, ts(ns), t9s(ns), rhos(ns)

    ! Output arguments
    Integer, Intent(out) :: nf
    Real(dp), Intent(out) :: t9f, rhof

    ! Local variables
    Real(dp) :: dt, rdt, dt9, drho
    Integer :: n

    If ( ns == 1 ) Then
      t9f  = t9s(1)
      rhof = rhos(1)
      nf   = 1
    Else
      Do n = 1, ns
        If ( tf <= ts(n) ) Exit
      EndDo
      nf = n
      If ( n > 1 .and. n <= ns ) Then
        rdt  = 1.0_dp / (ts(n) - ts(n-1))
        dt   = tf - ts(n-1)
        dt9  = t9s(n) - t9s(n-1)
        drho = rhos(n) - rhos(n-1)
        t9f  = dt * rdt * dt9 + t9s(n-1)
        rhof = dt * rdt * drho + rhos(n-1)
      ElseIf ( n == 1 ) Then
        t9f  = t9s(1)
        rhof = rhos(1)
      Else
        t9f  = t9s(ns)
        rhof = rhos(ns)
        Write(lun_stdout,*) 'Time beyond thermodynamic range',tf,' >',ts(ns)
      EndIf
    EndIf

    Return
  End Subroutine t9rhofind_scalar

  Subroutine t9rhofind_vector(kstep,tf,nf,t9f,rhof,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! Interpolate the trajectories of the active zones in the current batch.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: lzactive, gpu_queue, nzbatchmx
    Use xnet_types, Only: dp
    Implicit None

    ! Input arguments
    Integer, Intent(in) :: kstep
    Real(dp), Intent(in) :: tf(nzbatchmx)

    ! Input/Output arguments
    Integer, Intent(inout) :: nf(nzbatchmx)
    Real(dp), Intent(inout) :: t9f(nzbatchmx), rhof(nzbatchmx)

    ! Optional arguments
    Logical, Optional, Target, Intent(in) :: mask_in(nzbatchmx)

    ! Local variables
    Integer :: izb
    Logical, Pointer :: mask(:)

    If ( present(mask_in) ) Then
      mask => mask_in
    Else
      mask => lzactive
    EndIf
    If ( .not. any(mask) ) Return

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(mask,tf,nf,t9f,rhof,nh,th,t9h,rhoh)

    !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
    !XDIR XPRESENT(mask,tf,nf,t9f,rhof,th,nh,t9h,rhoh)
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        Call t9rhofind_scalar(kstep,tf(izb),nf(izb),t9f(izb),rhof(izb), &
          & nh(izb),th(:,izb),t9h(:,izb),rhoh(:,izb))
      EndIf
    EndDo

    !XDIR XEXIT_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYOUT(nf,t9f,rhof) &
    !XDIR XDELETE(mask,tf,nh,th,t9h,rhoh)
#if defined(XNET_OMP_OL)
    ! Finish tasks that use routine-local mappings before returning.
    !$omp taskwait depend(inout:gpu_queue)
#endif

    Return
  End Subroutine t9rhofind_vector

End Module xnet_conditions
