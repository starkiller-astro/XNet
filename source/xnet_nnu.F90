!***************************************************************************************************
! xnet_nnu.f90 for XNet version 7 3/13/12
! This file contains reaction data structures for neutrino-induced reactions according to Froehlich
! PhD thesis 2007 (using rates from Zinner & Langanke) and routines to read the data and calculate
! the reaction rates.  It also contains the data structures for time history of the neutrino fluxes
! and temperatures.
!
! Credit: Carla Froehlich
!***************************************************************************************************

#include "xnet_macros.fh"

Module xnet_nnu
  !-------------------------------------------------------------------------------------------------
  ! This module contains the data and routines to calculate neutrino-induced reactions.
  !-------------------------------------------------------------------------------------------------
  Use xnet_conditions, Only: nhmx
  Use xnet_types, Only: dp
  Implicit None

  Integer, Parameter :: nnuspec = 4            ! Number of neutrino species in thermo history
  Integer, Parameter :: ntnu = 7               ! Number of neutrino temperature grid points per rate
  Real(dp), Parameter :: tnugrid(ntnu) = &     ! Neutrino temperature grid for NNU rate data
    & (/ 2.8, 3.5, 4.0, 5.0, 6.4, 8.0, 10.0 /)
  Real(dp), Parameter :: ltnugrid(ntnu) = log(tnugrid(:))

  Real(dp), Parameter :: sigmamin = 1.0e-100   ! Floor for neutrino cross-section rate

  Real(dp), Allocatable :: tmevnu(:,:,:)  ! Neutrino temperature [MeV]
  Real(dp), Allocatable :: fluxcms(:,:,:) ! Neutrino fluxes [cm^-2 s^-1]
  Real(dp), Allocatable :: ltnu(:,:)      ! Interpolated neutrino temperature [MeV]
  Real(dp), Allocatable :: fluxnu(:,:)    ! Interpolated neutrino fluxes [cm^-2 s^-1]

  Integer, Allocatable :: irl(:)          ! Reaclib Chapter 1 index of reaction
  Integer, Allocatable :: nuspec(:)       ! The neutrino species involved in the reaction

  Real(dp), Allocatable :: sigmanu(:,:) ! dim(nnnu,ntnu)
  Real(dp), Allocatable :: rnnu(:,:,:)

  !XOMP threadprivate(tmevnu,fluxcms,ltnu,fluxnu,rnnu)

Contains

  Subroutine nnu_rates_initialize(nnnu)
    !-----------------------------------------------------------------------------------------------
    ! Allocate per-zone neutrino rate arrays on each thread and establish persistent device mappings.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: nzbatchmx, gpu_queue
    Implicit None
    Integer, Intent(in) :: nnnu

    !XOMP parallel default(shared)
    Allocate (ltnu(nnuspec,nzbatchmx),fluxnu(nnuspec,nzbatchmx))
    Allocate (rnnu(max(1,nnnu),nnuspec,nzbatchmx))
    ltnu = 0.0
    fluxnu = 0.0
    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(ltnu,fluxnu) &
    !XDIR XCREATE(rnnu)
    !XDIR XWAIT_QUEUE(gpu_queue)
    !XOMP end parallel
    Return
  End Subroutine nnu_rates_initialize


  Subroutine nnu_initialize(nhistory)
    !-----------------------------------------------------------------------------------------------
    ! Allocate and zero neutrino histories, then establish their persistent device mappings.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: gpu_queue, nzbatchmx
    Implicit None
    Integer, Intent(in) :: nhistory ! Allocated history points per zone

    !XOMP parallel default(shared)
    Allocate (tmevnu(nhistory,nnuspec,nzbatchmx),fluxcms(nhistory,nnuspec,nzbatchmx))
    tmevnu = 0.0_dp
    fluxcms = 0.0_dp
    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(tmevnu,fluxcms)
    !XDIR XWAIT_QUEUE(gpu_queue)
    !XOMP end parallel

    Return
  End Subroutine nnu_initialize

  Subroutine nnu_history_finalize
    !-----------------------------------------------------------------------------------------------
    ! Release the histories allocated by nnu_initialize. Reaction tables remain available until
    ! nnu_finalize releases the network data.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: gpu_queue
    Implicit None

    !XOMP parallel default(shared)
    If ( allocated(tmevnu) ) Then
      !XDIR XEXIT_DATA XASYNC(gpu_queue) &
      !XDIR XDELETE(tmevnu,fluxcms)
      !XDIR XWAIT_QUEUE(gpu_queue)
    EndIf
    If ( allocated(tmevnu) ) Deallocate (tmevnu)
    If ( allocated(fluxcms) ) Deallocate (fluxcms)

    !XOMP end parallel

    Return
  End Subroutine nnu_history_finalize

  Subroutine read_nnu_data(nnnu,data_dir)
    !-----------------------------------------------------------------------------------------------
    ! This routine reads the neutrino cross sections [in units of 10^-42 cm^2]
    !-----------------------------------------------------------------------------------------------
    Implicit None

    ! Input variables
    Integer, Intent(in) :: nnnu
    Character(*), Intent(in) :: data_dir

    ! Local variables
    Integer :: i, j, lun_nnu

    Allocate (sigmanu(nnnu,ntnu))
    sigmanu = 0.0

    Open(newunit=lun_nnu, file=trim(data_dir)//"/netneutr", status='old', action='read')
    Do i = 1, nnnu
      Read(lun_nnu,*)
      Read(lun_nnu,*) (sigmanu(i,j), j=1,ntnu)
    EndDo
    Close(lun_nnu)
    sigmanu = max( sigmamin, sigmanu )

    Return
  End Subroutine read_nnu_data

  Subroutine nnu_match(nnnu,nr,iwk,innu)
    !-----------------------------------------------------------------------------------------------
    ! This routine finds placement in the REACLIB list of each neutrino reaction.
    ! From this, the neutrino species involved is determined.
    !-----------------------------------------------------------------------------------------------
    Use, Intrinsic :: iso_fortran_env, Only: lun_stdout=>output_unit
    Use xnet_controls, Only: idiag, lun_diag, gpu_queue
    Implicit None

    ! Input variables
    Integer, Intent(in) :: nnnu, nr, iwk(nr), innu(nr)

    ! Local variables
    Integer :: i, j

    Allocate (irl(nnnu),nuspec(nnnu))
    irl = 0
    nuspec = 0

    Do j = 1, nr
      If ( innu(j) > 0 ) Then
        If ( idiag >= 6 ) Then
          Write(lun_diag,"(a,2i5)") "[NU]",j,iwk(j)
        EndIf
        irl(innu(j)) = j
        If ( iwk(j) == 7 ) Then
          nuspec(innu(j)) = 1
        ElseIf (iwk(j) == 8 ) Then
          nuspec(innu(j)) = 2
        ElseIf (iwk(j) == 9 ) Then
          nuspec(innu(j)) = 3
        ElseIf (iwk(j) == 10 ) Then
          nuspec(innu(j)) = 4
        Else
          Write(lun_stdout,"(a,3i5)") 'NNU match error',j,innu(j),iwk(j)
        EndIf
      EndIf
    EndDo

    If ( idiag>= 6 ) Then
      Write(lun_diag,"(a)") 'i,IRL,Nuspec'
      Write(lun_diag,"(3i6)") (i,irl(i),nuspec(i),i=1,nnnu)
    EndIf

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(irl,nuspec)

    Return
  End Subroutine nnu_match

  Subroutine nnu_flux(tf,nf,ltnuf,fluxf,ts,ns,tnus,fluxs)
    Use xnet_types, Only: dp
    Use xnet_util, Only: safe_exp
    Implicit None
    !XDIR XROUTINE_SEQ

    ! Input variables
    Integer, Intent(in) :: ns
    Real(dp), Intent(in) :: tf, ts(:), tnus(:,:), fluxs(:,:)

    ! Output variables
    Integer, Intent(out) :: nf
    Real(dp), Intent(out) :: ltnuf(:), fluxf(:)

    ! Local variables
    Real(dp) :: rdt, tlo, thi
    Integer :: j, n

    ! For constant conditions (ns = 1), do not interpolate in time
    If ( ns == 1 ) Then
      nf = 1

    ! Otherwise, locate the interval in the time history.
    Else
      Do n = 1, ns
        If ( tf <= ts(n) ) Exit
      EndDo
      nf = n
      If ( nf > 1 .and. nf <= ns ) Then
        rdt = ( tf - ts(nf-1)) / ( ts(nf) - ts(nf-1) )
      EndIf
    EndIf

    n = min(nf,ns)
    Do j = 1, nnuspec
      ltnuf(j) = 0.0_dp ! Finite placeholder when no sample supplies a spectrum
      If ( nf > 1 .and. nf <= ns ) Then
        If ( rdt == 1.0_dp ) Then
          fluxf(j) = fluxs(nf,j)
        ElseIf ( fluxs(nf,j) == 0.0_dp .or. fluxs(nf-1,j) == 0.0_dp ) Then
          fluxf(j) = rdt*fluxs(nf,j) + (1.0_dp-rdt)*fluxs(nf-1,j)
        Else
          fluxf(j) = safe_exp( rdt*log(fluxs(nf,j)) + (1.0_dp-rdt)*log(fluxs(nf-1,j)) )
        EndIf

        tlo = tnus(nf-1,j)
        thi = tnus(nf,j)
        If ( tlo > 0.0_dp .and. thi > 0.0_dp ) Then
          ltnuf(j) = rdt*log(thi) + (1.0_dp-rdt)*log(tlo)
        ElseIf ( tlo > 0.0_dp ) Then
          ltnuf(j) = log(tlo)
        ElseIf ( thi > 0.0_dp ) Then
          ltnuf(j) = log(thi)
        EndIf
      Else
        If ( tnus(n,j) > 0.0_dp ) ltnuf(j) = log(tnus(n,j))
        fluxf(j) = fluxs(n,j)
      EndIf
    EndDo

    Return
  End Subroutine nnu_flux

  Subroutine nnu_rate(nnnu,time,rate,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This routine calculates the neutrino nucleus reaction rates [in s^-1] as 
    ! flux [cm^-2 s^-1] * cross section [cm^2].
    ! Convert tabulated cross sections from units of 10^-42 cm^2.
    !
    ! Depending on the output of the prior simulation, the "neutrino flux" may need to be computed
    ! from neutrino luminosities.
    !-----------------------------------------------------------------------------------------------
    Use xnet_conditions, Only: nh, th
    Use xnet_controls, Only: lzactive, ineutrino, idiag, lun_diag, szbatch, gpu_queue, nzbatchmx
    Use xnet_types, Only: dp
    Use xnet_util, Only: safe_exp
    Implicit None

    ! Input variables
    Integer, Intent(in) :: nnnu
    Real(dp), Intent(in) :: time(nzbatchmx)

    ! Output variables
    Real(dp), Intent(out) :: rate(nnnu,nnuspec,nzbatchmx)

    ! Optional variables
    Logical, Optional, Target, Intent(in) :: mask_in(nzbatchmx)

    ! Local variables
    Real(dp) :: lsigmanu1, lsigmanu2
    Real(dp) :: rcsnu
    Real(dp) :: rdltnu, ltnu1, ltnu2
    Real(dp) :: xrate
    Integer :: izb, it, i, j, k, n, izone
    Logical, Pointer :: mask(:)

    If ( present(mask_in) ) Then
      mask => mask_in
    Else
      mask => lzactive
    EndIf
    If ( .not. any(mask) ) Return

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCREATE(rate) &
    !XDIR XCOPYIN(mask,time)

    ! Only interpolate if neutrino reactions are on
    If ( ineutrino == 0 ) Then
      !XDIR XLOOP(3) XASYNC(gpu_queue) &
      !XDIR XPRESENT(mask,rate)
      Do izb = 1, nzbatchmx
        Do j = 1, nnuspec
          Do k = 1, nnnu
            If ( mask(izb) ) Then
              rate(k,j,izb) = 0.0
            EndIf
          EndDo
        EndDo
      EndDo
    Else

      ! Interpolate flux and neutrino temperature from time history
      !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
      !XDIR XPRESENT(mask,time,ltnu,fluxnu,th,nh,tmevnu,fluxcms) &
      !XDIR XPRIVATE(n)
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          Call nnu_flux(time(izb),n,ltnu(:,izb),fluxnu(:,izb), &
            th(:,izb),nh(izb),tmevnu(:,:,izb),fluxcms(:,:,izb))
        EndIf
      EndDo

      ! Compute neutrino cross sections
      !XDIR XLOOP_OUTER(2) XASYNC(gpu_queue) &
      !XDIR XPRESENT(mask,sigmanu,ltnu,fluxnu,nuspec,rate) &
      !XDIR XPRIVATE(it)
      Do izb = 1, nzbatchmx
        Do j = 1, nnuspec
          If ( mask(izb) ) Then

            If ( fluxnu(j,izb) > 0.0_dp ) Then
              Do i = 1, ntnu
                If ( ltnu(j,izb) <= ltnugrid(i) ) Exit
              EndDo
              it = i
            EndIf

            !XDIR XLOOP_INNER(1) &
            !XDIR XPRIVATE(ltnu1,ltnu2,lsigmanu1,lsigmanu2,rdltnu,rcsnu,xrate)
            Do k = 1, nnnu

              rate(k,j,izb) = 0.0_dp
              ! Neutral-current rows also receive the matching electron-flavor contribution.
              If ( fluxnu(j,izb) > 0.0_dp .and. ( nuspec(k) == j .or. &
                & ( nuspec(k) == 3 .and. j == 1 ) .or. ( nuspec(k) == 4 .and. j == 2 ) ) ) Then
                If ( it == 1 ) Then
                  rcsnu = sigmanu(k,1)
                ElseIf ( it > ntnu ) Then
                  rcsnu = sigmanu(k,ntnu)
                Else
                  ltnu1 = ltnugrid(it-1)
                  ltnu2 = ltnugrid(it)
                  lsigmanu1 = log(sigmanu(k,it-1))
                  lsigmanu2 = log(sigmanu(k,it))
                  rdltnu = (ltnu(j,izb)-ltnu1) / (ltnu2-ltnu1)
                  rcsnu = safe_exp( rdltnu*lsigmanu2 + (1.0_dp-rdltnu)*lsigmanu1 )
                EndIf
                xrate = fluxnu(j,izb)*rcsnu*1.0e-42_dp
                If ( xrate > 1.0e-80_dp ) Then
                  rate(k,j,izb) = xrate
                EndIf
              EndIf
            EndDo
          EndIf
        EndDo
      EndDo
    EndIf

    If ( idiag >= 6 ) Then
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(fluxnu,rate)
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          izone = szbatch + izb - 1
          Write(lun_diag,"(a,i5)") 'NNU',izone
          Write(lun_diag,"(a,2i5)") 'Nuspec,Nnnu',nnuspec,nnnu
          If ( ineutrino == 0 ) Then
            Write(lun_diag,"(a,4es23.15)") 'Nu Flux',(0.0_dp, j=1,nnuspec)
          Else
            Write(lun_diag,"(a,4es23.15)") 'Nu Flux',(fluxnu(j,izb), j=1,nnuspec)
          EndIf
          Write(lun_diag,"(i5,4es13.5)") (k, (rate(k,j,izb),j=1,nnuspec), k=1,nnnu)
        EndIf
      EndDo
    EndIf

    !XDIR XEXIT_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYOUT(rate) &
    !XDIR XDELETE(mask,time)
#if defined(XNET_OMP_OL)
    ! Finish tasks that use routine-local mappings before returning.
    !$omp taskwait depend(inout:gpu_queue)
#endif

    Return
  End Subroutine nnu_rate

  Subroutine nnu_finalize
    !-----------------------------------------------------------------------------------------------
    ! Release persistent history and reaction-data mappings before their CPU allocations.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: gpu_queue
    Implicit None
    Call nnu_history_finalize
    !XOMP parallel default(shared)
    If ( Allocated(ltnu) ) Then
      !XDIR XEXIT_DATA XASYNC(gpu_queue) &
      !XDIR XDELETE(ltnu,fluxnu,rnnu)
      !XDIR XWAIT_QUEUE(gpu_queue)
    EndIf
    If ( allocated(ltnu) ) Deallocate (ltnu)
    If ( allocated(fluxnu) ) Deallocate (fluxnu)
    If ( allocated(rnnu) ) Deallocate (rnnu)
    !XOMP end parallel

    If ( allocated(irl) ) Then
      !XDIR XEXIT_DATA XASYNC(gpu_queue) &
      !XDIR XDELETE(irl,nuspec)
    EndIf
    If ( allocated(sigmanu) ) Then
      !XDIR XEXIT_DATA XASYNC(gpu_queue) &
      !XDIR XDELETE(sigmanu)
    EndIf
    !XDIR XWAIT_QUEUE(gpu_queue)
    If ( allocated(irl) ) Deallocate (irl)
    If ( allocated(nuspec) ) Deallocate (nuspec)
    If ( allocated(sigmanu) ) Deallocate (sigmanu)
    Return
  End Subroutine nnu_finalize

End Module xnet_nnu
