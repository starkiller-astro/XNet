!***************************************************************************************************
! xnet_ffn.f90 10/18/17
! This file contains reaction data structures for Fuller, Fowler, Neuman (FFN; 1982,1985) formated
! weak reactions and routines to read the data and calculate the reaction rates.
!***************************************************************************************************

#include "xnet_macros.fh"

Module xnet_ffn
  !-------------------------------------------------------------------------------------------------
  ! This module contains the data to calculate FFN formatted weak reactions.
  !-------------------------------------------------------------------------------------------------
  Use xnet_types, Only: dp
  Implicit None
  Integer, Parameter  :: nt9grid = 13             ! Number of temperature grid points per rate
  Integer, Parameter  :: nenegrid = 11            ! Number of electron density grid points per rate
  Integer, Parameter  :: ngrid = nt9grid*nenegrid ! Total number of grid points per rate
  Real(dp), Parameter :: t9grid(nt9grid) = &      ! Temperature grid for FFN rate data
    & (/ 0.01, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0, 100.0 /)
  Real(dp), Parameter :: enegrid(nenegrid) = &    ! Electron density grid for FFN rate data
    & (/ 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0 /)
  Real(dp), Allocatable :: ffn_ec(:,:), ffn_beta(:,:) ! dim(nffn,ngrid)
  Real(dp), Allocatable :: ffnsum(:,:), ffnenu(:,:)   ! dim(nffn,ngrid)
  Real(dp), Allocatable :: qkffn(:,:)                 ! Neutrino energy losses
  Real(dp), Allocatable :: ffn_qval(:)
  Real(dp), Allocatable :: phasei(:,:), dphaseidt9(:,:) ! dim(nffn,ngrid)
  Integer, Allocatable :: has_logft(:)

  Real(dp), Allocatable :: rffn(:,:)              ! FFN reaction rates
  Real(dp), Allocatable :: dlnrffndt9(:,:)        ! log FFN reaction rates

  Real(dp), Parameter :: lqkmin = -90.0, qkmin = 1.0e-90
  Real(dp), Parameter :: lrfmin = -30.0, rfmin = 1.0e-30

  !XOMP threadprivate(qkffn,phasei,dphaseidt9,rffn,dlnrffndt9)

Contains

  Subroutine ffn_workspace_initialize(nffn)
    !-----------------------------------------------------------------------------------------------
    ! Allocate per-zone FFN rate arrays on each thread and establish persistent device mappings.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: nzbatchmx, gpu_queue
    Implicit None
    Integer, Intent(in) :: nffn

    !XOMP parallel default(shared)
    If ( nffn > 0 ) Then
      Allocate (qkffn(0:nffn,nzbatchmx))
    Else
      Allocate (qkffn(1,nzbatchmx))
    EndIf
    Allocate (phasei(max(1,nffn),nzbatchmx),dphaseidt9(max(1,nffn),nzbatchmx))
    Allocate (rffn(max(1,nffn),nzbatchmx),dlnrffndt9(max(1,nffn),nzbatchmx))
    qkffn = 0.0
    phasei = 0.0
    dphaseidt9 = 0.0
    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(qkffn,phasei,dphaseidt9) &
    !XDIR XCREATE(rffn,dlnrffndt9)
    !XDIR XWAIT_QUEUE(gpu_queue)
    !XOMP end parallel
    Return
  End Subroutine ffn_workspace_initialize


  Subroutine read_ffn_data(nffn,data_dir)
    !-----------------------------------------------------------------------------------------------
    ! This routine decides whether to call the standard read or the logft table read
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: iweak0
    Implicit None

    ! Input variables
    Integer, Intent(in)  :: nffn
    Character(*), Intent(in) :: data_dir

    Allocate (has_logft(nffn))
    has_logft = 0

    Allocate (ffnsum(nffn,ngrid),ffnenu(nffn,ngrid))
    Allocate (ffn_ec(nffn,ngrid),ffn_beta(nffn,ngrid))
    Allocate (ffn_qval(nffn))
    ffnsum = 0.0
    ffnenu = 0.0
    ffn_ec = 0.0
    ffn_beta = 0.0
    ffn_qval = 0.0

    If ( abs(iweak0) == 2 ) Then  ! Allows to use -2 for weak interactions only
      Call read_ffn_data_logft(nffn,data_dir)
    Else
      Call read_ffn_data_table(nffn,data_dir)
    EndIf

  End Subroutine read_ffn_data

  Subroutine read_ffn_data_table(nffn,data_dir)
    !-----------------------------------------------------------------------------------------------
    ! This routine allocates and loads the data structures for FFN reaction rates.
    !-----------------------------------------------------------------------------------------------
    Implicit None

    ! Input variables
    Integer, Intent(in)  :: nffn
    Character(*), Intent(in) :: data_dir

    ! Local variables
    Integer :: i, j, lun_ffn

    Open(newunit=lun_ffn, file=trim(data_dir)//"/netweak", status='old', action='read')
    Do i = 1, nffn
      Read(lun_ffn,*)
      Read(lun_ffn,*) (ffnsum(i,j), ffnenu(i,j), j=1,ngrid)
    EndDo
    Close(lun_ffn)

    Return
  End Subroutine read_ffn_data_table

  Subroutine read_ffn_data_logft(nffn,data_dir)
    !-----------------------------------------------------------------------------------------------
    ! This routine allocates and loads the data structures for FFN reaction rates.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: lun_diag
    Implicit None

    ! Input variables
    Integer, Intent(in)  :: nffn
    Character(*), Intent(in) :: data_dir

    ! Local variables
    Integer :: i, j, lun_ffn
    Character(6) :: nuc1,nuc2
    Character(3) :: desc
    Real(dp) :: qval_in

    Open(newunit=lun_ffn, file=trim(data_dir)//"/netweak", status='old')
    Do i = 1, nffn
      Read(lun_ffn,*)  nuc1, nuc2,desc, ffn_qval(i)

      If ( desc == 'ft+' ) Then
        has_logft(i) = 2 ! positron capture
      ElseIf ( desc == 'ft-' ) Then
        has_logft(i) = 1 ! electron capture
      Else
        has_logft(i) = 0
      EndIf

      ! Read logft, beta-decay rate and sum.
      Read(lun_ffn,*) (ffn_beta(i,j),ffn_ec(i,j),ffnsum(i,j), ffnenu(i,j), j=1,ngrid)
    EndDo
    Close(lun_ffn)

    Do i = 1, nffn
      Do j = 1, ngrid
        If ( ffn_ec(i,j) < lrfmin ) ffn_ec(i,j) = 99.0
      EndDo
    EndDo

    Return
  End Subroutine read_ffn_data_logft

  Subroutine ffn_rate(nffn,t9,ene,rf,dlnrfdt9,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This routine calculates the reaction rates for FFN weak rates
    !-----------------------------------------------------------------------------------------------
    Use xnet_constants, Only: ln_2, ln_10, bok, m_e
    Use xnet_controls, Only: idiag, iheat, lun_diag, lzactive, gpu_queue, nzbatchmx
    Use xnet_conditions, Only: etae, detaedt9
    Use xnet_types, Only: dp
    Implicit None

    ! Input variables
    Integer, Intent(in)  :: nffn              ! Number of FFN rates
    Real(dp), Intent(in) :: t9(nzbatchmx)   ! Temperature [GK]
    Real(dp), Intent(in) :: ene(nzbatchmx)  ! Electron Density [g cm^{-3}]

    ! Output variables
    Real(dp), Intent(out) :: rf(nffn,nzbatchmx)       ! Temperature and density dependent FFN rates
    Real(dp), Intent(out) :: dlnrfdt9(nffn,nzbatchmx) ! Temperature and density dependent log FFN rate derivatives

    ! Optional variables
    Logical, Optional, Target, Intent(in) :: mask_in(nzbatchmx)

    ! Local variables
    Real(dp) :: r1, r2, dr1, dr2, dr1_ec, dr2_ec
    Real(dp) :: qdr1, qdr2, qr1, qr2, qk
    Real(dp) :: rf_beta, rf_ec, cheme, dchemedt9
    Real(dp) :: enel, dt9, dene, rdt9, rdene, drbeta_dt, drec_dt, table_slope
    Integer :: i, izb, k, le1, i1, i2, i3, i4
    Integer :: lt1(nzbatchmx)
    Logical, Pointer :: mask(:)

    If ( present(mask_in) ) Then
      mask => mask_in
    Else
      mask => lzactive
    EndIf
    If ( .not. any(mask) ) Return

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCREATE(rf,dlnrfdt9,lt1) &
    !XDIR XCOPYIN(mask,t9,ene)

    ! Phase space uses the actual state, independently of held logft table values.
    ! Pre-calculate phase space integrals and derivatives
    !XDIR XLOOP(2) XASYNC(gpu_queue) &
    !XDIR XPRESENT(mask,t9,etae,detaedt9,has_logft,ffn_qval,phasei,dphaseidt9) &
    !XDIR XPRIVATE(cheme,dchemedt9)
    Do izb = 1, nzbatchmx
      Do k = 1, nffn
        If ( mask(izb) .and. has_logft(k) > 0 ) Then
          ! The EOS gives kinetic electron degeneracy. Total lepton potentials
          ! are opposite in pair equilibrium, including the rest mass.
          cheme = m_e + bok*t9(izb)*etae(izb)
          dchemedt9 = bok*(etae(izb) + t9(izb)*detaedt9(izb))
          If ( has_logft(k) == 2 ) Then  ! positron capture
            cheme = -cheme
            dchemedt9 = -dchemedt9
          EndIf
          Call effphase(t9(izb),cheme,dchemedt9,ffn_qval(k),phasei(k,izb),dphaseidt9(k,izb))
        EndIf
      EndDo
    EndDo

    !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
    !XDIR XPRESENT(mask,t9,lt1)
    Do izb = 1, nzbatchmx
      ! Keep inactive indices valid when interpolation is hoisted before its mask.
      lt1(izb) = 1
      If ( mask(izb) ) Then

        ! Find the temperature grid point
        !XDIR XLOOP_SERIAL(1)
        Do i = 1, nt9grid
          If ( t9(izb) <= t9grid(i) ) Exit
        EndDo
        lt1(izb) = min(max(i-1,1),nt9grid-1)
      End If
    End Do

    !XDIR XLOOP(2) XASYNC(gpu_queue) &
    !XDIR XPRESENT(mask,t9,lt1,ene,rf,dlnrfdt9,has_logft,ffnsum,ffn_ec,ffn_beta) &
    !XDIR XPRESENT(ffnenu,qkffn,phasei,dphaseidt9) &
    !XDIR XPRIVATE(enel,le1,dt9,rdt9,dene,rdene,i1,i2,i3,i4,table_slope) &
    !XDIR XPRIVATE(dr1,dr2,r1,r2,dr1_ec,dr2_ec,rf_ec,rf_beta,drbeta_dt,drec_dt) &
    !XDIR XPRIVATE(qdr1,qdr2,qr1,qr2,qk)
    Do izb = 1, nzbatchmx
      Do k = 1, nffn
        If ( mask(izb) ) Then

          ! Find the density grid point (on log grid)
          enel = min(max(log10(ene(izb)),enegrid(1)),enegrid(nenegrid))
          le1 = min(max(int(enel),1),nenegrid-1)

          ! Hold the nearest table edge outside either grid, without extrapolation.
          ! At a temperature endpoint retain the adjacent interior derivative.
          table_slope = 1.0_dp
          If ( t9(izb) < t9grid(1) .or. t9(izb) > t9grid(nt9grid) ) table_slope = 0.0_dp

          ! Bi-linear interpolation
          dt9 = t9grid(lt1(izb)+1) - t9grid(lt1(izb))
          rdt9 = min(max((t9(izb) - t9grid(lt1(izb))) / dt9,0.0_dp),1.0_dp)
          dene = enegrid(le1+1) - enegrid(le1)
          rdene = (enel - enegrid(le1)) / dene
          i1 = nt9grid*(le1-1) + lt1(izb)
          i2 = i1 + 1
          i3 = nt9grid*le1 + lt1(izb)
          i4 = i3 + 1

          qdr1 = ffnenu(k,i2) - ffnenu(k,i1)
          qdr2 = ffnenu(k,i4) - ffnenu(k,i3)
          qr1 = ffnenu(k,i1) + rdt9*qdr1
          qr2 = ffnenu(k,i3) + rdt9*qdr2
          qk = qr1 + rdene*(qr2 - qr1)
          If ( qk > lqkmin ) Then
            qkffn(k,izb) = 10.0**qk
          Else
            qkffn(k,izb) = 0.0
          EndIf

          If ( has_logft(k) > 0 ) Then

            dr1_ec = ffn_ec(k,i2) - ffn_ec(k,i1)
            dr2_ec = ffn_ec(k,i4) - ffn_ec(k,i3)
            r1 = ffn_ec(k,i1) + rdt9*dr1_ec
            r2 = ffn_ec(k,i3) + rdt9*dr2_ec
            rf_ec = r1 + rdene*(r2 - r1) ! logft
            If ( phasei(k,izb) > rfmin .and. rf_ec > lrfmin ) then
              rf_ec = ln_2 * phasei(k,izb) / 10.0**rf_ec ! turn into rate
            Else
              rf_ec = 0.0
            EndIf

            dr1 = ffn_beta(k,i2) - ffn_beta(k,i1)
            dr2 = ffn_beta(k,i4) - ffn_beta(k,i3)
            r1 = ffn_beta(k,i1) + rdt9*dr1
            r2 = ffn_beta(k,i3) + rdt9*dr2
            rf_beta = r1 + rdene*(r2 - r1)
            If ( rf_beta > lrfmin ) Then
              rf_beta = 10.0**rf_beta
            Else
              rf_beta = 0.0
            EndIf

            rf(k,izb) = rf_beta + rf_ec

            If ( rf_beta < rfmin .and. rf_ec < rfmin ) Then
              rf(k,izb) = 0.0
              dlnrfdt9(k,izb) = 0.0
            Else
              If (rf_ec < rfmin) Then
                dlnrfdt9(k,izb) = ln_10 * ( rdene*dr2 + (1.0-rdene)*dr1 ) * table_slope / dt9
              Else
                drbeta_dt = rf_beta*ln_10 * ( rdene*dr2 + (1.0-rdene)*dr1 ) * table_slope / dt9
                drec_dt = rf_ec * ( -ln_10 * ( rdene*dr2_ec + (1.0-rdene)*dr1_ec ) * table_slope / dt9 &
                  & + dphaseidt9(k,izb) / phasei(k,izb) )
                dlnrfdt9(k,izb) = ( drbeta_dt + drec_dt ) / rf(k,izb)
              EndIf
            EndIf
          Else
            dr1 = ffnsum(k,i2) - ffnsum(k,i1)
            dr2 = ffnsum(k,i4) - ffnsum(k,i3)
            r1 = ffnsum(k,i1) + rdt9*dr1
            r2 = ffnsum(k,i3) + rdt9*dr2
            rf(k,izb) = r1 + rdene*(r2 - r1)
            If ( rf(k,izb) < lrfmin ) Then
              rf(k,izb) = 0.0
              dlnrfdt9(k,izb) = 0.0
            Else
              rf(k,izb) = 10.0**rf(k,izb)
              dlnrfdt9(k,izb) = ln_10 * ( rdene*dr2 + (1.0-rdene)*dr1 ) * table_slope / dt9
            EndIf
          EndIf
        EndIf
      EndDo
    EndDo

    If ( idiag >= 5 ) Then
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(rf,dlnrfdt9,phasei,dphaseidt9)
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          Do k = 1, nffn
            If ( has_logft(k) > 0 ) Then
              Write(lun_diag,"(a,i5,4es23.15)") "FFN rate, deriv., phase space: ", &
                & k,rf(k,izb),dlnrfdt9(k,izb),phasei(k,izb),dphaseidt9(k,izb)
            EndIf
          EndDo
        EndIf
      EndDo
    EndIf

    !XDIR XEXIT_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYOUT(rf,dlnrfdt9) &
    !XDIR XDELETE(lt1) &
    !XDIR XDELETE(mask,t9,ene)
#if defined(XNET_OMP_OL)
    ! Finish tasks that use routine-local mappings before returning.
    !$omp taskwait depend(inout:gpu_queue)
#endif

    Return
  End Subroutine ffn_rate

  Subroutine effphase(t9,chem,dchemdt9,qec,phasei,dphaseidt9)
    !-----------------------------------------------------------------------------------------------
    ! Routine to calculate the electron/positron capture phase space factors and derivatives w.r.t.
    ! temperature using the FD integrals of Fuller, Fowler & Newman (1985, ApJ 293, 1).
    !-----------------------------------------------------------------------------------------------
    Use xnet_constants, Only: m_e, bok
    Use xnet_types, Only: dp
    Use fd, Only: fd0h, fd2h, fd4h, fd6h, fd8h
    Implicit None
    !XDIR XROUTINE_SEQ

    ! Input variables
    Real(dp), Intent(in) :: t9, qec
    Real(dp), Intent(in) :: chem       ! Signed total incident lepton chemical potential [MeV]
    Real(dp), Intent(in) :: dchemdt9   ! Temperature derivative at fixed density and composition [MeV/GK]

    ! Output variables
    Real(dp), Intent(out) :: phasei, dphaseidt9

    ! Local variables
    Real(dp) :: beta, zeta, tbe, eta, xi, dxidt9, factor, dfactordt9, phi, dphidt9
    Real(dp) :: fd0, fd1, fd2, fd3, fd4, df0_dxi
    Real(dp) :: a0, a1, a2, a3, a4

    ! Define convenient variables
    beta = 1.0 / ( bok * t9 )
    factor = 1.0 / ( beta * m_e )**5
    dfactordt9 = 5.0 * factor / t9
    eta = chem * beta
    zeta = beta * qec

    ! In this case, when the q-value is effectively positive,
    ! the lower integration limit of the Fermi integrals
    ! is not equal to the energy-offset by the Q-value.
    If ( qec > -m_e ) Then

      tbe = beta * m_e
      xi  = eta - tbe
      dxidt9 = beta*dchemdt9 - xi/t9

      ! Coefficients
      a4 = 1.0
      a3 = 4.0*tbe+ 2.0*zeta
      a2 = 6.0*tbe**2 + 6.0*tbe*zeta + zeta**2
      a1 = 4.0*tbe**3 + 6.0*tbe**2*zeta + 2.0*tbe*zeta**2
      a0 = tbe**4 + 2.0*tbe**3*zeta + tbe**2*zeta**2

      ! Fermi integrals
      fd4 = fd8h(xi)
      fd3 = fd6h(xi)
      fd2 = fd4h(xi)
      fd1 = fd2h(xi)
      fd0 = fd0h(xi)
      ! dF0/dxi, written with nonpositive exponents for cold captures.
      df0_dxi = exp(-abs(xi))
      df0_dxi = merge(1.0_dp,df0_dxi,xi >= 0.0_dp) / (1.0_dp + df0_dxi)

      ! Phase space factor
      phi = ( a0*fd0 + a1*fd1 + a2*fd2 + a3*fd3 + a4*fd4 )

      ! Differentiate the Fermi integrals through xi and the coefficients through 1/T9.
      dphidt9 = dxidt9*(4.0*fd3 + 3.0*a3*fd2 + 2.0*a2*fd1 + a1*fd0 + a0*df0_dxi) &
        & - (a3*fd3 + 2.0*a2*fd2 + 3.0*a1*fd1 + 4.0*a0*fd0)/t9

    Else

      ! This is the more common electron capture rate with
      ! negative effective Q-value

      ! Fermi integrals
      xi  = eta + zeta
      dxidt9 = beta*dchemdt9 - xi/t9
      fd4 = fd8h(xi)
      fd3 = fd6h(xi)
      fd2 = fd4h(xi)
      fd1 = fd2h(xi)

      ! Phase space factor
      phi = ( fd4 - 2.0*zeta*fd3 + zeta**2*fd2 )

      ! Calculate the derivative w.r.t temperature
      dphidt9 = dxidt9*(4.0*fd3 - 6.0*zeta*fd2 + 2.0*zeta**2*fd1) &
        & - (-2.0*zeta*fd3 + 2.0*zeta**2*fd2)/t9

    EndIf

    ! Phase space factor and derivative
    phasei = factor * phi
    dphaseidt9 = phi*dfactordt9 + dphidt9*factor

    Return
  End Subroutine effphase

  Subroutine ffn_finalize
    !-----------------------------------------------------------------------------------------------
    ! Remove device mappings before releasing FFN tables and rate work arrays.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: gpu_queue
    Implicit None
    !XOMP parallel default(shared)
    If ( Allocated(qkffn) ) Then
      !XDIR XEXIT_DATA XASYNC(gpu_queue) &
      !XDIR XDELETE(qkffn,phasei,dphaseidt9,rffn,dlnrffndt9)
      !XDIR XWAIT_QUEUE(gpu_queue)
    EndIf
    If ( Allocated(qkffn) ) Deallocate (qkffn)
    If ( Allocated(phasei) ) Deallocate (phasei)
    If ( Allocated(dphaseidt9) ) Deallocate (dphaseidt9)
    If ( Allocated(rffn) ) Deallocate (rffn)
    If ( Allocated(dlnrffndt9) ) Deallocate (dlnrffndt9)
    !XOMP end parallel

    If ( Allocated(ffnsum) ) Then
      !XDIR XEXIT_DATA XASYNC(gpu_queue) &
      !XDIR XDELETE(ffnsum,ffnenu,has_logft,ffn_ec,ffn_beta,ffn_qval)
      !XDIR XWAIT_QUEUE(gpu_queue)
    EndIf
    If ( Allocated(ffn_ec) ) Deallocate (ffn_ec)
    If ( Allocated(ffn_beta) ) Deallocate (ffn_beta)
    If ( Allocated(ffnsum) ) Deallocate (ffnsum)
    If ( Allocated(ffnenu) ) Deallocate (ffnenu)
    If ( Allocated(ffn_qval) ) Deallocate (ffn_qval)
    If ( Allocated(has_logft) ) Deallocate (has_logft)
    Return
  End Subroutine ffn_finalize

End Module xnet_ffn
