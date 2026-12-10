!***************************************************************************************************
! xnet_eos_helm.F90 10/18/17
! Interface to HELMHOLTZ EoS.
! This file supplies EoS quantities for reaction-rate screening and self-heating.
!***************************************************************************************************

#include "xnet_macros.fh"

Module xnet_eos
  Use xnet_types, Only: dp
  Implicit None
  include 'vector_eos.dek'
  Real(dp), Allocatable :: ye(:), ytot(:), abar(:), zbar(:), z2bar(:), zibar(:), sratio(:)

  Interface eos_update
    Module Procedure eos_interface_scalar
    Module Procedure eos_interface_vector
  End Interface

  Interface eos_screen
    Module Procedure eos_screen_scalar
    Module Procedure eos_screen_vector
  End Interface

  Interface salpeter_ratio
    Module Procedure salpeter_ratio_scalar
    Module Procedure salpeter_ratio_vector
  End Interface

  !XOMP threadprivate(ye,ytot,abar,zbar,z2bar,zibar,sratio)

Contains

  Subroutine eos_initialize
    !-----------------------------------------------------------------------------------------------
    ! This routine updates the Equation of State for changes in temperature and density.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: nzbatchmx
    Implicit None

    Call read_helm_table

    !XOMP parallel default(shared)
    Allocate (ye(nzbatchmx))
    Allocate (ytot(nzbatchmx))
    Allocate (abar(nzbatchmx))
    Allocate (zbar(nzbatchmx))
    Allocate (z2bar(nzbatchmx))
    Allocate (zibar(nzbatchmx))
    Allocate (sratio(nzbatchmx))
    ye = 0.0
    ytot = 0.0
    abar = 0.0
    zbar = 0.0
    z2bar = 0.0
    zibar = 0.0
    sratio = 0.0

    !XOMP end parallel

    Return
  End Subroutine eos_initialize

  Subroutine eosx(t9,rho,ye,abar,zbar,cv,etae,detaedt9)
    !-----------------------------------------------------------------------------------------------
    ! This routine interfaces with and calls the underlying EoS.
    !-----------------------------------------------------------------------------------------------
    Use xnet_constants, Only: amu
    Use xnet_controls, Only: iheat, iscrn, iweak0
    Use xnet_types, Only: dp
    Implicit None

    ! Input variables
    Real(dp), Intent(in) :: t9, rho, ye, abar, zbar

    ! Ouput variables
    Real(dp), Intent(out) :: cv, etae, detaedt9

    cv = 0.0
    etae = 0.0
    detaedt9 = 0.0
    If ( iscrn > 0 .or. iheat > 0 .or. abs(iweak0) == 2 ) Then

      ! Load input variables for the eos
      jlo_eos = 1
      jhi_eos = 1
      den_row(1) = rho
      temp_row(1) = t9*1e9
      abar_row(1) = abar
      zbar_row(1) = ye*abar

      ! Call the eos
      Call helmeos

      ! Convert units from ergs/g to MeV/nucleon and K to GK
      cv = cv_row(1) * amu * 1e9
      etae = etaele_row(1)
      detaedt9 = detat_row(1) * 1e9
    EndIf

    Return
  End Subroutine eosx

  Subroutine eos_interface_scalar(t9,rho,y,ye,cv,etae,detaedt9,xext,aext,zext)
    !-----------------------------------------------------------------------------------------------
    ! This routine updates the equation of state for changes in temperature and density.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny
    Use xnet_abundances, Only: y_moment
    Use xnet_controls, Only: idiag, lun_diag
    Use xnet_types, Only: dp
    Implicit None

    ! Input variables
    Real(dp), Intent(in) :: t9, rho, y(ny), xext, aext, zext

    ! Ouput variables
    Real(dp), Intent(out) :: ye, cv, etae, detaedt9

    ! Local variables
    Real(dp) :: ytot, abar, zbar, z2bar, zibar

    ! Calculate Ye
    Call y_moment(y,ye,ytot,abar,zbar,z2bar,zibar,xext,aext,zext)

    ! Call the eos
    Call eosx(t9,rho,ye,abar,zbar,cv,etae,detaedt9)

    If ( idiag >= 3 ) Write(lun_diag,"(a,6es23.15)") 'EOS',t9,rho,ye,cv,etae,detaedt9

    Return
  End Subroutine eos_interface_scalar

  Subroutine eos_interface_vector(t9,rho,y,ye,cv,etae,detaedt9,xext,aext,zext,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This routine updates the equation of state for changes in temperature and density.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny
    Use xnet_abundances, Only: y_moment
    Use xnet_controls, Only: idiag, lun_diag, lzactive, nzbatchmx
    Use xnet_types, Only: dp
    Implicit None

    ! Input variables
    Real(dp), Intent(in) :: t9(nzbatchmx), rho(nzbatchmx), y(ny,nzbatchmx)
    Real(dp), Intent(in) :: xext(nzbatchmx), aext(nzbatchmx), zext(nzbatchmx)

    ! Ouput variables
    Real(dp), Intent(out) :: ye(nzbatchmx), cv(nzbatchmx)
    Real(dp), Intent(out) :: etae(nzbatchmx), detaedt9(nzbatchmx)

    ! Optional variables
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

    ! Calculate Ye
    Call y_moment(y,ye,ytot, &
      & abar,zbar,z2bar,zibar, &
      & xext,aext,zext,mask_in = mask_in)

    ! Call the eos
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        Call eosx(t9(izb),rho(izb),ye(izb),abar(izb),zbar(izb),cv(izb),etae(izb),detaedt9(izb))
      EndIf
    EndDo

    If ( idiag >= 3 ) Then
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          Write(lun_diag,"(a,6es23.15)") 'EOS',t9(izb),rho(izb),ye(izb),cv(izb),etae(izb),detaedt9(izb)
        EndIf
      EndDo
    EndIf

    Return
  End Subroutine eos_interface_vector

  Subroutine eos_screen_scalar(t9,rho,y,etae,detaedt9,ztilde,zinter,lambda0,gammae,dztildedt9,xext,aext,zext)
    !-----------------------------------------------------------------------------------------------
    ! This routine uses the current composition and prior updates to the Equation of State to
    ! calculate the factors needed for screening.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny
    Use xnet_abundances, Only: y_moment
    Use xnet_controls, Only: idiag, iheat, lun_diag
    Use xnet_types, Only: dp
    Use xnet_util, Only: plasma
    Implicit None

    ! Input variables
    Real(dp), Intent(in) :: t9, rho, y(ny), etae, detaedt9, xext, aext, zext

    ! Output variables
    Real(dp), Intent(out) :: ztilde, zinter, lambda0, gammae, dztildedt9

    ! Local variables
    Real(dp) :: ye, ytot, abar, zbar, z2bar, zibar
    Real(dp) :: sratio

    ! Calculate Ye and other needed moments of the abundance distribution
    Call y_moment(y,ye,ytot,abar,zbar,z2bar,zibar,xext,aext,zext)

    ! Calculate ratio f'/f for electrons (Salpeter, Eq. 24; DGC, Eq. 5)
    Call salpeter_ratio(etae,sratio,dztildedt9)
    ztilde = sqrt(z2bar + zbar*sratio) ! DGC, Eq. 4
    dztildedt9 = 0.5*zbar/ztilde * dztildedt9*detaedt9

    ! Calculate plasma quantities
    Call plasma(t9,rho,ytot,ye,zbar,zibar,ztilde,zinter,lambda0,gammae)
    If ( idiag >= 3 ) Write(lun_diag,"(a14,9es23.15)") 'EOS Screen', &
      & t9,rho,ye,z2bar,zbar,sratio,ztilde,ztilde*lambda0,gammae

    Return
  End Subroutine eos_screen_scalar

  Subroutine eos_screen_vector(t9,rho,y,etae,detaedt9,ztilde,zinter,lambda0,gammae,dztildedt9,xext,aext,zext,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This routine uses the current composition and prior updates to the Equation of State to
    ! calculate the factors needed for screening.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny
    Use xnet_abundances, Only: y_moment
    Use xnet_controls, Only: idiag, lun_diag, lzactive, nzbatchmx
    Use xnet_types, Only: dp
    Use xnet_util, Only: plasma
    Implicit None

    ! Input variables
    Real(dp), Intent(in) :: t9(nzbatchmx), rho(nzbatchmx), y(ny,nzbatchmx)
    Real(dp), Intent(in) :: etae(nzbatchmx), detaedt9(nzbatchmx)
    Real(dp), Intent(in) :: xext(nzbatchmx), aext(nzbatchmx), zext(nzbatchmx)

    ! Output variables
    Real(dp), Intent(out) :: ztilde(nzbatchmx), zinter(nzbatchmx)
    Real(dp), Intent(out) :: lambda0(nzbatchmx), gammae(nzbatchmx)
    Real(dp), Intent(out) :: dztildedt9(nzbatchmx)

    ! Optional variables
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

    ! Calculate Ye
    Call y_moment(y,ye,ytot, &
      & abar,zbar,z2bar,zibar, &
      & xext,aext,zext,mask_in = mask_in)

    ! Calculate ratio f'/f for electrons (Salpeter, Eq. 24; DGC, Eq. 5)
    Call salpeter_ratio(etae,sratio,dztildedt9,mask_in = mask_in)

    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        ztilde(izb) = sqrt(z2bar(izb) + sratio(izb)*zbar(izb)) ! DGC, Eq. 4
        dztildedt9(izb) = 0.5*zbar(izb)/ztilde(izb) * dztildedt9(izb)*detaedt9(izb)

        ! Calculate plasma quantities
        Call plasma(t9(izb),rho(izb),ytot(izb),ye(izb),zbar(izb), &
          & zibar(izb),ztilde(izb),zinter(izb),lambda0(izb),gammae(izb))
      EndIf
    EndDo
    If ( idiag >= 3 ) Then
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          Write(lun_diag,"(a14,9es23.15)") 'EOS Screen', &
            & t9(izb),rho(izb),ye(izb),z2bar(izb),zbar(izb),sratio(izb), &
            & ztilde(izb),ztilde(izb)*lambda0(izb),gammae(izb)
        EndIf
      EndDo
    EndIf

    Return
  End Subroutine eos_screen_vector

  Subroutine salpeter_ratio_scalar(eta,ratio,dratiodeta)
    !-----------------------------------------------------------------------------------------------
    ! This routine calculates the Salpeter (1954) ratio f'/f(eta) needed for electron screening.
    ! eta is the ratio of electron chemical potential to kT.
    ! f'/f is also defined as theta_e in DeWitt+ (1973).
    !
    ! Calculation uses Fermi function relation d/dx f_(k+1) = (k+1) f_k and the rational function
    ! expansions of Fukushima (2015; AMC 259 708) for the F-D integrals of order 1/2, -1/2, and -3/2.
    !-----------------------------------------------------------------------------------------------
    Use fd, Only: fdm1h, fd1h, fdm3h
    Use xnet_controls, Only: iheat
    Use xnet_types, Only: dp
    Implicit None

    ! Input variables
    Real(dp), Intent(in) :: eta

    ! Output variables
    Real(dp), Intent(out) :: ratio, dratiodeta

    ! Local variables
    Real(dp) :: fermip, fermim
    Real(dp) :: dfmdeta, dfpdeta

    ! Calculate f_(-1/2) and f_(1/2)
    fermim = fdm1h(eta)
    fermip = fd1h(eta)

    ! Evalutate the Salpeter ratio (extra factor of 1/2 from FD integral definition)
    ratio = 0.5 * fermim/fermip
    If ( iheat > 0 ) Then
      dfmdeta = -0.5 * fdm3h(eta)
      dfpdeta = +0.5 * fermim
      dratiodeta = ratio * (dfmdeta/fermim - dfpdeta/fermip)
    Else
      dratiodeta = 0.0
    EndIf

    Return
  End Subroutine salpeter_ratio_scalar

  Subroutine salpeter_ratio_vector(eta,ratio,dratiodeta,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This routine calculates the Salpeter (1954) ratio f'/f(eta) needed for electron screening.
    ! eta is the ratio of electron chemical potential to kT.
    ! f'/f is also defined as theta_e in DeWitt+ (1973).
    !
    ! Calculation uses Fermi function relation d/dx f_(k+1) = (k+1) f_k and the rational function
    ! expansions of Fukushima (2015; AMC 259 708) for the F-D integrals of order 1/2, -1/2, and -3/2.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: lzactive, nzbatchmx
    Use xnet_types, Only: dp
    Implicit None

    ! Input variables
    Real(dp), Intent(in) :: eta(nzbatchmx)

    ! Output variables
    Real(dp), Intent(out) :: ratio(nzbatchmx), dratiodeta(nzbatchmx)

    ! Optional variables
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

    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        Call salpeter_ratio_scalar(eta(izb),ratio(izb),dratiodeta(izb))
      EndIf
    EndDo

    Return
  End Subroutine salpeter_ratio_vector

  Subroutine eos_finalize
    !-----------------------------------------------------------------------------------------------
    ! Release composition work arrays.
    !-----------------------------------------------------------------------------------------------
    Implicit None
    !XOMP parallel default(shared)
    If ( Allocated(ye) ) Deallocate (ye)
    If ( Allocated(ytot) ) Deallocate (ytot)
    If ( Allocated(abar) ) Deallocate (abar)
    If ( Allocated(zbar) ) Deallocate (zbar)
    If ( Allocated(z2bar) ) Deallocate (z2bar)
    If ( Allocated(zibar) ) Deallocate (zibar)
    If ( Allocated(sratio) ) Deallocate (sratio)
    !XOMP end parallel

    Return
  End Subroutine eos_finalize

End Module xnet_eos
