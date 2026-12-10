Module eos_component_fixture
  Use nuclear_data, Only: aa, nname, ny, zz, zz2, zz53, zzi
  Use xnet_constants, Only: five3rd, thbim1
  Use xnet_controls, Only: lzactive, nzbatchmx
  Use xnet_eos, Only: eos_initialize
  Use xnet_types, Only: dp
  Implicit None
  Private

  Integer, Parameter, Public :: nstate = 5
  Integer, Parameter, Public :: nzone = 3
  Character(32), Public :: effectiveness_mutation = ''

  Public :: initialize_component
  Public :: set_interface_fixture
  Public :: set_scientific_fixture

Contains

  Subroutine initialize_component
    Implicit None

    Integer :: length, status

    ny = 4
    nzbatchmx = nzone


    Allocate (aa(ny),zz(ny),zz2(ny),zz53(ny),zzi(ny),nname(ny),lzactive(nzone))
    nname = (/ 'p    ', 'he4  ', 'c12  ', 'fe56 ' /)
    aa = (/ 1.0_dp, 4.0_dp, 12.0_dp, 56.0_dp /)
    zz = (/ 1.0_dp, 2.0_dp, 6.0_dp, 26.0_dp /)
    zz2 = zz**2
    zz53 = zz**five3rd
    zzi = zz**thbim1
    lzactive = .True.

    Call get_environment_variable('XNET_EOS_MUTATION',effectiveness_mutation, &
      & length=length,status=status)
    If ( status /= 0 ) effectiveness_mutation = ''
    Call eos_initialize

    Return
  End Subroutine initialize_component

  Subroutine set_interface_fixture(t9,rho,y,xext,aext,zext,mask)
    Implicit None

    Logical, Intent(out) :: mask(nzone)
    Real(dp), Intent(out) :: aext(nzone), rho(nzone), t9(nzone), xext(nzone)
    Real(dp), Intent(out) :: y(4,nzone), zext(nzone)

    t9 = (/ 0.08_dp, 0.9_dp, 3.0_dp /)
    rho = (/ 2.0e4_dp, 4.0e7_dp, 1.0e9_dp /)
    y = 0.0_dp
    y(:,1) = (/ 0.60_dp, 0.36_dp/4.0_dp, 0.04_dp/12.0_dp, 0.0_dp /)
    y(2,2) = 0.25_dp
    y(3,3) = 0.40_dp/12.0_dp
    y(4,3) = 0.60_dp/56.0_dp
    xext = 0.0_dp
    aext = 1.0_dp
    zext = 0.0_dp
    mask = (/ .True., .False., .True. /)
    If ( trim(effectiveness_mutation) == 'mask' ) mask(2) = .True.

    Return
  End Subroutine set_interface_fixture

  Subroutine set_scientific_fixture(t9,rho,y)
    Implicit None

    Real(dp), Intent(out) :: rho(nstate), t9(nstate), y(4,nstate)

    t9 = (/ 0.032_dp, 0.17_dp, 0.8_dp, 4.0_dp, 9.0_dp /)
    rho = (/ 2.5e2_dp, 3.0e6_dp, 2.0e9_dp, 7.0e7_dp, 1.0e10_dp /)
    y = 0.0_dp
    y(:,1) = (/ 0.70_dp, 0.28_dp/4.0_dp, 0.02_dp/12.0_dp, 0.0_dp /)
    y(2,2) = 0.25_dp
    y(3,3) = 1.0_dp/12.0_dp
    y(4,4) = 1.0_dp/56.0_dp
    y(3,5) = 0.50_dp/12.0_dp
    y(4,5) = 0.50_dp/56.0_dp

    Return
  End Subroutine set_scientific_fixture

End Module eos_component_fixture

Module test_eos_contracts
  Use, Intrinsic :: ieee_arithmetic, Only: ieee_is_finite
  Use eos_component_fixture, Only: effectiveness_mutation, nstate, nzone, &
    & set_interface_fixture, set_scientific_fixture
  Use testdrive, Only: check, error_type, new_unittest, unittest_type
  Use xnet_constants, Only: amu
  Use xnet_eos, Only: eos_update, eos_screen
  Use xnet_types, Only: dp
  Implicit None
  Private

  Real(dp), Parameter :: comparison_absolute_tolerance = 1.0e-12_dp
  Real(dp), Parameter :: comparison_relative_tolerance = 1.0e-11_dp
  Real(dp), Parameter :: sentinel = -9.87654321e99_dp

  Public :: collect_eos_contracts

Contains

  Subroutine collect_eos_contracts(testsuite)
    Implicit None

    Type(unittest_type), Allocatable, Intent(out) :: testsuite(:)

#if defined(TEST_STARKILLER)
    testsuite = [ &
      & new_unittest('EOS scalar/vector contract',test_eos_interface), &
      & new_unittest('screening scalar/vector contract',test_screen_interface), &
      & new_unittest('Helmholtz versus direct Timmes states',test_scientific_states), &
      & new_unittest('EOS Coulomb control and cutoff',test_coulomb_control) ]
#else
    testsuite = [ &
      & new_unittest('EOS scalar/vector contract',test_eos_interface), &
      & new_unittest('screening scalar/vector contract',test_screen_interface), &
      & new_unittest('EOS Coulomb control',test_coulomb_control) ]
#endif

    Return
  End Subroutine collect_eos_contracts

  Subroutine test_eos_interface(error)
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Integer :: zone
    Logical :: mask(nzone)
    Real(dp) :: aext(nzone), cv(nzone), detaedt9(nzone), etae(nzone), rho(nzone)
    Real(dp) :: repeat_cv(nzone), repeat_detaedt9(nzone), repeat_etae(nzone)
    Real(dp) :: repeat_ye(nzone), scalar_cv, scalar_detaedt9, scalar_etae, scalar_ye
    Real(dp) :: t9(nzone), xext(nzone), y(4,nzone), ye(nzone), zext(nzone)

    Call set_interface_fixture(t9,rho,y,xext,aext,zext,mask)
    ye = sentinel
    cv = sentinel
    etae = sentinel
    detaedt9 = sentinel
    Call eos_update(t9,rho,y,ye,cv,etae,detaedt9,xext,aext,zext,mask)

    Do zone = 1, nzone, 2
      If ( zone == 1 .and. trim(effectiveness_mutation) == 'argument_swap' ) Then
        Call eos_update(rho(zone),t9(zone),y(:,zone),scalar_ye,scalar_cv, &
          & scalar_etae,scalar_detaedt9,xext(zone),aext(zone),zext(zone))
      Else
        Call eos_update(t9(zone),rho(zone),y(:,zone),scalar_ye,scalar_cv, &
          & scalar_etae,scalar_detaedt9,xext(zone),aext(zone),zext(zone))
      EndIf
      Call check_close(error,ye(zone),scalar_ye)
      If ( allocated(error) ) Return
      Call check_close(error,cv(zone),scalar_cv)
      If ( allocated(error) ) Return
      Call check_close(error,etae(zone),scalar_etae)
      If ( allocated(error) ) Return
      Call check_close(error,detaedt9(zone),scalar_detaedt9)
      If ( allocated(error) ) Return
      Call check(error,ye(zone) > 0.0_dp .and. ye(zone) <= 1.0_dp)
      If ( allocated(error) ) Return
      Call check(error,cv(zone) > 0.0_dp .and. ieee_is_finite(cv(zone)))
      If ( allocated(error) ) Return
      Call check(error,ieee_is_finite(etae(zone)) .and. ieee_is_finite(detaedt9(zone)))
      If ( allocated(error) ) Return
    EndDo
    Call check_inactive(error,(/ ye(2), cv(2), etae(2), detaedt9(2) /))
    If ( allocated(error) ) Return

    repeat_ye = sentinel
    repeat_cv = sentinel
    repeat_etae = sentinel
    repeat_detaedt9 = sentinel
    Call eos_update(t9,rho,y,repeat_ye,repeat_cv,repeat_etae,repeat_detaedt9, &
      & xext,aext,zext,mask)
    Call check_repeatable(error,ye,repeat_ye)
    If ( allocated(error) ) Return
    Call check_repeatable(error,cv,repeat_cv)
    If ( allocated(error) ) Return
    Call check_repeatable(error,etae,repeat_etae)
    If ( allocated(error) ) Return
    Call check_repeatable(error,detaedt9,repeat_detaedt9)

    Return
  End Subroutine test_eos_interface

  Subroutine test_screen_interface(error)
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Integer :: zone
    Logical :: all_active(nzone), mask(nzone)
    Real(dp) :: aext(nzone), cv(nzone), detaedt9(nzone), dztildedt9(nzone)
    Real(dp) :: etae(nzone), gammae(nzone), lambda0(nzone), repeat_dztildedt9(nzone)
    Real(dp) :: repeat_gammae(nzone), repeat_lambda0(nzone), repeat_zinter(nzone)
    Real(dp) :: repeat_ztilde(nzone), rho(nzone), scalar_dztildedt9, scalar_gammae
    Real(dp) :: scalar_lambda0, scalar_zinter, scalar_ztilde, t9(nzone), xext(nzone)
    Real(dp) :: y(4,nzone), ye(nzone), zext(nzone), zinter(nzone), ztilde(nzone)

    Call set_interface_fixture(t9,rho,y,xext,aext,zext,mask)
    all_active = .True.
    ye = 0.0_dp
    cv = 0.0_dp
    etae = 0.0_dp
    detaedt9 = 0.0_dp
    Call eos_update(t9,rho,y,ye,cv,etae,detaedt9,xext,aext,zext,all_active)

    ztilde = sentinel
    zinter = sentinel
    lambda0 = sentinel
    gammae = sentinel
    dztildedt9 = sentinel
    Call eos_screen(t9,rho,y,etae,detaedt9,ztilde,zinter,lambda0,gammae, &
      & dztildedt9,xext,aext,zext,mask)

    Do zone = 1, nzone, 2
      Call eos_screen(t9(zone),rho(zone),y(:,zone),etae(zone),detaedt9(zone), &
        & scalar_ztilde,scalar_zinter,scalar_lambda0,scalar_gammae, &
        & scalar_dztildedt9,xext(zone),aext(zone),zext(zone))
      Call check_close(error,ztilde(zone),scalar_ztilde)
      If ( allocated(error) ) Return
      Call check_close(error,zinter(zone),scalar_zinter)
      If ( allocated(error) ) Return
      Call check_close(error,lambda0(zone),scalar_lambda0)
      If ( allocated(error) ) Return
      Call check_close(error,gammae(zone),scalar_gammae)
      If ( allocated(error) ) Return
      Call check_close(error,dztildedt9(zone),scalar_dztildedt9)
      If ( allocated(error) ) Return
      Call check(error,ztilde(zone) > 0.0_dp .and. zinter(zone) > 0.0_dp)
      If ( allocated(error) ) Return
      Call check(error,lambda0(zone) > 0.0_dp .and. gammae(zone) > 0.0_dp)
      If ( allocated(error) ) Return
      Call check(error,ieee_is_finite(dztildedt9(zone)))
      If ( allocated(error) ) Return
    EndDo
    Call check_inactive(error, &
      & (/ ztilde(2), zinter(2), lambda0(2), gammae(2), dztildedt9(2) /))
    If ( allocated(error) ) Return

    repeat_ztilde = sentinel
    repeat_zinter = sentinel
    repeat_lambda0 = sentinel
    repeat_gammae = sentinel
    repeat_dztildedt9 = sentinel
    Call eos_screen(t9,rho,y,etae,detaedt9,repeat_ztilde,repeat_zinter, &
      & repeat_lambda0,repeat_gammae,repeat_dztildedt9,xext,aext,zext,mask)
    Call check_repeatable(error,ztilde,repeat_ztilde)
    If ( allocated(error) ) Return
    Call check_repeatable(error,zinter,repeat_zinter)
    If ( allocated(error) ) Return
    Call check_repeatable(error,lambda0,repeat_lambda0)
    If ( allocated(error) ) Return
    Call check_repeatable(error,gammae,repeat_gammae)
    If ( allocated(error) ) Return
    Call check_repeatable(error,dztildedt9,repeat_dztildedt9)

    Return
  End Subroutine test_screen_interface

#if defined(TEST_STARKILLER)
  Subroutine test_scientific_states(error)
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Real(dp), Parameter :: cv_reference_cgs(nstate) = (/ &
      & 2.0653230156968951e8_dp, 4.6199576060239784e7_dp, &
      & 1.8932479108972270e7_dp, 9.8736503214137957e7_dp, &
      & 4.3195927677688472e7_dp /)
    Real(dp), Parameter :: detaedt_reference_per_k(nstate) = (/ &
      & -4.9592562974862513e-8_dp, -1.0876372950003569e-7_dp, &
      & -8.4721540555149227e-8_dp, -1.0485292044799550e-9_dp, &
      & -1.2091574746119109e-9_dp /)
    Real(dp), Parameter :: etae_reference(nstate) = (/ &
      & -1.8807503609806382_dp, 1.8319585249344883e1_dp, &
      & 6.7689241964853380e1_dp, 2.8245988707608238_dp, &
      & 1.0296830235239677e1_dp /)
    Real(dp), Parameter :: expected_ye(nstate) = (/ &
      & 0.85_dp, 0.5_dp, 0.5_dp, 26.0_dp/56.0_dp, 27.0_dp/56.0_dp /)
    Integer :: state
    Real(dp) :: cv, cv_reference, detaedt9, detaedt9_reference, etae, etae_expected
    Real(dp) :: rho(nstate), t9(nstate), y(4,nstate), ye

    Call set_scientific_fixture(t9,rho,y)
    Do state = 1, nstate
      Call eos_update(t9(state),rho(state),y(:,state),ye,cv,etae,detaedt9, &
        & 0.0_dp,1.0_dp,0.0_dp)
      cv_reference = cv_reference_cgs(state)*amu*1.0e9_dp
      detaedt9_reference = detaedt_reference_per_k(state)*1.0e9_dp
      etae_expected = etae_reference(state)
      If ( trim(effectiveness_mutation) == 'unit_conversion' .and. state == 1 ) &
        & cv_reference = cv_reference_cgs(state)*amu
      If ( trim(effectiveness_mutation) == 'reference' .and. state == 1 ) &
        & etae_expected = 1.01_dp*etae_expected

      Call check_close(error,ye,expected_ye(state),1.0e-13_dp,1.0e-13_dp)
      If ( allocated(error) ) Return
      Call check_close(error,cv,cv_reference,1.0e-12_dp,1.0e-5_dp)
      If ( allocated(error) ) Return
      Call check_close(error,etae,etae_expected,5.0e-6_dp,2.0e-5_dp)
      If ( allocated(error) ) Return
      Call check_close(error,detaedt9,detaedt9_reference,1.0e-6_dp,3.0e-4_dp)
      If ( allocated(error) ) Return
    EndDo

    Return
  End Subroutine test_scientific_states

  Subroutine test_coulomb_control(error)
    Use actual_eos_module, Only: actual_eos, actual_eos_cv, actual_eos_eta, actual_eos_finalize, actual_eos_init
    Use eos_type_module, Only: eos_input_rt, eos_t
    Use xnet_controls, Only: icoulomb
    Use xnet_eos, Only: eos_finalize, eos_initialize
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Integer, Parameter :: ncases = 7
    Real(dp), Parameter :: cutoff_density = 1.7782794100389228e-3_dp
    ! The last two states reproduce floating-point sensitivity at the energy cutoff and at Gamma=1.
    Real(dp), Parameter :: temp(ncases) = [1.0e9_dp, 1.0e6_dp, 1.0e4_dp, 1.0e3_dp, 1.2e4_dp, &
      & 1.443085141062312687e4_dp, 6.18915803973445145e3_dp]
    Real(dp), Parameter :: rho(ncases) = [1.0e6_dp, 1.0e5_dp, cutoff_density, cutoff_density, cutoff_density, &
      & 3.388441561392025597e-3_dp, 1.25892541179416611e-6_dp]
    Real(dp), Parameter :: abar = 4.0_dp, zbar = 2.0_dp, ye = zbar/abar
    Real(dp) :: cv(2,ncases), eta(2,ncases), detadt(2,ncases)
    Real(dp) :: coulomb(3), on(3), off(3), expected(3), corrected(3), gamma
    Real(dp) :: dtemp, drho, derivative(3)
    Type(eos_t) :: state(2,ncases), restored
    Integer :: mode, i, j
    Abstract Interface
      Subroutine cv_callback(temp,rho,abar,zbar,ye,cv)
        Import dp
        Implicit None
        Real(dp), Intent(in) :: temp,rho,abar,zbar,ye
        Real(dp), Intent(out) :: cv
      End Subroutine cv_callback
    End Interface
    Procedure(cv_callback), Pointer :: evaluate

    ! Applications can pass the public six-argument procedure as a callback.
    evaluate => actual_eos_cv

    ! The fixture has already initialized the default provider. Check that
    ! the provider reads the disabled mode and no-argument EOS initialization restores the default.
    Do mode = 1, 2
      If ( mode == 2 ) Then
        Call eos_finalize
        icoulomb = -1
        Call eos_initialize
      EndIf
      Do i = 1, ncases
        state(mode,i)%T = temp(i)
        state(mode,i)%rho = rho(i)
        state(mode,i)%abar = abar
        state(mode,i)%zbar = zbar
        state(mode,i)%y_e = ye
        Call actual_eos(eos_input_rt,state(mode,i))
        Call evaluate(temp(i),rho(i),abar,zbar,ye,cv(mode,i))
        Call actual_eos_eta(temp(i),rho(i),ye,eta(mode,i),detadt(mode,i))
      EndDo
    EndDo
    Call eos_finalize
    Call actual_eos_init()
    restored = state(2,1)
    Call actual_eos(eos_input_rt,restored)
    Call actual_eos_finalize
    icoulomb = 1
    Call eos_initialize
    Call check(error,restored%cv == state(1,1)%cv,'no-argument initialization restores Coulomb')
    If ( allocated(error) ) Return

    Call check(error,all(eta(1,:) == eta(2,:)) .and. all(detadt(1,:) == detadt(2,:)), &
      & 'pruned electron degeneracy is invariant')
    If ( allocated(error) ) Return
    Call check(error,all(state(1,:)%eta == state(2,:)%eta) .and. &
      & all(state(1,:)%detadt == state(2,:)%detadt),'full electron degeneracy is invariant')
    If ( allocated(error) ) Return

    Do i = 1, ncases
      Do mode = 1, 2
        Call check_close(error,cv(mode,i),state(mode,i)%cv)
        If ( allocated(error) ) Return
      EndDo
      If ( i >= 6 ) Cycle

      ! Use the analytic Coulomb terms to identify each cutoff independently
      ! and check that switching off removes the whole correction.
      gamma = helium_coupling(temp(i),rho(i))
      Call check(error,(gamma < 1.0_dp) .eqv. (i == 1),'weak and strong coupling fixtures')
      If ( allocated(error) ) Return
      coulomb = helium_coulomb(temp(i),rho(i))
      on = [state(1,i)%p,state(1,i)%e,state(1,i)%s]
      off = [state(2,i)%p,state(2,i)%e,state(2,i)%s]
      corrected = off + coulomb
      Select Case (i)
      Case (3)
        Call check(error,corrected(1) > 0.0_dp .and. corrected(2) < 0.0_dp,'energy-only cutoff fixture')
      Case (4)
        Call check(error,corrected(1) < 0.0_dp,'pressure cutoff fixture')
      Case Default
        Call check(error,all(corrected(1:2) > 0.0_dp),'correction stays active')
      End Select
      If ( allocated(error) ) Return
      expected = corrected
      If ( i == 3 .or. i == 4 ) expected = off
      Do j = 1, 3
        Call check_close(error,on(j),expected(j))
        If ( allocated(error) ) Return
      EndDo

      ! Centered differences of the analytic correction recover its rho and T
      ! derivatives. The 1e-4 perturbations keep the samples on the same branch.
      dtemp = 1.0e-4_dp * temp(i)
      drho = 1.0e-4_dp * rho(i)
      derivative = 0.0_dp
      If ( i /= 3 .and. i /= 4 ) derivative = &
        & (helium_coulomb(temp(i)+dtemp,rho(i)) - helium_coulomb(temp(i)-dtemp,rho(i))) / (2.0_dp*dtemp)
      on = [state(1,i)%dpdT,state(1,i)%dedT,state(1,i)%dsdT]
      off = [state(2,i)%dpdT,state(2,i)%dedT,state(2,i)%dsdT]
      Do j = 1, 3
        Call check_close(error,on(j),off(j)+derivative(j),relative_tolerance=1.0e-7_dp)
        If ( allocated(error) ) Return
      EndDo
      derivative = 0.0_dp
      If ( i /= 3 .and. i /= 4 ) derivative = &
        & (helium_coulomb(temp(i),rho(i)+drho) - helium_coulomb(temp(i),rho(i)-drho)) / (2.0_dp*drho)
      on = [state(1,i)%dpdr,state(1,i)%dedr,state(1,i)%dsdr]
      off = [state(2,i)%dpdr,state(2,i)%dedr,state(2,i)%dsdr]
      Do j = 1, 3
        Call check_close(error,on(j),off(j)+derivative(j),relative_tolerance=1.0e-7_dp)
        If ( allocated(error) ) Return
      EndDo
    EndDo
  End Subroutine test_coulomb_control

  Function helium_coupling(temp,rho) Result(gamma)
    Implicit None
    Real(dp), Intent(in) :: temp, rho
    Real(dp) :: gamma
    Real(dp), Parameter :: charge = 4.8032042712e-10_dp, avogadro = 6.0221417930e23_dp
    Real(dp), Parameter :: k = 1.380650424e-16_dp, pi = 3.1415926535897932384_dp

    gamma = (2.0_dp*charge)**2 / (k*temp) * (pi*avogadro*rho/3.0_dp)**(1.0_dp/3.0_dp)
  End Function helium_coupling

  Function helium_coulomb(temp,rho) Result(correction)
    ! Yakovlev and Shalybkov uniform-background pressure, energy and entropy for He-4.
    Implicit None
    Real(dp), Intent(in) :: temp, rho
    Real(dp) :: correction(3), gamma, fit, entropy, quarter_power
    Real(dp), Parameter :: ion_k = 6.0221417930e23_dp * 1.380650424e-16_dp / 4.0_dp
    Real(dp), Parameter :: weak_power = 1.9885_dp

    gamma = helium_coupling(temp,rho)
    If ( gamma >= 1.0_dp ) Then
      quarter_power = gamma**0.25_dp
      fit = -0.898004_dp*gamma + 0.96786_dp*quarter_power + 0.220703_dp/quarter_power - 0.86097_dp
      entropy = -3.0_dp*0.96786_dp*quarter_power + 5.0_dp*0.220703_dp/quarter_power &
        & + 0.86097_dp*(log(gamma)-1.0_dp) + 2.5269_dp
    Else
      fit = -3.0_dp*0.288675_dp*gamma**1.5_dp + 0.29561_dp*gamma**weak_power
      entropy = -0.288675_dp*gamma**1.5_dp + 0.29561_dp*(1.0_dp-1.0_dp/weak_power)*gamma**weak_power
    EndIf
    correction(2) = ion_k * temp * fit
    correction(1) = rho * correction(2) / 3.0_dp
    correction(3) = ion_k * entropy
  End Function helium_coulomb
#else
  Subroutine test_coulomb_control(error)
    Use xnet_constants, Only: asig, avn, bok
    Use xnet_controls, Only: icoulomb
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp), Parameter :: t9 = 1.0_dp, rho = 1.0e6_dp
    Real(dp) :: cv_on, cv_off, ye, eta_on, eta_off, detadt_on, detadt_off, expected
    Real(dp), Parameter :: helium(4) = [0.0_dp, 0.25_dp, 0.0_dp, 0.0_dp]

    Call eos_update(t9,rho,helium,ye,cv_on,eta_on,detadt_on,0.0_dp,1.0_dp,0.0_dp)
    icoulomb = 0
    Call eos_update(t9,rho,helium,ye,cv_off,eta_off,detadt_off,0.0_dp,1.0_dp,0.0_dp)
    icoulomb = 1
    expected = 1.5_dp * 0.25_dp * bok + 4.0_dp * asig * bok**4 * t9**3 / (rho*avn)
    Call check_close(error,cv_off,expected)
    If ( allocated(error) ) Return
    Call check(error,abs(cv_on-cv_off) > 1.0e-5_dp*cv_off,'Bahcall Coulomb term changes cv')
    If ( allocated(error) ) Return
    Call check(error,eta_on == eta_off .and. detadt_on == detadt_off,'Bahcall electron degeneracy is invariant')
  End Subroutine test_coulomb_control
#endif

  Subroutine check_close(error,actual,expected,absolute_tolerance,relative_tolerance)
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp), Intent(in) :: actual, expected
    Real(dp), Intent(in), Optional :: absolute_tolerance, relative_tolerance

    Real(dp) :: absolute_limit, relative_limit

    absolute_limit = comparison_absolute_tolerance
    relative_limit = comparison_relative_tolerance
    If ( present(absolute_tolerance) ) absolute_limit = absolute_tolerance
    If ( present(relative_tolerance) ) relative_limit = relative_tolerance
    Call check(error,abs(actual-expected) <= absolute_limit + relative_limit*abs(expected))

    Return
  End Subroutine check_close

  Subroutine check_inactive(error,values)
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp), Intent(in) :: values(:)

    Call check(error,all(abs(values-sentinel) <= 0.0_dp))

    Return
  End Subroutine check_inactive

  Subroutine check_repeatable(error,first,second)
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp), Intent(in) :: first(:), second(:)

    Call check(error,all(abs(first-second) <= 0.0_dp))

    Return
  End Subroutine check_repeatable

End Module test_eos_contracts

Program eos_contract_test_runner
  Use, Intrinsic :: iso_fortran_env, Only: error_unit
  Use eos_component_fixture, Only: initialize_component
  Use test_eos_contracts, Only: collect_eos_contracts
  Use testdrive, Only: new_testsuite, run_testsuite, testsuite_type
  Implicit None

  Integer :: stat
  Type(testsuite_type), Allocatable :: testsuites(:)

  Call initialize_component
  stat = 0
#if defined(TEST_STARKILLER)
  testsuites = [ new_testsuite('STARKILLER EOS contracts',collect_eos_contracts) ]
#else
  testsuites = [ new_testsuite('Bahcall EOS contracts',collect_eos_contracts) ]
#endif
  Write(error_unit,'("# Testing: ",a)') testsuites(1)%name
  Call run_testsuite(testsuites(1)%collect,error_unit,stat,parallel=.False.)
  If ( stat > 0 ) Then
    Write(error_unit,'(i0,1x,a)') stat,'test(s) failed'
    Stop 1
  EndIf
End Program eos_contract_test_runner
