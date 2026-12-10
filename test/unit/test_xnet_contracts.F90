Module test_xnet_contracts
  Use testdrive, Only: check, error_type, new_unittest, unittest_type
  Use xnet_types, Only: dp
  Implicit None
  Private

  Real(dp), Parameter :: tolerance = 1.0e-13_dp

  Public :: collect_xnet_contracts

Contains

  Subroutine collect_xnet_contracts(testsuite)
    Implicit None

    Type(unittest_type), Allocatable, Intent(out) :: testsuite(:)

    testsuite = [ &
      & new_unittest('safe exponential', test_safe_exp), &
      & new_unittest('mass normalization', test_norm), &
      & new_unittest('mass and charge normalization', test_ye_norm), &
      & new_unittest('positive logical unit allocation', test_get_new_unit), &
      & new_unittest('ordered output suffix', test_name_ordered), &
      & new_unittest('trajectory scalar boundaries', test_t9rhofind_scalar), &
      & new_unittest('trajectory vector mask', test_t9rhofind_vector), &
      & new_unittest('abundance scalar moment', test_y_moment_scalar), &
      & new_unittest('abundance vector mask', test_y_moment_vector), &
      & new_unittest('neutrino interpolation', test_nnu_flux), &
      & new_unittest('neutrino history and rate lifetimes', test_nnu_lifetimes), &
      & new_unittest('disabled neutrino rate with seeded history', test_disabled_nnu_rate), &
      & new_unittest('NSE unscreened states', test_nse_unscreened), &
      & new_unittest('NSE supplied guess repeatability', test_nse_repeatability), &
      & new_unittest('NSE screened behavior', test_nse_screened), &
      & new_unittest('NSE screening blend transitions', test_nse_screen_blend), &
      & new_unittest('NSE CP98 Coulomb corrections', test_nse_screen_cp98) ]

    Return
  End Subroutine collect_xnet_contracts

  Subroutine test_safe_exp(error)
    Use xnet_util, Only: safe_exp
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Real(dp) :: expected_max, expected_min
    Real(dp) :: input(3), output(3)

    expected_max = exp(real(maxexponent(1.0_dp),dp)*log(2.0_dp)*0.9_dp)
    expected_min = exp(real(minexponent(1.0_dp),dp)*log(2.0_dp)*0.9_dp)

    Call check(error,safe_exp(0.0_dp),1.0_dp,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,safe_exp(1.25_dp),exp(1.25_dp),thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,safe_exp(huge(1.0_dp)),expected_max,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,safe_exp(-huge(1.0_dp)),expected_min,thr=tolerance,rel=.True.)
    If ( allocated(error) ) Return

    input = (/ 0.0_dp, huge(1.0_dp), -huge(1.0_dp) /)
    output = safe_exp(input)
    Call check(error,output(1),1.0_dp,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,output(2),expected_max,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,output(3),expected_min,thr=tolerance,rel=.True.)

    Return
  End Subroutine test_safe_exp

  Subroutine test_norm(error)
    Use xnet_util, Only: norm
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Real(dp) :: aa(3), yy(3)

    aa = (/ 1.0_dp, 4.0_dp, 12.0_dp /)
    yy = (/ 0.20_dp, 0.05_dp, 0.01_dp /)

    Call norm(yy,aa)
    Call check(error,sum(aa*yy),1.0_dp,thr=tolerance)

    Return
  End Subroutine test_norm

  Subroutine test_ye_norm(error)
    Use xnet_util, Only: ye_norm
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Real(dp), Parameter :: target_ye = 0.45_dp
    Real(dp) :: aa(3), nn(3), yy(3), zz(3)

    aa = (/ 1.0_dp, 1.0_dp, 4.0_dp /)
    nn = (/ 1.0_dp, 0.0_dp, 2.0_dp /)
    zz = (/ 0.0_dp, 1.0_dp, 2.0_dp /)
    yy = (/ 0.20_dp, 0.30_dp, 0.10_dp /)

    Call ye_norm(yy,target_ye,zz,nn,aa)
    Call check(error,sum(aa*yy),1.0_dp,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,sum(zz*yy),target_ye,thr=tolerance)

    Return
  End Subroutine test_ye_norm

  Subroutine test_get_new_unit(error)
    Use xnet_util, Only: getNewUnit
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Integer :: candidate, i, ierr, opened_count
    Integer :: opened_units(1000)

    opened_count = 0
    Do
      candidate = getNewUnit()
      Call check(error,candidate > 0)
      If ( allocated(error) ) Exit
      Call check(error,candidate < 100 .or. candidate > 102)
      If ( allocated(error) ) Exit

      Open(unit=candidate,status='scratch',action='readwrite',iostat=ierr)
      Call check(error,ierr,0)
      If ( allocated(error) ) Exit
      opened_count = opened_count + 1
      opened_units(opened_count) = candidate

      If ( candidate > 102 ) Exit
    EndDo

    Do i = 1, opened_count
      Close(opened_units(i))
    EndDo

    Return
  End Subroutine test_get_new_unit

  Subroutine test_name_ordered(error)
    Use xnet_util, Only: name_ordered
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Character(20) :: name

    name = 'ev_zone_'
    Call name_ordered(name,1,9)
    Call check(error,trim(name),'ev_zone_1')
    If ( allocated(error) ) Return

    name = 'ev_zone_'
    Call name_ordered(name,1,12)
    Call check(error,trim(name),'ev_zone_01')
    If ( allocated(error) ) Return

    name = 'ev_zone_'
    Call name_ordered(name,12,12)
    Call check(error,trim(name),'ev_zone_12')

    Return
  End Subroutine test_name_ordered

  Subroutine test_t9rhofind_scalar(error)
    Use xnet_conditions, Only: t9rhofind
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Integer :: nf
    Real(dp) :: rho, t9
    Real(dp) :: rho_history(3), t9_history(3), time_history(3)

    time_history = (/ 1.0_dp, 2.0_dp, 4.0_dp /)
    t9_history = (/ 10.0_dp, 20.0_dp, 40.0_dp /)
    rho_history = (/ 100.0_dp, 400.0_dp, 1600.0_dp /)

    Call t9rhofind(0,1.0_dp,nf,t9,rho,3,time_history,t9_history,rho_history)
    Call check_trajectory(error,nf,t9,rho,1,10.0_dp,100.0_dp)
    If ( allocated(error) ) Return

    Call t9rhofind(0,2.0_dp,nf,t9,rho,3,time_history,t9_history,rho_history)
    Call check_trajectory(error,nf,t9,rho,2,20.0_dp,400.0_dp)
    If ( allocated(error) ) Return

    Call t9rhofind(0,3.0_dp,nf,t9,rho,3,time_history,t9_history,rho_history)
    Call check_trajectory(error,nf,t9,rho,3,30.0_dp,1000.0_dp)
    If ( allocated(error) ) Return

    Call t9rhofind(0,4.0_dp,nf,t9,rho,3,time_history,t9_history,rho_history)
    Call check_trajectory(error,nf,t9,rho,3,40.0_dp,1600.0_dp)
    If ( allocated(error) ) Return

    Call t9rhofind(0,5.0_dp,nf,t9,rho,3,time_history,t9_history,rho_history)
    Call check_trajectory(error,nf,t9,rho,4,40.0_dp,1600.0_dp)

    Return
  End Subroutine test_t9rhofind_scalar

  Subroutine test_t9rhofind_vector(error)
    Use xnet_conditions, Only: nh, rhoh, t9h, th, t9rhofind
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Integer :: nf(3), scalar_nf
    Logical :: mask(3)
    Real(dp) :: rho(3), scalar_rho, scalar_t9, t9(3), tf(3)

    Call initialize_zone_fixture
    mask = (/ .True., .False., .True. /)
    tf = (/ 3.0_dp, 3.0_dp, 2.0_dp /)
    nf = (/ -1, -99, -1 /)
    t9 = (/ -1.0_dp, -99.0_dp, -1.0_dp /)
    rho = (/ -1.0_dp, -99.0_dp, -1.0_dp /)

    Call t9rhofind(0,tf,nf,t9,rho,mask)

    Call t9rhofind(0,tf(1),scalar_nf,scalar_t9,scalar_rho,nh(1), &
      & th(:,1),t9h(:,1),rhoh(:,1))
    Call check_trajectory(error,nf(1),t9(1),rho(1),scalar_nf,scalar_t9,scalar_rho)
    If ( allocated(error) ) Return

    Call t9rhofind(0,tf(3),scalar_nf,scalar_t9,scalar_rho,nh(3), &
      & th(:,3),t9h(:,3),rhoh(:,3))
    Call check_trajectory(error,nf(3),t9(3),rho(3),scalar_nf,scalar_t9,scalar_rho)
    If ( allocated(error) ) Return

    Call check(error,nf(2),-99)
    If ( allocated(error) ) Return
    Call check(error,t9(2),-99.0_dp,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,rho(2),-99.0_dp,thr=tolerance)

    Return
  End Subroutine test_t9rhofind_vector

  Subroutine test_y_moment_scalar(error)
    Use xnet_abundances, Only: y_moment
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Real(dp) :: abar, ye, ytot, z2bar, zbar, zibar
    Real(dp) :: y(2)

    Call initialize_nuclear_fixture
    y = (/ 0.20_dp, 0.10_dp /)
    Call y_moment(y,ye,ytot,abar,zbar,z2bar,zibar,0.30_dp,3.0_dp,1.0_dp)

    Call check_moments(error,ye,ytot,abar,zbar,z2bar,zibar, &
      & 0.5555555555555556_dp,0.40_dp,2.25_dp,1.25_dp,1.75_dp, &
      & 1.4974246243174694_dp)

    Return
  End Subroutine test_y_moment_scalar

  Subroutine test_y_moment_vector(error)
    Use xnet_abundances, Only: y_moment
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Integer :: zone
    Logical :: mask(3)
    Real(dp) :: abar(3), aext(3), scalar_abar, scalar_ye, scalar_ytot
    Real(dp) :: scalar_z2bar, scalar_zbar, scalar_zibar
    Real(dp) :: xext(3), y(2,3), ye(3), ytot(3), z2bar(3), zbar(3), zext(3), zibar(3)

    Call initialize_zone_fixture
    Call initialize_nuclear_fixture
    mask = (/ .True., .False., .True. /)
    y(:,1) = (/ 0.20_dp, 0.10_dp /)
    y(:,2) = (/ 9.0_dp, 9.0_dp /)
    y(:,3) = (/ 0.30_dp, 0.05_dp /)
    xext = (/ 0.30_dp, 9.0_dp, 0.0_dp /)
    aext = (/ 3.0_dp, 9.0_dp, 1.0_dp /)
    zext = (/ 1.0_dp, 9.0_dp, 0.0_dp /)
    ye = -99.0_dp
    ytot = -99.0_dp
    abar = -99.0_dp
    zbar = -99.0_dp
    z2bar = -99.0_dp
    zibar = -99.0_dp

    Call y_moment(y,ye,ytot,abar,zbar,z2bar,zibar,xext,aext,zext,mask)

    Do zone = 1, 3, 2
      Call y_moment(y(:,zone),scalar_ye,scalar_ytot,scalar_abar,scalar_zbar, &
        & scalar_z2bar,scalar_zibar,xext(zone),aext(zone),zext(zone))
      Call check_moments(error,ye(zone),ytot(zone),abar(zone),zbar(zone), &
        & z2bar(zone),zibar(zone),scalar_ye,scalar_ytot,scalar_abar, &
        & scalar_zbar,scalar_z2bar,scalar_zibar)
      If ( allocated(error) ) Return
    EndDo

    Call check_moments(error,ye(2),ytot(2),abar(2),zbar(2),z2bar(2),zibar(2), &
      & -99.0_dp,-99.0_dp,-99.0_dp,-99.0_dp,-99.0_dp,-99.0_dp)

    Return
  End Subroutine test_y_moment_vector

  Subroutine test_nnu_lifetimes(error)
    Use xnet_controls, Only: nzbatchmx
    Use xnet_nnu, Only: nnu_initialize, nnu_history_finalize, nnu_finalize, &
      & tmevnu, fluxcms, sigmanu, ntnu
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Integer :: saved_nzbatchmx
    Logical :: histories_released, rates_preserved, histories_recreated, all_released

    saved_nzbatchmx = nzbatchmx
    nzbatchmx = 2
    Call nnu_finalize
    Allocate (sigmanu(1,ntnu))
    sigmanu = 7.0_dp
    Call nnu_initialize(3)
    Call nnu_history_finalize

    histories_released = .not. allocated(tmevnu) .and. .not. allocated(fluxcms)
    rates_preserved = .false.
    If ( allocated(sigmanu) ) rates_preserved = all(sigmanu == 7.0_dp)

    Call nnu_initialize(2)
    histories_recreated = size(tmevnu,1) == 2 .and. size(fluxcms,1) == 2
    Call nnu_finalize
    all_released = .not. allocated(tmevnu) .and. .not. allocated(fluxcms) .and. .not. allocated(sigmanu)
    Call nnu_finalize
    nzbatchmx = saved_nzbatchmx

    Call check(error,histories_released)
    If ( allocated(error) ) Return
    Call check(error,rates_preserved)
    If ( allocated(error) ) Return
    Call check(error,histories_recreated)
    If ( allocated(error) ) Return
    Call check(error,all_released)

    Return
  End Subroutine test_nnu_lifetimes

  Subroutine test_disabled_nnu_rate(error)
    Use xnet_conditions, Only: th
    Use xnet_controls, Only: ineutrino
    Use xnet_nnu, Only: nnu_initialize, nnu_rates_initialize, nnu_finalize, nnu_rate, &
      & nnuspec, ntnu, tmevnu, fluxcms, nuspec, sigmanu
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Integer :: saved_ineutrino
    Real(dp) :: disabled(1,nnuspec,3), enabled(1,nnuspec,3)

    saved_ineutrino = ineutrino
    Call initialize_zone_fixture
    Call nnu_initialize(size(th,1))
    Call nnu_rates_initialize(1)
    fluxcms(1,1,1) = 1.0e40_dp
    tmevnu(1,1,1) = 4.0_dp
    Allocate (nuspec(1),sigmanu(1,ntnu))
    nuspec = 1
    sigmanu = 2.0_dp

    ineutrino = 0
    Call nnu_rate(1,th(1,:),disabled)
    ineutrino = 1
    Call nnu_rate(1,th(1,:),enabled)

    Call nnu_finalize
    ineutrino = saved_ineutrino

    Call check(error,enabled(1,1,1),0.02_dp,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,all(disabled == 0.0_dp))

    Return
  End Subroutine test_disabled_nnu_rate

  Subroutine test_nnu_flux(error)
    Use xnet_nnu, Only: nnuspec, nnu_flux
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Integer :: nf
    Real(dp) :: flux(4), flux_history(3,4), ltnu(4), temperature_history(3,4)
    Real(dp) :: time_history(3)

    time_history = (/ 0.0_dp, 1.0_dp, 2.0_dp /)
    temperature_history(1,:) = (/ 2.0_dp, 4.0_dp, 8.0_dp, 16.0_dp /)
    temperature_history(2,:) = (/ 8.0_dp, 16.0_dp, 32.0_dp, 64.0_dp /)
    temperature_history(3,:) = (/ 18.0_dp, 36.0_dp, 72.0_dp, 144.0_dp /)
    flux_history(1,:) = (/ 0.0_dp, 0.0_dp, 10.0_dp, 4.0_dp /)
    flux_history(2,:) = (/ 0.0_dp, 20.0_dp, 40.0_dp, 16.0_dp /)
    flux_history(3,:) = (/ 5.0_dp, 30.0_dp, 90.0_dp, 25.0_dp /)

    Call nnu_flux(10.0_dp,nf,ltnu,flux,time_history,1,temperature_history,flux_history)
    Call check_nnu(error,nf,ltnu,flux,1,temperature_history(1,:),flux_history(1,:))
    If ( allocated(error) ) Return

    Call nnu_flux(0.0_dp,nf,ltnu,flux,time_history,3,temperature_history,flux_history)
    Call check_nnu(error,nf,ltnu,flux,1,temperature_history(1,:),flux_history(1,:))
    If ( allocated(error) ) Return

    Call nnu_flux(0.5_dp,nf,ltnu,flux,time_history,3,temperature_history,flux_history)
    Call check_nnu(error,nf,ltnu,flux,2, &
      & (/ 4.0_dp, 8.0_dp, 16.0_dp, 32.0_dp /), &
      & (/ 0.0_dp, 10.0_dp, 20.0_dp, 8.0_dp /))
    If ( allocated(error) ) Return

    Call nnu_flux(1.0_dp,nf,ltnu,flux,time_history,3,temperature_history,flux_history)
    Call check_nnu(error,nf,ltnu,flux,2,temperature_history(2,:),flux_history(2,:))
    If ( allocated(error) ) Return

    Call nnu_flux(2.0_dp,nf,ltnu,flux,time_history,3,temperature_history,flux_history)
    Call check_nnu(error,nf,ltnu,flux,3,temperature_history(3,:),flux_history(3,:))
    If ( allocated(error) ) Return

    Call nnu_flux(3.0_dp,nf,ltnu,flux,time_history,3,temperature_history,flux_history)
    Call check_nnu(error,nf,ltnu,flux,4,temperature_history(3,:),flux_history(3,:))
    If ( allocated(error) ) Return

    Call nnu_flux(-0.5_dp,nf,ltnu,flux,time_history,3,temperature_history,flux_history)
    Call check_nnu(error,nf,ltnu,flux,1,temperature_history(1,:),flux_history(1,:))

    Return
  End Subroutine test_nnu_flux

  Subroutine test_nse_unscreened(error)
    Use xnet_controls, Only: iscrn
    Use xnet_eos, Only: eos_screen_calls
    Use xnet_nse, Only: nse_solve
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Real(dp), Parameter :: densities(3) = (/ 1.0e6_dp, 1.0e7_dp, 1.0e8_dp /)
    Real(dp), Parameter :: temperatures(3) = (/ 7.0_dp, 9.0_dp, 11.0_dp /)
    Real(dp), Parameter :: electron_fractions(3) = (/ 0.45_dp, 0.50_dp, 0.55_dp /)
    Integer :: state

    Call initialize_nse_fixture
    iscrn = 0
    eos_screen_calls = 0
    Do state = 1, size(densities)
      Call nse_solve(densities(state),temperatures(state),electron_fractions(state))
      Call check_nse_solution(error,electron_fractions(state))
      If ( allocated(error) ) Return
    EndDo
    Call check(error,eos_screen_calls,0)

    Return
  End Subroutine test_nse_unscreened

  Subroutine test_nse_repeatability(error)
    Use xnet_controls, Only: iscrn
    Use xnet_nse, Only: nse_solve, unse, xnse
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Real(dp), Parameter :: electron_fraction = 0.49_dp
    Real(dp) :: default_composition(8), default_roots(2), supplied_guess(2)

    Call initialize_nse_fixture
    iscrn = 0
    Call nse_solve(1.0e7_dp,9.0_dp,electron_fraction)
    default_composition = xnse
    default_roots = (/ unse(1), unse(2) /)
    supplied_guess = default_roots + (/ 2.0_dp, -2.0_dp /)
    Call nse_solve(1.0e7_dp,9.0_dp,electron_fraction,supplied_guess)

    Call check(error,all(abs(xnse-default_composition) <= 1.0e-10_dp))
    If ( allocated(error) ) Return
    Call check_nse_solution(error,electron_fraction)

    Return
  End Subroutine test_nse_repeatability

  Subroutine test_nse_screened(error)
    Use xnet_controls, Only: iscrn
    Use xnet_eos, Only: eos_screen_calls
    Use xnet_nse, Only: nse_solve
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Call initialize_nse_fixture
    iscrn = 1
    eos_screen_calls = 0
    Call nse_solve(1.0e7_dp,9.0_dp,0.49_dp)
    Call check_nse_solution(error,0.49_dp)
    If ( allocated(error) ) Return
    Call check(error,eos_screen_calls > 0)

    Return
  End Subroutine test_nse_screened

  Subroutine test_nse_screen_blend(error)
    ! Check the legacy NSE screening factors against an independent calculation that uses the
    ! weak/intermediate/strong transitions of the rate-side screen_blend (xnet_screening.F90).
    ! The stub plasma quantities place lambda12 for the probed proton capture (Z2 = probe_z)
    ! at each transition point, with hi below, near and above hs at that charge.
    Use nuclear_data, Only: izmax
    Use xnet_constants, Only: bi, kbi
    Use xnet_controls, Only: iscrn
    Use xnet_eos, Only: default_gammae, default_lambda0, default_zinter, default_ztilde, &
      & stub_gammae, stub_lambda0, stub_zinter, stub_ztilde
    Use xnet_nse, Only: hnse, nse_screen, use_CP98
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    Integer, Parameter :: probe_z = 10
    Real(dp), Parameter :: lambda0 = 0.05_dp, gammae = 0.3_dp, eps = 1.0e-9_dp
    Real(dp), Parameter :: probes(20) = (/ 0.05_dp, 0.1_dp, 0.1125_dp, 0.125_dp, 1.0_dp, &
      & 2.0_dp-eps, 2.0_dp, 2.0_dp+eps, 2.075_dp, 2.15_dp, 2.15_dp+eps, 3.5_dp, &
      & 4.85_dp-eps, 4.85_dp, 4.85_dp+eps, 4.925_dp, 5.0_dp-eps, 5.0_dp, 5.0_dp+eps, 6.0_dp /)
    Real(dp), Parameter :: hi_scales(3) = (/ 0.8_dp, 1.0_dp, 1.25_dp /)
    Character(160) :: message, probe_message
    Integer :: iprobe, iscale, j, k, probe_failures
    Real(dp) :: ztilde, zinter, z2, hw, hi, hs, h0, expected, difference, probe_expected, probe_h0
    Logical :: passed

    Call initialize_nse_fixture
    passed = .true.
    message = ''
    probe_message = ''
    probe_failures = 0
    iscrn = 1
    use_CP98 = .false.
    stub_lambda0 = lambda0
    stub_gammae = gammae
    Do iscale = 1, size(hi_scales)
      Do iprobe = 1, size(probes)
        ! Set lambda12 = Z2*ztilde*lambda0 for the probe and scale hi relative to its hs.
        z2 = real(probe_z,dp)
        ztilde = probes(iprobe) / (z2*lambda0)
        zinter = hi_scales(iscale) * strong_exponent(z2) &
          & / ( kbi * lambda0**bi * intermediate_charge_factor(z2) )
        stub_ztilde = ztilde
        stub_zinter = zinter
        Call nse_screen

        ! Accumulate independent factors over successive proton captures (Z2 = 1, ..., izmax-1).
        expected = 0.0_dp
        If ( abs(hnse(1)) > 0.0_dp .and. passed ) Then
          passed = .false.
          Write(message,'(a,es12.5,a,es23.15)') 'lambda12=', probes(iprobe), ' hnse(1)=', hnse(1)
        EndIf
        Do j = 2, izmax
          k = j - 1
          z2 = real(k,dp)
          hw = z2 * ztilde * lambda0
          hi = kbi * zinter * lambda0**bi * intermediate_charge_factor(z2)
          hs = strong_exponent(z2)
          h0 = rate_side_blend(hw,hw,hi,hs)
          If ( k == probe_z ) probe_expected = h0
          expected = expected + h0
          difference = abs(hnse(j) - expected)
          If ( difference > 1.0e-12_dp * (1.0_dp + abs(expected)) .and. passed ) Then
            passed = .false.
            Write(message,'(a,es12.5,a,f5.2,a,i0,a,2es23.15)') 'lambda12=', probes(iprobe), &
              & ' hi/hs=', hi_scales(iscale), ' Z=', j, ' hnse, expected=', hnse(j), expected
          EndIf
        EndDo

        ! Screening factor of the probed capture itself.
        probe_h0 = hnse(probe_z+1) - hnse(probe_z)
        If ( abs(probe_h0 - probe_expected) > 1.0e-12_dp * (1.0_dp + abs(probe_expected)) ) Then
          probe_failures = probe_failures + 1
          If ( probe_failures == 1 ) Write(probe_message,'(a,es12.5,a,f5.2,a,2es23.15)') &
            & 'lambda12=', probes(iprobe), ' hi/hs=', hi_scales(iscale), ' h0, expected=', &
            & probe_h0, probe_expected
        EndIf
      EndDo
    EndDo
    ! Report probe failures first; otherwise keep the first accumulated-sum failure.
    If ( probe_failures > 0 ) Then
      passed = .false.
      Write(message,'(i0,a,i0,a,a)') probe_failures, ' of ', &
        & size(probes)*size(hi_scales), ' probes differ; first: ', trim(probe_message)
    EndIf

    ! Unscreened control.
    iscrn = 0
    Call nse_screen
    If ( any(hnse /= 0.0_dp) .and. passed ) Then
      passed = .false.
      message = 'unscreened hnse is nonzero'
    EndIf

    stub_ztilde = default_ztilde
    stub_zinter = default_zinter
    stub_lambda0 = default_lambda0
    stub_gammae = default_gammae
    Call check(error,passed,trim(message))

    Return

  Contains

    Pure Real(dp) Function intermediate_charge_factor(z2) Result(zetai)
      ! (Z1+Z2)**(b+1) - Z1**(b+1) - Z2**(b+1) for Z1 = 1, Graboske et al. (1973) Table 4
      Use xnet_constants, Only: bip1
      Real(dp), Intent(in) :: z2
      zetai = (1.0_dp + z2)**bip1 - 1.0_dp - z2**bip1
    End Function intermediate_charge_factor

    Pure Real(dp) Function strong_exponent(z2) Result(hs)
      ! DeWitt & Slattery (2003) free energies with linear mixing for Z1 = 1 capture by Z2
      Real(dp), Intent(in) :: z2
      hs = free_energy(1.0_dp) + free_energy(z2) - free_energy(1.0_dp+z2)
    End Function strong_exponent

    Pure Real(dp) Function free_energy(z) Result(f)
      Use xnet_constants, Only: cds
      Real(dp), Intent(in) :: z
      Real(dp) :: gammaz
      gammaz = gammae * z**(5.0_dp/3.0_dp)
      f = cds(1)*gammaz + cds(2)*gammaz**cds(5)/cds(5) + cds(3)*log(gammaz) + cds(4)
    End Function free_energy

    Pure Real(dp) Function rate_side_blend(lambda,hw,hi,hs) Result(h)
      ! Transitions of screen_blend: weak to intermediate over lambda 0.1-0.125; then, if
      ! hi >= hs, intermediate to strong over 2.0-2.15, otherwise over 4.85-5.0; strong above 5.0.
      Real(dp), Intent(in) :: lambda, hw, hi, hs
      Real(dp) :: theta
      If ( lambda <= 0.1_dp ) Then
        h = hw
      ElseIf ( lambda <= 0.125_dp ) Then
        theta = (lambda - 0.125_dp) / (0.1_dp - 0.125_dp)
        h = theta*hw + (1.0_dp - theta)*hi
      ElseIf ( lambda <= 2.0_dp ) Then
        h = hi
      ElseIf ( lambda > 5.0_dp ) Then
        h = hs
      ElseIf ( hi >= hs ) Then
        If ( lambda <= 2.15_dp ) Then
          theta = (lambda - 2.15_dp) / (2.0_dp - 2.15_dp)
          h = theta*hi + (1.0_dp - theta)*hs
        Else
          h = hs
        EndIf
      ElseIf ( lambda <= 4.85_dp ) Then
        h = hi
      Else
        theta = (lambda - 4.85_dp) / (5.0_dp - 4.85_dp)
        h = theta*hs + (1.0_dp - theta)*hi
      EndIf
    End Function rate_side_blend

  End Subroutine test_nse_screen_blend

  Subroutine test_nse_screen_cp98(error)
    ! Check the CP98 NSE Coulomb corrections hnse(Z) = Z*f(Gamma_e) - f(Gamma_e*Z**(5/3)) against
    ! an independent evaluation of the Chabrier & Potekhin (1998) free energy, Eq. (28), with
    ! A3 = -sqrt(3)/2 - A1/sqrt(A2), from weak to strong liquid coupling. Then check the
    ! Debye-Huckel limit f/Gamma**(3/2) -> -1/sqrt(3) at small Gamma_e.
    Use nuclear_data, Only: izmax
    Use xnet_constants, Only: avn, bok, e2, pi, third
    Use xnet_controls, Only: iscrn
    Use xnet_nse, Only: nse_screen_CP98, rhonse, t9nse, yense
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error

    ! Electron coupling of the compared states; Gamma_i = Gamma_e*Z**(5/3) runs from 1e-3 to 130.
    ! The production logarithm loses about eps/Gamma**(3/2) relative precision to cancellation
    ! (up to about 5e-12 at Gamma_e = 1e-3), so smaller couplings are left to the limit check.
    Real(dp), Parameter :: gammae_fit(4) = (/ 1.0e-3_dp, 1.0e-2_dp, 0.1_dp, 0.5_dp /)
    ! Small couplings for the Debye-Huckel limit. Cancellation costs up to about 2e-7 relative
    ! at 1e-6 (allowance 1e-5); the next term in the expansion is O(Gamma).
    Real(dp), Parameter :: gammae_dh(2) = (/ 1.0e-6_dp, 1.0e-5_dp /)
    Real(dp), Parameter :: t9 = 5.0_dp, ye = 0.5_dp
    Character(400) :: message
    Character(160) :: fit_message, dh_message
    Character(80) :: count_text
    Integer :: i, j, fit_failures, dh_failures
    Real(dp) :: h(izmax), gammae, z, expected, limit, gammaz
    Logical :: passed

    Call initialize_nse_fixture
    passed = .true.
    message = ''
    fit_message = ''
    dh_message = ''
    fit_failures = 0
    dh_failures = 0
    iscrn = 1
    t9nse = t9
    yense = ye

    Do i = 1, size(gammae_fit)
      Call set_state(gammae_fit(i),gammae)
      Call nse_screen_CP98(h)
      If ( abs(h(1)) > 0.0_dp .and. passed ) Then
        passed = .false.
        Write(message,'(a,es9.2,a,es23.15)') 'Gamma_e=', gammae_fit(i), ' hnse(1)=', h(1)
      EndIf
      Do j = 2, izmax
        z = real(j,dp)
        expected = z*free_energy(gammae) - free_energy(gammae*z**(5.0_dp/3.0_dp))
        If ( abs(h(j) - expected) > 1.0e-10_dp*abs(expected) ) Then
          fit_failures = fit_failures + 1
          If ( fit_failures == 1 ) Write(fit_message,'(a,es9.2,a,i0,a,2es23.15)') &
            & 'Gamma_e=', gammae_fit(i), ' Z=', j, ' hnse, expected=', h(j), expected
        EndIf
      EndDo
    EndDo

    ! Debye-Huckel limit: hnse(Z) -> Gamma_e**(3/2)*(Z**(5/2) - Z)/sqrt(3), with relative
    ! deviation below Gamma_e*Z**(5/3) plus the cancellation allowance.
    Do i = 1, size(gammae_dh)
      Call set_state(gammae_dh(i),gammae)
      Call nse_screen_CP98(h)
      Do j = 2, izmax
        z = real(j,dp)
        gammaz = gammae*z**(5.0_dp/3.0_dp)
        limit = gammae**1.5_dp * (z**2.5_dp - z) / sqrt(3.0_dp)
        If ( abs(h(j)/limit - 1.0_dp) > gammaz + 1.0e-5_dp ) Then
          dh_failures = dh_failures + 1
          If ( dh_failures == 1 ) Write(dh_message,'(a,es9.2,a,i0,a,es23.15)') &
            & 'Gamma_e=', gammae_dh(i), ' Z=', j, ' hnse/limit=', h(j)/limit
        EndIf
      EndDo
    EndDo

    ! Report both comparisons; otherwise keep the hnse(1) failure.
    If ( fit_failures > 0 .or. dh_failures > 0 ) Then
      passed = .false.
      message = ''
      If ( fit_failures > 0 ) Write(message,'(i0,a,i0,a,a,a)') fit_failures, ' of ', &
        & size(gammae_fit)*(izmax-1), ' CP98 values differ (first: ', trim(fit_message), '); '
      If ( dh_failures > 0 ) Then
        Write(count_text,'(i0,a,i0,a)') dh_failures, ' of ', size(gammae_dh)*(izmax-1), &
          & ' outside the Debye-Huckel limit (first:'
        message = trim(message)//' '//trim(count_text)//' '//trim(dh_message)//')'
      EndIf
    EndIf

    ! Unscreened control.
    iscrn = 0
    Call nse_screen_CP98(h)
    If ( any(abs(h) > 0.0_dp) .and. passed ) Then
      passed = .false.
      message = 'unscreened CP98 hnse is nonzero'
    EndIf

    Call check(error,passed,trim(message))

    Return

  Contains

    Subroutine set_state(target,gammae)
      ! Choose rhonse so that Gamma_e = e2/(a_e*kT) with a_e = (3/(4*pi*avn*rho*Ye))**(1/3).
      Real(dp), Intent(in) :: target
      Real(dp), Intent(out) :: gammae
      Real(dp) :: ae
      rhonse = 3.0_dp / (4.0_dp*pi*avn*ye) * (target*t9*bok/e2)**3
      ae = (3.0_dp / (4.0_dp*pi*avn*rhonse*ye))**third
      gammae = e2 / (ae*t9*bok)
    End Subroutine set_state

    Pure Real(dp) Function free_energy(gamma) Result(f)
      ! Chabrier & Potekhin (1998) Eq. (28), one-component plasma free energy per ion in kT
      Real(dp), Intent(in) :: gamma
      Real(dp), Parameter :: a1 = -0.9052_dp, a2 = 0.6322_dp
      Real(dp) :: a3
      a3 = -0.5_dp*sqrt(3.0_dp) - a1/sqrt(a2)
      f = a1*( sqrt(gamma*(a2 + gamma)) - a2*asinh(sqrt(gamma/a2)) ) &
        & + 2.0_dp*a3*( sqrt(gamma) - atan(sqrt(gamma)) )
    End Function free_energy

  End Subroutine test_nse_screen_cp98

  Subroutine initialize_zone_fixture
    Use xnet_conditions, Only: nh, rhoh, t9h, th
    Use xnet_controls, Only: lzactive, nzbatchmx
    Implicit None

    Integer :: zone


    nzbatchmx = 3
    If ( allocated(lzactive) ) Deallocate(lzactive)
    Allocate(lzactive(3))
    lzactive = .True.

    If ( allocated(nh) ) Deallocate(nh)
    If ( allocated(th) ) Deallocate(th)
    If ( allocated(t9h) ) Deallocate(t9h)
    If ( allocated(rhoh) ) Deallocate(rhoh)
    Allocate(nh(3),th(3,3),t9h(3,3),rhoh(3,3))
    nh = 3
    Do zone = 1, 3
      th(:,zone) = (/ 1.0_dp, 2.0_dp, 4.0_dp /)
      t9h(:,zone) = (/ 10.0_dp, 20.0_dp, 40.0_dp /) + real(zone-1,dp)
      rhoh(:,zone) = (/ 100.0_dp, 400.0_dp, 1600.0_dp /) + real(zone-1,dp)
    EndDo

    Return
  End Subroutine initialize_zone_fixture

  Subroutine initialize_nuclear_fixture
    Use nuclear_data, Only: aa, ny, zz, zz2, zzi
    Implicit None

    ny = 2
    If ( allocated(aa) ) Deallocate(aa)
    If ( allocated(zz) ) Deallocate(zz)
    If ( allocated(zz2) ) Deallocate(zz2)
    If ( allocated(zzi) ) Deallocate(zzi)
    Allocate(aa(2),zz(2),zz2(2),zzi(2))
    aa = (/ 1.0_dp, 4.0_dp /)
    zz = (/ 1.0_dp, 2.0_dp /)
    zz2 = (/ 1.0_dp, 4.0_dp /)
    zzi = (/ 1.0_dp, 2.989698497269877_dp /)

    Return
  End Subroutine initialize_nuclear_fixture

  Subroutine initialize_nse_fixture
    Use nuclear_data, Only: aa, angm, be, g, ia, iz, izmax, mex, mm, ng, nname, nn, ny, t9i, &
      & zz, zz2, zzi, zseq, zseq53, zseqi
    Use xnet_constants, Only: avn, bip1, five3rd, thbim1
    Use xnet_controls, Only: idiag, itsout
    Use xnet_nse, Only: nse_initialize, xnse
    Implicit None

    Integer :: i

    If ( allocated(xnse) ) Return

    ny = 8
    izmax = 28
    If ( allocated(aa) ) Deallocate(aa)
    If ( allocated(zz) ) Deallocate(zz)
    If ( allocated(zz2) ) Deallocate(zz2)
    If ( allocated(zzi) ) Deallocate(zzi)
    Allocate(aa(ny),angm(ny),be(ny),g(ng,ny),ia(ny),iz(ny),mex(ny),mm(ny),nname(ny), &
      & nn(ny),t9i(ng),zz(ny),zz2(ny),zzi(ny))
    Allocate(zseq(0:izmax+2),zseq53(0:izmax+2),zseqi(0:izmax+2))

    nname = (/ '    n', '    p', '  he4', ' si28', ' fe52', ' fe54', ' ni56', ' ni58' /)
    ia = (/ 1, 1, 4, 28, 52, 54, 56, 58 /)
    iz = (/ 0, 1, 2, 14, 26, 26, 28, 28 /)
    aa = real(ia,dp)
    zz = real(iz,dp)
    nn = aa - zz
    be = (/ 0.0_dp, 0.0_dp, 28.2957_dp, 236.5369_dp, 447.6996_dp, 471.7696_dp, &
      & 483.9957_dp, 506.4590_dp /)
    mex = 0.0_dp
    mm = aa / avn
    angm = 1.0_dp
    g = 1.0_dp
    t9i = (/ (0.5_dp*real(i,dp), i=1,ng) /)
    zz2 = zz*zz
    zzi = zz**thbim1
    zseq = (/ (real(i,dp), i=0,izmax+2) /)
    zseq53 = zseq**five3rd
    zseqi = zseq**bip1
    idiag = 0
    itsout = 0
    Call nse_initialize

    Return
  End Subroutine initialize_nse_fixture

  Subroutine check_nse_solution(error,expected_ye)
    Use, Intrinsic :: ieee_arithmetic, Only: ieee_is_finite
    Use nuclear_data, Only: aa, zz
    Use xnet_nse, Only: knrtot, xnse, ynse
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp), Intent(in) :: expected_ye

    Call check(error,all(ieee_is_finite(xnse)))
    If ( allocated(error) ) Return
    Call check(error,all(ieee_is_finite(ynse)))
    If ( allocated(error) ) Return
    Call check(error,all(xnse >= 0.0_dp))
    If ( allocated(error) ) Return
    Call check(error,all(ynse >= 0.0_dp))
    If ( allocated(error) ) Return
    Call check(error,all(abs(aa*ynse-xnse) <= 1.0e-12_dp))
    If ( allocated(error) ) Return
    Call check(error,sum(xnse),1.0_dp,thr=1.0e-8_dp)
    If ( allocated(error) ) Return
    Call check(error,sum(zz*xnse/aa),expected_ye,thr=1.0e-8_dp)
    If ( allocated(error) ) Return
    Call check(error,sum(aa*ynse),1.0_dp,thr=1.0e-8_dp)
    If ( allocated(error) ) Return
    Call check(error,sum(zz*ynse),expected_ye,thr=1.0e-8_dp)
    If ( allocated(error) ) Return
    Call check(error,all(knrtot >= 0))
    If ( allocated(error) ) Return
    Call check(error,knrtot(3) > 0)

    Return
  End Subroutine check_nse_solution

  Subroutine check_trajectory(error,nf,t9,rho,expected_nf,expected_t9,expected_rho)
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Integer, Intent(in) :: expected_nf, nf
    Real(dp), Intent(in) :: expected_rho, expected_t9, rho, t9

    Call check(error,nf,expected_nf)
    If ( allocated(error) ) Return
    Call check(error,t9,expected_t9,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,rho,expected_rho,thr=tolerance)

    Return
  End Subroutine check_trajectory

  Subroutine check_moments(error,ye,ytot,abar,zbar,z2bar,zibar, &
    & expected_ye,expected_ytot,expected_abar,expected_zbar,expected_z2bar,expected_zibar)
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp), Intent(in) :: abar, expected_abar, expected_ye, expected_ytot
    Real(dp), Intent(in) :: expected_z2bar, expected_zbar, expected_zibar
    Real(dp), Intent(in) :: ye, ytot, z2bar, zbar, zibar

    Call check(error,ye,expected_ye,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,ytot,expected_ytot,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,abar,expected_abar,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,zbar,expected_zbar,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,z2bar,expected_z2bar,thr=tolerance)
    If ( allocated(error) ) Return
    Call check(error,zibar,expected_zibar,thr=tolerance)

    Return
  End Subroutine check_moments

  Subroutine check_nnu(error,nf,ltnu,flux,expected_nf,expected_temperature,expected_flux)
    Use xnet_nnu, Only: nnuspec
    Implicit None

    Type(error_type), Allocatable, Intent(out) :: error
    Integer, Intent(in) :: expected_nf, nf
    Real(dp), Intent(in) :: expected_flux(nnuspec), expected_temperature(nnuspec)
    Real(dp), Intent(in) :: flux(nnuspec), ltnu(nnuspec)

    Call check(error,nf,expected_nf)
    If ( allocated(error) ) Return
    Call check(error,all(abs(ltnu-log(expected_temperature)) <= tolerance))
    If ( allocated(error) ) Return
    Call check(error,all(abs(flux-expected_flux) <= tolerance))

    Return
  End Subroutine check_nnu

End Module test_xnet_contracts

Program xnet_contract_test_runner
  Use, Intrinsic :: iso_fortran_env, Only: error_unit
  Use test_xnet_contracts, Only: collect_xnet_contracts
  Use testdrive, Only: new_testsuite, run_testsuite, testsuite_type
  Implicit None

  Integer :: stat
  Type(testsuite_type), Allocatable :: testsuites(:)

  stat = 0
  testsuites = [ new_testsuite('XNet deterministic contracts',collect_xnet_contracts) ]
  Write(error_unit,'("# Testing: ",a)') testsuites(1)%name
  Call run_testsuite(testsuites(1)%collect,error_unit,stat,parallel=.False.)

  If ( stat > 0 ) Then
    Write(error_unit,'(i0,1x,a)') stat,'test(s) failed'
    Stop 1
  EndIf
End Program xnet_contract_test_runner
