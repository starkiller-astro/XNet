Module test_xnet_screening
  Use testdrive, Only: check, error_type, new_unittest, unittest_type
  Use xnet_types, Only: dp
  Implicit None
  Private
  Real(dp), Parameter :: value_tolerance = 128.0_dp*epsilon(1.0_dp)
  Real(dp), Parameter :: derivative_tolerance = 5.0e-9_dp
  Public :: collect_screening_tests
Contains
  Subroutine collect_screening_tests(testsuite)
    Implicit None
    Type(unittest_type), Allocatable, Intent(out) :: testsuite(:)
    testsuite = [ &
      & new_unittest('three-reactant strong value',test_strong), &
      & new_unittest('three-reactant strong temperature derivative',test_derivative), &
      & new_unittest('three-reactant permutation invariance',test_permutations), &
      & new_unittest('three-reactant blend transitions',test_blends), &
      & new_unittest('weak blend temperature derivative',test_weak_derivatives), &
      & new_unittest('early strong blend temperature derivative',test_early_derivatives), &
      & new_unittest('late strong blend temperature derivative',test_late_derivatives), &
      & new_unittest('production screening temperature derivatives',test_screening_derivatives) ]
    Return
  End Subroutine collect_screening_tests

  Subroutine strong_pairs(h,dh)
    Use xnet_conditions, Only: t9t
    Use xnet_eos, Only: lambda_at_one, intermediate_moment
    Use xnet_screening, Only: screening, h2, dh2dt9
    Implicit None
    Real(dp), Intent(out) :: h(3), dh(3)

    t9t = 1.0_dp
    lambda_at_one = 10.0_dp
    intermediate_moment = 1.0_dp
    Call screening
    ! Sequential fusion cancels the intermediate Coulomb free energy (issue #171).
    ! These two-body production paths contain no three-reactant expression.
    h = (/ h2(1,1)+h2(2,1), h2(3,1)+h2(4,1), h2(3,1) /)
    dh = (/ dh2dt9(1,1)+dh2dt9(2,1), dh2dt9(3,1)+dh2dt9(4,1), dh2dt9(3,1) /)
    Return
  End Subroutine strong_pairs

  Subroutine test_strong(error)
    Use xnet_screening, Only: h3, dh3dt9
    Implicit None
    Type(error_type), Allocatable, Intent(out) :: error
    Integer, Parameter :: reactions(3) = (/ 1,2,5 /)
    Real(dp) :: h(3), dh(3)
    Integer :: i, mu

    Call strong_pairs(h,dh)
    Do i = 1, size(reactions)
      mu = reactions(i)
      Call check(error,abs(h3(mu,1)-h(i)) <= value_tolerance*max(1.0_dp,abs(h(i))), &
        & 'strong value must equal sequential two-reactant screening')
      If ( allocated(error) ) Return
      Call check(error,abs(dh3dt9(mu,1)-dh(i)) <= value_tolerance*max(1.0_dp,abs(dh(i))), &
        & 'strong derivative must equal sequential two-reactant derivatives')
      If ( allocated(error) ) Return
    EndDo
    Return
  End Subroutine test_strong

  Subroutine test_derivative(error)
    Use xnet_conditions, Only: t9t
    Use xnet_screening, Only: screening, h3, dh3dt9
    Implicit None
    Type(error_type), Allocatable, Intent(out) :: error
    Integer, Parameter :: reactions(3) = (/ 1,2,5 /)
    Real(dp), Parameter :: step = epsilon(1.0_dp)**(1.0_dp/3.0_dp)
    Real(dp) :: h(3), dh(3), returned(3), plus(3), minus(3), difference(3)
    Integer :: i

    Call strong_pairs(h,dh)
    returned = dh3dt9(reactions,1)
    t9t = 1.0_dp+step
    Call screening
    plus = h3(reactions,1)
    t9t = 1.0_dp-step
    Call screening
    minus = h3(reactions,1)
    difference = (plus-minus)/(2.0_dp*step)
    Do i = 1, size(reactions)
      Call check(error,abs(returned(i)-difference(i)) <= derivative_tolerance*max(1.0_dp,abs(returned(i))), &
        & 'strong derivative must agree with temperature finite differences')
      If ( allocated(error) ) Return
    EndDo
    t9t = 1.0_dp
    Return
  End Subroutine test_derivative

  Subroutine test_permutations(error)
    Use xnet_screening, Only: h3, dh3dt9
    Implicit None
    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp) :: h(3), dh(3)
    Integer :: mu

    Call strong_pairs(h,dh)
    ! The middle slot must not select which charged ion contributes to screening.
    Do mu = 3, 4
      Call check(error,abs(h3(mu,1)-h3(2,1)) <= value_tolerance*max(1.0_dp,abs(h3(2,1))), &
        & 'p+alpha+alpha value must be independent of reactant order')
      If ( allocated(error) ) Return
      Call check(error,abs(dh3dt9(mu,1)-dh3dt9(2,1)) <= value_tolerance*max(1.0_dp,abs(dh3dt9(2,1))))
      If ( allocated(error) ) Return
    EndDo
    Call check(error,abs(h3(5,1)-h3(6,1)) <= value_tolerance*max(1.0_dp,abs(h3(5,1))), &
      & 'moving a neutral reactant into the middle slot must preserve the value')
    Return
  End Subroutine test_permutations

  Subroutine test_blends(error)
    Use xnet_constants, Only: bi, kbi
    Use xnet_eos, Only: lambda_at_one, intermediate_moment
    Use xnet_screening, Only: screening, h3, zeta3w, zeta3i
    Implicit None
    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp), Parameter :: offset = 1.0e-7_dp
    Real(dp), Parameter :: lambdas(14) = (/ 2.0_dp-offset,2.0_dp,2.0_dp+offset,2.075_dp, &
      & 2.15_dp-offset,2.15_dp,2.15_dp+offset,4.85_dp-offset,4.85_dp,4.85_dp+offset, &
      & 4.925_dp,5.0_dp-offset,5.0_dp,5.0_dp+offset /)
    Real(dp), Parameter :: ratios(2) = (/ 0.5_dp,1.5_dp /)
    Integer, Parameter :: reactions(3) = (/ 1,2,5 /)
    Real(dp) :: h(3), dh(3), hi, weight, expected, lambda
    Integer :: i, j, k, mu

    Call strong_pairs(h,dh)
    Do i = 1, size(reactions)
      mu = reactions(i)
      Do j = 1, size(ratios)
        hi = ratios(j)*h(i)
        Do k = 1, size(lambdas)
          lambda = lambdas(k)
          lambda_at_one = lambda/zeta3w(mu)
          intermediate_moment = hi/(kbi*lambda_at_one**bi*zeta3i(mu))
          Call screening
          ! Independently set the strong weight on the two existing transition intervals.
          If ( j == 2 ) Then
            weight = max(0.0_dp,min(1.0_dp,(lambda-2.0_dp)/0.15_dp))
          Else
            weight = max(0.0_dp,min(1.0_dp,(lambda-4.85_dp)/0.15_dp))
          EndIf
          expected = (1.0_dp-weight)*hi+weight*h(i)
          Call check(error,abs(h3(mu,1)-expected) <= value_tolerance*max(1.0_dp,abs(expected)), &
            & 'blend value must use all reactants through both strong transitions')
          If ( allocated(error) ) Return
        EndDo
      EndDo
    EndDo
    Return
  End Subroutine test_blends
  Subroutine test_weak_derivatives(error)
    Implicit None
    Type(error_type), Allocatable, Intent(out) :: error
    Call check_blend_derivatives(error, &
      & (/ 0.0999_dp,0.1_dp,0.1001_dp,0.1125_dp,0.1249_dp,0.125_dp,0.1251_dp /))
    Return
  End Subroutine test_weak_derivatives

  Subroutine test_early_derivatives(error)
    Implicit None
    Type(error_type), Allocatable, Intent(out) :: error
    Call check_blend_derivatives(error, &
      & (/ 1.9999_dp,2.0_dp,2.0001_dp,2.075_dp,2.1499_dp,2.15_dp,2.1501_dp /))
    Return
  End Subroutine test_early_derivatives

  Subroutine test_late_derivatives(error)
    Implicit None
    Type(error_type), Allocatable, Intent(out) :: error
    Call check_blend_derivatives(error, &
      & (/ 4.8499_dp,4.85_dp,4.8501_dp,4.925_dp,4.9999_dp,5.0_dp,5.0001_dp /))
    Return
  End Subroutine test_late_derivatives

  Subroutine check_blend_derivatives(error,lambdas)
    Implicit None
    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp), Intent(in) :: lambdas(:)
    Real(dp), Parameter :: steps(3) = (/ 1.0e-5_dp,3.0e-6_dp,1.0e-6_dp /)
    Real(dp), Parameter :: ratios(3) = (/ 0.5_dp,1.5_dp,1.0_dp /)
    Real(dp), Parameter :: slopes(2) = (/ 0.0_dp,0.4_dp /)
    Real(dp) :: h, dh, plus, minus, unused, difference, step
    Integer :: i, j, k, l
    Character(160) :: message

    Do i = 1, size(lambdas)
      Do j = 1, size(ratios)
        Do k = 1, size(slopes)
          Call sample_blend(1.0_dp,lambdas(i),ratios(j),slopes(k),h,dh)
          Do l = 1, size(steps)
            step = steps(l)
            Call sample_blend(1.0_dp-step,lambdas(i),ratios(j),slopes(k),minus,unused)
            If ( i == 2 .or. i == 6 ) Then
              ! At a join, <= selects the branch on the lower-lambda side. The slope is nonnegative.
              Call sample_blend(1.0_dp-2.0_dp*step,lambdas(i),ratios(j),slopes(k),plus,unused)
              difference = (3.0_dp*h-4.0_dp*minus+plus)/(2.0_dp*step)
            Else
              Call sample_blend(1.0_dp+step,lambdas(i),ratios(j),slopes(k),plus,unused)
              difference = (plus-minus)/(2.0_dp*step)
            EndIf
            Write(message,'(a,4es16.7)') 'blend finite difference: lambda, hi/hs, slope, step=', &
              & lambdas(i),ratios(j),slopes(k),step
            Call check(error,abs(dh-difference) <= derivative_tolerance*max(1.0_dp,abs(dh)),trim(message))
            If ( allocated(error) ) Return
          EndDo
        EndDo
      EndDo
    EndDo
    Return
  End Subroutine check_blend_derivatives

  Subroutine sample_blend(t,lambda_ref,ratio,slope,h,dh)
    Use xnet_screening, Only: screen_blend
    Implicit None
    Real(dp), Intent(in) :: t, lambda_ref, ratio, slope
    Real(dp), Intent(out) :: h, dh
    Real(dp) :: delta, hw, hi, hs, dhw, dhi, dhs

    ! Polynomial components give an independent finite-difference check of the returned blend.
    delta = t-1.0_dp
    hw = lambda_ref*(1.0_dp+slope*delta)
    dhw = lambda_ref*slope
    hi = ratio*(1.0_dp+0.3_dp*delta+0.2_dp*delta**2)
    dhi = ratio*(0.3_dp+0.4_dp*delta)
    hs = 1.0_dp+0.1_dp*delta+0.1_dp*delta**2
    dhs = 0.1_dp+0.2_dp*delta
    If ( ratio == 1.0_dp ) Then
      ! Equal components throughout the stencil avoid an unrelated hi/hs branch crossing.
      hi = hs
      dhi = dhs
    EndIf
    Call screen_blend(hw,hw,hi,hs,dhw,dhi,dhs,h,dh)
    Return
  End Subroutine sample_blend

  Subroutine test_screening_derivatives(error)
    Use xnet_constants, Only: bi, kbi
    Use xnet_conditions, Only: t9t
    Use xnet_eos, Only: lambda_at_one, intermediate_moment, electron_power
    Use xnet_screening, Only: zeta2w, zeta3w, zeta4w, zeta2i, zeta3i, zeta4i
    Implicit None
    Type(error_type), Allocatable, Intent(out) :: error
    Real(dp), Parameter :: lambdas(3) = (/ 0.1125_dp,2.075_dp,4.925_dp /)
    Real(dp), Parameter :: ratios(2) = (/ 0.5_dp,1.5_dp /)
    Real(dp), Parameter :: powers(2) = (/ 0.0_dp,0.2_dp /)
    Real(dp), Parameter :: steps(3) = (/ 1.0e-5_dp,3.0e-6_dp,1.0e-6_dp /)
    Real(dp) :: strong(3), zweak(3), zinter(3), h(3), dh(3), plus(3), minus(3), unused(3), difference
    Integer :: arity, i, j, k, l
    Character(160) :: message

    t9t = 1.0_dp
    lambda_at_one = 100.0_dp
    intermediate_moment = 1.0_dp
    electron_power = 0.0_dp
    Call screening_values(strong,unused)
    zweak = (/ zeta2w(1),zeta3w(1),zeta4w(1) /)
    zinter = (/ zeta2i(1),zeta3i(1),zeta4i(1) /)
    Do arity = 1, 3
      Do i = 1, size(lambdas)
        lambda_at_one = lambdas(i)/zweak(arity)
        Do j = 1, size(ratios)
          intermediate_moment = ratios(j)*strong(arity)/(kbi*lambda_at_one**bi*zinter(arity))
          Do k = 1, size(powers)
            electron_power = powers(k)
            t9t = 1.0_dp
            Call screening_values(h,dh)
            Do l = 1, size(steps)
              t9t = 1.0_dp+steps(l)
              Call screening_values(plus,unused)
              t9t = 1.0_dp-steps(l)
              Call screening_values(minus,unused)
              difference = (plus(arity)-minus(arity))/(2.0_dp*steps(l))
              Write(message,'(a,i1,4es16.7)') 'production derivative: arity, lambda, hi/hs, electron power, step=', &
                & arity+1,lambdas(i),ratios(j),powers(k),steps(l)
              Call check(error,abs(dh(arity)-difference) <= &
                & derivative_tolerance*max(1.0_dp,abs(dh(arity))),trim(message))
              If ( allocated(error) ) Return
            EndDo
          EndDo
        EndDo
      EndDo
    EndDo
    t9t = 1.0_dp
    electron_power = 0.0_dp
    Return
  End Subroutine test_screening_derivatives

  Subroutine screening_values(h,dh)
    Use xnet_screening, Only: screening, h2, h3, h4, dh2dt9, dh3dt9, dh4dt9
    Implicit None
    Real(dp), Intent(out) :: h(3), dh(3)
    Call screening
    h = (/ h2(1,1),h3(1,1),h4(1,1) /)
    dh = (/ dh2dt9(1,1),dh3dt9(1,1),dh4dt9(1,1) /)
    Return
  End Subroutine screening_values
End Module test_xnet_screening

Program screening_test_runner
  Use, Intrinsic :: iso_fortran_env, Only: error_unit
  Use nuclear_data, Only: izmax, zseq, zseq53, zseqi
  Use xnet_constants, Only: five3rd, thbim1
  Use xnet_screening, Only: screening_initialize, screening_finalize
  Use xnet_types, Only: dp
  Use test_xnet_screening, Only: collect_screening_tests
  Use testdrive, Only: run_testsuite
  Implicit None
  Integer :: j, stat

  Do j = 1, izmax+2
    zseq(j) = real(j,dp)
  EndDo
  zseq53 = zseq**five3rd
  zseqi = zseq**thbim1
  Call screening_initialize
  stat = 0
  Call run_testsuite(collect_screening_tests,error_unit,stat,parallel=.False.)
  Call screening_finalize
  If ( stat > 0 ) Stop 1
End Program screening_test_runner
