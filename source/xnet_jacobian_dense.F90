!***************************************************************************************************
! xnet_jacobian_dense.F90 10/18/17
! The routines in this file assume a dense Jacobian and use a dense linear algebra package.
!
! The bulk of the computational cost of the network (60-95%) is the solving of the matrix equation.
! Careful selection of the matrix solver is therefore very important to fast computation. For
! networks from a few dozen up to a couple hundred species, hand tuned dense solvers such as those
! supplied by the hardware manufacturer (often LAPACK) or third-parties like NAG, IMSL, etc. are
! fastest. However for larger matrices, sparse solvers are faster.
!***************************************************************************************************

#include "xnet_macros.fh"

#if !defined(USE_NOPIVOT)
#define USE_NOPIVOT 0
#endif

Module xnet_jacobian
  !-------------------------------------------------------------------------------------------------
  ! The Jacobian matrix for the solver.
  !-------------------------------------------------------------------------------------------------
  Use, Intrinsic :: iso_c_binding
  Use xnet_types, Only: dp
  Implicit None
  Real(dp), Allocatable, Target :: dydotdy(:,:,:) ! dYdot/dY part of jac
  Real(dp), Allocatable, Target :: jac(:,:,:)     ! the Jacobian matrix
  Real(dp), Allocatable, Target :: rhs(:,:)       ! the Jacobian matrix
  Integer, Allocatable, Target :: indx(:,:)       ! Pivots in the LU decomposition
  Integer, Allocatable, Target :: info(:)

  Type(C_PTR), Allocatable, Target :: hjac(:), hrhs(:), hindx(:)
  Type(C_PTR), Allocatable, Target :: djac(:), drhs(:), dindx(:)

  ! Array size parameters
  Real(C_DOUBLE), Parameter :: ddummy = 0.0
  Integer(C_INT), Parameter :: idummy = 0
  Integer(C_INTPTR_T), Parameter :: cptr_dummy = 0
  Integer(C_SIZE_T), Parameter :: sizeof_double = c_sizeof(ddummy)
  Integer(C_SIZE_T), Parameter :: sizeof_int = c_sizeof(idummy)
  Integer(C_SIZE_T), Parameter :: sizeof_cptr = c_sizeof(cptr_dummy)
  Integer(C_SIZE_T) :: sizeof_jac, sizeof_rhs, sizeof_indx, sizeof_info, sizeof_batch

  ! Parameters for GPU array dimensions
  Integer :: msize ! Size of linear system to be solved

  Real(dp), Allocatable, Target :: diag0(:)
  Real(dp), Allocatable, Target :: mult1(:)

  Real(dp), Parameter :: pivot_thresh = 1.0e-4
  Logical, Allocatable :: pivot(:)

  !XOMP threadprivate(dydotdy,jac,rhs,indx,info,hjac,hrhs,hindx,djac,drhs,dindx,diag0,mult1,pivot)

Contains

  Subroutine jacobian_initialize(data_dir)
    !-----------------------------------------------------------------------------------------------
    ! Initializes the Jacobian data.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny
    Use xnet_controls, Only: iheat, gpu_queue, nzbatchmx
    Use xnet_gpu, Only: dev_ptr
    Implicit None

    ! Input variables
    Character(*), Intent(in) :: data_dir

    ! Local variables
    Integer :: izb

    ! Calculate array sizes
    If ( iheat > 0 ) Then
      msize = ny + 1
    Else
      msize = ny
    EndIf

    !XOMP parallel default(shared) private(izb)
    Allocate (diag0(nzbatchmx))
    Allocate (mult1(nzbatchmx))
    Allocate (pivot(nzbatchmx))
    diag0 = 0.0
    mult1 = 1.0
    pivot = .false.

    Allocate (dydotdy(msize,msize,nzbatchmx))
    Allocate (jac(msize,msize,nzbatchmx))
    Allocate (rhs(msize,nzbatchmx))
    Allocate (indx(msize,nzbatchmx))
    Allocate (info(nzbatchmx))
    dydotdy = 0.0
    jac = 0.0
    rhs = 0.0
    indx = 0
    info = 0

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(dydotdy,jac,rhs,indx,info,diag0,mult1,pivot)
#if defined(XNET_OMP_OL)
    ! dev_ptr below needs these mappings; an asynchronous OpenMP enter data maps when its task runs.
    !$omp taskwait depend(inout:gpu_queue)
#endif

    Allocate (hjac(nzbatchmx))
    Allocate (hrhs(nzbatchmx))
    Allocate (hindx(nzbatchmx))
    Do izb = 1, nzbatchmx
      hjac(izb) = c_loc( jac(1,1,izb) )
      hrhs(izb) = c_loc( rhs(1,izb) )
      hindx(izb) = c_loc( indx(1,izb) )
    EndDo

    Allocate (djac(nzbatchmx))
    Allocate (drhs(nzbatchmx))
    Allocate (dindx(nzbatchmx))
    Do izb = 1, nzbatchmx
      djac(izb) = dev_ptr( jac(1,1,izb) )
      drhs(izb) = dev_ptr( rhs(1,izb) )
      dindx(izb) = dev_ptr( indx(1,izb) )
    EndDo

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(djac,drhs,dindx)

    !XOMP end parallel

    Return
  End Subroutine jacobian_initialize

  Subroutine jacobian_finalize
    !-----------------------------------------------------------------------------------------------
    ! Remove device mappings before releasing dense matrix and solver arrays. Call outside
    ! parallel regions with the initialized OpenMP team, after all threads have finished,
    ! while controls and GPU resources are still available.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: gpu_queue
    Implicit None

    !XOMP parallel default(shared)
    If ( allocated(dydotdy) ) Then
      !XDIR XEXIT_DATA XASYNC(gpu_queue) &
      !XDIR XDELETE(dydotdy,jac,rhs,indx,info,djac,drhs,dindx,diag0,mult1,pivot)
      !XDIR XWAIT_QUEUE(gpu_queue)
      Deallocate (diag0,mult1,pivot)
      Deallocate (dydotdy,jac,rhs,indx,info)
      Deallocate (hjac,hrhs,hindx)
      Deallocate (djac,drhs,dindx)
    EndIf
    !XOMP end parallel

    Return
  End Subroutine jacobian_finalize

  Subroutine jacobian_scale(diag_in,mult_in,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This augments a previously calculation Jacobian matrix by multiplying all elements by mult and
    ! adding diag to the diagonal elements.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny, nname
    Use xnet_controls, Only: idiag, iheat, lun_diag, szbatch, lzactive, gpu_queue, nzbatchmx
    Use xnet_types, Only: dp
    Implicit None

    ! Input variables
    Real(dp), Optional, Target, Intent(in) :: diag_in(nzbatchmx), mult_in(nzbatchmx)

    ! Optional variables
    Logical, Optional, Target, Intent(in) :: mask_in(nzbatchmx)

    ! Local variables
    Integer :: i, j, i0, j1, izb, izone
    Real(dp) :: rsum
    Real(dp), Pointer :: diag(:), mult(:)
    Logical, Pointer :: mask(:)

    If ( present(mask_in) ) Then
      mask => mask_in
    Else
      mask => lzactive
    EndIf
    If ( .not. any(mask) ) Return

    If ( present(diag_in) ) Then
      diag => diag_in
    Else
      diag => diag0
    EndIf
    If ( present(mult_in) ) Then
      mult => mult_in
    Else
      mult => mult1
    EndIf

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(mask,diag,mult)

    !XDIR XLOOP_OUTER(2) XASYNC(gpu_queue) &
    !XDIR XPRESENT(jac,dydotdy,pivot) &
    !XDIR XPRESENT(mask,diag,mult) &
    !XDIR XPRIVATE(rsum)
    Do izb = 1, nzbatchmx
      Do j1 = 1, msize
        If ( mask(izb) ) Then
          rsum = 0.0
          !XDIR XLOOP_INNER(1) &
          !XDIR XREDUCTION(+,rsum)
          Do i0 = 1, msize
            jac(i0,j1,izb) = mult(izb) * dydotdy(j1,i0,izb)
            If ( i0 == j1 ) Then
              jac(i0,j1,izb) = jac(i0,j1,izb) + diag(izb)
            Else
              rsum = rsum + abs(jac(i0,j1,izb))
            EndIf
          EndDo
          pivot(izb) = ( rsum*pivot_thresh > abs(jac(j1,j1,izb)) )
        EndIf
      EndDo
    EndDo
    !XDIR XUPDATE XASYNC(gpu_queue) &
    !XDIR XHOST(pivot)

    If ( idiag >= 3 ) Then
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(pivot,jac)
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          izone = szbatch + izb - 1
          If ( pivot(izb) ) Then
            Do j = 1, msize
              rsum = 0.0
              Do i = 1, msize
                If ( i /= j ) Then
                  rsum = rsum + abs(jac(j,j,izb))
                EndIf
              EndDo
              i = maxloc(abs(jac(:,j,izb)),dim=1)
              If ( i /= j ) Then
                Write(lun_diag,"(a,2i5,3es24.16)") 'JAC_DIAG',i,j,jac(j,j,izb),jac(i,j,izb),rsum
              EndIf
            EndDo
          EndIf
        EndIf
      EndDo
    EndIf

    If ( idiag >= 5 ) Then
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(diag,mult,jac)
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          izone = szbatch + izb - 1
          Write(lun_diag,"(a9,i5,2es24.16)") 'JAC_SCALE',izone,diag(izb),mult(izb)
          Do i = 1, ny
            Write(lun_diag,"(3a)") 'J(',nname(i),',Y)'
            Write(lun_diag,"(7es24.16)") (jac(i,j,izb),j=1,ny)
          EndDo
          If ( iheat > 0 ) Then
            Write(lun_diag,"(3a)") 'J(Y,T9)'
            Write(lun_diag,"(7es24.16)") (jac(i,ny+1,izb),i=1,ny)
            Write(lun_diag,"(a)") 'J(T9,Y)'
            Write(lun_diag,"(7es24.16)") (jac(ny+1,j,izb),j=1,ny)
            Write(lun_diag,"(a)") 'J(T9,T9)'
            Write(lun_diag,"(es24.16)") jac(ny+1,ny+1,izb)
          EndIf
        EndIf
      EndDo
    EndIf

    !XDIR XEXIT_DATA XASYNC(gpu_queue) &
    !XDIR XDELETE(mask,diag,mult)
#if defined(XNET_OMP_OL)
    ! Finish tasks that use routine-local mappings before returning.
    !$omp taskwait depend(inout:gpu_queue)
#endif
    
    Return
  End Subroutine jacobian_scale

  Subroutine jacobian_build(diag_in,mult_in,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This routine calculates the reaction Jacobian matrix, dYdot/dY, and augments by multiplying
    ! all elements by mult and adding diag to the diagonal elements.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny, mex, nname
    Use reaction_data, Only: a1, a2, a3, a4, b1, b2, b3, b4, la, le, mu1, mu2, mu3, mu4, n11, n21, &
      & n22, n31, n32, n33, n41, n42, n43, n44, dcsect1dt9, dcsect2dt9, dcsect3dt9, dcsect4dt9, nan, &
      & n10, n20, n30, n40
    Use xnet_abundances, Only: yt
    Use xnet_conditions, Only: cv
    Use xnet_controls, Only: iheat, idiag, ktot, lun_diag, nzbatchmx, szbatch, lzactive, gpu_queue
    Use xnet_timers, Only: xnet_wtime, start_timer, stop_timer, timer_jacob
    Use xnet_types, Only: dp
    Implicit None

    ! Optional variables
    Real(dp), Optional, Target, Intent(in) :: diag_in(nzbatchmx), mult_in(nzbatchmx)
    Logical, Optional, Target, Intent(in) :: mask_in(nzbatchmx)

    ! Local variables
    Integer :: i, j, i0, j1, izb, izone
    Real(dp) :: s1, s2, s3, s4, sdot
    Logical, Pointer :: mask(:)

    If ( present(mask_in) ) Then
      mask => mask_in
    Else
      mask => lzactive
    EndIf
    If ( .not. any(mask) ) Return

    start_timer = xnet_wtime()
    timer_jacob = timer_jacob - start_timer

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYIN(mask)

    ! Build the Jacobian
    !XDIR XLOOP_OUTER(2) XASYNC(gpu_queue) &
    !XDIR XPRIVATE(s1,s2,s3,s4) &
    !XDIR XPRESENT(mask,dydotdy,yt,b1,b2,b3,b4,la,le,cv,mex) &
    !XDIR XPRESENT(n10,n11,n20,n21,n22,n30,n31,n32,n33,n40,n41,n42,n43,n44) &
    !XDIR XPRESENT(mu1,mu2,mu3,mu4,a1,a2,a3,a4) &
    !XDIR XPRESENT(dcsect1dt9,dcsect2dt9,dcsect3dt9,dcsect4dt9)
    Do izb = 1, nzbatchmx
      Do i0 = 1, ny
        If ( mask(izb) ) Then
          !XDIR XLOOP_INNER(1)
          Do j1 = 1, msize
            dydotdy(j1,i0,izb) = 0.0
          EndDo
          !XDIR XLOOP_INNER(1)
          Do j1 = la(1,i0), le(1,i0)
            !XDIR XATOMIC
            dydotdy(n11(j1),i0,izb) = dydotdy(n11(j1),i0,izb) + b1(j1,izb)
          EndDo
          !XDIR XLOOP_INNER(1)
          Do j1 = la(2,i0), le(2,i0)
            !XDIR XATOMIC
            dydotdy(n21(j1),i0,izb) = dydotdy(n21(j1),i0,izb) + b2(j1,izb) * yt(n22(j1),izb)
            !XDIR XATOMIC
            dydotdy(n22(j1),i0,izb) = dydotdy(n22(j1),i0,izb) + b2(j1,izb) * yt(n21(j1),izb)
          EndDo
          !XDIR XLOOP_INNER(1)
          Do j1 = la(3,i0), le(3,i0)
            !XDIR XATOMIC
            dydotdy(n31(j1),i0,izb) = dydotdy(n31(j1),i0,izb) + b3(j1,izb) * yt(n32(j1),izb) * yt(n33(j1),izb)
            !XDIR XATOMIC
            dydotdy(n32(j1),i0,izb) = dydotdy(n32(j1),i0,izb) + b3(j1,izb) * yt(n33(j1),izb) * yt(n31(j1),izb)
            !XDIR XATOMIC
            dydotdy(n33(j1),i0,izb) = dydotdy(n33(j1),i0,izb) + b3(j1,izb) * yt(n31(j1),izb) * yt(n32(j1),izb)
          EndDo
          !XDIR XLOOP_INNER(1)
          Do j1 = la(4,i0), le(4,i0)
            !XDIR XATOMIC
            dydotdy(n41(j1),i0,izb) = dydotdy(n41(j1),i0,izb) + b4(j1,izb) * yt(n42(j1),izb) * yt(n43(j1),izb) * yt(n44(j1),izb)
            !XDIR XATOMIC
            dydotdy(n42(j1),i0,izb) = dydotdy(n42(j1),i0,izb) + b4(j1,izb) * yt(n43(j1),izb) * yt(n44(j1),izb) * yt(n41(j1),izb)
            !XDIR XATOMIC
            dydotdy(n43(j1),i0,izb) = dydotdy(n43(j1),i0,izb) + b4(j1,izb) * yt(n44(j1),izb) * yt(n41(j1),izb) * yt(n42(j1),izb)
            !XDIR XATOMIC
            dydotdy(n44(j1),i0,izb) = dydotdy(n44(j1),i0,izb) + b4(j1,izb) * yt(n41(j1),izb) * yt(n42(j1),izb) * yt(n43(j1),izb)
          EndDo

          If ( iheat > 0 ) Then
            s1 = 0.0
            !XDIR XLOOP_INNER(1) &
            !XDIR XREDUCTION(+,s1)
            Do j1 = la(1,i0), le(1,i0)
              s1 = s1 + a1(j1) * dcsect1dt9(mu1(j1),izb) * yt(n11(j1),izb)
            EndDo
            s2 = 0.0
            !XDIR XLOOP_INNER(1) &
            !XDIR XREDUCTION(+,s2)
            Do j1 = la(2,i0), le(2,i0)
              s2 = s2 + a2(j1) * dcsect2dt9(mu2(j1),izb) * yt(n21(j1),izb) * yt(n22(j1),izb)
            EndDo
            s3 = 0.0
            !XDIR XLOOP_INNER(1) &
            !XDIR XREDUCTION(+,s3)
            Do j1 = la(3,i0), le(3,i0)
              s3 = s3 + a3(j1) * dcsect3dt9(mu3(j1),izb) * yt(n31(j1),izb) * yt(n32(j1),izb) * yt(n33(j1),izb)
            EndDo
            s4 = 0.0
            !XDIR XLOOP_INNER(1) &
            !XDIR XREDUCTION(+,s4)
            Do j1 = la(4,i0), le(4,i0)
              s4 = s4 + a4(j1) * dcsect4dt9(mu4(j1),izb) * yt(n41(j1),izb) * yt(n42(j1),izb) * yt(n43(j1),izb) * yt(n44(j1),izb)
            EndDo
            dydotdy(ny+1,i0,izb) = s1 + s2 + s3 + s4
          EndIf
        EndIf
      EndDo
    EndDo

    If ( iheat > 0 ) Then
      !XDIR XLOOP_OUTER(2) XASYNC(gpu_queue) &
      !XDIR XPRESENT(mask,dydotdy,cv,mex) &
      !XDIR XPRIVATE(sdot)
      Do izb = 1, nzbatchmx
        Do j1 = 1, msize
          If ( mask(izb) ) Then
            sdot = 0.0
            !XDIR XLOOP_INNER(1) &
            !XDIR XREDUCTION(-,sdot)
            Do i0 = 1, ny
              sdot = sdot - mex(i0)*dydotdy(j1,i0,izb) / cv(izb)
            EndDo
            dydotdy(j1,ny+1,izb) = sdot
          EndIf
        EndDo
      EndDo
    EndIf

    !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
    !XDIR XPRESENT(mask,ktot)
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        ktot(3,izb) = ktot(3,izb) + 1
      EndIf
    EndDo

    ! Apply the externally provided factors
    Call jacobian_scale(diag_in,mult_in,mask_in = mask_in)

    If ( idiag >= 5 ) Then
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(dydotdy)
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          izone = szbatch + izb - 1
          Write(lun_diag,"(a9,i5)") 'JAC_BUILD',izone
          Do i = 1, ny
            Write(lun_diag,"(3a)") 'dYDOT(',nname(i),')/dY'
            Write(lun_diag,"(7es24.16)") (dydotdy(j,i,izb),j=1,ny)
          EndDo
          If ( iheat > 0 ) Then
            Write(lun_diag,"(3a)") 'dYDOT/dT9'
            Write(lun_diag,"(7es24.16)") (dydotdy(ny+1,i,izb),i=1,ny)
            Write(lun_diag,"(a)") 'dT9DOT/dY'
            Write(lun_diag,"(7es24.16)") (dydotdy(j,ny+1,izb),j=1,ny)
            Write(lun_diag,"(a)") 'dT9DOT/dT9'
            Write(lun_diag,"(es24.16)") dydotdy(ny+1,ny+1,izb)
          EndIf
        EndIf
      EndDo
    EndIf

    !XDIR XEXIT_DATA XASYNC(gpu_queue) &
    !XDIR XDELETE(mask)
#if defined(XNET_OMP_OL)
    ! Finish tasks that use routine-local mappings before returning.
    !$omp taskwait depend(inout:gpu_queue)
#endif

    stop_timer = xnet_wtime()
    timer_jacob = timer_jacob + stop_timer

    Return
  End Subroutine jacobian_build

  Subroutine jacobian_solve(kstep,yrhs,dy,t9rhs,dt9,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This routine solves the system of equations composed of the Jacobian and RHS vector.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny
    Use xnet_controls, Only: idiag, iheat, lun_diag, szbatch, lzactive, gpu_queue, nzbatchmx
    Use xnet_linalg, Only: LinearSolveBatched_GPU, LinearSolve_CPU
    Use xnet_timers, Only: xnet_wtime, start_timer, stop_timer, timer_solve
    Use xnet_types, Only: dp
    Implicit None

    ! Input variables
    Integer, Intent(in) :: kstep
    Real(dp), Intent(in) :: yrhs(ny,nzbatchmx)
    Real(dp), Intent(in) :: t9rhs(nzbatchmx)

    ! Output variables
    Real(dp), Intent(out) :: dy(ny,nzbatchmx)
    Real(dp), Intent(out) :: dt9(nzbatchmx)

    ! Optional variables
    Logical, Optional, Target, Intent(in) :: mask_in(nzbatchmx)

    ! Local variables
    Integer :: i, izb, izone, istat
#if defined(XNET_GPU)
    Integer :: first, last, batchcount
#endif
    Logical :: any_pivot
    Logical, Pointer :: mask(:)

    If ( present(mask_in) ) Then
      mask => mask_in
    Else
      mask => lzactive
    EndIf
    If ( .not. any(mask) ) Return

    start_timer = xnet_wtime()
    timer_solve = timer_solve - start_timer

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCREATE(dy,dt9) &
    !XDIR XCOPYIN(mask,yrhs,t9rhs)

    !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
    !XDIR XPRESENT(mask,rhs,yrhs,t9rhs)
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        !XDIR XLOOP_INNER(1)
        Do i = 1, ny
          rhs(i,izb) = yrhs(i,izb)
        EndDo
        If ( iheat > 0 ) rhs(ny+1,izb) = t9rhs(izb)
      Else
        !XDIR XLOOP_INNER(1)
        Do i = 1, msize
          rhs(i,izb) = 0.0
        EndDo
      EndIf
    EndDo

    ! Solve the linear system
#if defined(XNET_GPU)
#if USE_NOPIVOT
    any_pivot = any(pivot)
#else
    any_pivot = .true.
#endif
    ! Vendor batched solves require contiguous systems. Submit each active run
    ! in its existing source order, leaving holes and cached factors untouched.
    first = 1
    Do last = 1, nzbatchmx
      If ( .not. mask(last) ) Then
        first = last + 1
        Cycle
      EndIf
      If ( last < nzbatchmx ) Then
        If ( mask(last+1) ) Cycle
      EndIf
      batchcount = last - first + 1
      call LinearSolveBatched_GPU &
        & ( 'N', msize, 1, jac(1,1,first), djac(first), msize, indx(1,first), &
        &   dindx(first), rhs(1,first), drhs(first), msize, info(first), batchcount, pivot = any_pivot )
    EndDo
#else
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        call LinearSolve_CPU &
          & ( 'N', msize, 1, jac(1,1,izb), msize, indx(1,izb), rhs(1,izb), msize, info(izb) )
      EndIf
    EndDo
#endif

    !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
    !XDIR XPRESENT(mask,rhs,dy,dt9)
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        !XDIR XLOOP_INNER(1)
        Do i = 1, ny
          dy(i,izb) = rhs(i,izb)
        EndDo
        If ( iheat > 0 ) dt9(izb) = rhs(ny+1,izb)
      EndIf
    EndDo

    If ( idiag >= 6 ) Then
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(dy,dt9)
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          izone = szbatch + izb - 1
          Write(lun_diag,"(a,i5)") 'JAC_SOLVE',izone
          Write(lun_diag,"(14es10.3)") (dy(i,izb),i=1,ny)
          If ( iheat > 0 ) Write(lun_diag,"(es10.3)") dt9(izb)
        EndIf
      EndDo
    EndIf

    !XDIR XEXIT_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYOUT(dy,dt9) &
    !XDIR XDELETE(mask,yrhs,t9rhs)
#if defined(XNET_OMP_OL)
    ! Finish tasks that use routine-local mappings before returning.
    !$omp taskwait depend(inout:gpu_queue)
#endif

    stop_timer = xnet_wtime()
    timer_solve = timer_solve + stop_timer

    Return
  End Subroutine jacobian_solve

  Subroutine jacobian_decomp(kstep,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This routine performs the LU matrix decomposition for the Jacobian.
    !-----------------------------------------------------------------------------------------------
    Use xnet_controls, Only: idiag, lun_diag, szbatch, lzactive, gpu_queue, nzbatchmx
    Use xnet_linalg, Only: LUDecompBatched_GPU, LUDecomp_CPU
#if defined(XNET_OMP_OL) && defined(XNET_LA_ROCM)
    Use xnet_gpu, Only: stream, stream_sync
#endif
    Use xnet_timers, Only: xnet_wtime, start_timer, stop_timer, timer_solve, timer_decmp
    Implicit None

    ! Input variables
    Integer, Intent(in) :: kstep

    ! Optional variables
    Logical, Optional, Target, Intent(in) :: mask_in(nzbatchmx)

    ! Local variables
    Integer :: i, j, izb, izone, istat
#if defined(XNET_GPU)
    Integer :: first, last, batchcount
#endif
    Logical :: any_pivot
    Logical, Pointer :: mask(:)

    If ( present(mask_in) ) Then
      mask => mask_in
    Else
      mask => lzactive
    EndIf
    If ( .not. any(mask) ) Return

    start_timer = xnet_wtime()
    timer_solve = timer_solve - start_timer
    timer_decmp = timer_decmp - start_timer

    ! Calculate the LU decomposition
#if defined(XNET_GPU)
#if USE_NOPIVOT
    any_pivot = any(pivot)
#else
    any_pivot = .true.
#endif
    ! BDF can reuse LU factors in zones outside the refactor mask.
    first = 1
    Do last = 1, nzbatchmx
      If ( .not. mask(last) ) Then
        first = last + 1
        Cycle
      EndIf
      If ( last < nzbatchmx ) Then
        If ( mask(last+1) ) Cycle
      EndIf
      batchcount = last - first + 1
      call LUDecompBatched_GPU &
        & ( msize, msize, jac(1,1,first), djac(first), msize, indx(1,first), &
        &   dindx(first), info(first), batchcount, pivot = any_pivot )
    EndDo
#else
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        call LUDecomp_CPU &
          & ( msize, msize, jac(1,1,izb), msize, indx(1,izb), info(izb) )
      EndIf
    EndDo
#endif

    If ( idiag >= 6 ) Then
#if defined(XNET_OMP_OL) && defined(XNET_LA_ROCM)
      ! OpenMP target updates are not ordered on the hipBLAS stream.
      Call stream_sync(stream)
#endif
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(jac,info)
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          izone = szbatch + izb - 1
          Write(lun_diag,"(a3,i5,i4)") 'LUD',izone,info(izb)
          Write(lun_diag,"(14es9.1)") ((jac(i,j,izb),j=1,msize),i=1,msize)
        EndIf
      EndDo
    EndIf

    stop_timer = xnet_wtime()
    timer_solve = timer_solve + stop_timer
    timer_decmp = timer_decmp + stop_timer

    Return
  End Subroutine jacobian_decomp

  Subroutine jacobian_bksub(kstep,yrhs,dy,t9rhs,dt9,mask_in)
    !-----------------------------------------------------------------------------------------------
    ! This routine performs back-substitution for a LU matrix and the RHS vector.
    !-----------------------------------------------------------------------------------------------
    Use nuclear_data, Only: ny
    Use xnet_controls, Only: idiag, iheat, lun_diag, szbatch, lzactive, gpu_queue, nzbatchmx
    Use xnet_linalg, Only: LUBksubBatched_GPU, LUBksub_CPU
    Use xnet_timers, Only: xnet_wtime, start_timer, stop_timer, timer_solve, timer_bksub
    Use xnet_types, Only: dp
    Implicit None

    ! Input variables
    Integer, Intent(in) :: kstep
    Real(dp), Intent(in) :: yrhs(ny,nzbatchmx)
    Real(dp), Intent(in) :: t9rhs(nzbatchmx)

    ! Output variables
    Real(dp), Intent(out) :: dy(ny,nzbatchmx)
    Real(dp), Intent(out) :: dt9(nzbatchmx)

    ! Optional variables
    Logical, Optional, Target, Intent(in) :: mask_in(nzbatchmx)

    ! Local variables
    Integer :: i, izb, izone
#if defined(XNET_GPU)
    Integer :: first, last, batchcount
#endif
    Logical :: any_pivot
    Logical, Pointer :: mask(:)

    If ( present(mask_in) ) Then
      mask => mask_in
    Else
      mask => lzactive
    EndIf
    If ( .not. any(mask) ) Return

    start_timer = xnet_wtime()
    timer_solve = timer_solve - start_timer
    timer_bksub = timer_bksub - start_timer

    !XDIR XENTER_DATA XASYNC(gpu_queue) &
    !XDIR XCREATE(dy,dt9) &
    !XDIR XCOPYIN(mask,yrhs,t9rhs)

    !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
    !XDIR XPRESENT(mask,rhs,yrhs,t9rhs)
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        !XDIR XLOOP_INNER(1)
        Do i = 1, ny
          rhs(i,izb) = yrhs(i,izb)
        EndDo
        If ( iheat > 0 ) rhs(ny+1,izb) = t9rhs(izb)
      Else
        !XDIR XLOOP_INNER(1)
        Do i = 1, msize
          rhs(i,izb) = 0.0
        EndDo
      EndIf
    EndDo

    ! Solve the LU-decomposed triangular system via back-substitution
#if defined(XNET_GPU)
#if USE_NOPIVOT
    any_pivot = any(pivot)
#else
    any_pivot = .true.
#endif
    first = 1
    Do last = 1, nzbatchmx
      If ( .not. mask(last) ) Then
        first = last + 1
        Cycle
      EndIf
      If ( last < nzbatchmx ) Then
        If ( mask(last+1) ) Cycle
      EndIf
      batchcount = last - first + 1
      call LUBksubBatched_GPU &
        & ( 'N', msize, 1, jac(1,1,first), djac(first), msize, indx(1,first), &
        &   dindx(first), rhs(1,first), drhs(first), msize, info(first), batchcount, pivot = any_pivot )
    EndDo
#else
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        call LUBksub_CPU &
          & ( 'N', msize, 1, jac(1,1,izb), msize, indx(1,izb), rhs(1,izb), msize, info(izb) )
      EndIf
    EndDo
#endif

    !XDIR XLOOP_OUTER(1) XASYNC(gpu_queue) &
    !XDIR XPRESENT(mask,rhs,dy,dt9)
    Do izb = 1, nzbatchmx
      If ( mask(izb) ) Then
        !XDIR XLOOP_INNER(1)
        Do i = 1, ny
          dy(i,izb) = rhs(i,izb)
        EndDo
        If ( iheat > 0 ) dt9(izb) = rhs(ny+1,izb)
      EndIf
    EndDo

    If ( idiag >= 6 ) Then
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(dy,dt9)
      Do izb = 1, nzbatchmx
        If ( mask(izb) ) Then
          izone = szbatch + izb - 1
          Write(lun_diag,"(a,i5)") 'BKSUB', izone
          Write(lun_diag,"(14es10.3)") (dy(i,izb),i=1,ny)
          If ( iheat > 0 ) Write(lun_diag,"(es10.3)") dt9(izb)
        EndIf
      EndDo
    EndIf

    !XDIR XEXIT_DATA XASYNC(gpu_queue) &
    !XDIR XCOPYOUT(dy,dt9) &
    !XDIR XDELETE(mask,yrhs,t9rhs)
#if defined(XNET_OMP_OL)
    ! Finish tasks that use routine-local mappings before returning.
    !$omp taskwait depend(inout:gpu_queue)
#endif

    stop_timer = xnet_wtime()
    timer_solve = timer_solve + stop_timer
    timer_bksub = timer_bksub + stop_timer

    Return
  End Subroutine jacobian_bksub

End Module xnet_jacobian
