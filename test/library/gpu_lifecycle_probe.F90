#include "xnet_macros.fh"

Program gpu_lifecycle_probe
  Use, Intrinsic :: iso_c_binding, Only: C_LOC, C_SIZEOF, C_PTR, C_NULL_PTR
  Use, Intrinsic :: iso_fortran_env, Only: output_unit
  Use, Intrinsic :: ieee_arithmetic, Only: ieee_is_finite
  Use xnet_controls, Only: myid, nproc, tid, nthread
  Use xnet_gpu, Only: gpu_initialize, gpu_finalize, mydevice, &
    & device_is_present, dev_ptr, stream, stream_sync
  Use xnet_linalg, Only: LinearSolveBatched_GPU
  Use xnet_types, Only: dp
#ifdef XNET_OACC
  Use openacc, Only: acc_on_device, acc_device_host
#else
  Use omp_lib, Only: omp_is_initial_device
#endif
  Implicit None

  Integer, Parameter :: n = 2
  Real(dp), Parameter :: matrix_original(n,n) = Reshape([2.0_dp,1.0_dp,1.0_dp,3.0_dp],[n,n])
  Real(dp), Parameter :: rhs_original(n) = [4.0_dp,7.0_dp]
  Real(dp), Parameter :: residual_limit = 1.0e-12_dp
  Real(dp), Target :: matrix(n,n), rhs(n,1)
  Integer, Target :: ipiv(n), info(1)
  Type(C_PTR), Target :: dmatrix(1), drhs(1), dipiv(1)
  Character(32) :: scenario
  Logical :: offloaded, missing_info
  Integer :: ierr, solve_info
  Real(dp) :: residual

  Call Get_Command_Argument(1,scenario)
  If ( scenario /= 'mapped' .and. scenario /= 'missing-info' ) Error Stop 'expected mapped or missing-info'
  missing_info = scenario == 'missing-info'

  myid = 0
  nproc = 1
  tid = 1
  nthread = 1
  Call gpu_initialize()

  offloaded = .false.
#ifdef XNET_OACC
  !$acc serial copy(offloaded)
  offloaded = .not. acc_on_device(acc_device_host)
  !$acc end serial
#else
  !$omp target map(from:offloaded)
  offloaded = .not. omp_is_initial_device()
  !$omp end target
#endif
  If ( .not. offloaded ) Error Stop 'GPU lifecycle probe requires device execution'

  matrix = matrix_original
  rhs(:,1) = rhs_original
  ipiv = 0
  info = -1
  dmatrix = C_NULL_PTR
  drhs = C_NULL_PTR
  dipiv = C_NULL_PTR

  !XDIR XENTER_DATA XCOPYIN(matrix,rhs,ipiv)
  If ( .not. missing_info ) Then
    !XDIR XENTER_DATA XCOPYIN(info)
  EndIf
  If ( .not. device_is_present(C_LOC(matrix(1,1)),mydevice,C_SIZEOF(matrix)) .or. &
    & .not. device_is_present(C_LOC(rhs(1,1)),mydevice,C_SIZEOF(rhs)) .or. &
    & .not. device_is_present(C_LOC(ipiv(1)),mydevice,C_SIZEOF(ipiv)) ) Error Stop 'solve array mapping missing'
  If ( device_is_present(C_LOC(info(1)),mydevice,C_SIZEOF(info)) .eqv. missing_info ) &
    & Error Stop 'unexpected info mapping'

#ifdef XNET_LA_CUBLAS
  dmatrix(1) = dev_ptr(matrix(1,1))
  drhs(1) = dev_ptr(rhs(1,1))
  dipiv(1) = dev_ptr(ipiv(1))
  !XDIR XENTER_DATA XCOPYIN(dmatrix,drhs,dipiv)
#endif

  Write(output_unit,'(a)') 'GPU_LIFECYCLE_PROBE on device '//Trim(scenario)
  Flush(output_unit)
  ! Pass array elements as the dense solver does. NVHPC can copy whole C_PTR arrays into unmapped temporaries.
  Call LinearSolveBatched_GPU('N',n,1,matrix(1,1),dmatrix(1),n,ipiv(1),dipiv(1),rhs(1,1),drhs(1),n,info(1),1)
  If ( missing_info ) Error Stop 'GPU factor returned with info unmapped'

  Call stream_sync(stream,ierr)
  If ( ierr /= 0 ) Error Stop 'GPU lifecycle probe stream synchronization failed'
  solve_info = info(1)
  !XDIR XUPDATE XHOST(rhs,info)
  !XDIR XEXIT_DATA XDELETE(matrix,rhs,ipiv,info)
#ifdef XNET_LA_CUBLAS
  !XDIR XEXIT_DATA XDELETE(dmatrix,drhs,dipiv)
#endif
  Call gpu_finalize()

  If ( info(1) /= 0 .or. solve_info /= 0 ) Error Stop 'nonzero numerical factor or solve info'
  If ( .not. All(ieee_is_finite(rhs)) ) Error Stop 'nonfinite mapped solve result'
  residual = Maxval(Abs(Matmul(matrix_original,rhs(:,1)) - rhs_original)) / Maxval(Abs(rhs_original))
  If ( .not. ieee_is_finite(residual) .or. residual > residual_limit ) Error Stop 'mapped solve exceeds residual limit'
  Write(output_unit,'(a,es24.16)') 'GPU_LIFECYCLE_PROBE PASS residual ',residual
End Program gpu_lifecycle_probe
