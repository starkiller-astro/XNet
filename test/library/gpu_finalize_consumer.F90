! Host-only regression of production xnet_gpu resource bookkeeping.
! Vendor calls model live handles, ownership, dependencies, and destruction
! errors. These checks do not establish recovery from a real GPU failure.
Module gpu_finalize_vendor
  Use, Intrinsic :: iso_c_binding, Only: C_INT, C_PTR
#ifdef TEST_OPENACC
  Use, Intrinsic :: iso_c_binding, Only: C_LONG_LONG
#endif
  Implicit None
  Integer, Parameter :: resource_stream = 1, resource_blas = 2, resource_solver = 3, caller_solver = 4
  Interface
    Integer(C_INT) Function vendor_reset() Bind(C)
      Import C_INT
    End Function
    Integer(C_INT) Function vendor_live(kind) Bind(C)
      Import C_INT
      Integer(C_INT), Value :: kind
    End Function
    Integer(C_INT) Function vendor_creates(kind) Bind(C)
      Import C_INT
      Integer(C_INT), Value :: kind
    End Function
    Integer(C_INT) Function vendor_destroys(kind) Bind(C)
      Import C_INT
      Integer(C_INT), Value :: kind
    End Function
    Integer(C_INT) Function vendor_invalid() Bind(C)
      Import C_INT
    End Function
    Integer(C_INT) Function vendor_syncs() Bind(C)
      Import C_INT
    End Function
    Subroutine vendor_fail(kind,count) Bind(C)
      Import C_INT
      Integer(C_INT), Value :: kind, count
    End Subroutine
    Subroutine vendor_fail_create(kind,count) Bind(C)
      Import C_INT
      Integer(C_INT), Value :: kind, count
    End Subroutine
    Subroutine vendor_fail_associate(kind,count) Bind(C)
      Import C_INT
      Integer(C_INT), Value :: kind, count
    End Subroutine
    Type(C_PTR) Function vendor_borrow(kind,stream) Bind(C)
      Import C_INT, C_PTR
      Integer(C_INT), Value :: kind
      Type(C_PTR), Value :: stream
    End Function
    Subroutine vendor_release_borrowed() Bind(C)
    End Subroutine
#ifdef TEST_OPENACC
    Integer(C_INT) Function vendor_acc_queries() Bind(C)
      Import C_INT
    End Function
    Integer(C_LONG_LONG) Function vendor_acc_last_queue() Bind(C)
      Import C_LONG_LONG
    End Function
#endif
  End Interface
End Module gpu_finalize_vendor

Program gpu_finalize_consumer
  Use, Intrinsic :: iso_c_binding, Only: C_PTR, C_NULL_PTR, C_Associated
  Use xnet_gpu, Only: gpu_initialize, gpu_finalize, gpu_check_device, xnet_gpu_t, mydevice, stream
  Use xnet_controls, Only: tid, myid
#ifdef TEST_OPENACC
  Use xnet_controls, Only: gpu_queue
  Use xnet_openaccf, Only: acc_async_sync, acc_async_noval, acc_get_cuda_stream
  Use iso_c_binding, Only: C_LONG_LONG
  Use gpu_finalize_vendor, Only: vendor_acc_queries, vendor_acc_last_queue
#endif
#if defined(XNET_HIP)
  Use xnet_rocblasf, Only: rocblas_handle
  Use xnet_rocsolverf, Only: rocsolver_handle
#endif
  Use gpu_finalize_vendor, Only: resource_stream, resource_blas, resource_solver, caller_solver, &
    & vendor_reset, vendor_live, vendor_creates, vendor_destroys, vendor_invalid, vendor_syncs, &
    & vendor_fail, vendor_fail_create, vendor_fail_associate, vendor_borrow, vendor_release_borrowed
  Implicit None
  Character(32) :: scenario

  tid = 1
  myid = 0
  Call Get_Command_Argument(1,scenario)
  Call require(vendor_reset() == 0,'initial vendor state')
  Select Case (Trim(scenario))
#ifdef TEST_OPENACC
  Case ('openacc-zero')
    Call openacc_queue(0,.true.,.false.)
  Case ('openacc-one')
    Call openacc_queue(1,.true.,.false.)
  Case ('openacc-positive')
    Call openacc_queue(7,.true.,.false.)
  Case ('openacc-sync')
    Call openacc_queue(int(acc_async_sync),.true.,.false.)
  Case ('openacc-noval')
    Call openacc_queue(int(acc_async_noval),.true.,.false.)
  Case ('openacc-invalid2')
    Call openacc_queue(-2,.false.,.false.)
  Case ('openacc-invalid3')
    Call openacc_queue(-3,.false.,.false.)
  Case ('openacc-invalid5')
    Call openacc_queue(-5,.false.,.false.)
  Case ('openacc-sync-borrowed')
    Call openacc_queue(int(acc_async_sync),.true.,.true.)
  Case ('openacc-noval-borrowed')
    Call openacc_queue(int(acc_async_noval),.true.,.true.)
  Case ('openacc-noval-rollback')
    Call openacc_rollback()
#endif
  Case ('stream')
    Call retry_one(resource_stream)
  Case ('readiness')
    Call check_readiness()
  Case ('blas')
    Call retry_one(resource_blas)
  Case ('solver')
    Call retry_one(resource_solver)
  Case ('both')
    Call retry_both()
#if defined(XNET_HIP)
    Call solver_alias_cleanup()
#endif
  Case ('borrowed')
    Call borrowed_resources()
  Case ('mixed-blas')
    Call mixed_resources(resource_blas)
  Case ('mixed-solver')
    Call mixed_resources(resource_solver)
  Case ('init-create-stream')
    Call failed_initialization(resource_stream,.false.,0,.false.)
  Case ('init-create-blas')
    Call failed_initialization(resource_blas,.false.,0,.false.)
  Case ('init-create-solver')
    Call failed_initialization(resource_solver,.false.,0,.false.)
  Case ('init-associate-blas')
    Call failed_initialization(resource_blas,.true.,0,.false.)
  Case ('init-associate-solver')
    Call failed_initialization(resource_solver,.true.,0,.false.)
  Case ('init-blas-retry')
    Call failed_initialization(resource_solver,.false.,resource_blas,.false.)
  Case ('init-solver-retry')
    Call failed_initialization(resource_solver,.true.,resource_solver,.false.)
  Case ('init-stream-retry')
    Call failed_initialization(resource_blas,.false.,resource_stream,.false.)
  Case ('init-borrowed')
    Call failed_initialization(resource_solver,.true.,resource_solver,.true.)
  Case ('init-persistent')
    Call persistent_rollback()
  Case ('init-malformed')
    Call malformed_initialization()
  Case Default
    Print '(A)', 'Unknown cleanup scenario: '//Trim(scenario)
    Stop 1
  End Select
  Call require(vendor_invalid() == 0,'no invalid, duplicate, or caller-owned destruction')
  Call check_live([0,0,0])
  Call require(vendor_live(caller_solver) == 0,'caller released its separate solver handle')
#if defined(XNET_CUDA)
  Print '(A)', 'PASS CUDA simulated cleanup bookkeeping: '//Trim(scenario)
#elif defined(XNET_HIP)
  Print '(A)', 'PASS HIP simulated cleanup bookkeeping: '//Trim(scenario)
#endif

Contains

  Subroutine require(condition,label)
    Implicit None
    Logical, Intent(in) :: condition
    Character(*), Intent(in) :: label
    If ( .not. condition ) Then
      Print '(A)', 'FAIL '//Trim(scenario)//': '//label
      Stop 1
    EndIf
    Return
  End Subroutine require

  Subroutine check_readiness()
    Implicit None
    Integer :: ierr
    Character(512) :: message
    Character(*), Parameter :: uninitialized = 'Initialize GPU resources before using them'

    Call gpu_check_device(ierr,message)
    Call require(ierr == 2 .and. message == uninitialized,'GPU use before initialize')
    Call initialize(xnet_gpu_t())
    Call gpu_check_device(ierr,message)
    Call require(ierr == 0 .and. message == ' ','GPU use after initialize')
    Call finish(0)
    Call gpu_check_device(ierr,message)
    Call require(ierr == 2 .and. message == uninitialized,'GPU use after finalize')
#ifdef TEST_OPENACC
    Call vendor_release_borrowed()
#endif
    Return
  End Subroutine check_readiness

  Subroutine check_live(expected)
    Implicit None
    Integer, Intent(in) :: expected(3)
    Integer :: kind
    Do kind = resource_stream, resource_solver
      If ( vendor_live(kind) /= expected(kind) ) Then
        Print '(A,3I5)', 'live kind, observed, expected:', kind, vendor_live(kind), expected(kind)
        Call require(.false.,'live resources after finalize')
      EndIf
    EndDo
    Return
  End Subroutine check_live

  Subroutine check_destroys(expected)
    Implicit None
    Integer, Intent(in) :: expected(3)
    Integer :: kind
    Do kind = resource_stream, resource_solver
      If ( vendor_destroys(kind) /= expected(kind) ) Then
        Print '(A,3I5)', 'destroy kind, observed, expected:', kind, vendor_destroys(kind), expected(kind)
        Call require(.false.,'destructor call count')
      EndIf
    EndDo
    Call require(vendor_invalid() == 0,'live handle keeps its stream; successful destruction is not repeated')
    Return
  End Subroutine check_destroys

  Subroutine check_creates(expected)
    Implicit None
    Integer, Intent(in) :: expected(3)
    Integer :: kind
    Do kind = resource_stream, resource_solver
      Call require(vendor_creates(kind) == expected(kind),'resource creation count')
    EndDo
    Return
  End Subroutine check_creates

  Subroutine initialize(context)
    Implicit None
    Type(xnet_gpu_t), Intent(in) :: context
    Integer :: ierr
    Character(512) :: message
    Call gpu_initialize(context,ierr,message)
    If ( ierr /= 0 ) Print '(A)', Trim(message)
    Call require(ierr == 0,'initialization succeeds')
    Return
  End Subroutine initialize

  Subroutine finish(failed_kind)
    Implicit None
    Integer, Intent(in) :: failed_kind
    Integer :: ierr
    Character(512) :: message
    Call gpu_finalize(ierr,message)
    If ( failed_kind == 0 ) Then
      If ( ierr /= 0 ) Print '(A)', Trim(message)
      Call require(ierr == 0 .and. Len_Trim(message) == 0,'cleanup succeeds after vendor errors stop')
      Call require(mydevice == -1 .and. .not. Associated(stream),'complete cleanup clears device and stream')
    Else
      Call require(ierr /= 0,'vendor destruction failure is reported on every attempt')
      Select Case (failed_kind)
      Case (resource_stream)
        Call require(Index(message,'GPU stream, status 71') > 0,'stream failure diagnostic')
      Case (resource_blas)
#if defined(XNET_CUDA)
        Call require(Index(message,'cuBLAS handle, status 72') > 0,'cuBLAS failure diagnostic')
#elif defined(XNET_HIP)
        Call require(Index(message,'hipBLAS handle, status 72') > 0,'hipBLAS failure diagnostic')
#endif
      Case (resource_solver)
#if defined(XNET_CUDA)
        Call require(Index(message,'cuSOLVER handle, status 73') > 0,'cuSOLVER failure diagnostic')
#elif defined(XNET_HIP)
        Call require(Index(message,'rocBLAS handle, status 73') > 0,'rocBLAS failure diagnostic')
#endif
      End Select
      Call require(mydevice == 0 .and. Associated(stream),'failed cleanup retains device and stream')
      Call require(C_Associated(stream),'failed cleanup retains a live stream pointer')
    EndIf
    Return
  End Subroutine finish

  Subroutine reject_reinitialize(context,expected_creates)
    Implicit None
    Type(xnet_gpu_t), Intent(in) :: context
    Integer, Intent(in) :: expected_creates(3)
    Integer :: ierr
    Character(512) :: message
    Call gpu_initialize(context,ierr,message)
    Call require(ierr == 2 .and. Index(message,'already initialized') > 0, &
      & 'initialization is rejected while cleanup remains pending')
    Call check_creates(expected_creates)
    Return
  End Subroutine reject_reinitialize

  Subroutine failed_initialization(kind,association,cleanup_kind,borrowed)
    Implicit None
    Integer, Intent(in) :: kind, cleanup_kind
    Logical, Intent(in) :: association, borrowed
    Type(xnet_gpu_t) :: context
    Integer :: ierr, owned(3), creates(3), counts(3), live(3), borrowed_live(3), sync_count
    Character(512) :: message
    Character(16) :: status_text

    owned = 0
    owned(:kind) = 1
    creates = owned
    If ( .not. association ) owned(kind) = 0
    borrowed_live = 0
    If ( borrowed ) Then
      context%stream = vendor_borrow(resource_stream,C_NULL_PTR)
      Call supply_handle(context,resource_blas,vendor_borrow(resource_blas,context%stream))
      borrowed_live = [1,1,0]
      owned(:resource_blas) = 0
      creates(:resource_blas) = 0
#if defined(XNET_HIP)
      context%rocsolver_handle = vendor_borrow(caller_solver,context%stream)
#endif
    EndIf
    If ( association ) Then
      Call vendor_fail_associate(kind,1)
      Write(status_text,'(I0)') 60+kind
    Else
      Call vendor_fail_create(kind,1)
      Write(status_text,'(I0)') 80+kind
    EndIf
    If ( cleanup_kind > 0 ) Call vendor_fail(cleanup_kind,2)
    Call gpu_initialize(context,ierr,message)
    Call require(ierr /= 0,'injected resource initialization failure is reported')
    Call require(Index(message,'status '//Trim(status_text)) > 0,'initialization diagnostic survives rollback')
    Call check_creates(creates)
    counts = owned
    live = borrowed_live
    If ( cleanup_kind > 0 ) Then
      live(cleanup_kind) = 1
      live(resource_stream) = 1
      If ( cleanup_kind /= resource_stream ) counts(resource_stream) = 0
    EndIf
    Call check_destroys(counts)
    Call check_live(live)
    If ( cleanup_kind > 0 ) Then
      Call reject_reinitialize(context,creates)
      Call finish(cleanup_kind)
      counts(cleanup_kind) = counts(cleanup_kind)+1
      Call check_destroys(counts)
      Call check_live(live)
      Call reject_reinitialize(context,creates)
      Call finish(0)
      counts(cleanup_kind) = counts(cleanup_kind)+1
      counts(resource_stream) = owned(resource_stream)
      If ( cleanup_kind == resource_stream ) counts(resource_stream) = 3
    Else
      Call finish(0)
    EndIf
    Call check_destroys(counts)
    Call check_live(borrowed_live)
    sync_count = vendor_syncs()
    Call finish(0)
    Call check_destroys(counts)
    Call require(vendor_syncs() == sync_count,'completed rollback finalization is a no-op')
    ! Every failure stage must permit a new lifetime once rollback is complete.
    Call initialize(context)
    owned = 1-borrowed_live
    Call check_creates(creates+owned)
    Call finish(0)
    Call check_destroys(counts+owned)
    Call check_live(borrowed_live)
#if defined(XNET_HIP)
    If ( borrowed ) Call require(vendor_live(caller_solver) == 1,'rollback preserves separate borrowed solver')
#endif
    Call vendor_release_borrowed()
    Return
  End Subroutine failed_initialization

  Subroutine persistent_rollback()
    Implicit None
    Type(xnet_gpu_t) :: context
    Integer :: ierr, attempt
    Character(512) :: message
    Call vendor_fail_associate(resource_solver,1)
    Call vendor_fail(resource_solver,-1)
    Call gpu_initialize(context,ierr,message)
    Call require(ierr /= 0,'initialization reports persistent rollback failure')
    Call check_creates([1,1,1])
    Call check_destroys([0,1,1])
    Call check_live([1,0,1])
    Do attempt = 2, 4
      Call reject_reinitialize(context,[1,1,1])
      Call finish(resource_solver)
      Call check_destroys([0,1,attempt])
      Call check_live([1,0,1])
    EndDo
    Call vendor_fail(resource_solver,0)
    Call vendor_fail(resource_stream,-1)
    Do attempt = 1, 3
      Call finish(resource_stream)
      Call check_destroys([attempt,1,5])
      Call check_live([1,0,0])
      Call reject_reinitialize(context,[1,1,1])
    EndDo
    Call vendor_fail(resource_stream,0)
    Call finish(0)
    Call check_destroys([4,1,5])
    Call finish(0)
    Call check_destroys([4,1,5])
    Call initialize(context)
    Call finish(0)
    Call check_destroys([5,2,6])
    Return
  End Subroutine persistent_rollback

  Subroutine malformed_initialization()
    Implicit None
    Type(xnet_gpu_t) :: context
    Type(C_PTR) :: other_stream
    Integer :: ierr
    Character(512) :: message
    context%stream = vendor_borrow(resource_stream,C_NULL_PTR)
    other_stream = vendor_borrow(resource_stream,C_NULL_PTR)
    Call supply_handle(context,resource_blas,vendor_borrow(resource_blas,other_stream))
    Call gpu_initialize(context,ierr,message)
    Call require(ierr /= 0 .and. Index(message,'do not match') > 0,'mismatched borrowed stream is rejected')
    Call check_creates([0,0,0])
    Call check_destroys([0,0,0])
    Call check_live([2,1,0])
    Call finish(0)
    Call check_destroys([0,0,0])
    Call check_live([2,1,0])
    Call vendor_release_borrowed()
    context = xnet_gpu_t()
    Call initialize(context)
    Call finish(0)
    Call check_destroys([1,1,1])
    Return
  End Subroutine malformed_initialization

#ifdef TEST_OPENACC
  Subroutine openacc_queue(queue,valid,borrowed)
    Implicit None
    Integer, Intent(in) :: queue
    Logical, Intent(in) :: valid, borrowed
    Type(xnet_gpu_t) :: context
    Integer :: ierr, attempt, queries, counts(3), live(3)
    Character(512) :: message

    context%queue = queue
    counts = [0,1,1]
    live = [1,0,0]
    If ( borrowed ) Then
      context%stream = acc_get_cuda_stream(int(queue,C_LONG_LONG))
      Call supply_handle(context,resource_blas,vendor_borrow(resource_blas,context%stream))
      Call supply_handle(context,resource_solver,vendor_borrow(resource_solver,context%stream))
      counts = 0
      live = 1
    EndIf
    Do attempt = 1, 2
      queries = vendor_acc_queries()
      Call gpu_initialize(context,ierr,message)
      Print '(A,I0,A,I0,2A)', 'OpenACC queue=',queue,' status=',ierr,' message=',Trim(message)
      If ( valid ) Then
        Call require(ierr == 0 .and. Len_Trim(message) == 0,'named/nonnegative queue initializes')
        Call require(gpu_queue == queue,'submitted queue is preserved')
        Call require(vendor_acc_queries() == queries+1,'one runtime queue lookup')
        Call require(vendor_acc_last_queue() == int(queue,C_LONG_LONG),'runtime receives submitted queue')
        Call check_creates(attempt*counts)
        Call finish(0)
        Call check_destroys(attempt*counts)
        Call check_live(live)
        queries = vendor_acc_queries()
        Call finish(0)
        Call check_destroys(attempt*counts)
        Call require(vendor_acc_queries() == queries,'repeated finalization performs no queue lookup')
      Else
        Call require(ierr == 1 .and. Trim(message) == 'Invalid OpenACC queue','invalid negative queue diagnostic')
        Call require(vendor_acc_queries() == queries,'invalid queue rejected before runtime lookup')
        Call check_creates([0,0,0])
        Call finish(0)
        Call check_destroys([0,0,0])
        Call check_live([0,0,0])
      EndIf
    EndDo
    ! This releases runtime/caller-owned model resources, independently of XNet destructors.
    Call vendor_release_borrowed()
    Return
  End Subroutine openacc_queue

  Subroutine openacc_rollback()
    Implicit None
    Type(xnet_gpu_t) :: context
    Integer :: ierr
    Character(512) :: message

    context%queue = int(acc_async_noval)
    Call vendor_fail_associate(resource_solver,1)
    Call vendor_fail(resource_solver,1)
    Call gpu_initialize(context,ierr,message)
    Call require(ierr /= 0 .and. Index(message,'status 63') > 0,'handle initialization error survives rollback')
    Call check_creates([0,1,1])
    Call check_destroys([0,1,1])
    Call check_live([1,0,1])
    Call reject_reinitialize(context,[0,1,1])
    Call finish(0)
    Call check_destroys([0,1,2])
    Call check_live([1,0,0])
    Call finish(0)
    Call check_destroys([0,1,2])
    Call initialize(context)
    Call finish(0)
    Call check_creates([0,2,2])
    Call check_destroys([0,2,3])
    Call check_live([1,0,0])
    Call vendor_release_borrowed()
    Return
  End Subroutine openacc_rollback
#endif

  Subroutine retry_one(kind)
    Implicit None
    Integer, Intent(in) :: kind
    Type(xnet_gpu_t) :: context
    Integer :: counts(3), live(3), attempt, sync_count

    Call initialize(context)
    Call check_creates([1,1,1])
    Call vendor_fail(kind,2)
    counts = [0,1,1]
    live = [1,0,0]
    If ( kind == resource_stream ) counts(resource_stream) = 1
    live(kind) = 1
    Do attempt = 1, 2
      counts(kind) = attempt
      Call finish(kind)
      Call check_destroys(counts)
      Call check_live(live)
      Call reject_reinitialize(context,[1,1,1])
    EndDo
    Call finish(0)
    counts = [1,1,1]
    counts(kind) = 3
    Call check_destroys(counts)
    Call check_live([0,0,0])
    sync_count = vendor_syncs()
    Call finish(0)
    Call check_destroys(counts)
    Call require(vendor_syncs() == sync_count,'completed cleanup is a no-op')

    Call initialize(context)
    Call check_creates([2,2,2])
    Call finish(0)
    Call check_destroys(counts+1)
    Return
  End Subroutine retry_one

  Subroutine retry_both()
    Implicit None
    Type(xnet_gpu_t) :: context
    Call initialize(context)
    Call vendor_fail(resource_solver,2)
    Call vendor_fail(resource_blas,1)
    Call finish(resource_solver)
    Call check_destroys([0,1,1])
    Call check_live([1,1,1])
    Call reject_reinitialize(context,[1,1,1])
    Call finish(resource_solver)
    Call check_destroys([0,2,2])
    Call check_live([1,0,1])
    Call finish(0)
    Call check_destroys([1,2,3])
    Return
  End Subroutine retry_both

#if defined(XNET_HIP)
  Subroutine solver_alias_cleanup()
    Implicit None
    Type(xnet_gpu_t) :: context
    Type(C_PTR) :: solver_before, solver_after, blas_after
    Integer :: separate_solver

    ! A successful rocBLAS destruction must clear its default solver alias,
    ! but preserve a separate borrowed solver while hipBLAS cleanup is pending.
    Do separate_solver = 0, 1
      Call require(vendor_reset() == 0,'reset completed alias test resources')
      context = xnet_gpu_t()
      context%stream = vendor_borrow(resource_stream,C_NULL_PTR)
      If ( separate_solver == 1 ) Then
        context%rocsolver_handle = vendor_borrow(caller_solver,context%stream)
      EndIf
      Call initialize(context)
      solver_before = rocsolver_handle
      Call check_creates([0,1,1])
      Call vendor_fail(resource_blas,1)
      Call finish(resource_blas)
      Call check_destroys([0,1,1])
      Call check_live([1,1,0])
      blas_after = rocblas_handle
      solver_after = rocsolver_handle
      Call require(.not. C_Associated(blas_after),'successful rocBLAS cleanup clears its handle')
      If ( separate_solver == 0 ) Then
        Call require(.not. C_Associated(solver_after),'successful rocBLAS cleanup clears its solver alias')
      Else
        Call require(C_Associated(solver_after,solver_before),'pending cleanup preserves the separate solver handle')
      EndIf
      Call require(vendor_live(caller_solver) == separate_solver,'borrowed solver remains live')
      Call finish(0)
      Call check_destroys([0,2,1])
      Call check_live([1,0,0])
      Call require(vendor_live(caller_solver) == separate_solver,'completed cleanup leaves the borrowed solver live')
      Call vendor_release_borrowed()
    EndDo
    Return
  End Subroutine solver_alias_cleanup
#endif

  Subroutine supply_handle(context,kind,pointer)
    Implicit None
    Type(xnet_gpu_t), Intent(inout) :: context
    Integer, Intent(in) :: kind
    Type(C_PTR), Intent(in) :: pointer
#if defined(XNET_CUDA)
    If ( kind == resource_blas ) context%cublas_handle = pointer
    If ( kind == resource_solver ) context%cusolver_handle = pointer
#elif defined(XNET_HIP)
    If ( kind == resource_blas ) context%hipblas_handle = pointer
    If ( kind == resource_solver ) context%rocblas_handle = pointer
#endif
    Return
  End Subroutine supply_handle

  Subroutine borrowed_resources()
    Implicit None
    Type(xnet_gpu_t) :: context
    Type(C_PTR) :: caller_stream
    Integer :: kind, attempt
    caller_stream = vendor_borrow(resource_stream,C_NULL_PTR)
    Do kind = resource_blas, resource_solver
      Call supply_handle(context,kind,vendor_borrow(kind,caller_stream))
    EndDo
#if defined(XNET_HIP)
    ! A separate borrowed rocSOLVER handle must not be destroyed with rocBLAS.
    context%rocsolver_handle = vendor_borrow(caller_solver,caller_stream)
#endif
    ! Infer the caller's stream from the handles instead of supplying it.
    Do attempt = 1, 2
      Call initialize(context)
      Call check_creates([0,0,0])
      Call require(C_Associated(stream,caller_stream),'inferred caller stream is unchanged')
      Call finish(0)
      Call check_destroys([0,0,0])
      Call check_live([1,1,1])
#if defined(XNET_HIP)
      Call require(vendor_live(caller_solver) == 1,'separate caller rocSOLVER handle remains live')
#endif
    EndDo
    Call vendor_release_borrowed()
    Return
  End Subroutine borrowed_resources

  Subroutine mixed_resources(owned_kind)
    Implicit None
    Integer, Intent(in) :: owned_kind
    Type(xnet_gpu_t) :: context
    Integer :: borrowed_kind, counts(3), live(3), creates(3), attempt
    borrowed_kind = resource_blas + resource_solver - owned_kind
    context%stream = vendor_borrow(resource_stream,C_NULL_PTR)
    Call supply_handle(context,borrowed_kind,vendor_borrow(borrowed_kind,context%stream))
#if defined(XNET_HIP)
    context%rocsolver_handle = vendor_borrow(caller_solver,context%stream)
#endif
    creates = 0
    creates(owned_kind) = 1
    counts = 0
    live = 1
    Call initialize(context)
    Call check_creates(creates)
    Call vendor_fail(owned_kind,2)
    Do attempt = 1, 2
      Call finish(owned_kind)
      counts(owned_kind) = attempt
      Call check_destroys(counts)
      Call check_live(live)
      Call reject_reinitialize(context,creates)
    EndDo
    Call finish(0)
    counts(owned_kind) = 3
    live(owned_kind) = 0
    Call check_destroys(counts)
    Call check_live(live)
#if defined(XNET_HIP)
    Call require(vendor_live(caller_solver) == 1,'separate caller rocSOLVER handle survives cleanup errors')
#endif
    Call vendor_release_borrowed()
    Return
  End Subroutine mixed_resources
End Program gpu_finalize_consumer
