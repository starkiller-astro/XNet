Program mpi_consumer
  ! MPI application that owns MPI and calls the XNet library on every rank.
  ! Arguments: root_dir other_dir data_dir iprocess expected_status output_prefix [fault_rank]
  ! Rank 0 changes to root_dir and the other ranks to other_dir before XNet initialization,
  ! so a relative data_dir and helm_table.dat can be made visible to rank 0 only.
  ! Each rank writes output_prefix.<rank>, recording its working directory, controls,
  ! initialization status, burn and NSE results, finalization status and an MPI
  ! reduction made after xnet_finalize.
  ! With fault_rank >= 0 (GPU libraries), every rank first passes a gpu_context, and fault_rank
  ! names a device other than the current one. Every rank must then return the same failure;
  ! the normal initialization that follows checks that the other ranks released their GPU setup.
  Use, Intrinsic :: iso_c_binding, Only: c_char, c_int, c_size_t, c_null_char, c_ptr, c_associated
  Use mpi
  Use xnet_api, Only: dp, xnet_controls_t, xnet_network_t, xnet_timing_t, xnet_gpu_t, &
    & set_xnet_controls_defaults, xnet_initialize, xnet_burn_batch, xnet_nse_composition, &
    & xnet_finalize, xnet_success, xnet_invalid
  Use consumer_fixture, Only: fixture_state
  Implicit None

  Interface
    Function c_getcwd(buf,size) Bind(c,name='getcwd')
      Import :: c_char, c_size_t, c_ptr
      Character(kind=c_char), Intent(out) :: buf(*)
      Integer(c_size_t), Value :: size
      Type(c_ptr) :: c_getcwd
    End Function c_getcwd
    Function c_chdir(path) Bind(c,name='chdir')
      Import :: c_char, c_int
      Character(kind=c_char), Intent(in) :: path(*)
      Integer(c_int) :: c_chdir
    End Function c_chdir
  End Interface

  Integer, Parameter :: lanes = 2
  Type(xnet_controls_t) :: controls
  Type(xnet_network_t) :: network
  Type(xnet_timing_t) :: timing
  Type(xnet_gpu_t) :: gpu_context
  Integer :: ierr, mpi_ierr, provided, rank, nranks, iprocess, expected_status, out, i, j
  Integer :: fault_rank
  Logical :: fault_ok, calls_ok
  Integer :: status_min, status_max, after_sum
  Integer :: ids(4,lanes), counters(5,lanes)
  Character(256) :: data_dir, prefix, arg, filename, root_dir, other_dir, work_dir
  Character(4096) :: cwd
  Character(kind=c_char) :: cbuf(4096)
  Character(512) :: message
  Logical :: active(lanes)
  Real(dp) :: density(lanes), temperature(lanes), ye(lanes), restart(lanes), loss(lanes)
  Real(dp) :: aux_x(lanes), aux_a(lanes), aux_z(lanes)
  Real(dp), Allocatable :: x(:,:), nse(:)

  Call MPI_Init_thread(MPI_THREAD_FUNNELED,provided,mpi_ierr)
  Call MPI_Comm_rank(MPI_COMM_WORLD,rank,mpi_ierr)
  Call MPI_Comm_size(MPI_COMM_WORLD,nranks,mpi_ierr)

  Call get_command_argument(1,root_dir)
  Call get_command_argument(2,other_dir)
  Call get_command_argument(3,data_dir)
  Call get_command_argument(4,arg)
  Read(arg,*) iprocess
  Call get_command_argument(5,arg)
  Read(arg,*) expected_status
  Call get_command_argument(6,prefix)
  fault_rank = -1
  If ( command_argument_count() >= 7 ) Then
    Call get_command_argument(7,arg)
    Read(arg,*) fault_rank
  EndIf
  Write(filename,'(a,a,i0)') Trim(prefix),'.',rank
  Open(newunit=out,file=Trim(filename),status='replace',action='write')
  work_dir = other_dir
  If ( rank == 0 ) work_dir = root_dir
  If ( c_chdir(Trim(work_dir)//c_null_char) /= 0 ) Then
    Write(out,'(a,a)') 'RESULT FAIL cannot change to ',Trim(work_dir)
    Call MPI_Abort(MPI_COMM_WORLD,2,mpi_ierr)
  EndIf

  cwd = ' '
  If ( c_associated(c_getcwd(cbuf,Int(Size(cbuf),c_size_t))) ) Then
    Do i = 1, Size(cbuf)
      If ( cbuf(i) == c_null_char ) Exit
      cwd(i:i) = cbuf(i)
    EndDo
  EndIf
  Write(out,'(a,i0,a,i0)') 'RANK ',rank,' of ',nranks
  Write(out,'(a,a)') 'CWD ',Trim(cwd)
  Write(out,'(a,a)') 'DATA_DIR ',Trim(data_dir)
  Write(out,'(a,i0)') 'IPROCESS ',iprocess
  If ( data_dir(1:1) == '/' ) Then
    Write(out,'(a,a)') 'SUNET_PATH ',Trim(data_dir)//'/sunet'
  Else
    Write(out,'(a,a)') 'SUNET_PATH ',Trim(cwd)//'/'//Trim(data_dir)//'/sunet'
  EndIf
  Flush(out)

  Call set_xnet_controls_defaults(controls)
  controls%data_dir = data_dir
  controls%iprocess = iprocess
  controls%nzone = lanes
  controls%nzbatchmx = lanes
  controls%idiag = -2
  controls%t9nse = 11.0_dp

  fault_ok = .true.
  calls_ok = .true.
  If ( fault_rank >= 0 ) Then
    gpu_context = xnet_gpu_t()
    If ( rank == fault_rank ) gpu_context%device = 1000
    Call xnet_initialize(controls,network,ierr,message,gpu_context=gpu_context)
    Write(out,'(a,i0,1x,a)') 'FAULT_INIT ',ierr,Trim(message)
    Call MPI_Allreduce(ierr,status_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,mpi_ierr)
    Call MPI_Allreduce(ierr,status_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpi_ierr)
    Write(out,'(a,2(1x,i0))') 'FAULT_STATUS_RANGE',status_min,status_max
    fault_ok = status_min == xnet_invalid .and. status_max == xnet_invalid
    Flush(out)
  EndIf

  Call xnet_initialize(controls,network,ierr,message)
  Write(out,'(a,i0,1x,a)') 'INIT ',ierr,Trim(message)
  Flush(out)

  ! Every rank must return the same initialization status.
  Call MPI_Allreduce(ierr,status_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,mpi_ierr)
  Call MPI_Allreduce(ierr,status_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,mpi_ierr)
  Write(out,'(a,2(1x,i0))') 'INIT_STATUS_RANGE',status_min,status_max

  If ( ierr == xnet_success ) Then
    Allocate (x(Size(network%names),lanes),nse(Size(network%names)))
    Call fixture_state(network%names,density,temperature,ye,x,restart,aux_x,aux_a,aux_z)
    active = .true.
    ids = 1
    Do j = 1, lanes
      ids(1,j) = j
    EndDo
    Call xnet_burn_batch(1.0e-3_dp,active,ids,density,temperature,ye,x,restart,loss,counters, &
      & timing,ierr,message)
    Write(out,'(a,i0,1x,a)') 'BURN ',ierr,Trim(message)
    calls_ok = calls_ok .and. ierr == xnet_success
    Do j = 1, lanes
      Write(out,'(a,1x,i0,4(1x,es26.17e3),5(1x,i0))') &
        & 'ZONE',j,temperature(j),ye(j),restart(j),loss(j),counters(:,j)
      Write(out,'(a,1x,i0,*(1x,es26.17e3))') 'X',j,(x(i,j),i=1,Size(x,1))
    EndDo
    Call xnet_nse_composition(1.0e7_dp,9.0e9_dp,0.49_dp,nse,ierr,message)
    Write(out,'(a,i0,1x,a)') 'NSE ',ierr,Trim(message)
    calls_ok = calls_ok .and. ierr == xnet_success
    Write(out,'(a,*(1x,es26.17e3))') 'NSE_X',nse
    Call xnet_finalize(ierr,message)
    Write(out,'(a,i0,1x,a)') 'FINALIZE ',ierr,Trim(message)
  EndIf

  ! The application's MPI must still work after XNet finalization.
  Call MPI_Allreduce(1,after_sum,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,mpi_ierr)
  Write(out,'(a,1x,i0,1x,i0)') 'MPI_AFTER_FINALIZE',mpi_ierr,after_sum
  ! After a successful initialization, ierr holds the finalization status and
  ! calls_ok records whether the burn and the NSE query succeeded.
  If ( fault_ok .and. calls_ok .and. status_min == expected_status .and. status_max == expected_status .and. &
    & after_sum == nranks .and. ( expected_status /= xnet_success .or. ierr == xnet_success ) ) Then
    Write(out,'(a)') 'RESULT PASS'
  Else
    Write(out,'(a,i0)') 'RESULT FAIL expected status ',expected_status
  EndIf
  Close(out)
  Call MPI_Finalize(mpi_ierr)
End Program mpi_consumer
