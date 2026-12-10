!***************************************************************************************************
! net.F90
! Standalone trajectory driver program for XNet.
!
! Reads runtime controls from controls.nml, optionally preprocesses nuclear and reaction data,
! initializes solver and accelerator workspaces, and evolves thermodynamic trajectories for zones
! distributed over MPI ranks and, within a rank, over batches handled by OpenMP threads.
!
! To embed XNet inside a hydrodynamics or multiphysics application, use the library interface in
! xnet_api.F90 (documented in doc/library-api.md) rather than calling full_net directly.
!***************************************************************************************************

#include "xnet_macros.fh"

Program net
  Use model_input_ascii, Only: load_initial_abundances, read_thermo_file
  Use nuclear_data, Only: ny, nname
!$ Use omp_lib
  Use reaction_data, Only: network_data_initialize, network_data_finalize
  Use xnet_abundances, Only: ystart, y, xext, zext, aext
  Use xnet_conditions, Only: t, tdel, t9, rho, ye, nt, nstart, tstart, tstop, tdelstart, &
    & t9start, rhostart, yestart, nh, th, t9h, rhoh, yeh, nhmx, t9rhofind
  Use xnet_controls, Only: idiag, iprocess, itsout, szone, nzone, zone_id, kstmx, ev_file_base, bin_file_base, &
    & thermo_file, inab_file, lun_diag, lun_stdout, tid, gpu_queue, nthread, nzbatchmx, nzbatch, szbatch, lzactive, &
    & myid, nproc, read_controls, write_controls, controls_finalize
  Use xnet_evolve, Only: full_net, evolve_initialize, evolve_finalize
  Use xnet_flux, Only: flx_int
  Use xnet_gpu, Only: gpu_initialize, gpu_finalize
  Use xnet_match, Only: mflx, nflx
  Use xnet_nnu, Only: tmevnu, fluxcms
  Use xnet_output, Only: map_output_nuc, open_ts_file, open_ev_file, close_output_files
  Use xnet_parallel, Only: parallel_finalize, parallel_initialize, parallel_myproc, &
    & parallel_nprocs, parallel_IOProcessor
  Use xnet_preprocess, Only: net_preprocess
  Use xnet_timers, Only: xnet_wtime, start_timer, stop_timer, timer_setup
  Use xnet_types, Only: dp
  Use xnet_util, Only: getNewUnit, name_ordered, xnet_terminate
  Implicit None

  ! Local variables
  Integer :: k, izone, izb, ibatch, batch_count
  Integer :: diag_ierr, ierr, kstep

  ! Reaction flux check and neutrino energy loss workspaces
  Real(dp), Allocatable :: dyf(:), flx_diff(:), denu(:)

  ! Input data and trajectory descriptions
  Character(256) :: message
  Character(80) :: data_desc, data_dir
  Character(80), Allocatable :: abund_desc(:), thermo_desc(:)

  ! Output filenames
  Character(80) :: ev_file, bin_file, diag_file
  Character(80), Parameter :: diag_file_base = 'net_diag'

  !-------------------------------------------------------------------------------------------------
  ! 1. Initialize MPI, OpenMP thread IDs, and GPU runtime
  !-------------------------------------------------------------------------------------------------
  Call parallel_initialize()
  myid  = parallel_myproc()
  nproc = parallel_nprocs()

  ! Offload may enable compiler OpenMP without enabling XNet host threading.
  nthread = 1
  !XOMP parallel default(shared)
  tid = 1
#ifdef XNET_OMP
  tid = omp_get_thread_num() + 1
  !XOMP single
  nthread = omp_get_num_threads()
  !XOMP end single
#endif
  !XOMP end parallel

  Call gpu_initialize()

  start_timer = xnet_wtime()
  timer_setup = timer_setup - start_timer

  !-------------------------------------------------------------------------------------------------
  ! 2. Read and apply standalone controls; optionally preprocess nuclear data
  !-------------------------------------------------------------------------------------------------
  Call read_controls(data_dir)

  If ( iprocess > 0 .and. parallel_IOProcessor() ) Then
    Call net_preprocess(lun_stdout,data_dir,data_dir)
  EndIf

  !-------------------------------------------------------------------------------------------------
  ! 3. Open per-thread diagnostic output files and log resolved controls
  !-------------------------------------------------------------------------------------------------
  ! Keep the long-lived diagnostic stream on a positive logical unit; some compiler runtimes can
  ! alias negative NEWUNIT values after many short-lived per-zone files are opened and closed.
  !XOMP parallel default(shared) private(diag_file,diag_ierr)
  If ( idiag >= 0 ) Then
    diag_file = trim(diag_file_base)
    Call name_ordered(diag_file,myid,nproc)
    Call name_ordered(diag_file,tid,nthread)
    diag_ierr = 0
    !$omp critical(diag_open)
    lun_diag = getNewUnit()
    If ( lun_diag > 0 ) Open(unit=lun_diag,file=diag_file,action='write',iostat=diag_ierr)
    !$omp end critical(diag_open)
    If ( lun_diag == 0 ) Call xnet_terminate('No free logical unit for diagnostic output')
    If ( diag_ierr /= 0 ) Call xnet_terminate('Failed to open diagnostic output: '//trim(diag_file),diag_ierr)
    Write(lun_diag,"(a5,2i5)") 'MyId',myid,nproc
#ifdef XNET_OMP
    !$ Write(lun_diag,"(a,i4,a,i4)") 'Thread ',tid,' of ',nthread
#endif
  Else
    lun_diag = lun_stdout
  EndIf
  Call write_controls(lun_diag,data_dir)
  !XOMP end parallel

  !-------------------------------------------------------------------------------------------------
  ! 4. Load network data and initialize the evolution engine
  !-------------------------------------------------------------------------------------------------
  Call network_data_initialize(data_dir,data_desc)
  Call map_output_nuc(ierr,message)
  If ( ierr /= 0 ) Call xnet_terminate(trim(message))
  If ( idiag >= 0 ) Write(lun_diag,"(a)") data_desc
  Call evolve_initialize(data_dir,nhmx)

  stop_timer = xnet_wtime()
  timer_setup = timer_setup + stop_timer

  !-------------------------------------------------------------------------------------------------
  ! 5. Evolve zone batches across MPI ranks and OpenMP threads
  !-------------------------------------------------------------------------------------------------
  batch_count = (nzone + nzbatchmx - 1) / nzbatchmx

  !XOMP parallel default(shared) &
  !XOMP   private(dyf,flx_diff,abund_desc,thermo_desc,denu,ev_file,bin_file,izone,ierr,ibatch,izb,kstep) &
  !XOMP   copyin(timer_setup)

  start_timer = xnet_wtime()
  timer_setup = timer_setup - start_timer
  Allocate (dyf(0:ny),flx_diff(ny))
  Allocate (abund_desc(nzbatchmx),thermo_desc(nzbatchmx),denu(nzbatchmx))
  denu = 0.0_dp

  !XDIR XENTER_DATA XASYNC(gpu_queue) &
  !XDIR XCOPYIN(denu)
  !XDIR XWAIT_QUEUE(gpu_queue)

  stop_timer = xnet_wtime()
  timer_setup = timer_setup + stop_timer

  !$omp do
  Do ibatch = myid+1, batch_count, nproc

    start_timer = xnet_wtime()
    timer_setup = timer_setup - start_timer

    ! Determine active zones in this batch
    szbatch = szone + (ibatch - 1) * nzbatchmx
    nzbatch = min(nzone - szbatch + 1, nzbatchmx)

    ! Active zone mask
    Do izb = 1, nzbatchmx
      lzactive(izb) = ( izb <= nzbatch )
    EndDo

    ! Read thermodynamic trajectories and interpolate conditions at tstart
    Call read_thermo_file(thermo_file,thermo_desc,ierr)
    Do izb = 1, nzbatchmx
      If ( lzactive(izb) ) Then
        Call t9rhofind(0,tstart(izb),nstart(izb),t9start(izb),rhostart(izb), &
          & nh(izb),th(:,izb),t9h(:,izb),rhoh(:,izb))
      EndIf
    EndDo

    ! Load initial abundances (from file or NSE) and initialize zone state
    Call load_initial_abundances(inab_file,abund_desc,ierr)
    Do izb = 1, nzbatchmx
      tdel(izb)      = 0.0_dp
      nt(izb)        = nstart(izb)
      t(izb)         = tstart(izb)
      t9(izb)        = t9start(izb)
      rho(izb)       = rhostart(izb)
      ye(izb)        = yestart(izb)
      y(:,izb)       = ystart(:,izb)
      zone_id(:,izb) = [izb,1,1,0]
    EndDo

    ! Open per-zone binary and ASCII time-series output files when requested
    If ( itsout > 0 ) Then
      Do izb = 1, nzbatchmx
        If ( lzactive(izb) ) Then
          izone = szbatch + izb - 1
          Write(lun_stdout,"(a,i6,a,i2,2(a,es10.3))") &
            & 'Max Step',kstmx,' IDiag=',idiag,' Start Time',tstart(izb),' Stop Time',tstop(izb)

          If ( itsout >= 1 ) Then
            bin_file = trim(bin_file_base)
            Call name_ordered(bin_file,izone,nzone)
            Call open_ts_file(izb,bin_file,data_desc,inab_file(izone),abund_desc(izb), &
              & thermo_file(izone),thermo_desc(izb),status='unknown')
          EndIf

          If ( itsout >= 2 ) Then
            ev_file = trim(ev_file_base)
            Call name_ordered(ev_file,izone,nzone)
            If ( idiag >= 0 ) Write(lun_diag,"(a,i5,7es10.3)") trim(ev_file), &
              & nh(izb),th(nh(izb),izb),t9h(nh(izb),izb),rhoh(nh(izb),izb),tstart(izb),tstop(izb)
            Call open_ev_file(izb,ev_file,status='unknown')
          EndIf
        EndIf
      EndDo
    EndIf

    !XDIR XUPDATE XASYNC(gpu_queue) &
    !XDIR XDEVICE(xext,aext,zext) &
    !XDIR XDEVICE(lzactive,tdel,t,t9,rho,ye,y,nt) &
    !XDIR XDEVICE(tstart,tstop,tdelstart,nstart,t9start,rhostart,yestart,ystart) &
    !XDIR XDEVICE(nh,th,t9h,rhoh,yeh,tmevnu,fluxcms)

    stop_timer = xnet_wtime()
    timer_setup = timer_setup + stop_timer

    ! Evolve abundances from tstart to tstop
    Call full_net(kstep,denu)

    ! Compare integrated reaction fluxes against net abundance changes when idiag >= 3
    If ( idiag >= 3 ) Then
      !XDIR XUPDATE XWAIT(gpu_queue) &
      !XDIR XHOST(y)
      Do izb = 1, nzbatchmx
        If ( lzactive(izb) ) Then
          dyf = 0.0_dp
          Do k = 1, mflx
            dyf(nflx(1:4,k)) = dyf(nflx(1:4,k)) + flx_int(k,izb)
            dyf(nflx(5:8,k)) = dyf(nflx(5:8,k)) - flx_int(k,izb)
          EndDo
          flx_diff(:) = y(:,izb) - ystart(:,izb) + dyf(1:ny)
          Write(lun_diag,"(a,es11.3)") 'Compare Integrated flux to abundance change',dyf(0)
          Write(lun_diag,"(a)") 'Species Flux Sum + Y Final - Y Initial = Flux Diff'
          Write(lun_diag,"(a5,4es11.3)") (nname(k),dyf(k),y(k,izb),ystart(k,izb),flx_diff(k),k=1,ny)
        EndIf
      EndDo
    EndIf

    Call close_output_files
  EndDo
  !$omp end do

  !XDIR XEXIT_DATA XASYNC(gpu_queue) &
  !XDIR XDELETE(denu)
  !XDIR XWAIT_QUEUE(gpu_queue)

  Deallocate (abund_desc,thermo_desc,denu)

  Deallocate (dyf,flx_diff)
  If ( idiag >= 0 ) Close(lun_diag)
  !XOMP end parallel

  !-------------------------------------------------------------------------------------------------
  ! 6. Release workspaces, GPU handles, and MPI resources
  !-------------------------------------------------------------------------------------------------
  ! Release the shared zone, solver and network state before controls and GPU/MPI shutdown.
  Call evolve_finalize
  Call network_data_finalize
  Call controls_finalize
  Call gpu_finalize()
  Call parallel_finalize()

End Program net
