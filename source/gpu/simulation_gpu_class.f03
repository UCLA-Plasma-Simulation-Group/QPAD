! Simulation driver for the GPU version of QPAD ("algorithm" : "gpu").
!
! Every MPI rank is one pipeline stage and uses one GPU. Initialization, plasma
! injection and all the output are done by the original CPU code. The loop below
! follows run_simulation of simulation_class, with its work done by the kernels
! in kkq*.cpp on arrays that stay on the GPU.
module simulation_gpu_class

use simulation_class
use parallel_module
use options_class
use input_class
use sysutil_module
use param
use mpi
! c_ptr is renamed because the MPI module of some compilers also has one
use iso_c_binding, only : c_int, c_double, c_f_pointer, gpu_ptr => c_ptr
use gpu_interface
use ufield_class
use field_class
use field_src_class
use beam3d_class
use part3d_class
use species2d_class
use part2d_class
use field_laser_class
use debug_tool

implicit none

private

public :: simulation_gpu

type, extends( simulation ) :: simulation_gpu

  integer :: nr, prev, next
  logical :: timing
  ! every stage makes its own plasma background, like the CPU code
  logical :: local_background = .false.
  ! requests of the pipeline messages being sent
  integer :: id_fwd = MPI_REQUEST_NULL, id_bwd = MPI_REQUEST_NULL
  integer, dimension(:), allocatable :: ids_spe, ids_beam, ids_bq, ids_laser

  contains

  procedure :: new => init_simulation_gpu
  procedure :: del => end_simulation_gpu
  procedure :: run => run_simulation_gpu
  procedure, private :: deposit_beams, start_species, push_beams, advance_lasers
  procedure, private :: get_diag_data

end type simulation_gpu

character(len=18), save :: cls_name = 'simulation_gpu'
integer, save :: cls_level = 1
logical, save :: if_fence = .false.

contains

! ------------------------------------------------------------------------------
! small helpers
! ------------------------------------------------------------------------------

! timing needs fences because kernels run asynchronously
subroutine tic( event )
  implicit none
  character(len=*), intent(in) :: event
  if ( .not. if_fence ) return
  call kkq_fence()
  call start_tprof( event )
end subroutine tic

subroutine toc( event )
  implicit none
  character(len=*), intent(in) :: event
  if ( .not. if_fence ) return
  call kkq_fence()
  call stop_tprof( event )
end subroutine toc

subroutine send( ptr, n, dest, tag, id )
  implicit none
  type(gpu_ptr), intent(in) :: ptr
  integer, intent(in) :: n, dest, tag
  integer, intent(inout) :: id
  real(c_double), dimension(:), pointer :: buf
  integer :: ierr
  call c_f_pointer( ptr, buf, [max(n,1)] )
  call mpi_isend( buf, n, MPI_DOUBLE_PRECISION, dest, tag, comm_world(), id, ierr )
end subroutine send

subroutine recv( ptr, n, src, tag )
  implicit none
  type(gpu_ptr), intent(in) :: ptr
  integer, intent(in) :: n, src, tag
  real(c_double), dimension(:), pointer :: buf
  integer :: ierr
  call c_f_pointer( ptr, buf, [max(n,1)] )
  call mpi_recv( buf, n, MPI_DOUBLE_PRECISION, src, tag, comm_world(), &
    MPI_STATUS_IGNORE, ierr )
end subroutine recv

function message_size( src, tag ) result(n)
  implicit none
  integer, intent(in) :: src, tag
  integer :: n, ierr
  integer, dimension(MPI_STATUS_SIZE) :: stat
  call mpi_probe( src, tag, comm_world(), stat, ierr )
  call mpi_get_count( stat, MPI_DOUBLE_PRECISION, n, ierr )
end function message_size

subroutine wait_for( id )
  implicit none
  integer, intent(inout) :: id
  integer :: ierr
  call mpi_wait( id, MPI_STATUS_IGNORE, ierr )
end subroutine wait_for

! real and imaginary parts of all the modes of a field, all slices
subroutine get_field( fld, id, idx, nz )
  implicit none
  class(field), intent(inout) :: fld
  integer, intent(in) :: id, idx, nz
  integer :: m
  do m = 0, fld%max_mode
    call kkq_get_f2( id, idx, max(2*m-1, 0), fld%dim, nz, fld%rf_re(m)%f2(:,:,1:nz) )
    if ( m == 0 ) cycle
    call kkq_get_f2( id, idx, 2*m, fld%dim, nz, fld%rf_im(m)%f2(:,:,1:nz) )
  enddo
end subroutine get_field

! ------------------------------------------------------------------------------
! start and end
! ------------------------------------------------------------------------------

subroutine init_simulation_gpu( this, input, opts )

  implicit none

  class(simulation_gpu), intent(inout) :: this
  type(input_json), intent(inout) :: input
  type(options), intent(in) :: opts

  integer(c_int) :: ndev, idev, nlocal, host
  integer :: k, sm_ord, open_bnd, tile, chunk, reorder
  real :: relax_fac, dz, amm
  real, dimension(3,1) :: dummy
  character(len=:), allocatable :: str
  character(len=32) :: sect
  character(len=32), save :: sname = 'init_simulation_gpu'

  call write_dbg( cls_name, sname, cls_level, 'starts' )

  if ( num_procs_loc() /= 1 .or. mod( num_procs(), num_stages() ) /= 0 ) then
    call write_err( 'The GPU version uses one MPI process per pipeline stage: set &
      &"nodes" to [1, n] and run with n processes, one for each GPU.' )
  endif
  if ( kind(1.0) /= c_double ) then
    call write_err( 'The Fortran part of the GPU version must be compiled in &
      &double precision. Use QPAD_GPU_SINGLE for single precision particles.' )
  endif

  ! host side initialization: particles, fields and output
  call this%simulation%new( input, opts )

  if ( this%nneutrals > 0 ) then
    call write_err( 'Neutrals (ionization) are not available in the GPU version.' )
  endif

  call kkq_init( ndev, idev, nlocal, host )
  if ( host == 1 ) then
    call write_stdout( 'Kokkos was built without a GPU backend: the "gpu" algorithm &
      &runs on the CPU. This is only useful for tests.' )
  else
    call write_stdout( 'Using GPU ' // num2str(int(idev)) // ' of ' // &
      num2str(int(ndev)) // ' on this node', only_root=.false. )
    if ( nlocal > ndev ) call write_stdout( 'WARNING: there are more MPI processes &
      &than GPUs on this node, so GPUs are shared.' )
  endif

  this%nr   = opts%get_nd(1)
  this%prev = id_proc() - 1
  this%next = id_proc() + 1
  dz = this%dxi

  call input%get( 'simulation.if_timing', this%timing )
  if_fence = this%timing

  call input%get( 'simulation.field_boundary', str )
  open_bnd = 0
  if ( trim(str) == 'open' ) open_bnd = 1
  relax_fac = 1.0d-3
  if ( input%found( 'simulation.relax_fac' ) ) then
    call input%get( 'simulation.relax_fac', relax_fac )
  endif

  ! tuning parameters: cells per tile, particles per team in the deposit and number
  ! of slices between two reorderings of the particle arrays
  tile = 8; chunk = 256; reorder = 16
  if ( input%found( 'simulation.gpu_tile' ) ) call input%get( 'simulation.gpu_tile', tile )
  if ( input%found( 'simulation.gpu_chunk' ) ) call input%get( 'simulation.gpu_chunk', chunk )
  if ( input%found( 'simulation.gpu_reorder' ) ) call input%get( 'simulation.gpu_reorder', reorder )
  if ( input%found( 'simulation.gpu_local_background' ) ) then
    call input%get( 'simulation.gpu_local_background', this%local_background )
  endif
  if ( min( tile, chunk, reorder ) < 1 ) then
    call write_err( 'gpu_tile, gpu_chunk and gpu_reorder must be positive.' )
  endif

  call kkq_setup( this%nr, this%nstep2d, opts%get_noff(2), this%max_mode, this%dr, dz, &
    relax_fac, open_bnd, this%nspecies, this%nbeams, this%nlasers, tile, chunk, reorder, &
    merge(1, 0, this%diag%has_vpotz), merge(1, 0, this%diag%has_vpott) )

  allocate( this%ids_spe(this%nspecies), this%ids_beam(this%nbeams) )
  allocate( this%ids_bq(this%nbeams), this%ids_laser(this%nlasers) )
  this%ids_spe = MPI_REQUEST_NULL; this%ids_beam  = MPI_REQUEST_NULL
  this%ids_bq  = MPI_REQUEST_NULL; this%ids_laser = MPI_REQUEST_NULL

  do k = 1, this%nspecies
    sect = 'species(' // num2str(k) // ')'
    sm_ord = 0
    if ( input%found( trim(sect) // '.smooth_order' ) ) then
      call input%get( trim(sect) // '.smooth_order', sm_ord )
    endif
    associate( spe => this%plasma%spe(k) )
      call kkq_spe_setup( k, spe%part%qbm, spe%push_type, sm_ord, spe%part%deposit_ax_corr, &
        merge(1, 0, this%plasma%pf_spe(k)%neutralized), int(spe%part%npmax) )
    end associate
  enddo

  do k = 1, this%nbeams
    associate( beam => this%beams%beam(k) )
      amm = 0.0
      if ( beam%part%has_spin ) amm = beam%part%amm
      call kkq_beam_setup( k, beam%part%qbm, beam%part%dt, beam%push_type, &
        merge(1, 0, beam%evol), merge(1, 0, beam%part%has_spin), amm, &
        beam%part%edge(1), beam%part%edge(2), opts%get_noff(2) * dz, &
        ( opts%get_noff(2) + opts%get_ndp(2) ) * dz )
      if ( beam%part%has_spin ) then
        call kkq_beam_put( k, int(beam%part%npp), beam%part%x, beam%part%p, beam%part%q, &
          beam%part%s )
      else
        call kkq_beam_put( k, int(beam%part%npp), beam%part%x, beam%part%p, beam%part%q, &
          dummy )
      endif
    end associate
  enddo

  do k = 1, this%nlasers
    call kkq_laser_setup( k, this%lasers%laser(k)%k0, this%dt, &
      this%lasers%laser(k)%iter )
    call put_laser( k, this%lasers%laser(k) )
  enddo

  call write_dbg( cls_name, sname, cls_level, 'ends' )

end subroutine init_simulation_gpu

subroutine put_laser( k, laser )
  implicit none
  integer, intent(in) :: k
  class(field_laser), intent(in) :: laser
  integer :: m
  do m = 0, laser%max_mode
    call kkq_laser_put( k, 0, max(2*m-1, 0), laser%cfr_re(m)%f2 )
    call kkq_laser_put( k, 1, max(2*m-1, 0), laser%cfi_re(m)%f2 )
    if ( m == 0 ) cycle
    call kkq_laser_put( k, 0, 2*m, laser%cfr_im(m)%f2 )
    call kkq_laser_put( k, 1, 2*m, laser%cfi_im(m)%f2 )
  enddo
end subroutine put_laser

subroutine end_simulation_gpu( this )
  implicit none
  class( simulation_gpu ), intent(inout) :: this
  call kkq_finalize()
  call this%simulation%del()
end subroutine end_simulation_gpu

! ------------------------------------------------------------------------------
! main loop
! ------------------------------------------------------------------------------

subroutine run_simulation_gpu( this )

  implicit none

  class( simulation_gpu ), intent(inout) :: this

  integer :: i, j, k, l, tag_fwd, tag_bwd
  integer(c_int) :: n
  real(c_double) :: rel_res, abs_res
  logical :: first_stage, last_stage
  type(gpu_ptr) :: ptr
  character(len=32), save :: sname = 'run_simulation_gpu'

  call write_dbg( cls_name, sname, cls_level, 'starts' )

  first_stage = id_stage() == 0
  last_stage  = id_stage() == num_stages() - 1

  call write_stdout( 'Starting simulation...' )

  ! output of the initial state, which is still on the host
  if ( this%start3d == 1 ) then
    call this%fields%q_beam%as( 0.0 )
    call this%fields%q_spe%as( 0.0 )
    do k = 1, this%nbeams
      this%tag_bq(k) = ntag()
      call this%beams%beam(k)%qdp( this%fields%q_beam, this%tag_bq(k), this%id_bq(k) )
    enddo
    call this%diag%run( 0, this%dt )
    do k = 1, this%nbeams
      call wait_for( this%id_bq(k) )
    enddo
  endif

  call start_tprof( 'total simulation time' )

  do i = this%start3d, this%nstep3d

    this%tstep = i
    call write_stdout( '3D step = '//num2str(i) )

    call this%deposit_beams()
    call this%start_species()

    call kkq_step_begin()

    ! current and plasma b field from the previous stage
    tag_fwd = ntag()
    tag_bwd = ntag()
    if ( .not. first_stage ) then
      call start_tprof( 'pipeline' )
      ptr = kkq_fwd_recvbuf( n )
      call recv( ptr, n, this%prev, tag_fwd )
      call kkq_fwd_unpack()
      call stop_tprof( 'pipeline' )
    endif

    do j = 1, this%nstep2d

      call tic( 'solve beam bt' )
      call kkq_beam_field( j )
      call toc( 'solve beam bt' )

      call tic( 'deposit 2D particles' )
      call kkq_deposit_q()
      call toc( 'deposit 2D particles' )

      call tic( 'solve psi' )
      call kkq_solve_psi()
      call kkq_interp_psi()
      call toc( 'solve psi' )

      call tic( 'solve bz' )
      call kkq_solve_bz()
      call toc( 'solve bz' )

      if ( this%nlasers > 0 ) call kkq_laser_slice( j )

      ! predictor-corrector iteration
      do l = 1, this%iter_max

        call tic( 'solve plasma et' )
        call kkq_iter_fields()
        call toc( 'solve plasma et' )

        call tic( 'deposit 2D particles' )
        call kkq_deposit_amj()
        call toc( 'deposit 2D particles' )

        call tic( 'solve plasma bt' )
        call kkq_iter_solve( rel_res, abs_res )
        call toc( 'solve plasma bt' )

        if ( rel_res < this%iter_reltol .or. abs_res < this%iter_abstol ) exit

      enddo

      call tic( 'deposit 2D particles' )
      call kkq_deposit_chi( j )
      call toc( 'deposit 2D particles' )

      call tic( 'copy slices' )
      call kkq_slice_end( j )
      call toc( 'copy slices' )

      ! e and b on the first slice go back to the previous stage, for its beam push.
      ! This is done as early as possible because that stage is waiting for them.
      if ( j == 1 .and. .not. first_stage ) then
        call start_tprof( 'pipeline' )
        call wait_for( this%id_bwd )
        ptr = kkq_bwd_pack( n )
        call send( ptr, n, this%prev, tag_bwd, this%id_bwd )
        call stop_tprof( 'pipeline' )
      endif

      call tic( 'push 2D particles' )
      call kkq_push_plasma()
      call toc( 'push 2D particles' )

    enddo ! 2d loop

    call start_tprof( 'pipeline' )

    if ( .not. last_stage ) then
      ! the last slice and the plasma go to the next stage
      call wait_for( this%id_fwd )
      ptr = kkq_fwd_pack( n )
      call send( ptr, n, this%next, tag_fwd, this%id_fwd )
      do k = 1, this%nspecies
        call wait_for( this%ids_spe(k) )
        ptr = kkq_spe_pack( k, n )
        call send( ptr, n, this%next, this%tag_spe(k), this%ids_spe(k) )
      enddo
      ! e and b on the first slice of the next stage
      ptr = kkq_bwd_recvbuf( n )
      call recv( ptr, n, this%next, tag_bwd )
      call kkq_bwd_unpack()
    endif

    call stop_tprof( 'pipeline' )

    call this%advance_lasers()
    call this%push_beams()

    if ( this%diag%num_diag > 0 ) then
      if ( mod( i, this%diag%ndump_gcd ) == 0 ) call this%get_diag_data()
    endif
    call this%diag%run( this%tstep, this%dt )

    ! new plasma particles for the next 3D step
    if ( first_stage .or. this%local_background ) then
      do k = 1, this%nspecies
        call this%plasma%spe(k)%renew( i*this%dt )
      enddo
    endif

  enddo ! 3d loop

  ! the message buffers are freed at the end, so all the messages must be complete
  call wait_for( this%id_fwd )
  call wait_for( this%id_bwd )
  do k = 1, this%nspecies
    call wait_for( this%ids_spe(k) )
  enddo
  do k = 1, this%nbeams
    call wait_for( this%ids_beam(k) )
    call wait_for( this%ids_bq(k) )
  enddo
  do k = 1, this%nlasers
    call wait_for( this%ids_laser(k) )
  enddo
  call kkq_fence()

  call stop_tprof( 'total simulation time' )

  call write_tprof()

  call write_dbg( cls_name, sname, cls_level, 'ends' )

end subroutine run_simulation_gpu

! ------------------------------------------------------------------------------
! parts of a 3D step
! ------------------------------------------------------------------------------

! charge of the beams. The guard slice is completed by the next stage
subroutine deposit_beams( this )
  implicit none
  class( simulation_gpu ), intent(inout) :: this
  integer :: k
  integer(c_int) :: n
  type(gpu_ptr) :: ptr

  call tic( 'deposit 3D particles' )
  do k = 1, this%nbeams
    this%tag_bq(k) = ntag()
    call kkq_beam_deposit( k )
    if ( id_stage() > 0 ) then
      ptr = kkq_beamq_recvbuf( k, n )
      call recv( ptr, n, this%prev, this%tag_bq(k) )
      call kkq_beamq_unpack( k )
    endif
    if ( id_stage() < num_stages() - 1 ) then
      call wait_for( this%ids_bq(k) )
      ptr = kkq_beamq_pack( k, n )
      call send( ptr, n, this%next, this%tag_bq(k), this%ids_bq(k) )
    endif
    call kkq_beamq_finish( k )
  enddo
  call toc( 'deposit 3D particles' )
end subroutine deposit_beams

! The first stage starts with undisturbed plasma. The others get the particles from
! the previous stage, together with the neutralizing background of that plasma.
!
! The CPU code instead makes the background of every stage from the particles that
! this stage has injected. With random angles (the default) they are not the particles
! of the first stage, which leaves a net charge in the m > 0 modes of all the other
! stages. "gpu_local_background" : true does the same, to compare with the CPU code.
subroutine start_species( this )
  implicit none
  class( simulation_gpu ), intent(inout) :: this
  integer :: k
  integer(c_int) :: n
  type(gpu_ptr) :: ptr

  do k = 1, this%nspecies
    this%tag_spe(k) = ntag()
    associate( part => this%plasma%spe(k)%part )
      if ( id_stage() == 0 .or. this%local_background ) then
        call kkq_spe_put( k, int(part%npp), part%x, part%p, part%gamma, part%psi, part%q )
      endif
    end associate
    if ( id_stage() == 0 ) cycle
    call start_tprof( 'pipeline' )
    n = message_size( this%prev, this%tag_spe(k) )
    ptr = kkq_spe_recvbuf( k, n )
    call recv( ptr, n, this%prev, this%tag_spe(k) )
    call kkq_spe_unpack( k, n, merge(0, 1, this%local_background) )
    call stop_tprof( 'pipeline' )
  enddo
end subroutine start_species

subroutine push_beams( this )
  implicit none
  class( simulation_gpu ), intent(inout) :: this
  integer :: k
  integer(c_int) :: n
  type(gpu_ptr) :: ptr

  do k = 1, this%nbeams
    this%tag_beam(k) = ntag()
    if ( .not. this%beams%beam(k)%evol ) cycle
    call tic( 'push 3D particles' )
    call kkq_beam_push( k )
    call toc( 'push 3D particles' )
    call tic( 'move 3D particles' )
    if ( id_stage() > 0 ) then
      n = message_size( this%prev, this%tag_beam(k) )
      ptr = kkq_beam_recvbuf( k, n )
      call recv( ptr, n, this%prev, this%tag_beam(k) )
      call kkq_beam_append( k, n )
    endif
    call wait_for( this%ids_beam(k) )
    ptr = kkq_beam_split( k, n )
    if ( id_stage() < num_stages() - 1 ) then
      call send( ptr, n, this%next, this%tag_beam(k), this%ids_beam(k) )
    endif
    call toc( 'move 3D particles' )
  enddo
end subroutine push_beams

subroutine advance_lasers( this )
  implicit none
  class( simulation_gpu ), intent(inout) :: this
  integer :: k, tag
  integer(c_int) :: n
  type(gpu_ptr) :: ptr

  do k = 1, this%nlasers
    tag = ntag()
    call kkq_laser_rhs( k )
    if ( id_stage() > 0 ) then
      ptr = kkq_laser_recvbuf( k, n )
      call recv( ptr, n, this%prev, tag )
      call kkq_laser_unpack( k )
    endif
    call kkq_laser_solve( k )
    if ( id_stage() < num_stages() - 1 ) then
      call wait_for( this%ids_laser(k) )
      ptr = kkq_laser_pack( k, n )
      call send( ptr, n, this%next, tag, this%ids_laser(k) )
    endif
  enddo
end subroutine advance_lasers

! ------------------------------------------------------------------------------
! copy everything the output may need to the host
! ------------------------------------------------------------------------------

subroutine get_diag_data( this )

  implicit none
  class( simulation_gpu ), intent(inout) :: this
  integer :: k, m, n, nz
  real, dimension(3,1) :: dummy

  nz = this%nstep2d

  call get_field( this%fields%e,     p_gpu_e,     0, nz )
  call get_field( this%fields%b,     p_gpu_b,     0, nz )
  call get_field( this%fields%psi,   p_gpu_psi,   0, nz )
  call get_field( this%fields%cu,    p_gpu_cu,    0, nz )
  call get_field( this%fields%q_spe, p_gpu_q_spe, 0, nz )
  call get_field( this%fields%e_spe, p_gpu_e_spe, 0, nz )
  call get_field( this%fields%b_spe, p_gpu_b_spe, 0, nz )
  if ( this%diag%has_vpotz .or. this%diag%has_vpott ) then
    call get_field( this%fields%vpot, p_gpu_vpot, 0, nz )
  endif

  do k = 1, this%nspecies
    call get_field( this%plasma%spe(k)%q, p_gpu_spe_q, k, nz )
    associate( part => this%plasma%spe(k)%part )
      n = kkq_spe_count( k )
      if ( n > part%npmax ) call part%realloc( ratio = 1.1 * real(n) / part%npmax )
      call kkq_spe_get( k, part%x, part%p, part%gamma, part%psi, part%q )
      part%npp = n
    end associate
  enddo

  do k = 1, this%nbeams
    call get_field( this%beams%beam(k)%q, p_gpu_beam_q, k, nz )
    associate( part => this%beams%beam(k)%part )
      n = kkq_beam_count( k )
      if ( n > part%npmax ) then
        call part%realloc( ratio = 1.1 * real(n) / part%npmax, buf_type = 'particle' )
      endif
      if ( part%has_spin ) then
        call kkq_beam_get( k, part%x, part%p, part%q, part%s )
      else
        call kkq_beam_get( k, part%x, part%p, part%q, dummy )
      endif
      part%npp = n
    end associate
  enddo

  if ( this%nlasers == 0 ) return

  call get_field( this%lasers%chi, p_gpu_chi, 0, nz )
  do k = 1, this%nlasers
    associate( laser => this%lasers%laser(k) )
      do m = 0, laser%max_mode
        call kkq_get_f2( p_gpu_ar, k, max(2*m-1, 0), 1, nz, laser%cfr_re(m)%f2(:,:,1:nz) )
        call kkq_get_f2( p_gpu_ai, k, max(2*m-1, 0), 1, nz, laser%cfi_re(m)%f2(:,:,1:nz) )
        if ( m == 0 ) cycle
        call kkq_get_f2( p_gpu_ar, k, 2*m, 1, nz, laser%cfr_im(m)%f2(:,:,1:nz) )
        call kkq_get_f2( p_gpu_ai, k, 2*m, 1, nz, laser%cfi_im(m)%f2(:,:,1:nz) )
      enddo
    end associate
  enddo

end subroutine get_diag_data

end module simulation_gpu_class
