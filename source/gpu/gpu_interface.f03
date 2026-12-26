! Fortran interfaces to the Kokkos kernels of QPAD (kkq*.cpp)
module gpu_interface

use iso_c_binding

implicit none

public

! array identifiers of kkq_get_f2
integer, parameter :: p_gpu_e = 1, p_gpu_b = 2, p_gpu_psi = 3, p_gpu_cu = 4, &
  p_gpu_q_spe = 5, p_gpu_e_spe = 6, p_gpu_b_spe = 7, p_gpu_vpot = 8, &
  p_gpu_chi = 9, p_gpu_spe_q = 10, p_gpu_ar = 11, p_gpu_ai = 12, &
  p_gpu_beam_q = 13

interface

! ---------------------------------------------------------------- setup
subroutine kkq_init( ndev, idev, nlocal, host ) bind(c, name='kkq_init')
  import
  integer(c_int), intent(out) :: ndev, idev, nlocal, host
end subroutine
subroutine kkq_finalize() bind(c, name='kkq_finalize')
end subroutine
subroutine kkq_fence() bind(c, name='kkq_fence')
end subroutine
subroutine kkq_setup( nr, nz, noff2, max_mode, dr, dxi, relax, open_bnd, nspe, &
  nbeam, nlaser, tile, chunk, reorder, vpotz, vpott ) bind(c, name='kkq_setup')
  import
  integer(c_int), value :: nr, nz, noff2, max_mode, open_bnd, nspe, nbeam, &
    nlaser, tile, chunk, reorder, vpotz, vpott
  real(c_double), value :: dr, dxi, relax
end subroutine

! -------------------------------------------------------------- one slice
subroutine kkq_step_begin() bind(c, name='kkq_step_begin')
end subroutine
subroutine kkq_beam_field( j ) bind(c, name='kkq_beam_field')
  import
  integer(c_int), value :: j
end subroutine
subroutine kkq_deposit_q() bind(c, name='kkq_deposit_q')
end subroutine
subroutine kkq_solve_psi() bind(c, name='kkq_solve_psi')
end subroutine
subroutine kkq_interp_psi() bind(c, name='kkq_interp_psi')
end subroutine
subroutine kkq_solve_bz() bind(c, name='kkq_solve_bz')
end subroutine
subroutine kkq_iter_fields() bind(c, name='kkq_iter_fields')
end subroutine
subroutine kkq_deposit_amj() bind(c, name='kkq_deposit_amj')
end subroutine
subroutine kkq_iter_solve( rel_res, abs_res ) bind(c, name='kkq_iter_solve')
  import
  real(c_double), intent(out) :: rel_res, abs_res
end subroutine
subroutine kkq_deposit_chi( j ) bind(c, name='kkq_deposit_chi')
  import
  integer(c_int), value :: j
end subroutine
subroutine kkq_slice_end( j ) bind(c, name='kkq_slice_end')
  import
  integer(c_int), value :: j
end subroutine
subroutine kkq_push_plasma() bind(c, name='kkq_push_plasma')
end subroutine

! --------------------------------------------- pipeline messages of fields
function kkq_fwd_pack( n ) result(p) bind(c, name='kkq_fwd_pack')
  import
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function
function kkq_fwd_recvbuf( n ) result(p) bind(c, name='kkq_fwd_recvbuf')
  import
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function
subroutine kkq_fwd_unpack() bind(c, name='kkq_fwd_unpack')
end subroutine
function kkq_bwd_pack( n ) result(p) bind(c, name='kkq_bwd_pack')
  import
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function
function kkq_bwd_recvbuf( n ) result(p) bind(c, name='kkq_bwd_recvbuf')
  import
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function
subroutine kkq_bwd_unpack() bind(c, name='kkq_bwd_unpack')
end subroutine

! ------------------------------------------------------- plasma particles
subroutine kkq_spe_setup( is, qbm, push, smooth, ax_corr, neutral, npmax ) &
  bind(c, name='kkq_spe_setup')
  import
  integer(c_int), value :: is, push, smooth, neutral, npmax
  real(c_double), value :: qbm, ax_corr
end subroutine
subroutine kkq_spe_put( is, npp, x, p, gam, psi, q ) bind(c, name='kkq_spe_put')
  import
  integer(c_int), value :: is, npp
  real(c_double), intent(in) :: x(*), p(*), gam(*), psi(*), q(*)
end subroutine
function kkq_spe_pack( is, n ) result(p) bind(c, name='kkq_spe_pack')
  import
  integer(c_int), value :: is
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function
function kkq_spe_recvbuf( is, n ) result(p) bind(c, name='kkq_spe_recvbuf')
  import
  integer(c_int), value :: is, n
  type(c_ptr) :: p
end function
subroutine kkq_spe_unpack( is, n, use_bg ) bind(c, name='kkq_spe_unpack')
  import
  integer(c_int), value :: is, n, use_bg
end subroutine
function kkq_spe_count( is ) result(n) bind(c, name='kkq_spe_count')
  import
  integer(c_int), value :: is
  integer(c_int) :: n
end function
subroutine kkq_spe_get( is, x, p, gam, psi, q ) bind(c, name='kkq_spe_get')
  import
  integer(c_int), value :: is
  real(c_double), intent(inout) :: x(*), p(*), gam(*), psi(*), q(*)
end subroutine

! --------------------------------------------------------- beam particles
subroutine kkq_beam_setup( ib, qbm, dt, push, evol, spin, amm, edge_r, edge_z, &
  zlo, zhi ) bind(c, name='kkq_beam_setup')
  import
  integer(c_int), value :: ib, push, evol, spin
  real(c_double), value :: qbm, dt, amm, edge_r, edge_z, zlo, zhi
end subroutine
subroutine kkq_beam_put( ib, npp, x, p, q, s ) bind(c, name='kkq_beam_put')
  import
  integer(c_int), value :: ib, npp
  real(c_double), intent(in) :: x(*), p(*), q(*), s(*)
end subroutine
function kkq_beam_count( ib ) result(n) bind(c, name='kkq_beam_count')
  import
  integer(c_int), value :: ib
  integer(c_int) :: n
end function
subroutine kkq_beam_get( ib, x, p, q, s ) bind(c, name='kkq_beam_get')
  import
  integer(c_int), value :: ib
  real(c_double), intent(inout) :: x(*), p(*), q(*), s(*)
end subroutine
subroutine kkq_beam_deposit( ib ) bind(c, name='kkq_beam_deposit')
  import
  integer(c_int), value :: ib
end subroutine
function kkq_beamq_pack( ib, n ) result(p) bind(c, name='kkq_beamq_pack')
  import
  integer(c_int), value :: ib
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function
function kkq_beamq_recvbuf( ib, n ) result(p) bind(c, name='kkq_beamq_recvbuf')
  import
  integer(c_int), value :: ib
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function
subroutine kkq_beamq_unpack( ib ) bind(c, name='kkq_beamq_unpack')
  import
  integer(c_int), value :: ib
end subroutine
subroutine kkq_beamq_finish( ib ) bind(c, name='kkq_beamq_finish')
  import
  integer(c_int), value :: ib
end subroutine
subroutine kkq_beam_push( ib ) bind(c, name='kkq_beam_push')
  import
  integer(c_int), value :: ib
end subroutine
function kkq_beam_recvbuf( ib, n ) result(p) bind(c, name='kkq_beam_recvbuf')
  import
  integer(c_int), value :: ib, n
  type(c_ptr) :: p
end function
subroutine kkq_beam_append( ib, n ) bind(c, name='kkq_beam_append')
  import
  integer(c_int), value :: ib, n
end subroutine
function kkq_beam_split( ib, n ) result(p) bind(c, name='kkq_beam_split')
  import
  integer(c_int), value :: ib
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function

! ------------------------------------------------------------------ laser
subroutine kkq_laser_setup( il, k0, ds, iter ) bind(c, name='kkq_laser_setup')
  import
  integer(c_int), value :: il, iter
  real(c_double), value :: k0, ds
end subroutine
subroutine kkq_laser_put( il, part, mm, f ) bind(c, name='kkq_laser_put')
  import
  integer(c_int), value :: il, part, mm
  real(c_double), intent(in) :: f(*)
end subroutine
subroutine kkq_laser_slice( j ) bind(c, name='kkq_laser_slice')
  import
  integer(c_int), value :: j
end subroutine
subroutine kkq_laser_rhs( il ) bind(c, name='kkq_laser_rhs')
  import
  integer(c_int), value :: il
end subroutine
subroutine kkq_laser_solve( il ) bind(c, name='kkq_laser_solve')
  import
  integer(c_int), value :: il
end subroutine
function kkq_laser_pack( il, n ) result(p) bind(c, name='kkq_laser_pack')
  import
  integer(c_int), value :: il
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function
function kkq_laser_recvbuf( il, n ) result(p) bind(c, name='kkq_laser_recvbuf')
  import
  integer(c_int), value :: il
  integer(c_int), intent(out) :: n
  type(c_ptr) :: p
end function
subroutine kkq_laser_unpack( il ) bind(c, name='kkq_laser_unpack')
  import
  integer(c_int), value :: il
end subroutine

! ------------------------------------------------------------ diagnostics
subroutine kkq_get_f2( id, idx, mm, dim, nplane, f ) bind(c, name='kkq_get_f2')
  import
  integer(c_int), value :: id, idx, mm, dim, nplane
  real(c_double), intent(inout) :: f(*)
end subroutine

end interface

end module gpu_interface
