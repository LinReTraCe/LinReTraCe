! Fermi level at T = 0 with Fermi statistics on a discrete k-mesh.
!
! The electron count N(mu) = sum_kn w_k theta(mu - e_kn) is a staircase: it
! jumps by the weight W_level of a level (one eigenvalue with all its
! symmetry copies and degenerate partners) whenever mu crosses it. The
! demanded number N usually lies inside such a jump; no mu then gives N, and
! the root search converges onto the level, landing on either side of it.
!
! The zero-temperature limit of the Fermi function at charge neutrality
! resolves this: as T -> 0, mu(T) approaches the level and its states keep
! the filling
!
!     f_F = (N - W_below) / W_level,     0 <= f_F <= 1,
!
! with W_below the weight of all states below the level. This module finds
! the level around the mu of the root search (states within level_tol of mu)
! and its filling, and stores both in info%fT0 / info%tolT0, which the T = 0
! occupation kernels use (fermi_T0_level in Mfermi). mu itself is left as
! found. Without a level (N on a plateau boundary, or mu in a gap) nothing
! changes.
module Mfermilevel
  use Mmpi_org
  use Mparams
  use Mtypes
  use Mauxiliary
  implicit none
  private
  public :: reset_fermi_level_T0, fermi_level_T0

  ! groups the copies of one eigenvalue (rounding ~1e-15 eV); far below the
  ! spacing of distinct eigenvalues and far above the root-search bracket
  real(8), parameter :: level_tol = 1d-10

contains

! defaults: Heaviside function with 1/2 at e = mu (called once per step)
subroutine reset_fermi_level_T0(info)
  implicit none
  type(runinfo) :: info
  info%fT0   = 0.5q0
  info%tolT0 = 0.d0
end subroutine reset_fermi_level_T0

! level at mu and its filling for the demanded electron number ntarget
subroutine fermi_level_T0(mu, ntarget, edisp, sct, kmesh, info)
  implicit none
  real(16), intent(in) :: mu, ntarget
  type(energydisp)     :: edisp
  type(scattering)     :: sct
  type(kpointmesh)     :: kmesh
  type(runinfo)        :: info

  real(16) :: below_loc, level_loc, wbelow, wlevel, x, f
  integer  :: is, ik, iband
  character(len=200) :: msg

  below_loc = 0.q0
  level_loc = 0.q0
  do is = 1, edisp%ispin
    do ik = ikstr, ikend
      do iband = 1, edisp%nband_max
        x = sct%zqp(iband,ik,is) * (edisp%band(iband,ik,is) - mu)
        if (x < -real(level_tol,16)) then
          below_loc = below_loc + kmesh%weightQ(ik)
        else if (x <= real(level_tol,16)) then
          level_loc = level_loc + kmesh%weightQ(ik)
        endif
      enddo
    enddo
  enddo
#ifdef MPI
  call mpi_reduce_quad(below_loc, wbelow)
  call mpi_reduce_quad(level_loc, wlevel)
#else
  wbelow = below_loc
  wlevel = level_loc
#endif

  if (wlevel == 0.q0) return  ! mu between levels: the count is exact already

  f = (ntarget - wbelow) / wlevel
  if (f < -1q-12 .or. f > 1.q0 + 1q-12) then
    write(msg,'(A,F8.4,A)') 'Warning: T = 0: the level at mu cannot hold the demanded charge (filling ', &
                            real(f,8), '); Heaviside occupation kept'
    call log_master(stdout, msg)
    return
  endif

  info%fT0   = min(max(f, 0.q0), 1.q0)
  info%tolT0 = level_tol
  write(msg,'(A,F18.12,A,ES11.4,A,F8.6)') '  T = 0: Fermi level at the eigenvalue ', real(mu,8), &
       ' eV (level weight ', real(wlevel,8), '), filling ', real(info%fT0,8)
  call log_master(stdout, msg)
end subroutine fermi_level_T0

end module Mfermilevel
