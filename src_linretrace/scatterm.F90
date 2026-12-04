! Additive energy-dependent scattering terms, available in every scattering
! mode (polynomial, ScatteringText, ScatteringFile, MuMode):
!
!   Gamma_nk += Z_nk * [ sum_j e_j |w_nk|^j                  EnergyCoefficients, j = 0, 1, ...
!                        + A (w_nk^2 + (pi kB T)^2)          FermiLiquid
!                        + g(T) D(w_nk) ]                    ScatteringDOS, g(T) = sum_i g_i T^i
!
! EnergyReference = bare:      w_nk = e_nk - mu0              (bare band energy, mu0 of the energy file)
!                                D(w) = c sum_k'n' w_k' K_eta(w - w_k'n')
! EnergyReference = physical:  w_nk = Z_nk (e_nk + s_nk - mu) (quasi-particle energy, band shift s)
!                                D(w) = c sum_k'n' w_k' Z_k'n' K_eta(w - w_k'n')
!
! c = 1/2 for one spin channel (unpolarised or spin-orbit; states per eV, cell
! and spin), c = 1 per channel of a spin-polarised system. K_eta is a
! Lorentzian (half width eta) or a Gaussian (standard deviation eta).
!
! The DOS is binned onto a grid of spacing eta/16 with linear (cloud-in-cell)
! weights, convolved with the kernel truncated at +-100 eta (Lorentzian) or
! +-6 eta (Gaussian), summed over the MPI ranks and interpolated linearly at
! w_nk. Bare terms do not depend on mu and are added before the chemical
! potential search; physical terms are added after it.
module Mscatterm
  use Mmpi_org
  use Mparams
  use Mtypes
  use Mauxiliary
  use hdf5_wrapper
  implicit none
  private
  public :: scatterm_active, scatterm_setup, scatterm_add, scatterm_print, &
            scatterm_write_dos, scatterm_write_gamma

  integer, parameter :: nsub = 16            ! grid points per eta
  real(8), parameter :: ktrunc_lor = 100.d0  ! Lorentzian truncation [eta]
  real(8), parameter :: ktrunc_gau = 6.d0    ! Gaussian truncation [eta]
  integer, parameter :: nmaxgrid = 50000000  ! refuse larger grids (memory, time)

contains

logical function scatterm_active(sct)
  implicit none
  type(scattering), intent(in) :: sct
  scatterm_active = sct%enescaling .or. sct%lfermiliquid .or. sct%ldos
end function scatterm_active

! once before the step loop: reference chemical potential, default broadening,
! and the (static) bare density of states
subroutine scatterm_setup(edisp, sct, kmesh, pot, temp)
  implicit none
  type(energydisp)  :: edisp
  type(scattering)  :: sct
  type(kpointmesh)  :: kmesh
  type(potential)   :: pot
  type(temperature) :: temp

  sct%mu0 = pot%mu_dft
  if (.not. sct%ldos) return
  if (sct%ldoseta_default) call default_broadening(edisp, sct, kmesh, temp)
  if (.not. sct%lphysical) call build_dos(edisp, sct, kmesh, .false., 0.d0)
end subroutine scatterm_setup

! bare band energy: band_file holds the energies without band shifts; it is
! deallocated when no shifts exist, and band is then identical
pure real(8) function bare_energy(edisp, iband, ik, is)
  implicit none
  type(energydisp), intent(in) :: edisp
  integer, intent(in)          :: iband, ik, is
  if (allocated(edisp%band_file)) then
    bare_energy = edisp%band_file(iband, ik, is)
  else
    bare_energy = edisp%band(iband, ik, is)
  endif
end function bare_energy

! sct%gam += Z * (terms); mu is used only for EnergyReference = physical.
! maxadd (optional): largest |Z * terms| over all states and ranks
subroutine scatterm_add(edisp, sct, kmesh, temperature, mu, maxadd)
  implicit none
  type(energydisp)    :: edisp
  type(scattering)    :: sct
  type(kpointmesh)    :: kmesh
  real(8), intent(in) :: temperature
  real(8), intent(in) :: mu
  real(8), intent(out), optional :: maxadd
  real(8) :: addmax

  integer :: is, ik, iband, j
  real(8) :: w, x, aw, pt2, gdos

  addmax = 0.d0
  if (present(maxadd)) maxadd = 0.d0
  if (.not. scatterm_active(sct)) return
  if (sct%ldos .and. sct%lphysical) call build_dos(edisp, sct, kmesh, .true., mu)

  pt2 = (pi * kB * temperature)**2
  do is = 1, edisp%ispin
    gdos = 0.d0
    if (sct%ldos) then
      do j = 1, size(sct%doscoeff, 1)
        gdos = gdos + sct%doscoeff(j, is) * temperature**(j-1)
      enddo
    endif
    do ik = ikstr, ikend
      do iband = 1, edisp%nband_max
        if (sct%lphysical) then
          w = sct%zqp(iband, ik, is) * (edisp%band(iband, ik, is) - mu)
        else
          w = bare_energy(edisp, iband, ik, is) - sct%mu0
        endif
        x = 0.d0
        if (sct%enescaling) then
          aw = abs(w)
          do j = size(sct%enecoeff, 1), 1, -1  ! Horner: sum_j e_j |w|^(j-1)
            x = x * aw + sct%enecoeff(j, is)
          enddo
        endif
        if (sct%lfermiliquid) then
          x = x + sct%flcoeff(1, is) * (w**2 + pt2)
        endif
        if (sct%ldos) then
          x = x + gdos * dos_at(sct, w, is)
        endif
        sct%gam(iband, ik, is) = sct%gam(iband, ik, is) + sct%zqp(iband, ik, is) * x
        addmax = max(addmax, abs(sct%zqp(iband, ik, is) * x))
      enddo
    enddo
  enddo
  if (present(maxadd)) then
#ifdef MPI
    call MPI_ALLREDUCE(MPI_IN_PLACE, addmax, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, mpierr)
#endif
    maxadd = addmax
  endif
end subroutine scatterm_add

! linear interpolation on the DOS grid; zero outside (beyond the kernel range)
pure real(8) function dos_at(sct, w, is)
  implicit none
  type(scattering), intent(in) :: sct
  real(8), intent(in)          :: w
  integer, intent(in)          :: is
  real(8) :: f
  integer :: i
  f = (w - sct%dos_emin) / sct%dos_de
  i = floor(f)
  if (i < 0 .or. i >= sct%dos_n - 1) then
    dos_at = 0.d0
  else
    f = f - real(i, 8)
    dos_at = (1.d0 - f) * sct%dos_grid(i+1, is) + f * sct%dos_grid(i+2, is)
  endif
end function dos_at

! density of states on the grid: bare (positions e - mu0, weights w_k) or
! physical (positions Z (e + s - mu), weights w_k Z)
subroutine build_dos(edisp, sct, kmesh, lphys, mu)
  implicit none
  type(energydisp)    :: edisp
  type(scattering)    :: sct
  type(kpointmesh)    :: kmesh
  logical, intent(in) :: lphys
  real(8), intent(in) :: mu

  real(8), allocatable :: hist(:,:), ker(:)
  real(8) :: pmin, pmax, p, wgt, f, ktr, norm
  integer :: is, ik, iband, i, j, m, lo, hi, n
  real(8) :: eta

  eta = sct%doseta
  ktr = ktrunc_lor
  if (sct%doskernel == 2) ktr = ktrunc_gau
  norm = 1.d0
  if (edisp%ispin == 1) norm = 0.5d0

  pmin = huge(1.d0)
  pmax = -huge(1.d0)
  do is = 1, edisp%ispin
    do ik = ikstr, ikend
      do iband = 1, edisp%nband_max
        p = position(iband, ik, is)
        pmin = min(pmin, p)
        pmax = max(pmax, p)
      enddo
    enddo
  enddo
#ifdef MPI
  call MPI_ALLREDUCE(MPI_IN_PLACE, pmin, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, mpierr)
  call MPI_ALLREDUCE(MPI_IN_PLACE, pmax, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, mpierr)
#endif

  sct%dos_de   = eta / real(nsub, 8)
  sct%dos_emin = pmin - ktr * eta
  if ((pmax - pmin + 2.d0*ktr*eta) / sct%dos_de > real(nmaxgrid, 8)) then
    call stop_with_message(stderr, 'ScatteringDOS: broadening too small for the band width '// &
                           '(DOS grid above 5e7 points); increase ScatteringDOSBroadening')
  endif
  n = ceiling((pmax - pmin + 2.d0*ktr*eta) / sct%dos_de) + 2
  sct%dos_n = n

  allocate(hist(n, edisp%ispin))
  hist = 0.d0
  do is = 1, edisp%ispin
    do ik = ikstr, ikend
      do iband = 1, edisp%nband_max
        p = position(iband, ik, is)
        wgt = kmesh%weight(ik)
        if (lphys) wgt = wgt * sct%zqp(iband, ik, is)
        f = (p - sct%dos_emin) / sct%dos_de
        i = floor(f)
        f = f - real(i, 8)
        hist(i+1, is) = hist(i+1, is) + wgt * (1.d0 - f)
        hist(i+2, is) = hist(i+2, is) + wgt * f
      enddo
    enddo
  enddo
#ifdef MPI
  call MPI_ALLREDUCE(MPI_IN_PLACE, hist, n*edisp%ispin, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpierr)
#endif

  m = nint(ktr * real(nsub, 8))
  allocate(ker(-m:m))
  do i = -m, m
    p = real(i, 8) * sct%dos_de
    if (sct%doskernel == 1) then
      ker(i) = eta / (pi * (p**2 + eta**2))
    else
      ker(i) = exp(-0.5d0 * (p/eta)**2) / (sqrt(2.d0*pi) * eta)
    endif
  enddo

  if (allocated(sct%dos_grid)) deallocate(sct%dos_grid)
  allocate(sct%dos_grid(n, edisp%ispin))
  sct%dos_grid = 0.d0
  do is = 1, edisp%ispin
    do j = 1, n
      if (hist(j, is) == 0.d0) cycle
      lo = max(1, j - m)
      hi = min(n, j + m)
      sct%dos_grid(lo:hi, is) = sct%dos_grid(lo:hi, is) + hist(j, is) * ker(lo-j:hi-j)
    enddo
  enddo
  sct%dos_grid = norm * sct%dos_grid
  deallocate(hist, ker)

contains

  real(8) function position(iband, ik, is)
    integer, intent(in) :: iband, ik, is
    if (lphys) then
      position = sct%zqp(iband, ik, is) * (edisp%band(iband, ik, is) - mu)
    else
      position = bare_energy(edisp, iband, ik, is) - sct%mu0
    endif
  end function position

end subroutine build_dos

! default broadening: weighted median over the states near mu0 of the largest
! energy step to a neighbouring k-point, max_j |v . b_j| / N_j (band-diagonal
! velocities, reciprocal vectors b_j, N_j k-points along b_j). Fallback without
! velocities, reciprocal lattice or regular grid: mean band width / k-points
! per direction.
subroutine default_broadening(edisp, sct, kmesh, temp)
  implicit none
  type(energydisp)  :: edisp
  type(scattering)  :: sct
  type(kpointmesh)  :: kmesh
  type(temperature) :: temp

  real(8), allocatable :: val(:), wgt(:), bmin(:), bmax(:)
  real(8) :: dmin, win, tmax, mm(3,3), b(3), step, vmax, wtot, wbelow, lo, hi, thr, nfull, ndir
  integer :: is, ik, iband, j, nloc, cnt, it, nk(3)
  logical :: lvel

  tmax = maxval(temp%TT)
  dmin = huge(1.d0)
  do is = 1, edisp%ispin
    do ik = ikstr, ikend
      do iband = 1, edisp%nband_max
        dmin = min(dmin, abs(bare_energy(edisp, iband, ik, is) - sct%mu0))
      enddo
    enddo
  enddo
#ifdef MPI
  call MPI_ALLREDUCE(MPI_IN_PLACE, dmin, 1, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, mpierr)
#endif
  win = dmin + 10.d0 * kB * max(tmax, 1.d0)

  lvel = edisp%lIntraMoments .and. kmesh%lkvec .and. kmesh%uniformgrid
  sct%doseta = 0.d0
  if (lvel) then
    nk = [kmesh%nkx, kmesh%nky, kmesh%nkz]
    nloc = (ikend - ikstr + 1) * (edisp%nbopt_max - edisp%nbopt_min + 1) * edisp%ispin
    allocate(val(nloc), wgt(nloc))
    cnt = 0
    do is = 1, edisp%ispin
      do ik = ikstr, ikend
        do iband = edisp%nbopt_min, edisp%nbopt_max
          if (abs(bare_energy(edisp, iband, ik, is) - sct%mu0) > win) cycle
          mm = 0.d0
          mm(1,1) = edisp%MoptDiag(1, iband, is, ik)
          mm(2,2) = edisp%MoptDiag(2, iband, is, ik)
          mm(3,3) = edisp%MoptDiag(3, iband, is, ik)
          if (edisp%iOptical >= 6) then
            mm(1,2) = edisp%MoptDiag(4, iband, is, ik); mm(2,1) = mm(1,2)
            mm(1,3) = edisp%MoptDiag(5, iband, is, ik); mm(3,1) = mm(1,3)
            mm(2,3) = edisp%MoptDiag(6, iband, is, ik); mm(3,2) = mm(2,3)
          endif
          step = 0.d0
          do j = 1, 3
            if (nk(j) <= 1) cycle
            b = kmesh%kvec(j,:)
            step = max(step, sqrt(max(0.d0, dot_product(b, matmul(mm, b)))) / real(nk(j), 8))
          enddo
          cnt = cnt + 1
          val(cnt) = step
          wgt(cnt) = kmesh%weight(ik)
        enddo
      enddo
    enddo
    wtot = sum(wgt(1:cnt))
    vmax = 0.d0
    if (cnt > 0) vmax = maxval(val(1:cnt))
#ifdef MPI
    call MPI_ALLREDUCE(MPI_IN_PLACE, wtot, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE, vmax, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, mpierr)
#endif
    if (wtot > 0.d0 .and. vmax > 0.d0) then
      lo = 0.d0
      hi = vmax
      do it = 1, 100            ! weighted median by bisection
        thr = 0.5d0 * (lo + hi)
        wbelow = sum(wgt(1:cnt), mask=(val(1:cnt) <= thr))
#ifdef MPI
        call MPI_ALLREDUCE(MPI_IN_PLACE, wbelow, 1, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpierr)
#endif
        ! k weights often put exactly half of the weight below a value; the
        ! relative margin makes that tie independent of the summation order
        ! (serial vs MPI): the lower of the two middle values is taken
        if (wbelow < 0.5d0 * wtot * (1.d0 - 1d-10)) then
          lo = thr
        else
          hi = thr
        endif
        if (hi - lo <= 1d-12 * vmax) exit
      enddo
      sct%doseta = hi
      write(sct%doseta_origin, '(A,F8.4,A)') 'median |v.dk| of the states within ', win, ' eV of mu0'
    endif
    deallocate(val, wgt)
  endif

  if (sct%doseta <= 0.d0) then
    allocate(bmin(edisp%nband_max), bmax(edisp%nband_max))
    bmin = huge(1.d0)
    bmax = -huge(1.d0)
    do is = 1, edisp%ispin
      do ik = ikstr, ikend
        do iband = 1, edisp%nband_max
          bmin(iband) = min(bmin(iband), bare_energy(edisp, iband, ik, is))
          bmax(iband) = max(bmax(iband), bare_energy(edisp, iband, ik, is))
        enddo
      enddo
    enddo
#ifdef MPI
    call MPI_ALLREDUCE(MPI_IN_PLACE, bmin, edisp%nband_max, MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, mpierr)
    call MPI_ALLREDUCE(MPI_IN_PLACE, bmax, edisp%nband_max, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, mpierr)
#endif
    if (kmesh%uniformgrid) then
      nfull = real(kmesh%nkx, 8) * real(kmesh%nky, 8) * real(kmesh%nkz, 8)
    else
      nfull = real(kmesh%nkp, 8)
    endif
    ndir = nfull**(1.d0 / real(max(kmesh%ndim, 1), 8))
    sct%doseta = sum(bmax - bmin) / real(edisp%nband_max, 8) / ndir
    sct%doseta_origin = 'mean band width / k-points per direction (no velocities or regular grid)'
    deallocate(bmin, bmax)
  endif

  if (sct%doseta <= 0.d0) then
    call stop_with_message(stderr, 'ScatteringDOS: no default broadening (flat bands); give ScatteringDOSBroadening')
  endif
end subroutine default_broadening

! formulas of the scattering rate in use (no numbers except the broadening)
subroutine scatterm_print(algo, edisp, sct)
  implicit none
  type(algorithm)  :: algo
  type(energydisp) :: edisp
  type(scattering) :: sct
  character(len=160) :: terms

  if (myid /= master) return
  write(stdout,*)
  write(stdout,*) '  scattering rate:'
  if (algo%lScatteringFile) then
    if (edisp%lBandShift) then
      write(stdout,*) '    band energy    e_nk(T) = e_nk + s_nk(T)   (band shift from file)'
    endif
    if (allocated(sct%gamcoeff)) then
      write(stdout,*) '    Gamma0_nk(T) = Gamma_file(nk,T) + Gamma_offset + sum_i c_i T^i'
    else
      write(stdout,*) '    Gamma0_nk(T) = Gamma_file(nk,T) + Gamma_offset'
    endif
    if (allocated(sct%zqpcoeff)) then
      write(stdout,*) '    1/Z_nk(T)    = 1/Z_file(nk,T) + 1/Z_config(T) - 1,   Z_config(T) = sum_i z_i T^i'
    else
      write(stdout,*) '    Z_nk(T)      = Z_file(nk,T)'
    endif
  else if (algo%lScatteringText) then
    write(stdout,*) '    Gamma0(T)    = Gamma_text(T) + Gamma_offset'
    write(stdout,*) '    Z(T)         = Z_text(T)'
  else if (algo%lMUMODE) then
    write(stdout,*) '    Gamma0       = Gamma (ScatteringRate)'
    write(stdout,*) '    Z            = QuasiParticleWeight'
  else
    write(stdout,*) '    Gamma0(T)    = sum_i c_i T^i'
    write(stdout,*) '    Z(T)         = sum_i z_i T^i'
  endif

  terms = 'Gamma0'
  if (sct%enescaling)   terms = trim(terms) // ' + sum_j e_j |w_nk|^j'
  if (sct%lfermiliquid) terms = trim(terms) // ' + A (w_nk^2 + (pi kB T)^2)'
  if (sct%ldos)         terms = trim(terms) // ' + g(T) D(w_nk)'
  write(stdout,*) '    Gamma_nk     = Z_nk * [ ' // trim(terms) // ' ]'
  if (.not. scatterm_active(sct)) return

  if (sct%lphysical) then
    write(stdout,*) '    w_nk         = Z_nk (e_nk - mu)                       [EnergyReference = physical]'
  else
    write(stdout,*) '    w_nk         = e_nk - mu0,  mu0: charge-neutral mu of the bands   [EnergyReference = bare]'
  endif
  if (sct%ldos) then
    write(stdout,*) '    g(T)         = sum_i g_i T^i'
    if (sct%lphysical) then
      write(stdout,*) '    D(w)         = c sum_kn w_k Z_kn K(w - w_kn)'
    else
      write(stdout,*) '    D(w)         = c sum_kn w_k K(w - w_kn)'
    endif
    write(stdout,*) '                   c = 1/2 (one spin channel) or 1 (per channel, spin-polarised): states/eV/cell/spin'
    if (sct%doskernel == 1) then
      write(stdout,*) '    K            = Lorentzian, half width eta, truncated at 100 eta'
    else
      write(stdout,*) '    K            = Gaussian, standard deviation eta, truncated at 6 eta'
    endif
    if (sct%ldoseta_default) then
      write(stdout,'(A,ES12.4,A)') '     eta          = ', sct%doseta, ' eV  (default: '//trim(sct%doseta_origin)//')'
    else
      write(stdout,'(A,ES12.4,A)') '     eta          = ', sct%doseta, ' eV  (ScatteringDOSBroadening)'
    endif
  endif
  if (sct%lmudependent .and. algo%lTMODE .and. algo%muSearch .and. .not. algo%muFermi) then
    write(stdout,*) '    mu and Gamma are determined self-consistently (digamma occupation depends on Gamma)'
  endif
end subroutine scatterm_print

! DOS grid to the output file: '.scattering/dos/...' (bare, once) or
! '.scattering/dos/step/NNNNNN/...' (physical); energies relative to mu0 / mu
subroutine scatterm_write_dos(algo, sct, istep)
  implicit none
  type(algorithm)     :: algo
  type(scattering)    :: sct
  integer, intent(in) :: istep
  integer(hid_t)      :: ifile
  character(len=64)   :: grp
  real(8), allocatable :: egrid(:)
  integer :: i

  if (myid /= master .or. .not. allocated(sct%dos_grid)) return
  if (istep > 0) then
    write(grp, '(A,I6.6,A)') '.scattering/dos/step/', istep, '/'
  else
    grp = '.scattering/dos/'
  endif
  allocate(egrid(sct%dos_n))
  do i = 1, sct%dos_n
    egrid(i) = sct%dos_emin + real(i-1, 8) * sct%dos_de
  enddo
  call hdf5_open_file(algo%output_file, ifile)
  call hdf5_write_data(ifile, trim(grp)//'energy', egrid)
  call hdf5_write_data(ifile, trim(grp)//'dos', sct%dos_grid)
  call hdf5_close_file(ifile)
  deallocate(egrid)
end subroutine scatterm_write_dos

! debug output (Debug: WriteScattering): Gamma and Z of every state at every
! step, '.scattering/step/NNNNNN/gamma' and '/zqp', shape (nband, ispin, nkp)
subroutine scatterm_write_gamma(algo, edisp, sct, kmesh, istep)
  implicit none
  type(algorithm)     :: algo
  type(energydisp)    :: edisp
  type(scattering)    :: sct
  type(kpointmesh)    :: kmesh
  integer, intent(in) :: istep
  integer(hid_t)      :: ifile
  character(len=64)   :: grp
  real(8), allocatable :: gloc(:,:,:), zloc(:,:,:), gall(:,:,:), zall(:,:,:)
  integer :: is, nb

  nb = edisp%nband_max
  allocate(gloc(nb, edisp%ispin, ikstr:ikend), zloc(nb, edisp%ispin, ikstr:ikend))
  do is = 1, edisp%ispin
    gloc(:, is, :) = sct%gam(:, :, is)
    zloc(:, is, :) = sct%zqp(:, :, is)
  enddo
  if (myid == master) then
    allocate(gall(nb, edisp%ispin, kmesh%nkp), zall(nb, edisp%ispin, kmesh%nkp))
  else
    allocate(gall(1,1,1), zall(1,1,1))
  endif
#ifdef MPI
  call MPI_gatherv(gloc, (ikend-ikstr+1)*nb*edisp%ispin, MPI_DOUBLE_PRECISION, gall, rcounts*nb*edisp%ispin, &
                   displs*nb*edisp%ispin, MPI_DOUBLE_PRECISION, master, MPI_COMM_WORLD, mpierr)
  call MPI_gatherv(zloc, (ikend-ikstr+1)*nb*edisp%ispin, MPI_DOUBLE_PRECISION, zall, rcounts*nb*edisp%ispin, &
                   displs*nb*edisp%ispin, MPI_DOUBLE_PRECISION, master, MPI_COMM_WORLD, mpierr)
#else
  gall = gloc
  zall = zloc
#endif
  if (myid == master) then
    write(grp, '(A,I6.6,A)') '.scattering/step/', istep, '/'
    call hdf5_open_file(algo%output_file, ifile)
    call hdf5_write_data(ifile, trim(grp)//'gamma', gall)
    call hdf5_write_data(ifile, trim(grp)//'zqp', zall)
    call hdf5_close_file(ifile)
  endif
  deallocate(gloc, zloc, gall, zall)
end subroutine scatterm_write_gamma

end module Mscatterm
