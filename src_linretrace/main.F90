program main
  use Mparams
  use Mauxiliary
  use Mroot
  use Mtypes
  use Mmpi_org
  use Mconfig
  use Minput
  use Moutput
  use Mresponse
  use Mscatterm
  use hdf5_wrapper
  use hdf5
  implicit none

  type(algorithm)   :: algo    ! contains run flags and file names
  type(kpointmesh)  :: kmesh   ! contains k-point mesh specifiers and logical switches on how to get the mesh from
  type(energydisp)  :: edisp   ! contains the band dispersion energy and the optical matrix elements
  type(dosgrid)     :: dos     ! DOS, integrated DOS, Fermi level
  type(scattering)  :: sct     ! scattering rates and quasi particle weights
  type(temperature) :: temp    ! temperature quantities
  type(potential)   :: pot     ! chemical potential quantities
  type(runinfo)     :: info    ! runtime information for the calculation routines, temps, betas, etc.
  type(impurity)    :: imp     ! impurity information

  ! response data double precision
  type(response_dp) :: resp_intra
  type(response_dp) :: resp_intra_Boltzmann
  type(response_dp) :: resp_inter
  type(response_dp) :: resp_inter_Boltzmann

  ! response data quad precision
  type(response_qp) :: qresp_intra
  type(response_qp) :: qresp_intra_Boltzmann
  type(response_qp) :: qresp_inter
  type(response_qp) :: qresp_inter_Boltzmann

  ! HDF5 file identifier
  integer(hid_t)    :: ifile_scatter_hdf5
  integer(hid_t)    :: ifile_energy
  integer(hid_t)    :: ifile_output


  integer :: is, ig, iT, ik, iimp, imu, icore
  integer :: niitact
  integer :: nkred
  integer :: iStart, iEnd, iStep
  real(8) :: ndevact
  real(16):: ndevactQ
  real(16):: ndevQ1, ndevQ2
  real(16):: wtestQ, wsumQ
  logical :: lexactweights
  logical :: lmuloop
  integer :: imuloop
  real(8) :: muprev, maxadd
  real(8), parameter :: mutol_scatterm = 1d-10   ! [eV] self-consistency of mu and Gamma
  integer, parameter :: nmuloop_scatterm = 50

  character(len=128) :: string
  real(8) :: tstart, tfinish, timings(6)
  real(8) :: time
  real(8), allocatable :: gap_file(:)
  logical :: gapped_file
  logical :: inter_magnetic

  ! quantities saved on the Temperature grid
  ! and derived quantities
  real(8), allocatable :: total_energy(:)          ! total energy
  real(8), allocatable :: carrier_concentration(:) ! carrier concentration = difference to nominal filling in cm-3
  real(8), allocatable :: activated_electrons(:)   ! thermally activated electrons (in gapped system: electrons in all conduction bands)
  real(8), allocatable :: activated_holes(:)       ! thermally activated holes (in gapped systems: holes in all valence bands)
  real(8), allocatable :: doping_contribution(:)   ! doping contribution to the filling
  real(8), allocatable :: impurity_contribution(:) ! impurity contribution to the filling
                                                   ! in normal system: charge - ( occupation - donor_imp + acceptor_imp - doping ) = 0
                                                   ! in gapped system: activated_electrons - activated_holes - donor_imp + acceptor_imp - doping = 0

  complex(8), allocatable  :: PolyGamma(:,:,:,:)
  complex(16), allocatable :: PolyGammaQ(:,:,:,:)


  ! work arrays
  real(8), allocatable    :: darr1(:)
  real(8), allocatable    :: darr2(:,:)
  real(8), allocatable    :: darr3(:,:,:)
  real(8), allocatable    :: darr4(:,:,:,:)

  complex(8), allocatable :: zarr1(:)
  complex(8), allocatable :: zarr2(:,:)
  complex(8), allocatable :: zarr3(:,:,:)
  complex(8), allocatable :: zarr4(:,:,:,:)

  call mpi_initialize()
  if (myid.eq.master) call main_greeting(stdout)

  call read_config(algo, edisp, sct, temp, pot, imp)
  call check_files(algo)

  timings = 0.d0        ! reset timings
  call cpu_time(tstart) ! start timer

  call hdf5_init()

  ! preprocess energy file, get the scalars and see which datasets are available
  call read_preproc_energy(algo, kmesh, edisp, sct, pot, imp)
  ! if the magnetic mode is activated and we have the full elements available we calculate the inter-band contribution
  inter_magnetic = (algo%lBfield .and. edisp%lBFullMoments)

  ! quick checks if run-options are in agreement with provided data
  if (algo%lBfield .and. .not. edisp%lBIntraMoments) then
    call stop_with_message(stderr, 'Bfield optical elements required for Bfield quantities')
  endif

  if (algo%lIntrabandQuantities .and. .not. edisp%lIntraMoments) then
    call stop_with_message(stderr, 'Intraband optical elements required for Intraband quantities')
  endif

  ! interband contributions do not exist in a single-band system:
  ! silently deactivate the interband option instead of demanding full
  ! optical elements (lconfig may set interband=yes generically)
  if (algo%lInterbandQuantities .and. edisp%nband_max == 1) then
    algo%lInterbandQuantities = .false.
  endif

  if (algo%lInterbandQuantities .and. .not. edisp%lFullMoments) then
    if (algo%lInterbandExplicit) then
      call stop_with_message(stderr, 'Full optical elements required for Interband quantities')
    else
      ! Interband is on by default; an energy file carrying only the band-diagonal
      ! moments cannot supply it.  Deactivate rather than abort, but say so --
      ! silently dropping interband is how the old .false. default went unnoticed.
      algo%lInterbandQuantities = .false.
      call log_master(stdout, 'Warning: energy file has no full optical elements;')
      call log_master(stdout, '         interband response deactivated (intraband only).')
      call log_master(stdout, '         Regenerate the energy file without --intraonly to enable it.')
    endif
  endif

  if (.not. algo%lIntrabandQuantities .and. .not. algo%lInterbandQuantities) then
    ! I will keep this running here
    ! One may just want to look at the chemical potential // total energy
    call log_master(stdout, 'WARNING: Neither Intra nor Interband responses will be calculated')
  endif

  ! distribute k-grid
  call mpi_genkstep(kmesh%nkp)

#ifdef MPI
  if (algo%ldebug .and. (index(algo%dbgstr,"Mpi") .ne. 0)) then
     write(stdout,*) "MPI: myid: ", myid, "ikstr: ", ikstr, "ikend: ", ikend
     call mpi_barrier(mpi_comm_world, mpierr)
  endif
#endif

  ! define kpoint weights on the MPI range
  allocate(kmesh%weightQ(ikstr:ikend))
  allocate(kmesh%weight(ikstr:ikend))
  ! The chemical potential is fixed by a quad-precision charge count over all
  ! states. Any offset of sum(weightQ) from weightsum enters that count as a
  ! spurious charge. Double-precision file weights carry such an offset
  ! (~1e-15 electrons for 10^3 points), larger than the root-finding tolerance:
  ! in a gap at low temperature mu then settles where thermal carriers cancel
  ! the offset instead of at charge neutrality. Hence:
  !  (a) regular grid, reducible or irreducible: exact rational weights
  !      multiplicity * weightsum / (nkx*nky*nkz), provided they agree with the
  !      file weights (relative 1e-12). The reconstruction is only DEFINED for a
  !      regular grid (uniformgrid, set in read_preproc_energy): a refined mesh
  !      carries nkx=nky=nkz=1 and would get weightQ = weightsum everywhere.
  !  (b) otherwise (refined / custom mesh): file weights rescaled in quad
  !      precision such that they sum to weightsum exactly.
  lexactweights = kmesh%uniformgrid
  if (lexactweights) then
     nkred = kmesh%nkx*kmesh%nky*kmesh%nkz
     do ik=1,kmesh%nkp
        wtestQ = kmesh%multiplicity(ik) * kmesh%weightsum / real(nkred,16)
        if (abs(wtestQ - real(kmesh%inputweight(ik),16)) > 1q-12 * wtestQ) then
           lexactweights = .false.
           exit
        endif
     enddo
     if (.not. lexactweights) then
        call log_master(stdout, 'Warning: .kmesh/weights differ from multiplicity * weightsum / (nkx*nky*nkz);')
        call log_master(stdout, '         using the file weights, rescaled to sum to weightsum.')
     endif
  endif
  if (lexactweights) then
     do ik=ikstr,ikend
        ! these integer statements here ARE NECESSARY TO PRODUCE THE REQUIRED ACCURACY
        kmesh%weightQ(ik) = kmesh%multiplicity(ik) * kmesh%weightsum / real(nkred,16)
        kmesh%weight(ik)  = real(kmesh%weightQ(ik), 8)
     enddo
  else
     nkred = kmesh%nkp ! required for the adaptive (non-uniform!) mesh
     ! global sum over all k-points: identical on every rank, no MPI reduction needed
     wsumQ = 0.q0
     do ik=1,kmesh%nkp
        wsumQ = wsumQ + real(kmesh%inputweight(ik),16)
     enddo
     do ik=ikstr,ikend
        kmesh%weightQ(ik) = real(kmesh%inputweight(ik),16) * (real(kmesh%weightsum,16) / wsumQ)
        kmesh%weight(ik)  = real(kmesh%weightQ(ik), 8)
     enddo
  endif

  ! read the energies and diagonal optical elements
  if (algo%ldebug .and. (index(algo%dbgstr,"SaveRAM") .ne. 0)) then
    do icore = 0, nproc-1
      if (myid.eq.icore) then
        call read_energy(algo,edisp)
      endif
#ifdef MPI
      call mpi_barrier(mpi_comm_world, mpierr)
#endif
    enddo
  else
    call read_energy(algo,edisp)
  endif

  ! save this values to print the old vs new information in the output summary
  allocate(gap_file(edisp%ispin))
  gap_file = edisp%gap
  gapped_file = edisp%gapped_complete

  ! apply scissors here
  ! this has to be saved in the band_file variable
  ! since it is reused if we apply possible band_shifts
  if (algo%lScissors) then
    do is=1,edisp%ispin
      edisp%band_file(edisp%conductionBand(is):, :, is) = &
      edisp%band_file(edisp%conductionBand(is):, :, is) + edisp%scissors(is)
    enddo
  endif
  edisp%band = edisp%band_file

  if (algo%lRedoMudft) then
    ! redo the DFT mu calculation -  if we apply a scissor operator or change the electron occupation
    ! redefine mu and adjust flags / gap sizes etc
    call find_mu_DFT(edisp,kmesh,pot)
  else
    ! use the value from the energy file
    pot%mu_dft = pot%mu_dft_file
  endif

  if (algo%muFermi .and. edisp%gapped_complete) then
    algo%rootMethod = 3
  else
    algo%rootMethod = 2
  endif

  ! debug strings to overwrite the standard behavior
  if (algo%ldebug) then
    if (index(algo%dbgstr,"Bisection") .ne. 0) then
      algo%rootMethod = 3
    else if (index(algo%dbgstr,"Ridders") .ne. 0) then
      algo%rootMethod = 2
    else if (index(algo%dbgstr,"Secant") .ne. 0) then
      algo%rootMethod = 0
    endif
  endif

  if (algo%lImpurities) then
    ! now that we have all the information we can adjust the energies of the impurity levels
    do iimp = 1, imp%nimp
      select case (imp%inputtype(iimp))
        ! case 1 -> already absolute
        case (2) ! relative upwards shift from top of valence band
          imp%Energy(iimp) = imp%Energy(iimp) + edisp%ene_valenceBand(imp%inputspin(iimp))
        case (3) ! relative downwards shift from bottom of conduction band
          imp%Energy(iimp) = -imp%Energy(iimp) + edisp%ene_conductionBand(imp%inputspin(iimp))
        case (4) ! percentage gap shift from top of valence band
          imp%Energy(iimp) = edisp%ene_valenceBand(imp%inputspin(iimp)) &
                           + edisp%gap(imp%inputspin(iimp)) * imp%Energy(iimp)
      end select
    enddo
  endif

  if (algo%lTMODE) then
    ! construct temperature grid
    if (algo%lScatteringFile) then
      ! at this point we just extract the temperature ranges
      ! and check wether bandshifts exist
      call read_preproc_scattering_hdf5(algo, kmesh, edisp, sct, pot, temp)
    else if (algo%lScatteringText) then
      call read_preproc_scattering_text(algo, kmesh, edisp, sct, pot, temp)
    else
      if (algo%steps .gt. 1) then
         if (temp%tlogarithmic) then
            if (temp%Tmin.gt.0) then
               temp%dT = (temp%Tmax/temp%Tmin) ** (1.d0 / dble(algo%steps-1)) ! logarithmic step
            else
               ! If the desired T-mesh is logarithmic but Tmin=0, then keep T=0 included but start log-mesh at T=0.1K.
               temp%dT = (temp%Tmax/1.d-1) ** (1.d0 / dble(algo%steps-2)) ! logarithmic step, excluding T=0
            endif
        else
          temp%dT = (temp%Tmax-temp%Tmin)/dble(algo%steps-1) ! linear step
        endif
      else
        temp%dT = 0 ! 0/0 ...
      endif
      allocate(temp%TT(algo%steps))
      allocate(temp%BB(algo%steps))
      allocate(sct%gam(edisp%nband_max, ikstr:ikend, edisp%ispin))
      allocate(sct%zqp(edisp%nband_max, ikstr:ikend, edisp%ispin))

      ! define Temperature grid
      if (temp%tlogarithmic) then
         if (temp%Tmin.gt.0) then
            do iT=1,algo%steps
               temp%TT(iT)=temp%Tmin * temp%dT**(real(iT-1,8))
            enddo
         else
            temp%TT(1)=0.d0
            do iT=2,algo%steps
               temp%TT(iT)=1.d-1 * temp%dT**(real(iT-2,8))
            enddo
         endif
      else
        do iT=1,algo%steps
           temp%TT(iT)=real(iT-1,8)*temp%dT+temp%Tmin
        enddo
      endif
      temp%BB = 1.d0/(temp%TT * kB)
    endif

    allocate(total_energy(algo%steps))
    allocate(carrier_concentration(algo%steps))
    allocate(activated_electrons(algo%steps))
    allocate(activated_holes(algo%steps))
    allocate(doping_contribution(algo%steps))
    allocate(impurity_contribution(algo%steps))
    total_energy          = 0.d0
    carrier_concentration = 0.d0
    activated_electrons   = 0.d0
    activated_holes       = 0.d0
    doping_contribution   = 0.d0
    impurity_contribution = 0.d0
    if (.not. allocated(pot%MM))  allocate(pot%MM(algo%steps))
    if (.not. allocated(pot%QMM)) allocate(pot%QMM(algo%steps))
    allocate(pot%occ(algo%steps))
    pot%occ = 0.d0

    if (algo%muSearch) then
      pot%MM  = pot%mu_dft ! initialize MM array with DFT mu (energy file)
      pot%QMM = pot%mu_dft
    else
      if (algo%lOldmuHdf5) then
        call read_muT_hdf5(algo, temp, pot%MM) ! this is saved in double
        pot%QMM = pot%MM
      else if (algo%lOldmuText) then
        call read_muT_text(algo, temp, pot%MM)   ! this usually comes from lprint -> double
        pot%QMM = pot%MM
      else if (algo%lMuFromScatteringFile) then
        ! pot%MM / pot%QMM already hold .quantities/muAxis (read_preproc_scattering_hdf5)
        continue
      else
        pot%MM  = pot%mu_config ! use fixed config mu for all points (config file)
        pot%QMM = pot%mu_config
      endif
    endif

  endif

  if (algo%lMUMODE) then
    if (algo%lScatteringFile) then
      call read_preproc_scattering_hdf5(algo, kmesh, edisp, sct, pot, temp)
    else
      ! construct mu grid
      allocate(temp%TT(algo%steps))
      allocate(temp%BB(algo%steps))
      allocate(sct%gam(edisp%nband_max, ikstr:ikend, edisp%ispin))
      allocate(sct%zqp(edisp%nband_max, ikstr:ikend, edisp%ispin))
      allocate(pot%MM(algo%steps))
      allocate(pot%QMM(algo%steps))
      temp%TT = temp%temp_config
      temp%BB = 1.d0/(temp%temp_config * kB)

      ! shift
      if (.not. pot%mabsolute) then
        pot%MuMin = pot%MuMin + pot%mu_dft
        pot%MuMax = pot%MuMax + pot%mu_dft
      endif
      ! define Chemical potential grid
      if (algo%steps .gt. 1) then
        if (pot%mlogarithmic) then
          pot%dMu= (pot%Mumax/pot%Mumin) ** (1.q0 / real((algo%steps -1),16))
        else
          pot%dMu= (pot%Mumax-pot%Mumin)/real((algo%steps-1),16)
        endif
      else
        pot%dMu = 0.q0
      endif

      if (pot%mlogarithmic) then
        do imu=1,algo%steps
           pot%QMM(imu)=pot%Mumin * pot%dMu**(real(imu-1,16))
        enddo
      else
        do imu=1,algo%steps
           pot%QMM(imu)=real(imu-1,16)*pot%dMu+pot%MuMin
        enddo
      endif
      pot%MM = real(pot%QMM,8)
    endif


    allocate(total_energy(algo%steps))
    allocate(activated_electrons(algo%steps))
    allocate(activated_holes(algo%steps))
    allocate(carrier_concentration(algo%steps))
    allocate(doping_contribution(algo%steps))
    allocate(impurity_contribution(algo%steps))
    allocate(pot%occ(algo%steps))
    total_energy          = 0.d0
    carrier_concentration = 0.d0
    activated_electrons   = 0.d0
    activated_holes       = 0.d0
    doping_contribution   = 0.d0
    impurity_contribution = 0.d0
    pot%occ               = 0.d0
  endif

  if (algo%ldoping) then
    doping_contribution = edisp%doping
  endif

  ! additive energy-dependent scattering terms: reference mu, default
  ! broadening, static (bare) density of states
  if (scatterm_active(sct)) then
    call scatterm_setup(edisp, sct, kmesh, pot, temp)
  endif

  if (.not. edisp%lBandShift) then
    deallocate(edisp%band_file)
  endif


  ! for the responses we need psi_1, psi_2 and psi_3
  if (algo%lIntrabandQuantities .or. algo%lInterbandQuantities) then
    if (algo%lQuad) then
      allocate(PolyGammaQ(3, edisp%nbopt_min:edisp%nbopt_max, ikstr:ikend, edisp%ispin))
    else
      allocate(PolyGamma(3, edisp%nbopt_min:edisp%nbopt_max, ikstr:ikend, edisp%ispin))
    endif
  endif

  ! allocate the arrays once outside of the main (temperature) loop
  if (algo%lQuad) then
    if (algo%lIntrabandQuantities) then
      call allocate_response(algo, edisp, temp, qresp_intra)
      if (algo%lBoltzmann) then
        call allocate_response(algo, edisp, temp, qresp_intra_Boltzmann)
      endif
    endif
    if (algo%lInterbandquantities) then
      call allocate_response(algo, edisp, temp, qresp_inter)
      if (algo%lBoltzmann) then
        call allocate_response(algo, edisp, temp, qresp_inter_Boltzmann)
      endif
    endif
  else
    if (algo%lIntrabandQuantities) then
      call allocate_response(algo, edisp, temp, resp_intra)
      if (algo%lBoltzmann) then
        call allocate_response(algo, edisp, temp, resp_intra_Boltzmann)
      endif
    endif
    if (algo%lInterbandquantities) then
      call allocate_response(algo, edisp, temp, resp_inter)
      if (algo%lBoltzmann) then
        call allocate_response(algo, edisp, temp, resp_inter_Boltzmann)
      endif
    endif
  endif

  ! this is kept open during the run, since we access it for each step once
  if (algo%lScatteringFile) then
    call hdf5_open_file(algo%input_scattering_hdf5, ifile_scatter_hdf5, rdonly=.true.)
  endif

  ! load the optical elements for each processes k-range
  if (algo%lInterbandQuantities) then
    call hdf5_open_file(algo%input_energies, ifile_energy, rdonly=.true.)
    allocate(edisp%Mopt(edisp%iOptical,edisp%nbopt_min:edisp%nbopt_max, &
                                       edisp%nbopt_min:edisp%nbopt_max, edisp%ispin, ikstr:ikend))
    allocate(edisp%Moptk(edisp%iOptical,edisp%nbopt_min:edisp%nbopt_max, &
                                       edisp%nbopt_min:edisp%nbopt_max, edisp%ispin))
    do ik = ikstr,ikend
      info%ik = ik ! save into the runinformation datatype
      call read_full_optical_elements(ifile_energy, edisp, info)  ! load them into edisp%Moptk
      edisp%Mopt(:,:,:,:,ik) = edisp%Moptk
    enddo
    deallocate(edisp%Moptk)
    call hdf5_close_file(ifile_energy)
  endif

  ! load the magnetic full elements for each processes k-range
  if (algo%lInterBandQuantities .and. algo%lBfield .and. edisp%lBFullMoments) then
    call hdf5_open_file(algo%input_energies, ifile_energy, rdonly=.true.)
    allocate(edisp%MBopt(3,3,3,edisp%nbopt_min:edisp%nbopt_max, &
                               edisp%nbopt_min:edisp%nbopt_max, edisp%ispin, ikstr:ikend))
    allocate(edisp%MBoptk(3,3,3,edisp%nbopt_min:edisp%nbopt_max, &
                                edisp%nbopt_min:edisp%nbopt_max, edisp%ispin))
    do ik = ikstr,ikend
      info%ik = ik ! save into the runinformation datatype
      call read_full_magnetic_elements(ifile_energy, edisp, info)  ! load them into edisp%Moptk
      edisp%MBopt(:,:,:,:,:,:,ik) = edisp%MBoptk
    enddo
    deallocate(edisp%MBoptk)
    call hdf5_close_file(ifile_energy)
  endif


  if (myid .eq. master) then
    write(stdout,*) 'ENERGY INPUT'
    write(stdout,*) '  energy-file:      ', trim(algo%input_energies)
    write(stdout,*) '  mu (file):        ', pot%mu_dft_file
    write(stdout,*) '  electrons (file): ', edisp%nelect_file
    write(stdout,*) '  gapped (file):              ', gapped_file
    if (gapped_file) then
    write(stdout,*) '  gap (file):       ', gap_file
    endif
    write(stdout,*) '  dimensions:       ', kmesh%ndim
    write(stdout,*) '  k-Points:         ', kmesh%nkp
    write(stdout,*) '  bands:            ', edisp%nband_max
    write(stdout,*) '  spins:            ', edisp%ispin
    if (algo%lRedoMudft .or. algo%ldoping) then
      write(stdout,*)
      write(stdout,*) 'ENERGY ADJUSTMENTS'
      if (algo%ldoping) then
      write(stdout,*) '  doping:            ', edisp%doping
      endif
      if (edisp%nelect_config > 0.d0) then
      write(stdout,*) '  new electrons:     ', edisp%nelect
      endif
      if (edisp%gapped_complete .and. (nint(edisp%nelect) /= edisp%nelect)) then
      write(stdout,*)
      write(stdout,*) '  WARNING: Detected gapped system without integer filling. Correct input?'
      write(stdout,*)
      endif
      if(edisp%gapped_complete .neqv. gapped_file) then
      write(stdout,*)
      write(stdout,*) '  WARNING - gapped :',  gapped_file, ' -> ', edisp%gapped_complete
      write(stdout,*)
      endif
      if (algo%lscissors) then
      write(stdout,*) '  new gap:           ', edisp%gap
      endif
      if (algo%lRedoMudft) then
      write(stdout,*) '  new mu:            ', pot%mu_dft
      endif
    endif
    if (algo%lTMODE) then
      write(stdout,*)
      write(stdout,*) 'CHEMICAL POTENTIAL'
      if (algo%muSearch) then
        if (algo%muFermi) then
          write(stdout,*) '  via: Fermi function'
        else
          write(stdout,*) '  via: Digamma function'
        endif
      else
        if (algo%lOldmuHdf5) then
          write(stdout,*) '  from hdf5 file: ', trim(adjustl(algo%input_mu_hdf5))
        else if (algo%lOldmuText) then
          write(stdout,*) '  from text file: ', trim(adjustl(algo%input_mu_text))
        else if (algo%lMuFromScatteringFile) then
          write(stdout,*) '  from scattering file: ', trim(adjustl(algo%input_scattering_hdf5))
        else
          write(stdout,*) '  constant: ', pot%MM(1)
        endif
      endif
    endif
    if (algo%lImpurities) then
      write(stdout,*) '  impurity levels: ', imp%nimp
      write(stdout,*) '    _________________________________________________________________'
      write(stdout,*) '    imp  dopant      density      energy [eV]  degeneracy  width [eV]'
      do iimp = 1,imp%nimp
        if (nint(imp%Dopant(iimp)) == 1) then
          string = 'donor'
        else
          string = 'acceptor'
        endif
        write(stdout,'(5X,I1,4X,A8,E14.4,E13.4,I4,7X,E14.4)') &
            iimp, string, imp%Density(iimp), &
            imp%Energy(iimp), nint(imp%Degeneracy(iimp)), imp%Bandwidth(iimp)
      enddo
    endif
    write(stdout,*)
    write(stdout,*) 'SCATTERING'
    if (algo%lScatteringFile) then
      write(stdout,*) '  HDF5 scattering-file: ', trim(algo%input_scattering_hdf5)
      write(stdout,*) '  additional impurity offset: ', sct%gamimp
    else if (algo%lScatteringText) then
      write(stdout,*) '  TEXT scattering-file: ', trim(algo%input_scattering_text)
      write(stdout,*) '  additional impurity offset: ', sct%gamimp
    else
      if (edisp%ispin == 1) then
        write(stdout,*) '  scattering coefficients: ', sct%gamcoeff(:,1)
        write(stdout,*) '  quasi particle weight coefficients: ', sct%zqpcoeff(:,1)
      else
        write(stdout,*) '  UP scattering coefficients: ', sct%gamcoeff(:,1)
        write(stdout,*) '  DN scattering coefficients: ', sct%gamcoeff(:,2)
        write(stdout,*) '  UP quasi particle weight coefficients: ', sct%zqpcoeff(:,1)
        write(stdout,*) '  DN quasi particle weight coefficients: ', sct%zqpcoeff(:,2)
      endif
      if (sct%enescaling) then
        if (edisp%ispin == 1) then
          write(stdout,*) '  energy (scattering) coefficients: ', sct%enecoeff(:,1)
        else
          write(stdout,*) '  UP energy (scattering) coefficients: ', sct%enecoeff(:,1)
          write(stdout,*) '  DN energy (scattering) coefficients: ', sct%enecoeff(:,2)
        endif
      endif
    endif
    call scatterm_print(algo, edisp, sct)
    write(stdout,*)
    write(stdout,*) 'OUTPUT'
    write(stdout,*) '  output-file: ', trim(algo%output_file)
    select case (algo%fulloutput)
      case (0)
        write(stdout,*) '  full output: false'
      case (1)
        write(stdout,*) '  full output: full dependence'
      case (2)
        write(stdout,*) '  full output: momentum summation'
      case (3)
        write(stdout,*) '  full output: band summation'
    end select
    write(stdout,*)
    if (algo%lTMODE) then
    write(stdout,*) 'TEMPERATURE MODE'
    write(stdout,*) '  Temperature range:'
    write(stdout,*) '  Tmin: ', temp%Tmin
    write(stdout,*) '  Tmax: ', temp%Tmax
    write(stdout,*) '  Temperature points: ', algo%steps
    else if (algo%lMUMODE) then
    write(stdout,*) 'MU MODE'
    write(stdout,*) '  Temperature: ', temp%TT(1)
    write(stdout,*) '  Chemical Potential range:'
    write(stdout,*) '  Mumin: ', pot%Mumin
    write(stdout,*) '  Mumax: ', pot%Mumax
    write(stdout,*) '  Chemical Potential points:   ', algo%steps
    endif
    write(stdout,*)
    write(stdout,*) 'TRANSPORT RESPONSES'
    write(stdout,*) '  Intraband      : ', algo%lIntrabandQuantities
    write(stdout,*) '  Interband      : ', algo%lInterbandQuantities
    write(stdout,*) '  Boltzmann      : ', algo%lBoltzmann
    write(stdout,*) '  Magnetic field : ', algo%lBfield
    write(stdout,*) '  Quad Precision : ', algo%lQuad
    write(stdout,*)
    if (algo%lDebug) then
      write(stdout,*) 'DEBUG MODE'
      write(stdout,*) '  DEBUG STRING: "', trim(adjustl(algo%dbgstr)),'"'
      write(stdout,*)
    endif
    write(stdout,*) 'Starting calculation...'
    write(stdout,*) '____________________________________________________________________________'
    write(stdout,*) 'Temperature[K], invTemperature[1/eV], chemicalPotential[eV], rootFindingSteps'
  endif

  call cpu_time(tfinish)
  timings(1) = timings(1) + (tfinish - tstart) ! alloc + readin
  tstart = tfinish

  if (algo%lTMODE  .and. .not. (algo%lDebug .and. (index(algo%dbgstr,"LoopReverse") .ne. 0)) .or. &
     (algo%lMUMODE .and. algo%lDebug .and. (index(algo%dbgstr,"LoopReverse") .ne. 0))) then
    iStart = algo%steps
    iEnd   = 1
    algo%step_dir  = -1
  else
    iStart = 1
    iEnd   = algo%steps
    algo%step_dir  = +1
  endif

  if (myid .eq. master) then
    call hdf5_create_file(algo%output_file)
    call output_auxiliary(algo, info, pot, temp, kmesh, edisp, sct, imp)
  endif
  if (sct%ldos .and. .not. sct%lphysical) call scatterm_write_dos(algo, sct, 0)
  deallocate(kmesh%multiplicity)

  ! MAIN LOOP
  do iStep=iStart,iEnd,algo%step_dir
    ! run time information
    info%iStep   = iStep
    info%Temp    = temp%TT(iStep)
    info%TempQ   = real(info%Temp,16)

    ! canonical T=0 flag: consumed by the chemical potential search (Mroot,
    ! via set_occ_kernels below) and the impurity occupation
    info%lT0 = (info%Temp == 0.d0)

    ! If T=0 then give finite value to beta, otherwise code won't run. If T less than 0, revert back to original
    if (info%lT0) then ! T=0 limiting Kubo Kernel functions are independent of beta, Boltzmann kernels will be set to NaN.
       ! CAVEAT 1 (resolved)
       ! The chemical potential search now uses the analytical T->0 limits of the
       ! distribution functions (Heaviside / arctan, see Mfermi and Mroot). The
       ! (fermi|digamma) x (T=0|T>0) kernel choice is resolved ONCE per step via
       ! procedure pointers (set_occ_kernels), outside all momentum/band loops.
       ! The mu search therefore no longer consumes beta at T=0.
       ! The Fermi variants of the auxiliary quantities (calc_total_energy_fermi,
       ! calc_elecholes_fermi) use the T=0 step with the filling of the level at
       ! the Fermi energy (Mfermilevel). The gigantic-but-finite beta below
       ! remains ONLY for their digamma variants, which are smooth at T=0 for
       ! Gamma > 0 (checked: T = 0 agrees with T = 0.1 K and 0.2 K).
       ! CAVEAT 2
       ! Kubo kernels then work for all K's and L's. In lprint sigma, rho, sigmaB, RH work.
       ! But Seebeck and Nernst have a 1/T factor. Physically these quantitites are zero. Indeed, the Onsager coefficients decay with at least T^2.
       ! Numerically, however, this produces S = -1/T * (L12/L11) = -1/0 * (0/finite) = NaN. Therefore, we set Seebeck, Nernst etc to zero in
       ! lprint (postproc/output.py).
      info%beta    = 1.d50
      info%beta2p  = 1.d50

      info%betaQ   = 1.q50
      info%beta2pQ = 1.q50
    else
      info%beta    = 1.d0/(kB*info%Temp)
      info%beta2p  = info%beta/(2.d0*pi)

      info%betaQ   = 1.q0/(kB*info%TempQ)
      info%beta2pQ = info%betaQ/(2.q0*piQ)
    endif

    ! define scattering rates and quasi particle weights
    ! for the current temperature
    if (algo%lScatteringFile) then
      ! read in the scattering data for the current temperature
      ! scattering rates; quasi-particle weights and possible band-shifts
      if (algo%ldebug .and. (index(algo%dbgstr,"SaveRAM") .ne. 0)) then
        do icore = 0, nproc-1
          if (myid.eq.icore) then
            call read_scattering_hdf5(ifile_scatter_hdf5, edisp, kmesh, sct, info)
          endif
#ifdef MPI
          call mpi_barrier(mpi_comm_world, mpierr)
#endif
        enddo
      else
        call read_scattering_hdf5(ifile_scatter_hdf5, edisp, kmesh, sct, info)
      endif
      ! in case we have band shifts we might open or close the DFT gap
      ! for that reason : redo the mudft calculation and set the flags for each step
      ! also change the algorithm if necessary to speed things up / make things more robust
      ! but only when there is no debugstring overwriting it
      if (algo%lTMODE .and. edisp%lBandShift) then
        call find_mu_DFT(edisp,kmesh,pot)
        if (.not. (algo%ldebug .and. ((index(algo%dbgstr,"Bisection") .ne. 0) .or. &
                                      (index(algo%dbgstr,"Ridders") .ne. 0) .or. &
                                      (index(algo%dbgstr,"Secant") .ne. 0)))) then
          if (algo%muFermi .and. edisp%gapped_complete) then
            algo%rootMethod = 3
          else
            algo%rootMethod = 2
          endif
        endif
      endif
    else if (algo%lTMODE .and. algo%lScatteringText) then
      do is=1,edisp%ispin
        sct%gam(:,:,is) = sct%gamtext(iStep,is)
        sct%zqp(:,:,is) = sct%zqptext(iStep,is)
        ! test the scalar input: zqp is distributed over k (ikstr:ikend), so
        ! zqp(1,1,is) lies outside the local range on every rank but the first
        if (sct%zqptext(iStep,is) > 1.d0) then
          call log_master(stdout, 'ERROR: Zqp is bigger than 1 ... truncating to 1')
          sct%zqp(:,:,is) = 1.d0
        endif
      enddo
      sct%gam = sct%zqp * sct%gam
    else ! this is entered for both the MuMode and the TempMode
      sct%gam = 0.d0
      sct%zqp = 0.d0
      do is=1,edisp%ispin
        do ig=1,size(sct%gamcoeff,dim=1)
           sct%gam(:,:,is) = sct%gam(:,:,is) + sct%gamcoeff(ig,is)*(temp%TT(iStep)**(ig-1))
        enddo
        do ig=1,size(sct%zqpcoeff,dim=1)
           sct%zqp(:,:,is) = sct%zqp(:,:,is) + sct%zqpcoeff(ig,is)*(temp%TT(iStep)**(ig-1))
        enddo
        if (sct%zqp(1,ikstr,is) > 1.d0) then ! since its a constant array
          call log_master(stdout, 'WARNING: Zqp is bigger than 1 ... truncating to 1')
          sct%zqp(:,:,is) = 1.d0
        endif
      enddo
      sct%gam = sct%zqp * sct%gam  ! convention we use
    endif

    ! additive energy-dependent terms (Mscatterm), all scattering modes.
    ! Terms referenced to the bare bands do not depend on mu: add them now,
    ! before the chemical potential search. Terms referenced to the
    ! quasi-particle energies need mu: they are added after the search, from
    ! gam_base. With digamma occupation the search uses Gamma, so mu and
    ! Gamma are then iterated to self-consistency.
    if (scatterm_active(sct) .and. .not. sct%lphysical) then
      call scatterm_add(edisp, sct, kmesh, info%Temp, 0.d0)
    endif
    if (sct%lmudependent) then
      if (.not. allocated(sct%gam_base)) allocate(sct%gam_base(edisp%nband_max, ikstr:ikend, edisp%ispin))
      sct%gam_base = sct%gam
    endif
    lmuloop = sct%lmudependent .and. algo%lTMODE .and. algo%muSearch .and. .not. algo%muFermi
    imuloop = 0

    call cpu_time(tfinish)
    timings(1) = timings(1) + (tfinish - tstart) ! alloc + readin
    tstart = tfinish

    ! resolve the occupation kernels (fermi | digamma) x (T=0 | T>0) for this
    ! step -- the choice is made HERE, once, outside all momentum/band loops;
    ! ndeviation_D/Q then simply dispatch through the procedure pointers.
    ! must come after info%lT0 and the scattering quantities are set;
    ! also needed when muSearch is off (ndeviation_Q is evaluated below for
    ! the occupation / carrier-concentration output)
    call set_occ_kernels(algo, info)

    ! root finding (mu)
    niitact = 0
    muloop: do
    if (algo%lTMODE .and. algo%muSearch) then

      ! initialize the new chemical potential
      if (iStep /= iStart .and. imuloop == 0) then
        pot%QMM(iStep) = pot%QMM(iStep-algo%step_dir) ! we initialize it to the value from the previous iteration
      endif

      if (edisp%gapped_complete) then
        call find_mu(pot%QMM(iStep),ndevVQ,ndevactQ,niitact, edisp, sct, kmesh, imp, algo, info)
      else
        call find_mu(pot%QMM(iStep),ndevQ,ndevactQ,niitact, edisp, sct, kmesh, imp, algo, info)
      endif

      if (niitact > niitQ) then
        if (iStep == iStart) then
          call stop_with_message(stderr, 'ERROR: Cannot determine mu')
        else if (algo%step_dir == (-1) .and. iStep <= iStart-2) then
          call log_master(stdout, 'Warning: mu determination aborted, using dMu/dT')
          pot%QMM(iStep) = pot%QMM(iStep+1) + (pot%QMM(iStep+2)-pot%QMM(iStep+1))/(temp%TT(iStep+2)-temp%TT(iStep+1)) * &
                                      (temp%TT(iStep)-temp%TT(iStep+1))
        else
          call log_master(stdout, 'Warning: mu determination aborted, mu from previous step')
          pot%QMM(iStep) = pot%QMM(iStep-algo%step_dir)
        endif
      endif

      pot%MM(iStep) = real(pot%QMM(iStep),8)

      call cpu_time(tfinish)
      timings(3) = timings(3) + (tfinish - tstart) ! mu search time
      tstart = tfinish
    endif

    ! self-consistency of mu and the mu-dependent scattering terms
    ! (digamma occupation only; otherwise a single pass)
    if (.not. lmuloop) exit muloop
    if (imuloop > 0) then
      if (abs(pot%MM(iStep) - muprev) <= mutol_scatterm) exit muloop
    endif
    if (imuloop >= nmuloop_scatterm) then
      write(string,'(A,F12.4,A,ES10.2,A)') 'Warning: T = ', info%Temp, &
        ' K: mu and Gamma not self-consistent, last change ', abs(pot%MM(iStep) - muprev), ' eV'
      call log_master(stdout, string)
      exit muloop
    endif
    imuloop = imuloop + 1
    muprev  = pot%MM(iStep)
    sct%gam = sct%gam_base
    call scatterm_add(edisp, sct, kmesh, info%Temp, muprev, maxadd)
    ! the first search used gam_base: if the terms add nothing, mu stands
    if (imuloop == 1 .and. maxadd == 0.d0) exit muloop
    enddo muloop

    ! mu-dependent terms at the final chemical potential (also for fixed mu
    ! and MuMode, where mu is known in advance)
    if (sct%lmudependent) then
      sct%gam = sct%gam_base
      call scatterm_add(edisp, sct, kmesh, info%Temp, pot%MM(iStep))
    endif
    if (algo%ldebug .and. (index(algo%dbgstr,"WriteScattering") .ne. 0)) then
      call scatterm_write_gamma(algo, edisp, sct, kmesh, iStep)
      if (sct%ldos .and. sct%lphysical) call scatterm_write_dos(algo, sct, iStep)
    endif

    ! after this step the mu stays for the evaluation -> save it
    ! all the response routines then access it via the runinfo data structure
    info%mu  = pot%MM(iStep)
    info%muQ = pot%QMM(iStep)

    ! calculating total energy according to the occuption above
    if (algo%muFermi) then
      call calc_total_energy_fermi(total_energy(iStep), edisp, sct, kmesh, imp, algo, info)
      call calc_elecholes_fermi(activated_electrons(iStep), activated_holes(iStep), &
                                edisp, sct, kmesh, imp, algo, info)
    else
      call calc_total_energy_digamma(total_energy(iStep), edisp, sct, kmesh, imp, algo, info)
      call calc_elecholes_digamma(activated_electrons(iStep), activated_holes(iStep), &
                                  edisp, sct, kmesh, imp, algo, info)
    endif

    ! calculates the difference to the demanded electron number
    !  === N - occupation + impurity_contribution + doping
    call ndeviation_Q(pot%QMM(iStep), ndevQ1, edisp, sct, kmesh, imp, algo, info)

    ! calculate the impurity contribution
    if (algo%lTMODE .and. algo%lImpurities) then
      call occ_impurity(ndevQ2, pot%QMM(iStep), imp, info)
      impurity_contribution(iStep) = real(ndevQ2, 8)
      ndevQ1 = ndevQ1 - ndevQ2
      ! now: N - occupation + doping
    endif
    if (algo%lTMODE .and. algo%ldoping ) then
      ndevQ1 = ndevQ1 - edisp%doping
      ! now: N - occupation
    endif
    ! (N-occupation) rescaled to volume is the carrier concentration
    carrier_concentration(iStep) = -real(ndevQ1 / kmesh%vol * 1q24, 8)! 1 / A**3 -> 1 / cm**3
    ! actual occupation is then the difference to the charge neutrality
    pot%occ(iStep) = edisp%nelect - real(ndevQ1,8)

    call cpu_time(tfinish)
    timings(2) = timings(2) + (tfinish - tstart) ! auxiliary functions
    tstart = tfinish

    if (myid.eq.master) then
      write(stdout,'(3X,2F15.7,F18.12,I7)') info%Temp, info%beta, pot%MM(iStep), niitact
    endif

    ! calculate the polygamma function (1...3)
    ! for all optical bands, spins and each core's kpoints
    ! once and use it later for all the different response types
    if (algo%lIntraBandQuantities .or. algo%lInterBandQuantities) then
      if (algo%lQuad) then
        call calc_polygamma(PolyGammaQ, edisp, sct, kmesh, algo, info)
        if (algo%lIntrabandQuantities) then
          call initialize_response(algo, qresp_intra)
        endif
        if (algo%lInterBandQuantities) then
          call initialize_response(algo, qresp_inter)
        endif
        if (algo%lBoltzmann) then
          if (algo%lIntrabandQuantities) then
            call initialize_response(algo, qresp_intra_Boltzmann)
          endif
          if (algo%lInterBandQuantities) then
            call initialize_response(algo, qresp_inter_Boltzmann)
          endif
        endif
      else
        call calc_polygamma(PolyGamma, edisp, sct, kmesh, algo, info)
        ! initialize the already allocated arrays to 0
        if (algo%lIntraBandQuantities) then
          if (algo%lIntrabandQuantities) then
            call initialize_response(algo, resp_intra)
          endif
          if(algo%lBoltzmann) then
            call initialize_response(algo, resp_intra_Boltzmann)
          endif
        endif
        if (algo%lInterBandQuantities) then
          if (algo%lIntrabandQuantities) then
            call initialize_response(algo, resp_inter)
          endif
          if (algo%lBoltzmann) then
            call initialize_response(algo, resp_inter_Boltzmann)
          endif
        endif
      endif
    endif

    call cpu_time(tfinish)
    timings(4) = timings(4) + (tfinish - tstart) ! polygamma eval
    tstart = tfinish

    ! do the k-point loop and calculate the response
    do ik = ikstr,ikend
      info%ik = ik ! save into the runinformation datatype
      if (algo%lQuad) then
        ! quad precision routines
        if (algo%lIntrabandQuantities) then
          call response_intra_km_Q(qresp_intra, PolyGammaQ, edisp, sct, kmesh, algo, info)
          if (algo%lBoltzmann) then
            call response_intra_Boltzmann_km_Q(qresp_intra_Boltzmann, edisp, sct, kmesh, algo, info)
          endif
        endif
        if (algo%lInterBandQuantities) then
          call response_inter_km_Q(qresp_inter, PolyGammaQ, edisp, sct, kmesh, algo, info)
          if (algo%lBoltzmann) then
            call response_inter_Boltzmann_km_Q(qresp_inter_Boltzmann, edisp, sct, kmesh, algo, info)
          endif
        endif
      else
        ! double precision routines
        if (algo%lIntrabandQuantities) then
          call response_intra_km(resp_intra,  PolyGamma, edisp, sct, kmesh, algo, info)
          if (algo%lBoltzmann) then
            call response_intra_Boltzmann_km(resp_intra_Boltzmann, edisp, sct, kmesh, algo, info)
          endif
        endif

        if (algo%lInterbandquantities) then
          call response_inter_km(resp_inter, PolyGamma, edisp, sct, kmesh, algo, info)
          if (algo%lBoltzmann) then
            call response_inter_Boltzmann_km(resp_inter_Boltzmann, edisp, sct, kmesh, algo, info)
          endif
        endif
      endif
    enddo

    call cpu_time(tfinish)
    timings(5) = timings(5) + (tfinish - tstart) ! response eval
    tstart = tfinish

    ! output the response
    ! this subroutines include the summations necessary
    if (algo%lQuad) then
      if (algo%lIntrabandQuantities) then
        call output_response_Q(qresp_intra, "intra", edisp, algo, info, temp, kmesh)
        if (algo%lBoltzmann) then
          call output_response_Q(qresp_intra_Boltzmann, "intraBoltzmann", edisp, algo, info, temp, kmesh)
        endif
      endif
      if (algo%lInterbandQuantities) then
        call output_response_Q(qresp_inter, "inter", edisp, algo, info, temp, kmesh, inter_magnetic)
        if (algo%lBoltzmann) then
          call output_response_Q(qresp_inter_Boltzmann, "interBoltzmann", edisp, algo, info, temp, kmesh, inter_magnetic)
        endif
      endif
    else
      if (algo%lIntrabandQuantities) then
        call output_response_D(resp_intra, "intra", edisp, algo, info, temp, kmesh)
        if (algo%lBoltzmann) then
          call output_response_D(resp_intra_Boltzmann, "intraBoltzmann", edisp, algo, info, temp, kmesh)
        endif
      endif
      if (algo%lInterbandQuantities) then
        ! here we don't have the Bfield quantities ... no optical elements yet
        call output_response_D(resp_inter, "inter", edisp, algo, info, temp, kmesh, inter_magnetic)
        if (algo%lBoltzmann) then
          call output_response_D(resp_inter_Boltzmann, "interBoltzmann", edisp, algo, info, temp, kmesh, inter_magnetic)
        endif
      endif
    endif

    ! deprecated for the time being : we only have the current k-range
    ! would require a all to one mpi communication
    ! --
    ! output the renormalized energies defined by Z*(ek - mu)
    ! for each temperature point
    ! if (myid.eq.master .and. algo%lEnergyOutput) then
    !   call output_energies(algo, edisp, kmesh, sct, info)
    ! endif

    call cpu_time(tfinish)
    timings(6) = timings(6) + (tfinish - tstart) ! mpi summation + response output
    tstart = tfinish

  enddo ! end of the outer temperature / chemical potential loop

  if (allocated(edisp%Mopt)) deallocate(edisp%Mopt)

  if (myid.eq.master) then
    call hdf5_open_file(algo%output_file, ifile_output)
    call hdf5_write_data(ifile_output, '.quantities/mu', pot%MM)
    call hdf5_write_data(ifile_output, '.quantities/occupation', pot%occ)
    call hdf5_write_data(ifile_output, '.quantities/carrier', carrier_concentration)
    call hdf5_write_data(ifile_output, '.quantities/energy', total_energy)
    call hdf5_write_data(ifile_output, '.quantities/electrons', activated_electrons)
    call hdf5_write_data(ifile_output, '.quantities/holes', activated_holes)
    if (algo%lImpurities) then
      call hdf5_write_data(ifile_output, '.quantities/imp_contribution', impurity_contribution)
    endif
    if (algo%ldoping) then
      call hdf5_write_data(ifile_output, '.quantities/doping_contribution', doping_contribution)
    endif
    call hdf5_close_file(ifile_output)
  endif

  call cpu_time(tfinish)
  timings(2) = timings(2) + (tfinish - tstart) ! auxiliary functions
  tstart = tfinish


  ! gather the timings
  time = sum(timings)
#ifdef MPI
  call MPI_allreduce(MPI_IN_PLACE, timings, size(timings), MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, mpierr) ! total CPU time
  call MPI_allreduce(MPI_IN_PLACE, time, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, mpierr)      ! total real time
#endif
  timings = timings / dble(nproc)
  if (myid .eq. master) then
    write(stdout,*)
    write(stdout,*) '  Timings (average) [s]:'
    write(stdout,'(A21,F19.6)') '    readin + alloc:  ', timings(1)
    write(stdout,'(A21,F19.6)') '    auxiliary-eval:  ', timings(2)
    write(stdout,'(A21,F19.6)') '    mu-search:       ', timings(3)
    write(stdout,'(A21,F19.6)') '    polygamma-eval:  ', timings(4)
    write(stdout,'(A21,F19.6)') '    response-eval:   ', timings(5)
    write(stdout,'(A21,F19.6)') '    mpi summation:   ', timings(6)
    write(stdout,*)
    write(stdout,'(A23,F17.6)') 'Total real time [s]:', time
    write(stdout,'(A23,F17.6)') 'Total CPU  time [s]:', sum(timings) * dble(nproc)
    write(stdout,*)
  endif

  if (kmesh%ndim /= 3) then
    call log_master(stdout, 'Warning: Reduced dimensions detected')
    call log_master(stdout, 'Warning: Onsager coefficient units may change')
  endif



  if (algo%lScatteringFile) then
    call hdf5_close_file(ifile_scatter_hdf5)
  endif

  call hdf5_finalize()
  call mpi_close()
end program main
