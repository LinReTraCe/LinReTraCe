module Mconfig
  use Mlookup
  use Mtypes
  use Mparams
  use Mauxiliary
  implicit none

contains

! read config file, set default flags
! algorithm datatype   : run flags
! scattering datatype  : scattering / quasiparticle coefficients
! temperature datatype : (inverse) temperature array
! potential datatype   : chemical potential array
! impurity dataype     : doping information
subroutine read_config(algo, edisp, sct, temp, pot, imp)
  implicit none
  type(algorithm)   :: algo
  type(kpointmesh)  :: kmesh
  type(energydisp)  :: edisp
  type(scattering)  :: sct
  type(temperature) :: temp
  type(potential)   :: pot
  type(impurity)    :: imp

  character(20)        :: date, time, zone
  integer,dimension(8) :: time_date_values

  character(len=256) :: config_file, output
  character(len=256) :: str_temp, str_imp
  integer :: i,j,k,l,stat,iimp

  integer :: search_start, search_end
  integer :: subsearch_start, subsearch_end
  integer :: subsubsearch_start, subsubsearch_end
  integer :: pst, empty
  integer :: er
  integer :: nmusources
  character(len=256) :: mustring

  real(8), allocatable :: impurityinfo(:)
  character(len=256), allocatable :: impdescription(:)
  character(len=256), allocatable :: imptype(:)
  character(len=256), allocatable :: dictionary(:)
  character(len=256), allocatable :: outputmethod(:)
  character(len=256) :: erstr
  integer :: nshape(1)
  integer :: nmaxshape
  real(8) :: floattemp
  real(8), allocatable :: floatntemp(:)

  logical :: found
  logical :: impfound

  ! abort if program is not executed properly
  if (iargc() .ne. 1) then
    call stop_with_message(stderr, 'The program has to be executed with exactly one argument. (Name of config file)')
  end if

  ! use first argument in execution as config file name
  call getarg(1,config_file)

  ! open config file
  open(unit=10,file=trim(config_file),action='read',iostat=stat)
  if (stat .ne. 0) then
    call stop_with_message(stderr, 'Config file could not be opened') ! send to stderr
  endif

  ! config file preprocessing: line counting
  lines=0
  read_count: do
    read(10,'(A)',END=200) str_temp ! read whole line as string, doesnt skip empty lines
    lines=lines+1
  enddo read_count

  200 continue
  rewind 10

  allocate(file_temp(lines))

  ! config file preprocessing: remove empty lines and comment strings
  empty=0
  read_temp: do i=1,lines
    read(10,'(A)') str_temp
      str_temp = trim(adjustl(str_temp))
      pst=scan(str_temp,cmnt) ! find out possible comment symbol
      if (pst .eq. 1) then ! whole line is commented
        file_temp(i) = ''
      elseif (pst .eq. 0) then ! no comment symbol found
        file_temp(i) = str_temp
      else  ! getting left side of comment
        file_temp(i) = trim(str_temp(1:pst-1))
      endif

      if (len_trim(file_temp(i)) .eq. 0) then ! filter out empty lines
        empty=empty+1
      endif
  enddo read_temp

  ! config file preprocessing: write config into a continous array
  ! config file: saved in file_save : has exactly _lines_ entries
  allocate(file_save(lines-empty))
  j=1
  read_save: do i=1,lines
    if(len_trim(file_temp(i)) .ne. 0) then
      file_save(j)=file_temp(i)
      j=j+1
    endif
  enddo read_save
  deallocate(file_temp)

  lines=lines-empty
  close(unit=10)

  ! config preprocessing: setting up defaults
  algo%lTMODE         = .false.
  algo%lMUMODE        = .false.

  algo%output_file           = ''
  algo%input_energies        = ''
  algo%input_scattering_hdf5 = ''
  algo%input_scattering_text = ''
  algo%input_mu_text         = ''
  algo%input_mu_hdf5         = ''
  algo%lBField               = .false.
  algo%rootMethod            = 2     ! 0 -> secant; 1 -> linint; 2 -> ridders; 3 -> bisection
  algo%muFermi               = .true. ! we evaluate the occupation with the digamma function
  algo%lQuad                 = .false.
  algo%lNominalDoping        = .false.
  algo%muSearch              = .true.

  algo%lScatteringFile      = .false.
  algo%lScatteringText      = .false.
  algo%lImpurities          = .false.
  ! Interband transitions are a distinguishing capability of LinReTraCe and the
  ! documented default (documentation/configspec) has always been T; the code
  ! said otherwise, so a config that omitted the key silently produced an
  ! intraband-only run.  Default is now ON.  Energy files without full optical
  ! elements (e.g. 'ltb run --intraonly') do not error out on this: main.F90
  ! deactivates interband with a warning unless the user asked for it by name.
  algo%lInterbandQuantities = .true.
  algo%lInterbandExplicit   = .false.
  algo%lIntrabandQuantities = .true.

  algo%lRedoMudft     = .false.
  algo%lOldmuHdf5     = .false.
  algo%lOldmuText     = .false.
  algo%lMuFromScatteringFile = .false.

  ! algo%lEnergyOutput  = .false.
  algo%lBoltzmann     = .true.
  algo%lBoltzmannFermi= .true.       ! deprecated flag that switches between boltzmann and psi1 approx -- keep true always
  algo%fullOutput     = 0 ! disabled
  sct%gamimp          = 0.d0
  sct%enescaling      = .false.
  imp%nimp            = 0

  temp%tlogarithmic   = .false.
  pot%mlogarithmic    = .false.
  pot%mabsolute       = .false.
  pot%mu_config       = 0.d0

  edisp%doping        = 0.d0
  algo%ldoping        = .false.

  !--------------------------------------------------------------------------------
  !------ For each group, scan through each possible entry
  !--------------------------------------------------------------------------------

  ! search for General stuff + Allocation of values
  call group_find('[General]', search_start, search_end)
  if (search_start .eq. 0) then
    call stop_with_message(stderr, 'General Group not found')
  else if (search_start .eq. -1) then
    call stop_with_message(stderr, 'General Group empty')
  endif

  !--------------------------------------------------------------------------------
  allocate(dictionary(12))
  dictionary(1) = 'EnergyFile'
  dictionary(2) = 'OutputFile'
  dictionary(3) = 'RunMode'
  dictionary(4) = 'Bandgap'
  dictionary(5) = 'ElectronOccupation'
  dictionary(6) = 'FullOutput'
  dictionary(7) = 'QuadResponse'
  dictionary(8) = 'Interband'
  dictionary(9) = 'Intraband'
  dictionary(10) = 'Boltzmann'
  dictionary(11) = 'BFieldMode'
  dictionary(12) = 'FermiOccupation'
  call spell_check(search_start,search_end, '[General]', dictionary, er, erstr)
  deallocate(dictionary)
  if (er /= 0) call stop_with_message(stdout, erstr)
  !--------------------------------------------------------------------------------

  call string_find('EnergyFile', algo%input_energies, search_start, search_end, found)
  call string_find('RunMode', str_temp, search_start, search_end, found)
  if (.not. found) then
    call stop_with_message(stderr, 'RunMode was not provided in [General]')
  else
    if (index('mu',to_lower(trim(str_temp))) .ne. 0) then
      algo%lMUMODE = .true.
    else if (index('temp',to_lower(trim(str_temp))) .ne. 0) then
      algo%lTMODE = .true.
    endif
  endif

  if ((algo%lMUMODE .and. algo%lTMODE) .or. (.not. (algo%lMUMODE .or. algo%lTMODE)))then
    call stop_with_message(stderr, 'Program has to be executed with RunMode = mu or temp.')
  endif

  call bool_find('BFieldMode', algo%lBfield, search_start, search_end, found)
  call string_find('OutputFile', algo%output_file, search_start, search_end, found)

  if (.not. found) then
    call date_and_time(date,time,zone,time_date_values)
    algo%output_file = 'lrtc-'//trim(date)//'-'//trim(time)//'-output.hdf5'
  endif

  call bool_find('FermiOccupation', algo%muFermi, search_start, search_end, found)

  call bool_find('Boltzmann', algo%lBoltzmann, search_start, search_end, found)
  ! call bool_find('EnergyOutput', algo%lEnergyOutput, search_start, search_end, found)
  ! call bool_find('BoltzFermi',algo%lBoltzmannFermi, search_start, search_end, found)
  call bool_find('Interband', algo%lInterbandQuantities, search_start, search_end, found)
  algo%lInterbandExplicit = found
  call bool_find('Intraband', algo%lIntrabandQuantities, search_start, search_end, found)
  call bool_find('QuadResponse', algo%lQuad, search_start, search_end, found)

  call floatn_find('Bandgap', edisp%scissors, search_start, search_end, found)
  if (found) then
    algo%lScissors  = .true.
    algo%lRedoMudft = .true.
  else
    algo%lScissors = .false.
  endif

  call float_find('ElectronOccupation', edisp%nelect_config, search_start, search_end, found)
  if (.not. found) then ! set to -1 if not found or wrong value
    edisp%nelect_config = -1.d0
  else
    if (edisp%nelect_config <= 0.d0) then
      edisp%nelect_config = -1.d0
      call stop_with_message(stderr, 'Error: ElectronOccupation must be > 0.0')
    else
      algo%lRedoMudft = .true.
    endif
  endif

  allocate(outputmethod(3))
  outputmethod(1) = 'full'
  outputmethod(2) = 'ksum'
  outputmethod(3) = 'bsum'
  call string_find('FullOutput', str_temp, search_start, search_end, found)
  if (found) then
    algo%fullOutput = -1
    do i=1,3
      if (index(trim(outputmethod(i)),to_lower(trim(str_temp))) .ne. 0) then
        algo%fullOutput = i
      endif
    enddo
    if (algo%fullOutput == -1) then
      call stop_with_message(stderr, 'FullOutput Description not available')
    endif
  else
    algo%fullOutput = 0
  endif
  deallocate(outputmethod)


  ! MU MODE CONFIGURATION
  if (algo%lMUMODE) then
    algo%musearch = .false.

    call group_find('[MuMode]', search_start, search_end)
    if (search_start .eq. 0) then
      call stop_with_message(stderr, 'MuMode Group not found')
    else if (search_start .eq. -1) then
      call stop_with_message(stderr, 'MuMode Group empty')
    endif
    call subgroup_find('[[Scattering]]', search_start, search_end, subsearch_start, subsearch_end)
    if (subsearch_start .le. 0) then
      call stop_with_message(stderr, 'Scattering group not found')
    endif

    !--------------------------------------------------------------------------------
    allocate(dictionary(20))
    dictionary(1)  = 'ScatteringFile'
    dictionary(2)  = 'ScatteringOffset'
    dictionary(3)  = 'Temperature'
    dictionary(4)  = 'MuMinimum'
    dictionary(5)  = 'MuMaximum'
    dictionary(6)  = 'MuPoints'
    dictionary(7)  = 'MuLogarithmic'
    dictionary(8)  = 'MuAbsolute'
    dictionary(9)  = 'ScatteringRate'
    dictionary(10) = 'QuasiParticleWeight'
    dictionary(11) = 'EnergyCoefficients'
    dictionary(12) = 'UpEnergyCoefficients'
    dictionary(13) = 'DnEnergyCoefficients'
    dictionary(14) = 'ScatteringDOS'
    dictionary(15) = 'UpScatteringDOS'
    dictionary(16) = 'DnScatteringDOS'
    dictionary(17) = 'ScatteringDOSBroadening'
    dictionary(18) = 'ScatteringDOSKernel'
    dictionary(19) = 'FermiLiquid'
    dictionary(20) = 'EnergyReference'
    call spell_check(subsearch_start,subsearch_end, '[MuMode] [[Scattering]]', dictionary, er, erstr)
    deallocate(dictionary)
    if (er /= 0) call stop_with_message(stdout, erstr)
    !--------------------------------------------------------------------------------

    call float_find('ScatteringOffset', sct%gamimp, search_start, search_end, found)
    call string_find('ScatteringFile', algo%input_scattering_hdf5, subsearch_start, subsearch_end, found)
    if (found) then
      algo%lScatteringFile = .true.
    else
      algo%lScatteringFile = .false.
    endif

    if (.not. algo%lScatteringFile) then
      call bool_find('MuLogarithmic', pot%mlogarithmic, search_start, search_end, found)
      call bool_find('MuAbsolute', pot%mabsolute, search_start, search_end, found)
      call float_find('Temperature', temp%temp_config, subsearch_start, subsearch_end, found)
      if (.not. found) call stop_with_message(stderr, 'Temperature in MuMode group not found')
      call float_find('MuMinimum', pot%MuMin, subsearch_start, subsearch_end, found)
      if (.not. found) call stop_with_message(stderr, 'MuMinimum in MuMode group not found')
      call float_find('MuMaximum', pot%MuMax, subsearch_start, subsearch_end, found)
      if (.not. found) call stop_with_message(stderr, 'MuMaximum in MuMode group not found')
      call int_find('MuPoints', algo%steps, subsearch_start, subsearch_end, found)
      if (.not. found) call stop_with_message(stderr, 'MuPoints in MuMode group not found')
      if (algo%steps < 1) then
        call stop_with_message(stderr, 'MuPoints must be >= 1')
      endif
      if (algo%steps == 1 .and. .not. (pot%MuMin == pot%MuMax)) then
        call stop_with_message(stderr, 'MuMinimum must be identical to MuMaximum for MuPoints = 1')
      endif

      if (pot%MuMin > pot%MuMax) then
        call stop_with_message(stderr, 'MuMinimum must be smaller than MuMaximum')
      endif
      ! with respect to Fermi level at given Temperature
      ! shift afterwards

      call floatn_find('ScatteringRate', floatntemp, subsearch_start, subsearch_end, found)
      if (.not. found) call stop_with_message(stderr, 'ScatteringRate in MuMode group not found')
      if (size(floatntemp) < 1 .or. size(floatntemp) > 2) then
        call stop_with_message(stderr, 'ScatteringRate in MuMode group must have 1 or 2 elements')
      endif
      allocate(sct%gamcoeff(1, size(floatntemp)))
      sct%gamcoeff(1,:) = floatntemp
      deallocate(floatntemp)

      call floatn_find('QuasiParticleWeight', floatntemp, subsearch_start, subsearch_end, found)
      if (.not. found) call stop_with_message(stderr, 'QuasiParticleWeight in MuMode group not found')
      if (size(floatntemp) < 1 .or. size(floatntemp) > 2) then
        call stop_with_message(stderr, 'QuasiParticleWeight in MuMode group must have 1 or 2 elements')
      endif
      allocate(sct%zqpcoeff(1, size(floatntemp)))
      sct%zqpcoeff(1,:) = floatntemp
      deallocate(floatntemp)

      edisp%lBandShift = .false. ! only with scattering HDF5 File where we have full control
    endif

    ! additive energy-dependent terms: every scattering mode
    call read_additive_scattering(sct, subsearch_start, subsearch_end, '[MuMode][[Scattering]]')
  endif

  ! TEMP MODE CONFIGURATION
  if (algo%lTMODE) then

    call group_find('[TempMode]', search_start, search_end)
    if (search_start .le. 0) then
      call stop_with_message(stderr, 'TempMode group not found')
    endif

    !--------------------------------------------------------------------------------
    allocate(dictionary(7))
    dictionary(1) = 'ConstantMu'
    dictionary(2) = 'OldMuHdf5'
    dictionary(3) = 'OldMuText'
    dictionary(4) = 'NImp'
    dictionary(5) = 'Doping'
    dictionary(6) = 'NominalDoping'
    dictionary(7) = 'MuFromScatteringFile'
    call spell_check(search_start,search_end, '[TempMode]', dictionary, er, erstr)
    deallocate(dictionary)
    if (er /= 0) call stop_with_message(stdout, erstr)
    !--------------------------------------------------------------------------------

    ! sources of a fixed chemical potential: at most one may be given
    nmusources = 0
    call float_find('ConstantMu', pot%mu_config, search_start, search_end, found)
    if (found) then
      algo%muSearch = .false.
      nmusources = nmusources + 1
    endif
    call bool_find('MuFromScatteringFile', algo%lMuFromScatteringFile, search_start, search_end, found)
    if (algo%lMuFromScatteringFile) then
      algo%muSearch = .false.
      nmusources = nmusources + 1
    endif

    call string_find('OldMuHdf5', algo%input_mu_hdf5, search_start, search_end, found)
    if (found) then
      algo%lOldmuHdf5   = .true.
      algo%muSearch = .false. !overwrite the previous option
    else
      algo%lOldmuHdf5 = .false.
    endif

    if (.not. algo%lOldmuHdf5) then
      call string_find('OldMuText', algo%input_mu_text, search_start, search_end, found)
      if (found) then
        algo%lOldmuText   = .true.
        algo%muSearch = .false. !overwrite the previous option
      else
        algo%lOldmuText = .false.
      endif
    else
      call string_find('OldMuText', mustring, search_start, search_end, found)
      if (found) nmusources = nmusources + 1
    endif
    if (algo%lOldmuHdf5) nmusources = nmusources + 1
    if (algo%lOldmuText) nmusources = nmusources + 1
    if (nmusources > 1) then
      call stop_with_message(stderr, &
        'Give at most one of ConstantMu, OldMuHdf5, OldMuText and MuFromScatteringFile in [TempMode]')
    endif

    call bool_find('NominalDoping', algo%lNominalDoping, search_start, search_end, found)
    call float_find('Doping', edisp%doping, search_start, search_end, found)
    if (found) then
      if (edisp%doping /= 0.d0) then
        algo%lDoping = .true.
      endif
    endif

    call int_find('NImp', imp%nimp, search_start, search_end, found)
    if (found) then
      if (imp%nimp > 0) then
        algo%lImpurities = .true.
        allocate(imp%inputspin(imp%nimp))
        allocate(imp%inputtype(imp%nimp))
        allocate(imp%Dopant(imp%nimp))
        allocate(imp%Density(imp%nimp))
        allocate(imp%Energy(imp%nimp))
        allocate(imp%Degeneracy(imp%nimp))
        allocate(imp%Bandwidth(imp%nimp))
        allocate(imp%Bandtype(imp%nimp))
        allocate(imp%Band(imp%nimp))
      else if (imp%nimp == 0) then
        algo%lImpurities = .false.
      else
        call stop_with_message(stderr, 'Error: NImp must be > 0')
      endif
    else
      algo%lImpurities = .false.
    endif

    call subgroup_find('[[Scattering]]', search_start, search_end, subsearch_start, subsearch_end)
    if (subsearch_start .le. 0) then
      call stop_with_message(stderr, 'Scattering group not found')
    endif

    !--------------------------------------------------------------------------------
    allocate(dictionary(23))
    dictionary(1) = 'ScatteringFile'
    dictionary(2) = 'ScatteringText'
    dictionary(3) = 'ScatteringOffset'
    dictionary(4) = 'TMinimum'
    dictionary(5) = 'TMaximum'
    dictionary(6) = 'TPoints'
    dictionary(7) = 'TLogarithmic'
    dictionary(8) = 'ScatteringCoefficients'
    dictionary(9) = 'UpScatteringCoefficients'
    dictionary(10)= 'DnScatteringCoefficients'
    dictionary(11)= 'QuasiParticleCoefficients'
    dictionary(12)= 'UpQuasiParticleCoefficients'
    dictionary(13)= 'DnQuasiParticleCoefficients'
    dictionary(14)= 'EnergyCoefficients'
    dictionary(15)= 'UpEnergyCoefficients'
    dictionary(16)= 'DnEnergyCoefficients'
    dictionary(17)= 'ScatteringDOS'
    dictionary(18)= 'UpScatteringDOS'
    dictionary(19)= 'DnScatteringDOS'
    dictionary(20)= 'ScatteringDOSBroadening'
    dictionary(21)= 'ScatteringDOSKernel'
    dictionary(22)= 'FermiLiquid'
    dictionary(23)= 'EnergyReference'
    call spell_check(subsearch_start,subsearch_end, '[TempMode] [[Scattering]]', dictionary, er, erstr)
    deallocate(dictionary)
    if (er /= 0) call stop_with_message(stdout, erstr)
    !--------------------------------------------------------------------------------
    call float_find('ScatteringOffset', sct%gamimp, search_start, search_end, found)
    call string_find('ScatteringFile', algo%input_scattering_hdf5, subsearch_start, subsearch_end, found)
    if (found) then
      algo%lScatteringFile = .true.
    else
      algo%lScatteringFile = .false.
    endif

    call string_find('ScatteringText', algo%input_scattering_text, subsearch_start, subsearch_end, found)
    if (found) then
      algo%lScatteringText = .true.
    else
      algo%lScatteringText = .false.
    endif

    if (algo%lScatteringFile .and. algo%lScatteringText) then
      call stop_with_message(stdout, 'Provide either ScatteringFile OR ScatteringText')
    endif

    if (algo%lMuFromScatteringFile .and. .not. algo%lScatteringFile) then
      call stop_with_message(stderr, 'MuFromScatteringFile requires a ScatteringFile in [TempMode][[Scattering]]')
    endif

    ! optional ADDITIVE phenomenological coefficients on top of a scattering
    ! file (e.g. inelastic e-e / e-ph rates of non-disorder origin):
    ! Gamma_add(T) = sum_i c_i * T**(i-1)  [c_i in eV/K**(i-1), T in Kelvin]
    ! and an additional quasi-particle weight combined with the file's
    ! qpweight; both are applied per temperature step in input.f90.
    if (algo%lScatteringFile) then
      call floatn_find('ScatteringCoefficients', floatntemp, subsearch_start, subsearch_end, found)
      if (found) then
        allocate(sct%gamcoeff(size(floatntemp), 1))
        sct%gamcoeff(:,1) = floatntemp
        deallocate(floatntemp)
      endif
      call floatn_find('QuasiParticleCoefficients', floatntemp, subsearch_start, subsearch_end, found)
      if (found) then
        allocate(sct%zqpcoeff(size(floatntemp), 1))
        sct%zqpcoeff(:,1) = floatntemp
        deallocate(floatntemp)
      endif
    endif

    if (.not. (algo%lScatteringFile .or. algo%lScatteringText)) then
        call float_find('ScatteringOffset', sct%gamimp, search_start, search_end, found)
        if (found) call stop_with_message(stderr, &
                   'ScatteringOffset is only valid in combination with ScatteringFile or ScatteringText')

        call float_find('TMinimum', temp%Tmin, search_start, search_end, found)
        if (.not. found) call stop_with_message(stderr, 'TMinimum in Scattering group not found')
        call float_find('TMaximum', temp%Tmax, search_start, search_end, found)
        if (.not. found) call stop_with_message(stderr, 'TMaximum in Scattering group not found')
        if (temp%TMin > temp%TMax) then
          call stop_with_message(stderr, 'TMinimum must be smaller than TMaximum')
        endif
        call int_find('TPoints', algo%steps, search_start, search_end, found)
        if (.not. found) call stop_with_message(stderr, 'TPoints in Scattering group not found')
        if (algo%steps < 1) then
          call stop_with_message(stderr, 'TPoints must be >= 1')
        endif
        if (algo%steps == 1 .and. .not. (temp%Tmin == temp%Tmax)) then
          call stop_with_message(stderr, 'TMinimum must be identical to TMaximum for TPoints = 1')
        endif
        call bool_find('TLogarithmic', temp%tlogarithmic, search_start, search_end, found)
        call floatn_find('ScatteringCoefficients', floatntemp, search_start, search_end, found)
        if (found) then
          allocate(sct%gamcoeff(size(floatntemp), 1))
          sct%gamcoeff(:,1) = floatntemp
          deallocate(floatntemp)
          call floatn_find('UpScatteringCoefficients', floatntemp, search_start, search_end, found)
          if (found) call stop_with_message(stderr, &
                     'ScatteringCoefficients and UpScatteringCoefficients found in [TempMode][[Scattering]]')
          call floatn_find('DnScatteringCoefficients', floatntemp, search_start, search_end, found)
          if (found) call stop_with_message(stderr, &
                     'ScatteringCoefficients and DnScatteringCoefficients found in [TempMode][[Scattering]]')
        else
          ! check validity .. and maximal entries
          call floatn_find('UpScatteringCoefficients', floatntemp, search_start, search_end, found)
          if (.not. found) call stop_with_message(stderr, &
                     'No valid Scattering Description found in [TempMode][[Scattering]]')
          nmaxshape = size(floatntemp)
          deallocate(floatntemp)
          call floatn_find('DnScatteringCoefficients', floatntemp, search_start, search_end, found)
          if (.not. found) call stop_with_message(stderr, &
                     'No valid Scattering Description found in [TempMode][[Scattering]]')
          if (size(floatntemp) > nmaxshape) then
            nmaxshape = size(floatntemp)
          endif
          deallocate(floatntemp)
          ! load them into the allocated array
          allocate(sct%gamcoeff(nmaxshape, 2))
          sct%gamcoeff = 0.0
          call floatn_find('UpScatteringCoefficients', floatntemp, search_start, search_end, found)
          sct%gamcoeff(:size(floatntemp),1) = floatntemp
          deallocate(floatntemp)
          call floatn_find('DnScatteringCoefficients', floatntemp, search_start, search_end, found)
          sct%gamcoeff(:size(floatntemp),2) = floatntemp
          deallocate(floatntemp)
        endif
        call floatn_find('QuasiParticleCoefficients', floatntemp, search_start, search_end, found)
        if (found) then
          allocate(sct%zqpcoeff(size(floatntemp),1))
          sct%zqpcoeff(:,1) = floatntemp
          deallocate(floatntemp)
          call floatn_find('UpQuasiParticleCoefficients', floatntemp, search_start, search_end, found)
          if (found) call stop_with_message(stderr, &
                     'QuasiParticleCoefficients and UpQuasiParticleCoefficients found in [TempMode][[Scattering]]')
          call floatn_find('DnQuasiParticleCoefficients', floatntemp, search_start, search_end, found)
          if (found) call stop_with_message(stderr, &
                     'QuasiParticleCoefficients and DnQuasiParticleCoefficients found in [TempMode][[Scattering]]')
        else
          ! check validity .. and maximal entries
          call floatn_find('UpQuasiParticleCoefficients', floatntemp, search_start, search_end, found)
          if (.not. found) call stop_with_message(stderr, &
                     'No valid QuasiParticle Description found in [TempMode][[Scattering]]')
          nmaxshape = size(floatntemp)
          deallocate(floatntemp)
          call floatn_find('DnQuasiParticleCoefficients', floatntemp, search_start, search_end, found)
          if (.not. found) call stop_with_message(stderr, &
                     'No valid QuasiParticle Description found in [TempMode][[Scattering]]')
          if (size(floatntemp) > nmaxshape) then
            nmaxshape = size(floatntemp)
          endif
          deallocate(floatntemp)
          ! load them into the allocated array
          allocate(sct%zqpcoeff(nmaxshape,2))
          sct%zqpcoeff = 0.0
          call floatn_find('UpQuasiParticleCoefficients', floatntemp, search_start, search_end, found)
          sct%zqpcoeff(:size(floatntemp),1) = floatntemp
          deallocate(floatntemp)
          call floatn_find('DnQuasiParticleCoefficients', floatntemp, search_start, search_end, found)
          sct%zqpcoeff(:size(floatntemp),2) = floatntemp
          deallocate(floatntemp)
        endif
      edisp%lBandShift = .false. ! only with scattering HDF5 File where we have full control
    endif

    ! additive energy-dependent terms: every scattering mode
    call read_additive_scattering(sct, subsearch_start, subsearch_end, '[TempMode][[Scattering]]')

    if (algo%lImpurities) then
      call subgroup_find('[[Impurities]]', search_start, search_end, subsearch_start, subsearch_end)
      if (subsearch_start .le. 0) then
        call stop_with_message(stderr, 'Impurities group not found')
      endif

      allocate(impdescription(4))
      impdescription(1) = 'Absolute'
      impdescription(2) = 'Valence'
      impdescription(3) = 'Conduction'
      impdescription(4) = 'Percentage'
      allocate(imptype(7))
      imptype(1) = 'box'
      imptype(2) = 'triangle'
      imptype(3) = 'halfcircle'
      imptype(4) = 'sine'
      imptype(5) = 'sine2'
      imptype(6) = 'sine3'
      imptype(7) = 'sine4'

      do iimp=1,imp%nimp
        write(str_imp,'(A3,I1,A3)') '[[[',iimp,']]]'
        call subsubgroup_find(str_imp, subsearch_start, subsearch_end, subsubsearch_start, subsubsearch_end)
        if (subsubsearch_start .le. 0) then
          call stop_with_message(stderr, 'Impurity sub group not found: '//str_imp)
        endif

        !--------------------------------------------------------------------------------
        allocate(dictionary(6))
        dictionary(1) = 'Absolute'
        dictionary(2) = 'Valence'
        dictionary(3) = 'Conduction'
        dictionary(4) = 'Percentage'
        dictionary(5) = 'Bandtype'
        dictionary(6) = 'Bandwidth'
        call spell_check(subsubsearch_start,subsubsearch_end, &
             '[TempMode] [[Impurities]] '//str_imp, dictionary, er, erstr)
        deallocate(dictionary)
        if (er /= 0) call stop_with_message(stdout, erstr)
        !--------------------------------------------------------------------------------

        impfound = .false.
        do i=1,4
          call floatn_find(impdescription(i), impurityinfo, subsubsearch_start, subsubsearch_end, found)
          if (.not. found) then
            cycle
          endif
          if (.not. impfound) then
            imp%inputtype(iimp) = i
            impfound = .true.
          else
            call stop_with_message(stderr, 'More than one impurity Description found in '//str_imp)
          endif
        enddo

        ! if we didn't find an identifier
        if (.not. impfound) then
          call stop_with_message(stderr, 'Valid impurity Description not found in '//str_imp)
        endif

        call float_find('Bandwidth', imp%Bandwidth(iimp), subsubsearch_start, subsubsearch_end, found)
        if (.not. found) then
          imp%Bandwidth(iimp) = 0.d0
          imp%Band(iimp) = .false.
        else
          if (imp%Bandwidth(iimp) <= 0.d0) then
            imp%Bandwidth(iimp) = 0.d0
            imp%Band(iimp) = .false.
          else
            imp%Band(iimp) = .true.
          endif
        endif

        call string_find('Bandtype', str_temp, subsubsearch_start, subsubsearch_end, found)
        if (.not. found) then
          imp%Bandtype(iimp) = 0
        else
          imp%Bandtype(iimp) = -1
          do i=1,7
            if (index(trim(imptype(i)),to_lower(trim(str_temp))) .ne. 0) then
              imp%Bandtype(iimp) = i
              exit ! so sine does not find sine2 and sine3 ...
            endif
          enddo
          if (imp%Bandtype(iimp) == -1) then
            call stop_with_message(stderr, 'Bandtype Description not available in '//str_imp)
          endif
        endif

        ! the saved information
        nshape = shape(impurityinfo)

        if (imp%inputtype(iimp) == 1) then
          if (nshape(1) /= 4) then
            call stop_with_message(stderr, 'Absolute impurity description has exactly 4 parameters in '//str_imp)
          else
            imp%inputspin(iimp) = 1 ! default to spin up
            ! we don't really need a spin descprtion because this is an absolute energy level
          endif
        else
          if (nshape(1) == 4) then
            imp%inputspin(iimp) = 0
          else if (nshape(1) /= 5) then
            call stop_with_message(stderr, 'Relative impurity description have 4 or 5 parameters in '//str_imp)
          endif
        endif

        if (abs(impurityinfo(1)) == 1.d0) then
          imp%Dopant(iimp)     = impurityinfo(1) ! +1 (donor) ; -1 (acceptor)
        else
          call stop_with_message(stderr, 'Dopant description is either +1 or -1 in '//str_imp)
        endif

        if (impurityinfo(2) < 0.d0) then
          call stop_with_message(stderr, 'Density description must be > 0 in '//str_imp)
        endif

        if (impurityinfo(4) < 0.d0) then
          call stop_with_message(stderr, 'Degeneracy description must be > 0 in '//str_imp)
        endif

        if (abs(nint(impurityinfo(4)) - impurityinfo(4)) > 1e-6) then
          call stop_with_message(stderr, 'Degeneracy description must be integer in '//str_imp)
        endif

        if ((nshape(1) == 5)) then
          if (impurityinfo(5) == 1.d0 .or. impurityinfo(5) == 2.d0) then
            imp%inputspin(iimp) = nint(impurityinfo(5))
          else
            call stop_with_message(stderr, 'Spin description must be either 1 or 2 in '//str_imp)
          endif
        endif

        imp%Density(iimp)    = impurityinfo(2) ! density / unit cell
        imp%Energy(iimp)     = impurityinfo(3) ! energylevel [eV]
        imp%Degeneracy(iimp) = impurityinfo(4) ! degeneracy g
        deallocate(impurityinfo)
      enddo
      deallocate(impdescription)
      deallocate(imptype)
    endif !algo %lImpurities
  endif ! algo%TMODE

  ! note here: the adjustment for the energy level
  ! will be after we read in the gap information

  algo%lDebug = .false.
  algo%dbgstr = ''
  call group_find('[Debug]', search_start, search_end)
  if (search_start .ge. 1) then
     algo%lDebug = .true.
     algo%dbgstr = file_save(search_start)
  endif

  deallocate(file_save)
end subroutine read_config


! check provided file names for existance
subroutine check_files(algo)
  implicit none
  type(algorithm) :: algo
  logical         :: there

  inquire (file=trim(adjustl(algo%input_energies)), exist=there)
  if (.not. there) then
    call stop_with_message(stderr, "Can not find the 'EnergyFile' file")
  endif

  if (algo%lScatteringFile) then
    inquire (file=trim(adjustl(algo%input_scattering_hdf5)), exist=there)
    if (.not. there) then
      call stop_with_message(stderr, "Can not find the 'ScatteringFile' file")
    endif
  endif

  if (algo%lScatteringText) then
    inquire (file=trim(adjustl(algo%input_scattering_text)), exist=there)
    if (.not. there) then
      call stop_with_message(stderr, "Can not find the 'ScatteringText' file")
    endif
  endif

  if (algo%lOldmuHdf5) then
    inquire (file=trim(adjustl(algo%input_mu_hdf5)), exist=there)
    if (.not. there) then
      call stop_with_message(stderr, "Can not find the 'OldMuHdf5' file")
    endif
  endif

  if (algo%lOldmuText) then
    inquire (file=trim(adjustl(algo%input_mu_text)), exist=there)
    if (.not. there) then
      call stop_with_message(stderr, "Can not find the 'OldMuText' file")
    endif
  endif

end subroutine check_files


! coefficient list given as <key> (all spins) or as Up<key> / Dn<key>
! returns coeff(ncoeff, 1) or coeff(ncoeff, 2); the shorter of Up / Dn is
! padded with zeros; mixing <key> with Up/Dn<key> is refused
subroutine find_spin_coefficients(key, coeff, found, istart, iend, group)
  implicit none
  character(len=*), intent(in)        :: key, group
  real(8), allocatable, intent(inout) :: coeff(:,:)
  logical, intent(out)                :: found
  integer, intent(in)                 :: istart, iend

  real(8), allocatable :: tmp(:), up(:), dn(:)
  logical :: fup, fdn

  call floatn_find(key, tmp, istart, iend, found)
  call floatn_find('Up'//key, up, istart, iend, fup)
  call floatn_find('Dn'//key, dn, istart, iend, fdn)
  if (found .and. (fup .or. fdn)) then
    call stop_with_message(stderr, key//' and Up/Dn'//key//' found in '//group)
  endif
  if (found) then
    allocate(coeff(size(tmp),1))
    coeff(:,1) = tmp
  else if (fup .or. fdn) then
    if (.not. (fup .and. fdn)) then
      call stop_with_message(stderr, 'Up'//key//' and Dn'//key//' must be given together in '//group)
    endif
    allocate(coeff(max(size(up),size(dn)),2))
    coeff = 0.d0
    coeff(:size(up),1) = up
    coeff(:size(dn),2) = dn
    found = .true.
  endif
  if (allocated(tmp)) deallocate(tmp)
  if (allocated(up))  deallocate(up)
  if (allocated(dn))  deallocate(dn)
end subroutine find_spin_coefficients

! additive energy-dependent scattering terms, valid in every scattering mode
! of [TempMode] and [MuMode]: EnergyCoefficients, FermiLiquid, ScatteringDOS
subroutine read_additive_scattering(sct, istart, iend, group)
  implicit none
  type(scattering), intent(inout) :: sct
  integer, intent(in)             :: istart, iend
  character(len=*), intent(in)    :: group

  logical :: found
  real(8), allocatable :: tmp(:)
  character(len=256) :: str

  call find_spin_coefficients('EnergyCoefficients', sct%enecoeff, sct%enescaling, istart, iend, group)

  call floatn_find('FermiLiquid', tmp, istart, iend, found)
  if (found) then
    if (size(tmp) < 1 .or. size(tmp) > 2) then
      call stop_with_message(stderr, 'FermiLiquid in '//group//' must have 1 or 2 (spin) elements')
    endif
    allocate(sct%flcoeff(1,size(tmp)))
    sct%flcoeff(1,:) = tmp
    sct%lfermiliquid = .true.
    deallocate(tmp)
  endif

  call find_spin_coefficients('ScatteringDOS', sct%doscoeff, sct%ldos, istart, iend, group)
  if (sct%ldos) then
    call float_find('ScatteringDOSBroadening', sct%doseta, istart, iend, found)
    if (found) then
      if (sct%doseta <= 0.d0) then
        call stop_with_message(stderr, 'ScatteringDOSBroadening in '//group//' must be positive')
      endif
    else
      sct%ldoseta_default = .true.
    endif
    str = 'lorentzian'
    call string_find('ScatteringDOSKernel', str, istart, iend, found)
    select case (to_lower(trim(adjustl(str))))
      case ('lorentzian')
        sct%doskernel = 1
      case ('gaussian')
        sct%doskernel = 2
      case default
        call stop_with_message(stderr, 'ScatteringDOSKernel in '//group//' must be lorentzian or gaussian')
    end select
  else
    call float_find('ScatteringDOSBroadening', sct%doseta, istart, iend, found)
    if (found) call stop_with_message(stderr, 'ScatteringDOSBroadening without ScatteringDOS in '//group)
    call string_find('ScatteringDOSKernel', str, istart, iend, found)
    if (found) call stop_with_message(stderr, 'ScatteringDOSKernel without ScatteringDOS in '//group)
  endif

  str = 'bare'
  call string_find('EnergyReference', str, istart, iend, found)
  select case (to_lower(trim(adjustl(str))))
    case ('bare')
      sct%lphysical = .false.
    case ('physical')
      sct%lphysical = .true.
    case default
      call stop_with_message(stderr, 'EnergyReference in '//group//' must be bare or physical')
  end select

  sct%lmudependent = sct%lphysical .and. (sct%enescaling .or. sct%lfermiliquid .or. sct%ldos)
end subroutine read_additive_scattering


end module Mconfig
