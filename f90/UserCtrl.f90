! *****************************************************************************
module UserCtrl
  ! This module defines the derived data type structure with all filenames
  use utilities

  implicit none

  character*1, parameter  :: READ_WRITE = 'R'
  character*1, parameter	:: FORWARD = 'F'
  character*1, parameter	:: SECONDARY_FIELD = 'E'
  character*1, parameter	:: COMPUTE_J = 'J'
  character*1, parameter	:: MULT_BY_J = 'M'
  character*1, parameter	:: MULT_BY_J_T = 'T'
  character*1, parameter	:: MULT_BY_J_T_multi_Tx = 'x'
  character*1, parameter	:: INVERSE = 'I'
  character*1, parameter	:: APPLY_COV = 'C'
  character*1, parameter    :: EXTRACT_BC = 'b'
  character*1, parameter    :: DATA_FROM_E = 'd'
  character*1, parameter  :: TEST_GRAD = 'g'
  character*1, parameter  :: TEST_ADJ = 'A'
  character*1, parameter  :: TEST_SENS = 'S'
  character*1, parameter  :: GEN_NAMELIST = 'N'

  character(len=*), parameter :: MODEM_NAMELIST = 'namelist.modem.nl'

  ! ***************************************************************************
  ! * The forward configuration groups of the namelist (SFF, its primary): group
  ! * 0 is &forward, for every transmitter type in the run; groups 1.. are
  ! * &forward_<type> for one transmitter type each (SFF_GROUP_TYPE). A key a
  ! * group does not set stays unset: SFF_UNSET for the strings, SFF_set =
  ! * .false. for SFF. Nothing is inferred from a key being left out here; the
  ! * resolution, the defaults and the checks are in 3D_MT/SFFConfig.f90.
  integer, parameter          :: SFF_NGROUPS = 5
  character(len=*), parameter :: SFF_UNSET = '<unset>'
  character(len=8), parameter :: SFF_GROUP_TYPE(0:SFF_NGROUPS) = &
       [character(len=8) :: 'ALL', 'MT', 'CSEM', 'TIDE', 'GLOBAL', 'SFF']
  character(len=16), parameter :: SFF_GROUP_NAME(0:SFF_NGROUPS) = &
       [character(len=16) :: 'forward', 'forward_mt', 'forward_csem', 'forward_tide', &
                             'forward_global', 'forward_sff']
  integer, parameter          :: SFF_NKEYS = 7   ! the string keys of sff_keys_t
  character(len=24), parameter :: SFF_KEY_NAME(SFF_NKEYS) = &
       [character(len=24) :: 'preset', 'primary_model', 'primary_model_file', 'primary_field', &
                             'primary_field_file', 'primary_source_file', 'primary_normalization']

  type :: sff_keys_t
     logical       :: SFF_set = .false.   ! the group sets SFF
     logical       :: SFF = .false.
     ! preset, primary_model, primary_model_file, primary_field,
     ! primary_field_file, primary_source_file, primary_normalization
     character(80) :: key(SFF_NKEYS) = SFF_UNSET
  end type sff_keys_t

  ! ***************************************************************************
  ! * userdef_control contains the list of all essential input information currently
  ! * read in from fn_startup.
  type :: userdef_control

	! Options: FORWARD, COMPUTE_J, MULT_BY_J, MULT_BY_J_T,
	!          INVERSE, TEST_COV, READ_WRITE
	character(80)       :: job

	! File to set up inversion controls
	character(80)       :: rFile_invCtrl

	! File to set up forward solver controls
	character(80)       :: rFile_fwdCtrl

	! Output file name for MPI nodes status info
	character(80)       :: wFile_MPI

	! Option to supply configuration file in place of command line
	character(80)       :: rFile_Config

	! Input files
	character(80)       :: rFile_Grid, rFile_Model, rFile_Data
	character(80)       :: rFile_dModel, rFile_Model1D
	character(80)       :: rFile_EMsoln, rFile_EMrhs, rFile_Prior

	! Output files
	character(80)       :: wFile_Grid, wFile_Model, wFile_Data
	character(80)       :: wFile_dModel
	character(80)       :: wFile_EMsoln, wFile_EMrhs, wFile_Sens

   ! Output granularity for the EM solution (wFile_EMsoln, e.g. the -E job's
   ! total field): 'ALL' (default) writes every transmitter/polarization
   ! into ONE combined .esoln, exactly as before. 'PER_PERIOD' writes one
   ! .esoln per transmitter (period), bundling all of its polarizations
   ! (modes) together. 'PER_PERIOD_MODE' writes one .esoln per individual
   ! (period,mode) pair -- the finest granularity, most useful for the
   ! secondary field formulation's N-polarization output, where a single
   ! combined file can otherwise get unwieldy for downstream per-mode
   ! tooling. Applies to whatever is written, not only to SFF transmitters
   ! specifically. See ioMod/ioAscii.f90's write_solnVectorMTX. 'NONE'
   ! writes no EM solution file at all (e.g. a forward run that only needs
   ! the data or the surface fields).
   character(80)       :: esoln_output
    
	! Specify covariance configuration
	character(80)       :: rFile_Cov

	! Choose the inverse search algorithm
	character(80)       :: search

	! Choose the sort of test / procedure variant you wish to perform
	character(80)       :: option

    ! Out-of-core file prefix for storing working E-field solutions
    character(80)       :: prefix

    ! Input and output format - file types
    character(80)       :: data_input_format
    character(80)       :: data_output_format
    character(80)       :: model_input_format
    character(80)       :: model_output_format
    character(80)       :: efield_input_format
    character(80)       :: efield_output_format
    character(80)       :: jacobian_output_format
    ! Internal 1D primary (SFF), namelist &primary1d and &forward -- see
    ! 3D_MT/Primary1D.f90 and docs/SFF_internal_primary_implementation.md
    character(80)       :: primary_solver          ! 'S1' | 'S2'
    character(80)       :: source_convention       ! 'auto' | output_convention preset | 'NATIVE'
    character(80)       :: primary_output          ! 'off' | 'modem' | 'global'
    character(80)       :: average_rule            ! primary_model='average': 'boundary' | 'volume'

	! Specify damping parameter for the inversion
	real(8)             :: lambda

	! Misfit tolerance for the forward solver
	real(8)             :: eps

	! Specify the magnitude for random perturbations
	real(8)             :: delta

	! Specify the Covariance Type used in 3D
	integer             :: CovType

	! Indicate how much output you want
	integer             :: output_level

    ! Used for storing E-fields in files (works with prefix above)
    logical             :: storeSolnsInFile

    ! Internal 1D primary output switches (&primary1d)
    logical             :: primary_surface_output
    logical             :: primary_qresponse_output
    ! surface_output = .true. (&forward) also writes the E and H fields of
    ! every transmitter at the Earth's surface, at the lateral cell centres,
    ! one ASCII file per period and mode (3D_MT/SurfaceOutput.f90; spherical
    ! build only). (Not between the strings above: Sub_MPI packs those as one
    ! block from ctrl%job.)
    logical             :: surface_output
    ! The forward configuration (SFF or not, and its primary) as the namelist
    ! gives it, per group: sff_keys(0) is &forward (every transmitter type),
    ! sff_keys(1:) are &forward_mt, &forward_csem, &forward_tide,
    ! &forward_global and &forward_sff. Keys left out stay unset
    ! (SFF_UNSET, SFF_set = .false.); 3D_MT/SFFConfig.f90 resolves them.
    ! Packed separately from the fields above (Sub_MPI.f90).
    type(sff_keys_t)    :: sff_keys(0:SFF_NGROUPS)
  end type userdef_control

  ! Increment these when adding a new field to userdef_control
  ! These are used in Sub_MPI.f90 to pack/send/recieve the userdef_control
  ! package.
  integer, parameter :: USER_CTRL_N_STRINGS = 36
  integer, parameter :: USER_CTRL_N_INTEGERS = 2
  integer, parameter :: USER_CTRL_N_FLOAT_DOUBLES =  3
  integer, parameter :: USER_CTRL_N_LOGICALS = 4

Contains

  ! Initialize userCtrl. The defaults are not empty strings.
  ! This is because the inquire statements with empty file names
  ! are not understood on IBM machines.

  subroutine initUserCtrl(ctrl)

  	type(userdef_control), intent(out)   :: ctrl

    character(8) date
    character(10) time
  	integer(4) pid

  	ctrl%job = ''
  	ctrl%rFile_invCtrl = 'n'
  	ctrl%rFile_fwdCtrl = 'n'
  	ctrl%wFile_MPI = 'n'
  	ctrl%rFile_Config = 'n'
  	ctrl%rFile_Grid = 'n'
  	ctrl%wFile_Grid = 'n'
  	ctrl%rFile_Model = 'n'
  	ctrl%wFile_Model = 'n'
   	ctrl%rFile_Model1D = 'n'
  	ctrl%rFile_Data = 'n'
  	ctrl%wFile_Data = 'n'
  	ctrl%rFile_dModel = 'n'
  	ctrl%wFile_dModel = 'n'
  	ctrl%rFile_EMrhs = 'n'
    ctrl%wFile_EMrhs = 'n'
    ctrl%rFile_EMsoln = 'n'
  	ctrl%wFile_EMsoln = 'n'
  	ctrl%rFile_Prior = 'n'
  	ctrl%wFile_Sens = 'n'
  	ctrl%rFile_Cov = 'n'
    ctrl%esoln_output = 'ALL'
    ctrl%surface_output = .false.
#ifdef HDF5
    ctrl%data_input_format ='HDF5'
    ctrl%data_output_format ='HDF5'
    ctrl%model_input_format = 'HDF5'
    ctrl%model_output_format = 'HDF5'
#else
    ctrl%data_input_format ='ASCII'
    ctrl%data_output_format ='ASCII'
    ctrl%model_input_format = 'WS'
    ctrl%model_output_format = 'WS'
#endif
    ctrl%efield_input_format = 'ASCII'
    ctrl%efield_output_format = 'ASCII'
    ctrl%jacobian_output_format = 'ASCII'
  	ctrl%search = 'NLCG'
  	ctrl%option = 'J'
  	ctrl%lambda = 10.
  	ctrl%eps = 1.0e-7
  	ctrl%delta = 0.05
    ! 1 for AR (default), 2 for H2 (Bi-Helmholtz)
    ctrl%CovType = 1
    ctrl%output_level = 3
	  ctrl%prefix = 'n'
	  ctrl%storeSolnsInFile = .false.
    ctrl%sff_keys(:) = sff_keys_t()
    ctrl%primary_solver = 'S1'
    ctrl%source_convention = 'auto'
    ctrl%primary_output = 'off'
    ctrl%average_rule = 'boundary'
    ctrl%primary_surface_output = .false.
    ctrl%primary_qresponse_output = .false.

    ! Using process ID in MPI output file name has the advantage that
    ! the user may run several instances of the program in one directory
    ! simultaneously. Unfortunately, getpid is one of the portability
    ! routines that is not universally supported. Use start time instead.
    ! pid = getpid()
    ! write(ctrl%wFile_MPI,'(a13,i6.6,a5)') 'Nodes_Status_',pid,'.info'

    call date_and_time(date,time)
    write(ctrl%wFile_MPI,'(a13,a8,a1,a10,a5)') 'Nodes_Status_',date,'T',time,'.info'

  end subroutine initUserCtrl

  subroutine parseArgs(program,ctrl)

     character(1)     :: job
     integer (kind=4) :: iargc, narg, k
     integer (kind=4) :: nOptArgs, optArgSize
     integer          :: istat
     logical          :: exists
     character*80  gridType, header,arg, verbose, paramtype
     character*80, dimension(:), pointer :: temp
     character(*), intent(in)            :: program
     type(userdef_control), intent(out)  :: ctrl
     logical :: res

     write(*,*) 'Copyright (c) 2004-2014 Oregon State University'
     write(*,*) 'AUTHORS  Gary Egbert, Anna Kelbert & Naser Meqbel'
     write(*,*) 'College of Earth, Ocean and Atmospheric Sciences'
     write(*,*)

     call initUserCtrl(ctrl)

     !  parse command line ...  for now just uses first argument
     !   to set job
     narg = iargc()

     !  quick fix against compilers which add additional parameters to mpirun;
     !   only read the first argument with a dash, or the argument -v followed
     !   by the verbose level; ignore the others
     verbose = 'regular'
     if(narg .gt. 1) then
        k=1
        nOptArgs = 0
        search_arg: &
        do
            k=k+1
            if (k .eq. narg) exit  search_arg
            call getarg(k, arg)

            if(arg(1:1).eq.'-') then
                ! Set `optArgSize` to the number of argument parts: e.g. `-P [file_prefix]`
                ! has an optArgSize == 2, one part for the `-P` and one part for `[file_prefix]`.
                if (arg(2:2).eq.'v') then
                    call getarg(k+1, verbose)
                    optArgSize = 2
                end if

                if (arg(2:2) .eq. 'P') then
                    call getarg(k+1, ctrl % prefix)
                    ctrl % storeSolnsInFile = .true.
                    optArgSize = 2
                end if

                nOptArgs = nOptArgs + optArgSize
            end if
        end do search_arg
        narg = narg - nOptArgs
     end if

	 !  set the level of output based on the user input
	 select case (verbose)
	 case ('debug')
	   print *,'Output all information including debugging lines.'
	   ctrl%output_level = 5
	 case ('full')
	   print *,'Output full information to screen and to files.'
	   ctrl%output_level = 4
	 case ('regular')
	   print *,'Output information to files, and progress report to screen (default).'
	   ctrl%output_level = 3
	 case ('compact')
	   print *,'Output information to files, and compact summary to screen.'
	   ctrl%output_level = 2
	 case ('result')
	   print *,'Output minimal information to files, and result to screen.'
	   ctrl%output_level = 1
	 case ('none')
	   print *,'Output nothing at all except result to screen and to files.'
	   ctrl%output_level = 0
	 case default
	   ctrl%output_level = 3
	 end select

     if(narg .gt. 0) then
        call getarg(1,arg)
        if(arg(1:1).eq.'-') job = arg(2:2)
     else
        write(*,*) 'Usage: ',trim(program),' -[job] [args]'
        write(*,*)
        write(*,*) '[READ_WRITE]'
        write(*,*) ' -R  rFile_Model rFile_Data [wFile_Model wFile_Data]'
        write(*,*) '  Reads your input files and checks them for validity;'
        write(*,*) '  optionally also writes them out'
        write(*,*) '[FORWARD]'
        write(*,*) ' -F  rFile_Model rFile_Data wFile_Data [wFile_EMsoln rFile_fwdCtrl]'
        write(*,*) '  Calculates the predicted data and saves the EM solution'
        write(*,*) '[SECONDARY_FIELD]'
        write(*,*) ' -E  rFile_Model rFile_Model1D rFile_EMsoln1D rFile_Data wFile_Data ... '
        write(*,*) '  Calculates the predicted data and saves the EM solution'
        write(*,*) '      using the primary field E1D defined on grid edges'
        write(*,*) '      from an external file rFile_EMsoln. Unless BCs are supplied,'
        write(*,*) '      will set them to zero to accommodate secondary field formulation.'
        write(*,*) '      rFile_Model1D is assumed to store the primary conductivity'
        write(*,*) '      that was used to compute the primary field E1D.'
        write(*,*) '      Total field E = E1D + dE is evaluated and output.'
        write(*,*) '      Spherical build: rFile_EMsoln1D may instead be a source .prm'
        write(*,*) '      (global1d "Format: harmonic"); the primary is then computed'
        write(*,*) '      from it, and rFile_Model1D may be ''average'' (the depth'
        write(*,*) '      average of rFile_Model).'
        write(*,*) '[INVERSE]'
        write(*,*) ' -I NLCG rFile_Model rFile_Data [lambda eps]'
        write(*,*) '  Here, lambda = the initial damping parameter for inversion'
        write(*,*) '           eps = misfit tolerance for the forward solver'
        write(*,*) 'OR'
        write(*,*) ' -I NLCG rFile_Model rFile_Data [rFile_invCtrl rFile_fwdCtrl]'
        write(*,*) '  Optionally, may also supply'
        write(*,*) '      the model covariance configuration file   [rFile_Cov]'
        write(*,*) '      the starting model parameter perturbation [rFile_dModel]'
        write(*,*) '  Runs an inverse search to yield an inverse model at every iteration'
        write(*,*) '  NOTE: NLCG can be replaced with DCG or LBFGS to '
        write(*,*) '      select a different inverse algorithm'
        write(*,*) '[COMPUTE_J]'
        write(*,*) ' -J  rFile_Model rFile_Data wFile_Sens [rFile_fwdCtrl]'
        write(*,*) '  Calculates and saves the full J(acobian)'
        write(*,*) '[MULT_BY_J]'
        write(*,*) ' -M  rFile_Model rFile_dModel rFile_Data wFile_Data [rFile_fwdCtrl]'
        write(*,*) '  Multiplies a model by J to create a data vector'
        write(*,*) '[MULT_BY_J_T]'
        write(*,*) ' -T  rFile_Model rFile_Data wFile_dModel [rFile_fwdCtrl]'
        write(*,*) '  Multiplies a data vector by J^T to create a model'
        write(*,*) '[MULT_BY_J_T_multi_Tx]'
        write(*,*) ' -x  rFile_Model rFile_Data wFile_dModel [rFile_fwdCtrl]'
        write(*,*) '  Multiplies a data vector by J^T to output models for each transmitter'
        write(*,*) '[APPLY_COV]'
        write(*,*) ' -C FWD rFile_Model wFile_Model [rFile_Cov [rFile_Prior]]'
        write(*,*) '  Applies the model covariance to produce a smooth model output'
        write(*,*) '  Optionally, also specify the prior model to compute resistivities'
        write(*,*) '  from model perturbation: m = C_m^{1/2} \\tilde{m} + m_0'
        write(*,*) '[DATA_FROM_E]'
        write(*,*) ' -d  rFile_Model rFile_Data rFile_EMsoln wFile_Data [wFile_EMrhs]'
        write(*,*) '  Reads your input files to set up the grid and data functionals;'
        write(*,*) '  computes the data functionals from the supplied electric field'
        write(*,*) '[EXTRACT_BC]'
        write(*,*) ' -b rFile_Model rFile_Data wFile_EMrhs [rFile_fwdCtrl]'
        write(*,*) '  Initializes the forward solver and extracts the boundary conditions,'
        write(*,*) '  writes to file.'
        write(*,*) '[TEST_GRAD]'
        write(*,*) ' -g  rFile_Model rFile_Data rFile_dModel [rFile_fwdCtrl rFile_EMrhs]'
        write(*,*) '  Runs the ultimate test of the gradient computation based on'
        write(*,*) '  Taylor series approximation.'
        write(*,*) '[TEST_ADJ]'
        write(*,*) ' -A  J rFile_Model rFile_dModel rFile_Data [wFile_Model wFile_Data]'
        write(*,*) '  Tests the equality d^T J m = m^T J^T d for any model and data.'
        write(*,*) '  Optionally, outputs J m and J^T d.'
        write(*,*) '[TEST_SENS]'
        write(*,*) ' -S  rFile_Model rFile_dModel rFile_Data wFile_Data [rFile_fwdCtrl]'
        write(*,*) '  Multiplies by the full Jacobian, row by row, to get d = J m.'
        write(*,*) '  Compare to the output of [MULT_BY_J] to test [COMPUTE_J]'
        write(*,*) '[GEN_NAMELIST]'
        write(*,*) ' -N'
        write(*,*) '  Generate the optional namelist into the current directory (namelist.modem.nl).'
        write(*,*)
        write(*,*) 'Optional final argument -v [debug|full|regular|compact|result|none]'
        write(*,*) 'indicates the desired level of output to screen and to files.'
        write(*,*)
        call ModEM_abort()
     endif

     ! extract all following command line arguments
     allocate(temp(1:narg-1))
     do k = 1,narg-1
       call getarg(k+1,temp(k))
     end do

     ! write feedback to standard output for records
     if (narg > 1) then
        write(6,*) 'Running job -',job,' with command line options:'
        do k = 1,narg-1
          ! write(6,'(x1a)',advance='no') trim(temp(k)) ! old format
          write(6,'(x,A)',advance='no') trim(temp(k))
        end do
        write(6,*)
        write(6,*)
     end if

     ! set narg to the number of actual arguments (after the job is specified)
     narg = narg-1

     select case (job)

      case (READ_WRITE) !R
        if (narg < 2) then
           call errStop('Usage: -R  rFile_Model rFile_Data [wFile_Model wFile_Data]')
        else
	       ctrl%rFile_Model = temp(1)
	       ctrl%rFile_Data = temp(2)
	    end if
	    if (narg > 2) then
	       ctrl%wFile_Model = temp(3)
	    end if
	    if (narg > 3) then
	       ctrl%wFile_Data = temp(4)
	    end if

      case (FORWARD) !F
        if (narg < 3) then
           write(0,*) 'Usage: -F  rFile_Model rFile_Data wFile_Data [wFile_EMsoln rFile_fwdCtrl rFile_EMrhs]'
           write(0,*)
           write(0,*) 'Here, rFile_fwdCtrl is the forward solver control file in the format'
           write(0,*)
           write(0,*) 'Number of QMR iters per divergence correction : 40'
           write(0,*) 'Maximum number of divergence correction calls : 20'
           write(0,*) 'Maximum number of divergence correction iters : 100'
           write(0,*) 'Misfit tolerance for EM forward solver        : 1.0e-7'
           write(0,*) 'Misfit tolerance for EM adjoint solver        : 1.0e-7'
           write(0,*) 'Misfit tolerance for divergence correction    : 1.0e-5'
           write(0,*) 'Optional EM solution file name for nested BC  : nested.esoln'
           write(0,*)
           write(0,*) 'To specify air layers, append one of these three options. Default ''mirror 10 3. 30.'' '
           write(0,*)
           write(0,*) 'Option 1:'
           write(0,*) 'Air layers mirror|fixed height|read from file : mirror'
           write(0,*) 'Number of air layers and min top dz in km     : 10 3. 30.'
           write(0,*)
           write(0,*) 'Option 2:'
           write(0,*) 'Air layers mirror|fixed height|read from file : fixed height'
           write(0,*) 'Number of air layers and max height in km     : 12 1000.'
           write(0,*)
           write(0,*) 'Option 3:'
           write(0,*) 'Air layers mirror|fixed height|read from file : read from file'
           write(0,*) 'Number of air layers and dz top to bottom km  : 10 500. 200. 100. 50. 20. 10. 5. 2. 1. 0.5'
           write(0,*)
           write(0,*) 'Different solvers are available; QMR and BICG in all versions of 3D MT;'
           write(0,*) 'For matrix-free version (default), QMR is recommended. Otherwise, BICG.'
           write(0,*)
           write(0,*) 'Forward solver method PCG|QMR|TFQMR|BICG      : QMR'
           call ModEM_abort()
        else
	       ctrl%rFile_Model = temp(1)
	       ctrl%rFile_Data = temp(2)
	       ctrl%wFile_Data = temp(3)
	    end if
	    if (narg > 3) then
	       ctrl%wFile_EMsoln = temp(4)
	    end if
	    if (narg > 4) then
	       ctrl%rFile_fwdCtrl = temp(5)
	    end if
	    if (narg > 5) then
	       ctrl%rFile_EMrhs = temp(6)
	    end if

      case (SECONDARY_FIELD) !E
        if (narg < 5) then
           write(0,*) 'Usage: -F  rFile_Model rFile_Data wFile_Data [wFile_EMsoln rFile_fwdCtrl rFile_EMrhs]'
           write(0,*)
           write(0,*) 'or, for the secondary field formulation, use the command'
           write(0,*)
           write(0,*) '       -E  rFile_Model rFile_Model1D rFile_EMsoln1D rFile_Data wFile_Data ...'
           write(0,*)
           write(0,*) 'where rFile_EMsoln specifies the primary field E1D for some 1D model. Then, can use'
           write(0,*) '(sigma-sigma1d)*E1D for the interior source. This option sets BCs to zero.'
           write(0,*) 'Note that the primary field does not have to be 1D; use for any general sources.'
           write(0,*) 'Assumes the primary field on the same grid as model and at the correct frequencies.'
           write(0,*) 'Spherical build: rFile_EMsoln1D may instead be a source .prm (a global1d harmonic'
           write(0,*) 'source file, "Format: harmonic ..."): the primary is then computed from it, with'
           write(0,*) '&primary1d source_convention (default LWS), and rFile_Model1D may be ''average'''
           write(0,*) '(the depth average of rFile_Model).'
           write(0,*)
           write(0,*) 'Here, rFile_fwdCtrl is the forward solver control file in the format'
           write(0,*)
           write(0,*) 'Number of QMR iters per divergence correction : 40'
           write(0,*) 'Maximum number of divergence correction calls : 20'
           write(0,*) 'Maximum number of divergence correction iters : 100'
           write(0,*) 'Misfit tolerance for EM forward solver        : 1.0e-7'
           write(0,*) 'Misfit tolerance for EM adjoint solver        : 1.0e-7'
           write(0,*) 'Misfit tolerance for divergence correction    : 1.0e-5'
           write(0,*) 'Optional EM solution file name for nested BC  : nested.esoln'
           write(0,*)
           write(0,*) 'To specify air layers, append one of these three options. Default ''mirror 10 3. 30.'' '
           write(0,*)
           write(0,*) 'Option 1:'
           write(0,*) 'Air layers mirror|fixed height|read from file : mirror'
           write(0,*) 'Number of air layers and min top dz in km     : 10 3. 30.'
           write(0,*)
           write(0,*) 'Option 2:'
           write(0,*) 'Air layers mirror|fixed height|read from file : fixed height'
           write(0,*) 'Number of air layers and max height in km     : 12 1000.'
           write(0,*)
           write(0,*) 'Option 3:'
           write(0,*) 'Air layers mirror|fixed height|read from file : read from file'
           write(0,*) 'Number of air layers and dz top to bottom km  : 10 500. 200. 100. 50. 20. 10. 5. 2. 1. 0.5'
           write(0,*)
           write(0,*) 'Different solvers are available; QMR and BICG in all versions of 3D MT'
           write(0,*) 'For matrix-free version (default), QMR is recommended. Otherwise, BICG.'
           write(0,*)
           write(0,*) 'Forward solver method PCG|QMR|TFQMR|BICG      : QMR'
           call ModEM_abort()
        else
	       ctrl%rFile_Model = temp(1)
          ctrl%rFile_Model1D = temp(2)
	       ctrl%rFile_EMsoln = temp(3)
          ctrl%rFile_Data = temp(4)
	       ctrl%wFile_Data = temp(5)
	    end if
	    if (narg > 5) then
	       ctrl%wFile_EMsoln = temp(6)
	    end if
	    if (narg > 6) then
	       ctrl%rFile_fwdCtrl = temp(7)
	    end if
       if (narg > 7) then
          ctrl%rFile_EMrhs = temp(8)
       end if

      case (COMPUTE_J) ! J
        if (narg < 3) then
           write(0,*) 'Usage: -J  rFile_Model rFile_Data wFile_Sens [rFile_fwdCtrl]'
           call ModEM_abort()
        else
	       ctrl%rFile_Model = temp(1)
	       ctrl%rFile_Data = temp(2)
	       ctrl%wFile_Sens = temp(3)
	    end if
	    if (narg > 3) then
	       ctrl%rFile_fwdCtrl = temp(4)
	    end if

      case (MULT_BY_J) ! M
        if (narg < 4) then
           call errStop('Usage: -M  rFile_Model rFile_dModel rFile_Data wFile_Data [rFile_fwdCtrl]')
        else
	       ctrl%rFile_Model = temp(1)
	       ctrl%rFile_dModel = temp(2)
	       ctrl%rFile_Data = temp(3)
	       ctrl%wFile_Data = temp(4)
	    end if
	    if (narg > 4) then
	       ctrl%rFile_fwdCtrl = temp(5)
	    end if

      case (MULT_BY_J_T) ! T
        if (narg < 3) then
           call errStop('Usage: -T  rFile_Model rFile_Data wFile_dModel [rFile_fwdCtrl]')
        else
	       ctrl%rFile_Model = temp(1)
	       ctrl%rFile_Data = temp(2)
	       ctrl%wFile_dModel = temp(3)
	    end if
	    if (narg > 3) then
	       ctrl%rFile_fwdCtrl = temp(4)
	    end if

      case (MULT_BY_J_T_multi_Tx) ! x
        if (narg < 3) then
           call errStop('Usage: -x  rFile_Model rFile_Data wFile_dModel [rFile_fwdCtrl]')
        else
	       ctrl%rFile_Model = temp(1)
	       ctrl%rFile_Data = temp(2)
	       ctrl%wFile_dModel = temp(3)
	    end if
	    if (narg > 3) then
	       ctrl%rFile_fwdCtrl = temp(4)
	    end if

      case (INVERSE) ! I
        if (narg < 3) then
           write(0,*) 'Usage: -I NLCG rFile_Model rFile_Data [lambda eps]'
           write(0,*)
           write(0,*) 'Here, lambda = the initial damping parameter for inversion'
           write(0,*) '         eps = misfit tolerance for the forward solver'
           write(0,*) 'OR'
           write(0,*) 'Usage: -I NLCG rFile_Model rFile_Data [rFile_invCtrl rFile_fwdCtrl]'
           write(0,*)
           write(*,*) 'NOTE: NLCG can be replaced with DCG, LBFGS or NLCG_DIST to '
           write(*,*) '      select a different inverse algorithm'
           write(0,*)
           write(0,*) 'Here, rFile_invCtrl = the inversion control file in the format'
           write(0,*)
           write(0,*) 'Model and data output file name    : Example'
           write(0,*) 'Initial damping factor lambda      : 1.'
           write(0,*) 'To update lambda divide by         : 10.'
           write(0,*) 'Initial search step in model units : 100.'
           write(0,*) 'Restart when rms diff is less than : 2.0e-3'
           write(0,*) 'Exit search when rms is less than  : 1.05'
           write(0,*) 'Exit when lambda is less than      : 1.0e-4'
            write(0,*) 'Maximum number of iterations       : 120'
            write(0,*)
            write(0,*) 'For NLCG_DIST, optionally append (any order, by label):'
            write(0,*) 'Distortion damping factor nu       : 0.1'
            write(0,*) 'Distortion output filename         : distortion.dat'
            write(0,*) 'Reference distortion filename      :'
            write(0,*) 'Distortion type (full|diag)        : full'
            write(0,*)
            write(0,*) 'NOTE: change the maximum number of iterations to '
           write(0,*) '    a value < 20 if DCG is the inverse algorithm'
           write(0,*)
           write(0,*) '      rFile_fwdCtrl = the forward solver control file in the format'
           write(0,*)
           write(0,*) 'Number of QMR iters per divergence correction : 40'
           write(0,*) 'Maximum number of divergence correction calls : 20'
           write(0,*) 'Maximum number of divergence correction iters : 100'
           write(0,*) 'Misfit tolerance for EM forward solver        : 1.0e-7'
           write(0,*) 'Misfit tolerance for EM adjoint solver        : 1.0e-7'
           write(0,*) 'Misfit tolerance for divergence correction    : 1.0e-5'
           write(0,*) 'Optional EM solution file name for nested BC  : nested.esoln'
           write(0,*) 'Air layers mirror|fixed height|read from file : fixed height'
           write(0,*) 'Number of air layers and max height in km     : 12 1000'
           write(0,*) 'Forward solver method PCG|QMR|TFQMR|BICG      : QMR'
           write(0,*)
            write(0,*) 'The covariance backend is selected by the covariance file itself:'
            write(0,*) '  line 17 of the 16-line header gives "Nx Ny NzEarth <CovType>" with'
            write(0,*) '  CovType=1 (AR, default) or CovType=2 (H2 / Bi-Helmholtz).'
            write(0,*) '  AR cov file format: 16-line header, N, Sx/Sy/Sz/S blocks, mask.'
            write(0,*) '  H2 cov file format: 16-line header, CovType=2, Nx Ny NzEarth,'
            write(0,*) '    kappa (dimensionless, cells), pcg_tol, pcg_maxIt, mask blocks.'
            write(0,*)
            write(0,*) 'Optionally, may also supply'
           write(0,*)
           write(0,*) '      rFile_Cov     = the model covariance configuration file'
           write(0,*) '      rFile_dModel  = the starting model parameter perturbation'
           write(0,*)
           write(0,*) 'Optional final arguments:'
           write(0,*) ' -v [debug|full|regular|compact|result|none]'
           write(0,*) '   indicates the desired level of output to screen and to files'
           write(0,*)
#ifdef MPI
           write(0,*) ' -P [file_prefix]'
           write(0,*) '   indicates that the partial solutions should be stored as '
           write(0,*) '   temporary files on disk rather in memory with file prefix'
           write(0,*) '   [file_prefix]'
           write(0,*)
#endif
           call ModEM_abort()
        else
           ctrl%search = temp(1)
           select case (ctrl%search)
           case ('NLCG','DCG','Hybrid','LBFGS','NLCG_DIST')
               	! write(0,*) 'Inverse search ',trim(ctrl%search),' selected.'
           case default
		call errStop('Unknown inverse search. Usage: -I [NLCG | DCG | Hybrid | LBFGS | NLCG_DIST]')
           end select
	       ctrl%rFile_Model = temp(2)
	       ctrl%rFile_Data = temp(3)
	    end if
	    if (narg > 3) then
          read(temp(4),*,iostat=istat) ctrl%lambda
          res=is_letter(temp(4))
          if (res) then
            ! check for the inverse solver configuration file
            ctrl%rFile_invCtrl = temp(4)
            inquire(FILE=ctrl%rFile_invCtrl,EXIST=exists)
            if (.not. exists) then
            	! problem - invalid argument
		call errStop('Please specify a valid inverse control file or damping parameter')
            end if
          end if
        end if
        if (narg > 4) then
          read(temp(5),*,iostat=istat) ctrl%eps
          res=is_letter(temp(5))
          if (res) then
            ! check for the forward solver configuration file
            ctrl%rFile_fwdCtrl = temp(5)
            inquire(FILE=ctrl%rFile_fwdCtrl,EXIST=exists)
            if (.not. exists) then
            	! problem - invalid argument
		call errStop('Please specify a valid forward solver control file or misfit tolerance')
            end if
          end if
        end if
	    if (narg > 5) then
	       ctrl%rFile_Cov = temp(6)
	    end if
        if (narg > 6) then
            ! check for the optional starting model file
            ctrl%rFile_dModel = temp(7)
            inquire(FILE=ctrl%rFile_dModel,EXIST=exists)
            if (.not. exists) then
            	! problem - invalid argument
		call errStop('Please specify a valid starting model file')
            end if
        end if

      case (APPLY_COV) ! C
        if (narg < 3) then
           write(0,*) 'Usage: -C [FWD|INV] rFile_Model wFile_Model [rFile_Cov [rFile_Prior]]'
           write(0,*)
           write(0,*) ' -C FWD rFile_Model wFile_Model [rFile_Cov [rFile_Prior]]'
           write(0,*) '  Applies the model covariance to produce a smooth model output'
           write(0,*) '  Optionally, also specify the prior model to compute resistivities'
           write(0,*) '  from model perturbation: m = C_m^{1/2} \\tilde{m} + m_0'
           write(0,*)
           write(0,*) ' -C INV rFile_Model wFile_Model [rFile_Cov [rFile_Prior]]'
           write(0,*) '  Applies the inverse of model covariance (if implemented)'
           write(0,*) '  Optionally, also specify the prior model to compute starting'
           write(0,*) '  perturbation for the inversion: \\tilde{m} = C_m^{-1/2} (m - m_0)'
           write(0,*) '  WARNING: may be poorly conditioned if the smoothing is too strong;'
           write(0,*) '  always check your model for white noise after using this option.'
           write(0,*)
           write(0,*) 'Note -C options can be run in serial only.'
           write(0,*) 'The covariance backend is selected by the covariance file itself:'
           write(0,*) '  line 17 of the 16-line header gives "Nx Ny NzEarth <CovType>" with'
           write(0,*) '  CovType=1 (AR, default) or CovType=2 (H2 / Bi-Helmholtz).'
           write(0,*) '  AR cov file format: 16-line header, N, Sx/Sy/Sz/S blocks, mask.'
           write(0,*) '  H2 cov file format: 16-line header, CovType=2, Nx Ny NzEarth,'
           write(0,*) '    kappa (dimensionless, cells), pcg_tol, pcg_maxIt, mask blocks.'
           write(0,*)
            write(0,*) 'The covariance backend (CovType) is read from the covariance'
           write(0,*) 'file; legacy 3-value headers default to CovType=1 (AR).'
            call ModEM_abort()
        else
        ctrl%option = temp(1)
	    ctrl%rFile_Model = temp(2)
	    ctrl%wFile_Model = temp(3)
        end if
        if (narg > 3) then
            ctrl%rFile_Cov = temp(4)
        end if
        if (narg > 4) then
            ctrl%rFile_Prior = temp(5)
        end if

      case (DATA_FROM_E) ! d
        if (narg < 4) then
           write(0,*) 'Usage: -d  rFile_Model rFile_Data rFile_EMsoln wFile_Data [wFile_EMrhs wFile_EMsoln]'
           write(0,*)
           write(0,*) '  Reads your input files to set up the grid and data functionals;'
           write(0,*) '  computes the data functionals from the supplied electric field'
           write(0,*) '  Optionally writes out the BCs extracted from the electric field.'
           write(0,*) '  Optionally also writes back the electric field for debugging.'
           call ModEM_abort()
        else
            ctrl%rFile_Model = temp(1)
            ctrl%rFile_Data = temp(2)
            ctrl%rFile_EMsoln = temp(3)
            ctrl%wFile_Data = temp(4)
            if (narg > 4) then
                ctrl%wFile_EMrhs = temp(5)
            end if
            if (narg > 5) then
                ctrl%wFile_EMsoln = temp(6)
            end if
        end if

      case (EXTRACT_BC) ! b
        if (narg < 3) then
           write(0,*) 'Usage: -b  rFile_Model rFile_Data wFile_EMrhs [rFile_fwdCtrl]'
           write(0,*)
           write(0,*) '  Initializes the forward solver and extracts the boundary conditions,'
           write(0,*) '  writes to file.'
           call ModEM_abort()
        else
            ctrl%rFile_Model = temp(1)
            ctrl%rFile_Data = temp(2)
            ctrl%wFile_EMrhs = temp(3)
            if (narg > 3) then
                ctrl%rFile_fwdCtrl = temp(4)
            end if
        end if

      case (TEST_GRAD) !g
        if (narg < 3) then
           write(0,*) 'Usage: -g  rFile_Model rFile_Data rFile_dModel [rFile_fwdCtrl rFile_EMrhs]'
           write(0,*)
           write(0,*) '  The ultimate test of the gradient computations. Based on the Taylor'
           write(0,*) '  series approximation:'
           write(0,*) '  Compute f(m0+dm) - f(m0)'
           write(0,*) '  Compute df/dm|_m0 x dm as a dot product'
           write(0,*) '  Compare the two resultant scalars'
           write(0,*)
           call ModEM_abort()
        else
           ctrl%rFile_Model = temp(1)
           ctrl%rFile_Data = temp(2)
           ctrl%rFile_dModel = temp(3)
        end if
        if (narg > 3) then
           ctrl%rFile_fwdCtrl = temp(4)
        end if
        if (narg > 4) then
           ctrl%rFile_EMrhs = temp(5)
        end if

      case (TEST_ADJ) ! A
        if (narg < 3) then
           write(0,*) 'Usage: Test the adjoint implementation for each of the critical'
           write(0,*) '       operators in J = L S^{-1} P + Q'
           write(0,*)
           write(0,*) '-A J rFile_Model rFile_dModel rFile_Data [wFile_Model wFile_Data rFile_fwdCtrl]'
           write(0,*) ' Tests the equality d^T J m = m^T J^T d for any model and data.'
           write(0,*) ' Optionally, outputs J m and J^T d.'
           write(0,*)
           write(0,*) '-A L rFile_Model rFile_EMsoln rFile_Data [wFile_EMrhs wFile_Data rFile_fwdCtrl]'
           write(0,*) ' Tests the equality d^T L e = e^T L^T d for any EMsoln and data.'
           write(0,*) ' Optionally, outputs L e and L^T d.'
           write(0,*)
           write(0,*) '-A S rFile_Model rFile_EMrhs rFile_Data [wFile_EMsoln rFile_fwdCtrl]'
           write(0,*) ' Tests the equality b^T S^{-1} b = b^T (S^{-1})^T b for any EMrhs.'
           write(0,*) ' For simplicity, use one EMrhs for forward and transpose solvers.'
           write(0,*) ' Data file only needed to set up dictionaries.'
           write(0,*) ' Optionally, outputs e = S^{-1} b.'
           write(0,*)
           write(0,*) '-A P rFile_Model rFile_dModel rFile_EMsoln rFile_Data [wFile_Model wFile_EMrhs]'
           write(0,*) ' Tests the equality e^T P m = m^T P^T e for any EMsoln and data.'
           write(0,*) ' The data template isn''t needed here except to set up the transmitters.'
           write(0,*) ' Optionally, outputs P m and P^T e.'
           write(0,*)
           write(0,*) '-A Q rFile_Model rFile_dModel rFile_Data [wFile_Model wFile_Data rFile_fwdCtrl]'
           write(0,*) ' Tests the equality d^T Q m = m^T Q^T d for any model and data.'
           write(0,*) ' Optionally, outputs Q m and Q^T d.'
           write(0,*)
           write(0,*) '-A O rFile_Model rFile_Data [rFile_fwdCtrl]'
           write(0,*) ' Tests all intermediate operators: grad, curl, div and grid elements.'
           write(0,*)
           write(0,*) 'Finally, generates random 5% perturbations, if implemented:'
           write(0,*) ' -A  m rFile_Model wFile_Model [delta]'
           write(0,*) ' -A  d rFile_Data wFile_Data [delta]'
           write(0,*) ' -A  e rFile_Model rFile_Data rFile_EMsoln wFile_EMsoln [delta rFile_fwdCtrl]'
           write(0,*) ' -A  b rFile_Model rFile_Data rFile_EMrhs wFile_EMrhs [delta rFile_fwdCtrl]'
           call ModEM_abort()
        else
           ctrl%option = temp(1)
           ctrl%delta = 0.05
           select case (ctrl%option)
           ! tests of adjoint implementation ...
           case ('J')
                ctrl%rFile_Model = temp(2)
                ctrl%rFile_dModel = temp(3)
                ctrl%rFile_Data = temp(4)
                if (narg > 4) then
                    ctrl%wFile_Model = temp(5)
                endif
                if (narg > 5) then
                    ctrl%wFile_Data = temp(6)
                endif
                if (narg > 6) then
                    ctrl%rFile_fwdCtrl = temp(7)
                endif
           case ('L')
                ctrl%rFile_Model = temp(2)
                ctrl%rFile_EMsoln = temp(3)
                ctrl%rFile_Data = temp(4)
                if (narg > 4) then
                    ctrl%wFile_EMrhs = temp(5)
                endif
                if (narg > 5) then
                    ctrl%wFile_Data = temp(6)
                endif
                if (narg > 6) then
                    ctrl%rFile_fwdCtrl = temp(7)
                endif
           case ('S')
                ctrl%rFile_Model = temp(2)
                ctrl%rFile_EMrhs = temp(3)
                ctrl%rFile_Data = temp(4)
                if (narg > 4) then
                    ctrl%wFile_EMsoln = temp(5)
                endif
                if (narg > 5) then
                    ctrl%rFile_fwdCtrl = temp(6)
                endif
           case ('P')
                ctrl%rFile_Model = temp(2)
                ctrl%rFile_dModel = temp(3)
                ctrl%rFile_EMsoln = temp(4)
                if (narg < 5) then
                    write(0,*) 'Usage: -P rFile_Model rFile_dModel rFile_EMsoln rFile_Data [wFile_Model wFile_EMrhs rFile_fwdCtrl]'
                    write(0,*) 'Please specify data template file to set up the transmitter dictionary'
                    call ModEM_abort()
                endif
                ctrl%rFile_Data = temp(5)
                if (narg > 5) then
                    ctrl%wFile_Model = temp(6)
                endif
                if (narg > 6) then
                    ctrl%wFile_EMrhs = temp(7)
                endif
                if (narg > 7) then
                    ctrl%rFile_fwdCtrl = temp(8)
                endif
           case ('Q')
                ctrl%rFile_Model = temp(2)
                ctrl%rFile_dModel = temp(3)
                ctrl%rFile_Data = temp(4)
                if (narg > 4) then
                    ctrl%wFile_Model = temp(5)
                endif
                if (narg > 5) then
                    ctrl%wFile_Data = temp(6)
                endif
                if (narg > 6) then
                    ctrl%rFile_fwdCtrl = temp(7)
                endif
           case ('O')
                ctrl%rFile_Model = temp(2)
                ctrl%rFile_Data = temp(3)
                if (narg > 3) then
                    ctrl%rFile_fwdCtrl = temp(4)
                endif
           ! random perturbations ... in principle, shouldn't need model and data
           ! to create random solution and RHS. But using these to create dictionaries.
           ! This is an artifact of reading routines and can later be fixed.
           case ('m')
                ctrl%rFile_Model = temp(2)
                ctrl%wFile_Model = temp(3)
                if (narg > 3) then
                    read(temp(4),*,iostat=istat) ctrl%delta
                endif
           case ('d')
                ctrl%rFile_Data = temp(2)
                ctrl%wFile_Data = temp(3)
                if (narg > 3) then
                    read(temp(4),*,iostat=istat) ctrl%delta
                endif
           case ('e')
                ctrl%rFile_Model = temp(2)
                ctrl%rFile_Data = temp(3)
                ctrl%rFile_EMsoln = temp(4)
                ctrl%wFile_EMsoln = temp(5)
                if (narg > 5) then
                    read(temp(6),*,iostat=istat) ctrl%delta
                endif
                if (narg > 6) then
                    ctrl%rFile_fwdCtrl = temp(7)
                endif
           case ('b')
                ctrl%rFile_Model = temp(2)
                ctrl%rFile_Data = temp(3)
                ctrl%rFile_EMrhs = temp(4)
                ctrl%wFile_EMrhs = temp(5)
                if (narg > 5) then
                    read(temp(6),*,iostat=istat) ctrl%delta
                endif
                if (narg > 6) then
                    ctrl%rFile_fwdCtrl = temp(7)
                endif
           case default
                call errStop('Unknown operator. Usage: -A [J | L | S | P | Q] OR -A [m | d | e | b]')
           end select
        end if

      case (TEST_SENS) ! S
        if (narg < 4) then
           call errStop('Usage: -S  rFile_Model rFile_dModel rFile_Data wFile_Data [rFile_fwdCtrl wFile_Sens]')
        else
           ctrl%rFile_Model = temp(1)
           ctrl%rFile_dModel = temp(2)
           ctrl%rFile_Data = temp(3)
           ctrl%wFile_Data = temp(4)
        end if
        if (narg > 4) then
           ctrl%rFile_fwdCtrl = temp(5)
        end if
        if (narg > 5) then
           ctrl%wFile_Sens = temp(6)
        end if

      case (GEN_NAMELIST) ! N - Generate the optional namelist - 'hidden' for now
          ! NO-OP - Don't need to do anything here...
      case default
         call errStop('Unknown job. Please check your command line options')

     end select


     deallocate(temp)

     ! save this info for the main program
     ctrl%job = job

  end subroutine parseArgs

  subroutine generate_optional_nml()

     implicit none

     integer :: nl_fid
     logical :: namelist_exists
     character (len=256) :: iomsg
     integer :: iostat

     inquire(file=trim(MODEM_NAMELIST), exist=namelist_exists)
     if (namelist_exists) then
         write(0,*) "Namelist file '", trim(MODEM_NAMELIST), "' already exists"
         write(0,*) "Delete it and re-run this program to overwrite it"
         call ModEM_abort()
     end if

     open(newunit=nl_fid, file=trim(MODEM_NAMELIST), status='new', action='write', iostat=iostat, iomsg=iomsg)
     if (iostat /= 0) then
         write(0,*) "Failed to open namelist '", trim(MODEM_NAMELIST), "': ", trim(iomsg)
         call ModEM_abort()
     end if

     call gen_nml_section_settings(nl_fid)
     call gen_nml_section_io(nl_fid)

     call gen_nml_section_forward(nl_fid)
#ifdef BUILD_SPHERICAL
     call gen_nml_section_primary1d(nl_fid)
#endif

     close(nl_fid)

  end subroutine generate_optional_nml

  subroutine process_optional_namelist(ctrl)

     implicit none
     type(userdef_control), intent(inout)   :: ctrl

     logical :: namelist_exists
     integer :: nl_fid, iostat, ig

     character(len=256) :: iomsg

     inquire(file=trim(MODEM_NAMELIST), exist=namelist_exists)

     if (.not. namelist_exists) then
         ! The namelist doesn't exist, so set defaults (if there are any)
         ! and return
         return
     end if

     write(0,*) "Optional ModEM namelist: '", trim(MODEM_NAMELIST), "' was found! Reading..."

     open(newunit=nl_fid, file=trim(MODEM_NAMELIST), status='old', action='read', iostat=iostat, iomsg=iomsg)
     if (iostat /= 0) then
         write(0,*) "Failed to open namelist '", trim(MODEM_NAMELIST), "': ", trim(iomsg)
         call ModEM_abort()
     end if

     ! The following subroutines *attempt* to read a namelist section.
     ! We should allow namelist sections to appear in any order, and allow the user
     ! to ommit any undesired sections.
     !
     ! So, we should rewind, so ftran can find the section we are asking for.
     call process_nml_section_settings(ctrl, nl_fid)
     rewind(nl_fid) ! Be kind! Rewind!

     call process_nml_section_io(ctrl, nl_fid)
     rewind(nl_fid)

     call process_nml_section_forward(ctrl, nl_fid)
     rewind(nl_fid) 

     ! &forward_mt, &forward_csem, ...: the forward configuration of one
     ! transmitter type each (SFFConfig.f90)
     do ig = 1, SFF_NGROUPS
        call process_nml_section_forward_type(ctrl, nl_fid, ig)
        rewind(nl_fid)
     end do

     ! read in both builds, so that a Cartesian run asking for an internal
     ! primary can be refused with a clear message (Primary1D)
     call process_nml_section_primary1d(ctrl, nl_fid)
     rewind(nl_fid)

     call warn_nml_section_spherical_mt(nl_fid)

     close(nl_fid)

  end subroutine process_optional_namelist

  subroutine process_nml_section_settings(ctrl, nl_fid)

     implicit none

     type (userdef_control), intent(inout) :: ctrl
     integer, intent(in) :: nl_fid

     integer :: iostat
     integer :: output_level_int
     integer :: CovType_int

     ! Namelist - &settings - section
     character (len=80) :: output_level
     character (len=80) :: covariance_type
     character (len=256) :: iomsg

     namelist /settings/ output_level, covariance_type

     output_level = 'regular'
     covariance_type = 'AR'
     CovType_int = ctrl % CovType

     read(nl_fid, nml=settings, iostat=iostat, iomsg=iomsg)
     if (iostat /= 0) then
        ! Returns true if we have read to the EOF. Meaning that the section was not present (iostat == -1)
        if (IS_IOSTAT_END(iostat)) then
             write(0,*) "Optional namelist section '&settings' was not present in ", trim(MODEM_NAMELIST), " skipping..."
             return
        end if

        ! Any other error means we have an error with the namelist
        ! that should be reported to the user
        write(0,*) "ERROR: Processing namelist section '&settings': ", trim(iomsg)
        call ModEM_abort()
     end if

     write(0,*) "Optional namelist section '&settings' was read!"
     ! NOTE: CovType namelist field is accepted but no longer processed.
     ! The covariance backend is now selected by the covariance file itself
     ! (line 17 of the 16-line header: "Nx Ny NzEarth <1|2>").
     if (CovType_int /= ctrl % CovType) then
        write(0,*) 'WARNING: CovType from optional namelist is ignored (set CovType in the covariance file header).'
     end if

     ! Process output_level
     select case (output_level) ! Determine output_level number for comparision in CL arg
         case ('debug')
           output_level_int = 5
         case ('full')
           output_level_int = 4
         case ('regular')
           output_level_int = 3
         case ('compact')
           output_level_int = 2
         case ('result')
           output_level_int = 1
         case ('none')
           output_level_int = 0
         case default
           output_level_int = 3
    end select

    ! Alert the user that we are changing the output level
    if (output_level_int /= ctrl % output_level) then
        ! output_level differs, so override the current setting
         write(0,*) 'WARNING: output_level from optional namelist overrides current output level (including any -V): ', &
             trim(MODEM_NAMELIST)
        select case (output_level)
             case ('debug')
               write(0,*) 'Output all information including debugging lines.'
               ctrl%output_level = 5
             case ('full')
               write(0,*) 'Output full information to screen and to files.'
               ctrl%output_level = 4
             case ('regular')
               write(0,*) 'Output information to files, and progress report to screen (default).'
               ctrl%output_level = 3
             case ('compact')
               write(0,*) 'Output information to files, and compact summary to screen.'
               ctrl%output_level = 2
             case ('result')
               write(0,*) 'Output minimal information to files, and result to screen.'
               ctrl%output_level = 1
             case ('none')
               write(0,*) 'Output nothing at all except result to screen and to files.'
               ctrl%output_level = 0
             case default
               ctrl%output_level = 3
        end select
    end if

    ! NOTE: CovType namelist field is accepted but no longer processed.
    ! CovType override sources (low->high priority): default(1) -> CLI 6th arg (-C) -> inv-ctrl 9th line (-I).
    ! We aren't actually setting anything here...
    select case (covariance_type)
        case ('AR', 'ar')
            CovType_int = 1
        case ('H1', 'h1')
            CovType_int = 2
    end select


    if (CovType_int /= ctrl % CovType) then
       write(0,*) 'WARNING: CovType from optional namelist is ignored (use -C CLI or inv-ctrl instead).'
    end if

  end subroutine process_nml_section_settings

  subroutine gen_nml_section_settings(nl_fid)

      implicit none

      integer, intent(in) :: nl_fid

      write(nl_fid, '(a)') "&settings"
      write(nl_fid, '(a)') "    ! 'output_level' below overrides -V passed in on the command line"
      write(nl_fid, '(a)') "    output_level = 'regular'"
      write(nl_fid, '(a)') "    ! covariance_type: 'AR' (default) | 'H1' (Bi-Helmholtz). (Note: namelist value is not currently applied; set CovType in the covariance file header.)"
      write(nl_fid, '(a)') "    covariance_type = 'AR'"
      write(nl_fid, '(a)') "/"

  end subroutine gen_nml_section_settings

  subroutine process_nml_section_forward(ctrl, nl_fid)

     ! &forward: esoln_output, and the forward configuration for every
     ! transmitter type in the run (group 0; see sff_read_keys)

     implicit none

     type (userdef_control), intent(inout) :: ctrl
     integer, intent(in) :: nl_fid

     integer :: iostat
     character (len=256) :: iomsg

     ! Namelist - &forward - section
     logical :: SFF
     character(len=80) :: preset, primary_model, primary_model_file, primary_field
     character(len=80) :: primary_field_file, primary_source_file, primary_normalization
     character(len=80) :: esoln_output
     logical :: surface_output

     namelist /forward/ SFF, preset, primary_model, primary_model_file, &
                        primary_field, primary_field_file, &
                        esoln_output, surface_output, primary_source_file, &
                        primary_normalization

     esoln_output = ctrl % esoln_output
     surface_output = ctrl % surface_output
     call init_keys(.false.)
     read(nl_fid, nml=forward, iostat=iostat, iomsg=iomsg) 
     if (iostat /= 0) then
        ! Returns true if we have read to the EOF. Meaning that the section was not present (iostat == -1)
        if (IS_IOSTAT_END(iostat)) then 
             write(0,*) "Optional namelist section '&forward' was not present in ", trim(MODEM_NAMELIST), " skipping..."
             return
        end if

        ! Any other error means we have an error with the namelist
        ! that should be reported to the user
        write(0,*) "ERROR: Processing namelist section '&forward': ", trim(iomsg)
        call ModEM_abort()
     end if
     call store_keys(ctrl % sff_keys(0))

     ! Was SFF given? A namelist read leaves an absent key at its initial
     ! value, so read the section again from the other initial value: the two
     ! results differ only if SFF is not in the file.
     rewind(nl_fid)
     call init_keys(.true.)
     read(nl_fid, nml=forward, iostat=iostat, iomsg=iomsg)
     if (iostat /= 0) then
        write(0,*) "ERROR: Processing namelist section '&forward' (second read): ", trim(iomsg)
        call ModEM_abort()
     end if
     ctrl % sff_keys(0) % SFF_set = (SFF .eqv. ctrl % sff_keys(0) % SFF)
     if (.not. ctrl % sff_keys(0) % SFF_set) ctrl % sff_keys(0) % SFF = .false.

     write(0,*) "Optional namelist section '&forward' was read!"

     select case (trim(esoln_output))
        case ('ALL','PER_PERIOD','PER_PERIOD_MODE','NONE')
           continue
        case default
           write(0,*) "ERROR: namelist '&forward' esoln_output must be 'ALL', 'PER_PERIOD', ", &
                      "'PER_PERIOD_MODE' or 'NONE' (got '"//trim(esoln_output)//"')"
           call ModEM_abort()
     end select
     ctrl % esoln_output = esoln_output
     ctrl % surface_output = surface_output

  contains

     subroutine init_keys(sff0)
        logical, intent(in) :: sff0
        SFF = sff0
        preset = SFF_UNSET; primary_model = SFF_UNSET; primary_model_file = SFF_UNSET
        primary_field = SFF_UNSET; primary_field_file = SFF_UNSET
        primary_source_file = SFF_UNSET; primary_normalization = SFF_UNSET
     end subroutine init_keys

     subroutine store_keys(k)
        type(sff_keys_t), intent(inout) :: k
        k % SFF = SFF
        k % key = [character(len=80) :: preset, primary_model, primary_model_file, primary_field, &
                   primary_field_file, primary_source_file, primary_normalization]
     end subroutine store_keys

  end subroutine process_nml_section_forward

  subroutine process_nml_section_forward_type(ctrl, nl_fid, ig)

     ! &forward_mt, &forward_csem, &forward_tide, &forward_global, &forward_sff:
     ! the forward configuration of one transmitter type (group ig). The keys
     ! are those of &forward's configuration; more may follow per type.

     implicit none

     type (userdef_control), intent(inout) :: ctrl
     integer, intent(in) :: nl_fid, ig

     integer :: iostat, pass
     character (len=256) :: iomsg
     character (len=16) :: gname

     logical :: SFF
     character(len=80) :: preset, primary_model, primary_model_file, primary_field
     character(len=80) :: primary_field_file, primary_source_file, primary_normalization

     namelist /forward_mt/ SFF, preset, primary_model, primary_model_file, primary_field, &
                           primary_field_file, primary_source_file, primary_normalization
     namelist /forward_csem/ SFF, preset, primary_model, primary_model_file, primary_field, &
                             primary_field_file, primary_source_file, primary_normalization
     namelist /forward_tide/ SFF, preset, primary_model, primary_model_file, primary_field, &
                             primary_field_file, primary_source_file, primary_normalization
     namelist /forward_global/ SFF, preset, primary_model, primary_model_file, primary_field, &
                               primary_field_file, primary_source_file, primary_normalization
     namelist /forward_sff/ SFF, preset, primary_model, primary_model_file, primary_field, &
                            primary_field_file, primary_source_file, primary_normalization

     gname = SFF_GROUP_NAME(ig)
     ! two reads, from opposite initial SFF values: they differ only if SFF is
     ! not in the section (as for &forward)
     do pass = 1, 2
        SFF = (pass == 2)
        preset = SFF_UNSET; primary_model = SFF_UNSET; primary_model_file = SFF_UNSET
        primary_field = SFF_UNSET; primary_field_file = SFF_UNSET
        primary_source_file = SFF_UNSET; primary_normalization = SFF_UNSET
        if (pass == 2) rewind(nl_fid)
        select case (ig)
        case (1); read(nl_fid, nml=forward_mt, iostat=iostat, iomsg=iomsg)
        case (2); read(nl_fid, nml=forward_csem, iostat=iostat, iomsg=iomsg)
        case (3); read(nl_fid, nml=forward_tide, iostat=iostat, iomsg=iomsg)
        case (4); read(nl_fid, nml=forward_global, iostat=iostat, iomsg=iomsg)
        case (5); read(nl_fid, nml=forward_sff, iostat=iostat, iomsg=iomsg)
        end select
        if (iostat /= 0) then
           if (IS_IOSTAT_END(iostat)) return     ! the section is not in the file
           write(0,*) "ERROR: Processing namelist section '&"//trim(gname)//"': ", trim(iomsg)
           call ModEM_abort()
        end if
        if (pass == 1) then
           ctrl % sff_keys(ig) % SFF = SFF
           ctrl % sff_keys(ig) % key = [character(len=80) :: preset, primary_model, primary_model_file, &
                primary_field, primary_field_file, primary_source_file, primary_normalization]
        else
           ctrl % sff_keys(ig) % SFF_set = (SFF .eqv. ctrl % sff_keys(ig) % SFF)
           if (.not. ctrl % sff_keys(ig) % SFF_set) ctrl % sff_keys(ig) % SFF = .false.
        end if
     end do
     write(0,*) "Optional namelist section '&"//trim(gname)//"' was read!"

  end subroutine process_nml_section_forward_type

  subroutine gen_nml_section_forward(nl_fid)

      ! &forward and the &forward_<type> groups. The template sets no
      ! forward-configuration key in &forward (they would apply to every
      ! transmitter type); the spherical build writes &forward_mt with the
      ! spherical_mt preset, its default for MT data in the jobs with forward solves, explicitly.

      implicit none

      integer :: nl_fid

      write(nl_fid, '(a)') '&forward'
      write(nl_fid, '(a)') '    esoln_output = "ALL"        ! EM solution output granularity: "ALL" | "PER_PERIOD" | "PER_PERIOD_MODE" | "NONE"'
      write(nl_fid, '(a)') '    surface_output = .false.    ! also write the surface E and H of each period and mode (spherical build)'
      write(nl_fid, '(a)') '    ! The keys below configure the forward computation of EVERY transmitter type in the'
      write(nl_fid, '(a)') '    ! run; to configure one type, use its group (&forward_mt, &forward_tide, ...) instead.'
      write(nl_fid, '(a)') '    ! Setting them both here and in a &forward_<type> group is an error.'
      write(nl_fid, '(a)') '    !   SFF = .true. | .false.        secondary field formulation (SFF) on or off'
      write(nl_fid, '(a)') '    !   preset = "spherical_mt"       spherical build, MT data only (see &forward_mt)'
      write(nl_fid, '(a)') '    !   primary_model = "average" | "file"      1D model of the primary'
      write(nl_fid, '(a)') '    !   primary_model_file = "..."              when primary_model = "file"'
      write(nl_fid, '(a)') '    !   primary_field = "compute" | "file"      the primary E-field (compute: spherical build)'
      write(nl_fid, '(a)') '    !   primary_field_file = "..."              when primary_field = "file" (.esoln)'
      write(nl_fid, '(a)') '    !   primary_source_file = "..."            spherical-harmonic source (use b); needed for'
      write(nl_fid, '(a)') '    !                                           a computed primary of non-MT transmitters'
      write(nl_fid, '(a)') '    !   primary_normalization = "auto" | "modem" | "none" | "surface"'
      write(nl_fid, '(a)') '    !        scale of a computed primary (the data do not depend on it): modem ='
      write(nl_fid, '(a)') '    !        E = 1 at the top of the air, as Cartesian ModEM (depends on the air'
      write(nl_fid, '(a)') '    !        thickness); surface = E = 1 at the surface at the region centre'
      write(nl_fid, '(a)') '/'
      write(nl_fid, '(a)') '&forward_mt'
#ifdef BUILD_SPHERICAL
      write(nl_fid, '(a)') '    ! MT transmitters. spherical_mt: SFF with the internally computed primary of the'
      write(nl_fid, '(a)') '    ! depth-averaged model (the MT plane-wave preset source); the run prints every'
      write(nl_fid, '(a)') '    ! setting it implies. It is also what MT data get (jobs with forward solves) when no'
      write(nl_fid, '(a)') '    ! group sets the forward configuration. SFF = .false. instead: legacy quasi-1D BCs.'
      write(nl_fid, '(a)') '    preset = "spherical_mt"'
#else
      write(nl_fid, '(a)') '    ! MT transmitters: legacy quasi-1D BCs unless SFF = .true. with file primaries'
      write(nl_fid, '(a)') '    ! (primary_model = "file", primary_field = "file"; the Cartesian build cannot'
      write(nl_fid, '(a)') '    ! compute one, and preset = "spherical_mt" is an error here).'
      write(nl_fid, '(a)') '    SFF = .false.'
#endif
      write(nl_fid, '(a)') '/'
      write(nl_fid, '(a)') '&forward_tide'
      write(nl_fid, '(a)') '    ! TIDE transmitters (and likewise &forward_csem, &forward_global): their own source'
      write(nl_fid, '(a)') '    ! unless SFF = .true., which needs primary_source_file or primary_field = "file".'
      write(nl_fid, '(a)') '    SFF = .false.'
      write(nl_fid, '(a)') '/'

  end subroutine gen_nml_section_forward

  subroutine process_nml_section_io(ctrl, nl_fid)

      implicit none

      type (userdef_control), intent(inout) :: ctrl
      integer, intent(in) :: nl_fid

     ! Namelist - &io- section
     character(len=80) :: data_input_format, data_output_format
     character(len=80) :: model_input_format, model_output_format
     character(len=80) :: efield_input_format, efield_output_format
     character(len=80) :: jacobian_output_format

     integer :: iostat
     character (len=256) :: iomsg

     namelist /io/ data_input_format, data_output_format, model_input_format, model_output_format, &
                efield_input_format, efield_output_format, jacobian_output_format

     data_input_format = ctrl % data_input_format
     data_output_format = ctrl % data_output_format
     model_input_format = ctrl % model_input_format
     model_output_format = ctrl % model_output_format
     efield_input_format = ctrl % efield_input_format
     efield_output_format = ctrl % efield_output_format
     jacobian_output_format = ctrl % jacobian_output_format

     read(nl_fid, nml=io, iostat=iostat, iomsg=iomsg) 
     if (iostat /= 0) then
        ! Returns true if we have read to the EOF. Meaning that the section was not present (iostat == -1)
        if (IS_IOSTAT_END(iostat)) then 
             write(0,*) "Optional namelist section '&io' was not present in ", trim(MODEM_NAMELIST), " skipping..."
             return
        end if

        ! Any other error means we have an error with the namelist
        ! that should be reported to the user
        write(0,*) "ERROR: Processing namelist section '&io': ", trim(iomsg)
        call ModEM_abort()
     end if

     write(0,*) "Optional namelist section '&io' was read!"
     ctrl % data_input_format = data_input_format
     ctrl % data_output_format = data_output_format
     ctrl % model_input_format = model_input_format
     ctrl % model_output_format = model_output_format
     ctrl % efield_input_format = efield_input_format
     ctrl % efield_output_format = efield_output_format
     ctrl % jacobian_output_format = jacobian_output_format

  end subroutine process_nml_section_io

  subroutine gen_nml_section_io(nl_fid)

      implicit none

      integer, intent(in) :: nl_fid

      write(nl_fid, '(a)') "&io"
      write(nl_fid, '(a)') "    data_input_format = 'ASCII'"
      write(nl_fid, '(a)') "    data_output_format = 'ASCII'"
      write(nl_fid, '(a)') "    model_input_format = 'WS'"
      write(nl_fid, '(a)') "    model_output_format = 'WS'"
      write(nl_fid, '(a)') "    efield_input_format = 'binary' ! Not yet implemented"
      write(nl_fid, '(a)') "    efield_output_format = 'binary' ! Not yet implemented"
      write(nl_fid, '(a)') "    jacobian_output_format = 'binary' ! Not yet implemented"
      write(nl_fid, '(a)') "/"

  end subroutine gen_nml_section_io

  ! The &spherical_mt section (fake_grid, fake_center_latlon,
  ! fake_data_orientation) has been removed: its keys were never used, and
  ! ModEM does not rotate or recentre the grid or the data. For the SFF, the
  ! 1D primary source is rotated to the model instead (Primary1D). A namelist
  ! that still has the section is accepted; the section is ignored, with a
  ! warning.
  subroutine warn_nml_section_spherical_mt(nl_fid)

     implicit none

     integer, intent(in) :: nl_fid

     integer :: iostat
     character (len=256) :: line

     do
        read(nl_fid, '(a)', iostat=iostat) line
        if (iostat /= 0) return
        line = adjustl(line)
        if (len_trim(line) >= 13) then
           if (lowercase_ascii(line(1:13)) == '&spherical_mt') then
              write(0,*) "WARNING: namelist section '&spherical_mt' in ", trim(MODEM_NAMELIST), &
                         " is no longer supported and is ignored. ModEM does not rotate the grid", &
                         " or the data (fake_grid, fake_center_latlon, fake_data_orientation).", &
                         " (The SFF configuration of MT data in spherical coordinates is the preset", &
                         " 'spherical_mt' of &forward_mt.)"
              return
           end if
        end if
     end do

  end subroutine warn_nml_section_spherical_mt

  pure function lowercase_ascii(str) result(low)

     character(*), intent(in) :: str
     character(len(str))      :: low
     integer                  :: k, ic

     low = str
     do k = 1, len(str)
        ic = iachar(str(k:k))
        if (ic >= iachar('A') .and. ic <= iachar('Z')) low(k:k) = achar(ic + 32)
     end do

  end function lowercase_ascii



  subroutine process_nml_section_primary1d(ctrl, nl_fid)

     ! Options of the internally computed 1D primary field (3D_MT/Primary1D.f90).
     ! They are those of ModEM-global1d's FWD1D, which has them as compile-time
     ! parameters and command-line arguments. They apply to every computed
     ! primary; the layered model, the arbitrary source file and the
     ! normalization are keys of &forward / &forward_<type>.

     implicit none

     type (userdef_control), intent(inout) :: ctrl
     integer, intent(in) :: nl_fid

     integer :: iostat
     character (len=256) :: iomsg

     character(len=80) :: primary_solver, source_convention, primary_output, average_rule
     logical :: primary_surface_output, primary_qresponse_output

     namelist /primary1d/ primary_solver, source_convention, primary_output, &
                          primary_surface_output, primary_qresponse_output, average_rule

     primary_solver = ctrl % primary_solver
     source_convention = ctrl % source_convention
     primary_output = ctrl % primary_output
     primary_surface_output = ctrl % primary_surface_output
     primary_qresponse_output = ctrl % primary_qresponse_output
     average_rule = ctrl % average_rule

     read(nl_fid, nml=primary1d, iostat=iostat, iomsg=iomsg)
     if (iostat /= 0) then
        if (IS_IOSTAT_END(iostat)) then
             write(0,*) "Optional namelist section '&primary1d' was not present in ", trim(MODEM_NAMELIST), " skipping..."
             return
        end if
        write(0,*) "ERROR: Processing namelist section '&primary1d': ", trim(iomsg)
        call ModEM_abort()
     end if

     write(0,*) "Optional namelist section '&primary1d' was read!"

     ctrl % primary_solver = primary_solver
     ctrl % source_convention = source_convention
     ctrl % primary_output = primary_output
     ctrl % primary_surface_output = primary_surface_output
     ctrl % primary_qresponse_output = primary_qresponse_output
     ctrl % average_rule = average_rule

  end subroutine process_nml_section_primary1d

  subroutine gen_nml_section_primary1d(nl_fid)

      implicit none

      integer :: nl_fid

      write(nl_fid, '(a)') '&primary1d'
      write(nl_fid, '(a)') '    primary_solver = "S1"          ! 1D solver: "S1" (field1d) | "S2" (field1d_s2, cross-check)'
      write(nl_fid, '(a)') '    source_convention = "auto"     ! convention of the source coefficients and output:'
      write(nl_fid, '(a)') '                                   ! "auto" | "EGBERTKELBERT2012_MODEM" | "LWS" | "NATIVE" | ...'
      write(nl_fid, '(a)') '    primary_output = "off"         ! write the computed primary: "off" | "modem" | "global"'
      write(nl_fid, '(a)') '    primary_surface_output = .false.    ! also write surface fields at cell centres'
      write(nl_fid, '(a)') '    primary_qresponse_output = .false.  ! also write Q- and C-responses of the 1D model'
      write(nl_fid, '(a)') '    average_rule = "boundary"      ! 1D model for primary_model = "average", per earth layer:'
      write(nl_fid, '(a)') '                                   ! "boundary" (median over the side cells) | "volume" (volume mean)'
      write(nl_fid, '(a)') '/'

  end subroutine gen_nml_section_primary1d

end module UserCtrl
