! *****************************************************************************
! Primary1D: the internally computed 1D primary field for the secondary field
! formulation (SFF) in spherical ModEM.
!
! Design: docs/SFF_internal_primary_design.md (section 0 is authoritative);
! plan and test log: docs/SFF_internal_primary_implementation.md; running
! notes: docs/SFF_internal_primary_notes.md.
!
! The solvers are those of ModEM-global1d (f90/GLOBAL/FWD): S1 = field1d
! (default), S2 = field1d_s2 (cross-check). This module is derived from
! ModEM-global1d's FWD1D.f90 and keeps all of its options. FWD1D has them as
! compile-time parameters and command-line arguments; here they come from the
! &primary1d namelist and &forward (see UserCtrl.f90):
!
!   FWD1D                 Primary1D (namelist key)
!   SOLVER                primary_solver           'S1' | 'S2'
!   OUTPUT_CONVENTION     source_convention        a preset name, 'NATIVE' or 'auto'
!   (modem_normalize)     primary_normalization    'auto' | 'modem' | 'none'
!   OUTPUT_FORMAT         primary_output           'off' | 'modem' | 'global'
!   ESOLN_OUTPUT          esoln_output (&forward)  'ALL' | 'PER_PERIOD' | 'PER_PERIOD_MODE'
!   OUTPUT_SURFACE        primary_surface_output
!   OUTPUT_QRESPONSE      primary_qresponse_output
!   fake pole (args 5,6)  none: cfg%fake_center, test-only (see below)
!   layered model (arg 1) primary_model_file (&forward)
!   source file (arg 2)   external_source_file (&forward); empty = MT preset
!
! FWD1D's fake pole (a translation of the grid, not a rotation) is not a
! namelist key: ModEM never moves the grid or the data. It is kept as
! cfg%fake_center only so that the FWD1D-equivalent driver can be compared
! with FWD1D (testing/SFF/unit). Use (a) rotates the source instead.
!
! The module is compiled in both builds. Only the spherical build
! (BUILD_SPHERICAL) has the solvers; there primary1D_available() is true.
!
! Step 2 provided the configuration, the run-time banner, an FWD1D-equivalent
! driver (primary1d_run_fwd1d, for testing against FWD1D) and the remap of a
! native solver field into ModEM's MT layout (primary1d_native_to_modem).
! Step 3 (this version) computes the primary for the SFF (primary1d_compute):
! the layered model from primary_model_file (a global1d .prm, or a laterally
! uniform ModEM .rho), the source (use a: the MT preset rotated to the region
! centre; use b: external_source_file, unmodified), the solve on the ModEM
! grid's global view (setup_global_grid), and the fill of eAllPrimary and
! sigmaPrimary. Step 4: the depth-averaged model (primary_model = 'average',
! primary1d_average_model): the volume-weighted mean of log conductivity of
! the 3D model in each earth layer, which then takes the .rho route.
! *****************************************************************************
module Primary1D

  use math_constants
  use utilities
  use file_units
  use UserCtrl,  only: userdef_control
  use GridDef
  use GridCalc,  only: gridCoords
  use ModelSpace, only: modelParam_t
  use SolnSpace,  only: solnVectorMTX_t
#ifdef BUILD_SPHERICAL
  use GridCalc,  only: setup_global_grid
  use ModelSpace, only: create_modelParam, getValue_modelParam, getType_modelParam, &
                        read_modelParam, deall_modelParam, LOGE, LINEAR
  use SolnSpace,  only: create_solnVectorMTX, create_solnVector
  use transmitters, only: txDict
  use sg_scalar,  only: rscalar, create_rscalar, deall_rscalar
  use sg_vector
  use sg_spherical, only: coordFlip, GC_KELBERT2006, GC_MODEM_MT
  use field1d,      only: conf1d_t, fwd1d_timer, sourceField1d, surfaceField1d, qResponse1d, &
                          legendre_deallocate_at_nodes, legendre_deallocate_at_edges
  use field1d_s2,   only: sourceField1d_s2, surfaceField1d_s2, qResponse1d_s2
  use output_convention
  use GlobalModelSpace, only: global_modelParam_t     => modelParam_t, &
                              global_read_modelParam  => read_modelParam, &
                              global_getParamValues   => getParamValues_modelParam, &
                              global_getDegree        => getDegree_modelParam, &
                              global_deall_modelParam => deall_modelParam
#endif

  implicit none
  private

  ! Options of the internal 1D primary, from the namelists (primary1d_configure).
  type, public :: primary1d_cfg_t
     character(len=20)  :: solver            = 'S1'
     character(len=24)  :: source_convention = 'auto'
     character(len=12)  :: normalization     = 'auto'
     character(len=12)  :: output            = 'off'
     character(len=20)  :: esoln_output      = 'ALL'
     logical            :: surface_output    = .false.
     logical            :: qresponse_output  = .false.
     logical            :: fake_center       = .false.  ! test-only (FWD1D parity); no namelist key
     real(kind=prec)    :: fake_center_lat   = 0.0d0
     real(kind=prec)    :: fake_center_lon   = 0.0d0
     logical            :: average_model     = .false.  ! primary_model = 'average'
     character(len=256) :: model_file        = ''   ! layered 1D model (.prm or .rho); '' if average
     character(len=256) :: source_file       = ''   ! arbitrary source (.prm); empty = MT preset
  end type primary1d_cfg_t

  ! the configuration of this run
  type(primary1d_cfg_t), public, save :: p1d_cfg

  public :: primary1D_available
  public :: primary1d_configure, primary1d_banner
  public :: primary1d_convention_name
  public :: primary1d_compute, primary1d_esoln_name, primary1d_cartesian_message
#ifdef BUILD_SPHERICAL
  public :: primary1d_run_fwd1d
  public :: primary1d_native_to_modem
  public :: primary1d_resolve_conventions
  public :: primary1d_region_centre, primary1d_preset_coeffs
  public :: primary1d_write_source_prm, primary1d_build_model, primary1d_average_model
#endif

  ! base name of the files that the internal primary writes (primary_output,
  ! primary_surface_output, primary_qresponse_output)
  character(len=*), parameter, public :: PRIMARY1D_OUTPUT_BASE = 'Primary1D'

contains

  ! ***************************************************************************
  ! * true when this build can compute the 1D primary (spherical grid)
  logical function primary1D_available()
    primary1D_available = (trim(gridCoords) == trim(SPHERICAL))
  end function primary1D_available

  ! ***************************************************************************
  ! * copy and validate the Primary1D options from the user controls
  subroutine primary1d_configure(ctrl, cfg)

    type(userdef_control), intent(in)             :: ctrl
    type(primary1d_cfg_t), intent(out), optional  :: cfg
    type(primary1d_cfg_t)                         :: c

    c%solver            = upper(adjustl(ctrl%primary_solver))
    c%source_convention = adjustl(ctrl%source_convention)
    if (lower(c%source_convention) == 'auto') then
       c%source_convention = 'auto'
    else
       c%source_convention = upper(c%source_convention)
    end if
    c%normalization     = lower(adjustl(ctrl%primary_normalization))
    c%output            = lower(adjustl(ctrl%primary_output))
    c%esoln_output      = upper(adjustl(ctrl%esoln_output))
    c%surface_output    = ctrl%primary_surface_output
    c%qresponse_output  = ctrl%primary_qresponse_output
    c%average_model     = (lower(adjustl(ctrl%primary_model)) == 'average')
    c%model_file        = ''
    if (.not. c%average_model .and. .not. is_none(ctrl%primary_model_file)) &
         c%model_file = adjustl(ctrl%primary_model_file)
    c%source_file       = ''
    if (.not. is_none(ctrl%external_source_file)) c%source_file = adjustl(ctrl%external_source_file)

    select case (trim(c%solver))
    case ('S1', 'S2')
    case default
       call errStop("&primary1d: primary_solver must be 'S1' or 'S2' (got '"//trim(c%solver)//"')")
    end select
    select case (trim(c%normalization))
    case ('auto', 'modem', 'none')
    case default
       call errStop("&forward: primary_normalization must be 'auto', 'modem' or 'none' (got '"// &
                    trim(c%normalization)//"')")
    end select
    select case (trim(c%output))
    case ('off', 'modem', 'global')
    case default
       call errStop("&primary1d: primary_output must be 'off', 'modem' or 'global' (got '"// &
                    trim(c%output)//"')")
    end select
    select case (trim(c%esoln_output))
    case ('ALL', 'PER_PERIOD', 'PER_PERIOD_MODE')
    case default
       call errStop("&forward: esoln_output must be 'ALL', 'PER_PERIOD' or 'PER_PERIOD_MODE' (got '"// &
                    trim(c%esoln_output)//"')")
    end select
    select case (trim(c%source_convention))
    case ('auto', 'NATIVE', 'KELBERT2006', 'SUNEGBERT2012', 'EGBERTKELBERT2012', &
          'EGBERTKELBERT2012_MODEM', 'LWS')
    case default
       call errStop("&primary1d: source_convention must be 'auto', 'NATIVE', 'KELBERT2006', "// &
                    "'SUNEGBERT2012', 'EGBERTKELBERT2012', 'EGBERTKELBERT2012_MODEM' or 'LWS' (got '"// &
                    trim(c%source_convention)//"')")
    end select
    p1d_cfg = c
    if (present(cfg)) cfg = c

  end subroutine primary1d_configure

  ! ***************************************************************************
  ! * the source convention actually used: 'auto' is 'LWS' for a source file
  ! * (use b) and 'EGBERTKELBERT2012_MODEM' for the MT preset (use a)
  function primary1d_convention_name(cfg) result(name)
    type(primary1d_cfg_t), intent(in) :: cfg
    character(len=24)                 :: name
    if (trim(cfg%source_convention) /= 'auto') then
       name = cfg%source_convention
    else if (len_trim(cfg%source_file) > 0) then
       name = 'LWS'
    else
       name = 'EGBERTKELBERT2012_MODEM'
    end if
  end function primary1d_convention_name

  ! ***************************************************************************
  ! * run-time banner of the spherical build: which forward mode is in use.
  ! * Prints nothing in the Cartesian build.
  subroutine primary1d_banner(use_sff, primary_e_from_file, efile, bc_from_file)

    logical, intent(in)       :: use_sff, primary_e_from_file, bc_from_file
    character(*), intent(in)  :: efile

    if (.not. primary1D_available()) return

    write(*,'(a)') ' Spherical ModEM: forward mode'
    if (use_sff .and. primary_e_from_file) then
       write(*,'(a)') '   secondary field formulation (SFF) with the primary E-field read from'
       write(*,'(a)') '   '//trim(efile)//'; it is used as given (no rotation, no rescale).'
    else if (use_sff) then
       write(*,'(a)') '   secondary field formulation (SFF) with an internally computed 1D primary;'
       if (p1d_cfg%average_model) then
          write(*,'(a)') '   layered model: the 3D model averaged over each earth layer (volume-weighted'
          write(*,'(a)') '   mean of log conductivity).'
       else
          write(*,'(a)') '   layered model '//trim(p1d_cfg%model_file)//'.'
       end if
    else if (bc_from_file) then
       write(*,'(a)') '   boundary conditions from a file (nested or RHS); no SFF.'
    else
       write(*,'(a)') '   legacy quasi-1D boundary conditions (approximate). The SFF with an exact'
       write(*,'(a)') '   1D primary is in development; an SFF run with a primary from file is'
       write(*,'(a)') '   available now (-E, or SFF=.true. in &forward with primary_field=''file'').'
    end if
    if (use_sff .and. .not. primary_e_from_file) then
       write(*,'(a)') '   internal primary options:'
    else
       write(*,'(a)') '   internal primary options (not used in this run):'
    end if
    write(*,'(a)') '     solver='//trim(p1d_cfg%solver)// &
                   ', source_convention='//trim(p1d_cfg%source_convention)// &
                   ' (-> '//trim(primary1d_convention_name(p1d_cfg))//')'// &
                   ', normalization='//trim(p1d_cfg%normalization)
    if (len_trim(p1d_cfg%source_file) > 0) then
       write(*,'(a)') '     source: file '//trim(p1d_cfg%source_file)//' (use b: taken unmodified)'
    else
       write(*,'(a)') '     source: MT preset (use a: two l=1 modes, rotated to the model centre)'
    end if

  end subroutine primary1d_banner

  ! ***************************************************************************
  ! * the error for an internal-primary request in the Cartesian build
  ! * (design section 6.11)
  function primary1d_cartesian_message() result(msg)
    character(len=400) :: msg
    msg = 'Internal 1D primary-field computation from a spherical-harmonic source is only '// &
          'available in the spherical build (Mod3DMT_*_SPH). This is a Cartesian build. '// &
          'Supply a precomputed primary field (-E ... rFile_EMsoln1D ..., or primary_field = ''file'' '// &
          'in &forward), or rebuild with -DBUILD_SPHERICAL=ON.'
  end function primary1d_cartesian_message

  ! ***************************************************************************
  ! * file name of the primary_output = 'modem' dump of eAllPrimary
  function primary1d_esoln_name(cfg) result(fname)
    type(primary1d_cfg_t), intent(in) :: cfg
    character(len=200)                :: fname
    fname = PRIMARY1D_OUTPUT_BASE//'.'//trim(lower(cfg%solver))//'.'// &
            trim(primary1d_convention_name(cfg))//'.esoln'
  end function primary1d_esoln_name

#ifndef BUILD_SPHERICAL
  ! ***************************************************************************
  ! * Cartesian build: the internal primary is not available (design 6.11)
  subroutine primary1d_compute(cfg, grid, airLayers, model_file, sigmaPrimary, eAllPrimary, verbose, model3d)
    type(primary1d_cfg_t), intent(in)      :: cfg
    type(grid_t), target, intent(in)       :: grid
    type(airLayers_t), intent(in)          :: airLayers
    character(*), intent(in)               :: model_file
    type(modelParam_t), intent(inout)      :: sigmaPrimary
    type(solnVectorMTX_t), intent(inout)   :: eAllPrimary
    logical, intent(in)                    :: verbose
    type(modelParam_t), intent(in), optional :: model3d
    call errStop(trim(primary1d_cartesian_message()))
  end subroutine primary1d_compute
#endif

#ifdef BUILD_SPHERICAL
  ! ***************************************************************************
  ! * target convention and radial normalization for a configuration and
  ! * solver, as FWD1D resolves its OUTPUT_CONVENTION. primary_normalization
  ! * overrides the preset's modem_normalize unless it is 'auto'.
  subroutine primary1d_resolve_conventions(cfg, native, target_conv, eff_radial)

    type(primary1d_cfg_t), intent(in)       :: cfg
    type(output_convention_t), intent(out)  :: native, target_conv
    character(len=12), intent(out)          :: eff_radial
    character(len=24)                       :: cname

    native = native_convention(cfg%solver)
    cname  = primary1d_convention_name(cfg)
    if (trim(cname) == 'NATIVE') then
       target_conv = native
    else
       target_conv = get_convention(cname)
    end if
    select case (trim(cfg%normalization))
    case ('modem'); target_conv%modem_normalize = .true.
    case ('none');  target_conv%modem_normalize = .false.
    end select

    ! ModEM normalization is calibrated in the SURFACE radial scale (FWD1D)
    if (target_conv%modem_normalize) then
       eff_radial = RADIAL_SURFACE
    else
       eff_radial = target_conv%radial_norm
    end if

  end subroutine primary1d_resolve_conventions

  ! ***************************************************************************
  ! * FWD1D-equivalent driver: the FWD1D program of ModEM-global1d, with its
  ! * parameters and arguments taken from cfg, on a grid in the global layout
  ! * (read_grid, or setup_global_grid of a ModEM grid). Writes the same files
  ! * with the same names as FWD1D. Used to test this module against FWD1D.
  ! * The grid is changed in place if cfg%fake_center is set (as in FWD1D;
  ! * test-only, see the module header).
  subroutine primary1d_run_fwd1d(cfg, layered_model_file, source_model_file, grid, fields_output_file)

    type(primary1d_cfg_t), intent(in)  :: cfg
    character(*), intent(in)           :: layered_model_file, source_model_file, fields_output_file
    type(grid_t), target, intent(inout) :: grid

    type(output_convention_t)          :: target_conv, native
    character(len=12)                  :: eff_radial
    character(len=24)                  :: conv_name
    character(len=20)                  :: solver
    complex(8), allocatable            :: Qresp(:), Cresp(:)
    character(240)                     :: qfile
    integer                            :: lq
    type(conf1d_t)                     :: earth
    type(global_modelParam_t)          :: model, source, source_imag
    type(cvector)                      :: h1d, e1d
    complex(8), allocatable            :: Hsurf(:,:,:), Esurf(:,:,:)
    character(240)                     :: sfile
    real(8)                            :: th_mid, ph_mid, lat_deg, lon_deg, d_air, Gnorm
    complex(8)                         :: msfac
    integer                            :: is, js
    character(len=1)                   :: primary_grid
    character(240)                     :: cfile
    character(20)                      :: solver_tag
    character(220)                     :: hdr
    character(16)                      :: period_str
    real(8), allocatable               :: depths(:), coeff_real(:), coeff_imag(:), logrho(:), T(:)
    real(8)                            :: days
    character(3)                       :: ich, ichmode
    complex(8), allocatable            :: coeff(:)
    integer                            :: i, icoeff, nL, nper, ncoeff, lmax, ios, istat
    integer                            :: n_modes, n_periods, iper, imode
    character(240)                     :: modem_file
    character(len=10)                  :: output_format
    real(8)                            :: omega_i

    solver = cfg%solver
    select case (trim(cfg%output))
    case ('modem');  output_format = 'MODEM'
    case ('global'); output_format = 'GLOBAL'
    case default;    output_format = 'OFF'
    end select

    write(*,*) 'Primary1D: FWD1D-equivalent run (ModEM-global1d FWD1D.f90)'
    if (solver == 'S1') then
       write(*,*) 'Solver: S1 (field1d.f90 -- Kelbert, 2011, orig. Jin Sun MATLAB code; see Sun, Kelbert & Egbert, 2015) [DEFAULT]'
    else if (solver == 'S2') then
       write(*,*) 'Solver: S2 (field1d_s2.f90 -- Sun & Egbert, 2012, Section 2)'
    else
       call errStop('Unknown SOLVER flag; valid options are S1 (default) and S2')
    end if

    call primary1d_resolve_conventions(cfg, native, target_conv, eff_radial)
    conv_name = primary1d_convention_name(cfg)
    write(*,*) 'Output convention requested: ', trim(conv_name)
    primary_grid = native%primary_grid

    write(*,*) '  (solver native: time=',trim(native%time_convention),' norm=',trim(native%harmonic_norm), &
               ' CS=',native%condon_shortley,' theta=',trim(native%theta_convention), &
               ' r=',trim(native%r_convention),' primary=',native%primary_grid, &
               ' radial=',trim(native%radial_norm),')'
    write(*,*) '  (target:        time=',trim(target_conv%time_convention),' norm=',trim(target_conv%harmonic_norm), &
               ' CS=',target_conv%condon_shortley,' theta=',trim(target_conv%theta_convention), &
               ' r=',trim(target_conv%r_convention),' primary=',target_conv%primary_grid, &
               ' radial=',trim(target_conv%radial_norm),' modem_normalize=',target_conv%modem_normalize,')'
    write(*,*)

    ! model file should be 1D layered
    call global_read_modelParam(model, layered_model_file)
    if (model%nL /= model%nc) then
       call errStop('Primary1D: input model file is not layered 1D: '//trim(layered_model_file))
    end if
    nL = model%nL
    allocate(depths(nL), logrho(nL), STAT=istat)
    do i = 1,nL
       depths(i) = model%L(i)%depth
    end do
    call global_getParamValues(model, logrho)

    ! source file contains the complex source for multiple periods
    call global_read_modelParam(source, source_model_file, source_imag)
    allocate(coeff_real(source%nc), coeff_imag(source%nc), coeff(source%nc), STAT=istat)
    call global_getParamValues(source, coeff_real)
    call global_getParamValues(source_imag, coeff_imag)
    coeff = dcmplx(coeff_real, coeff_imag)

    ! blocks: periods outer, modes inner
    nper = source%nL
    n_modes = source%nModes
    n_periods = nper / n_modes
    allocate(T(nper), STAT=istat)
    do i = 1,nper
       days = source%L(i)%period
       T(i) = days * (24*3600)
    end do
    lmax = global_getDegree(source)
    ncoeff = (lmax + 1)**2

    if (cfg%fake_center) then
       call recenter_grid_fake_pole(grid, cfg%fake_center_lat, cfg%fake_center_lon)
    end if

    ! earth radius and domain top radius (in metres); the same literals as FWD1D
    earth%r0  = 6371.0e3
    earth%rmax= 1.0e3 * grid%r(1)
    earth%tol = 1.e-9
    earth%tau = 0.0e0

    ! layers include the core
    allocate(earth%layer(nL+1), earth%sigma(nL+1), STAT=istat)
    earth%layer(1) = 0.0d0
    earth%layer(2:nL+1) = 1.0e3 * depths(1:nL)
    earth%sigma(1:nL) = 10.0**( -logrho(1:nL) )
    earth%sigma(nL+1) = 10.0**( 5.0 ) ! core conductivity

    write(*,*) 'Tops of model layers: ',earth%layer
    write(*,*) 'Conductivity values:  ',earth%sigma

    if (primary_grid == 'H') then
       call create_cvector(grid, h1d, EDGE)
       call create_cvector(grid, e1d, FACE)
    else if (primary_grid == 'E') then
       call create_cvector(grid, e1d, EDGE)
       call create_cvector(grid, h1d, FACE)
    else
       call errStop('Unknown primary_grid flag; valid options are H (default) and E')
    end if

    if (cfg%surface_output) then
       allocate(Hsurf(grid%nx,grid%ny,3), Esurf(grid%nx,grid%ny,3), STAT=istat)
    end if

    if (solver == 'S1') then
       solver_tag = 's1'
    else
       solver_tag = 's2'
    end if

    if (output_format == 'OFF' .and. .not. cfg%surface_output) then
       call errStop('primary_output=off leaves no output: set primary_surface_output=.true. to write the &
                     &surface fields, or choose primary_output=modem/global for the volume output')
    end if
    if (output_format == 'MODEM' .and. primary_grid /= 'E') then
       call errStop('primary_output=modem requires primary_grid=E')
    end if

    if (output_format == 'MODEM' .and. trim(cfg%esoln_output) == 'ALL') then
       modem_file = trim(fields_output_file)//'.'//trim(solver_tag)//'.'//trim(conv_name)//'.esoln'
       write(*,*) 'Writing ModEM-format E-field solution to: ',trim(modem_file)
       call write_modem_header(modem_file, grid, n_periods, n_modes)
    end if

    if (cfg%qresponse_output) then
       allocate(Qresp(lmax), Cresp(lmax), STAT=istat)
       qfile = trim(fields_output_file)//'.'//trim(solver_tag)//'.qresp'
       write(*,*) 'Writing Q- and C-responses to: ',trim(qfile)
       open(ioQRESP,file=qfile,status='unknown',form='formatted',iostat=ios)
       write(ioQRESP,'(a)') '# FWD1D Q- and C-responses of the layered model '//trim(layered_model_file)// &
                            ' SOLVER='//trim(solver)
       write(ioQRESP,'(a)') '# Q_l = iota_l/eps_l (internal/external magnetic scalar potential); '// &
                            'C_l = a(l-(l+1)Q_l)/(l(l+1)(1+Q_l))'
       write(ioQRESP,'(a)') '# time convention: NATIVE e^{-i*omega*t} (conjugate of the e^{+i*omega*t} '// &
                            'literature values: here Im C > 0, Im Q < 0)'
       write(ioQRESP,'(a,f12.4,a,es12.4,a)') '# reference radius a [km] = ', (earth%r0+1.0d0)/1.0d3, &
                            '   surface conductance tau [S] = ', earth%tau, ''
       write(ioQRESP,'(a)') '# period_s  l  Re(Q)  Im(Q)  Re(C)_km  Im(C)_km'
    end if

    icoeff = 0

    do i = 1,nper
       iper  = (i-1)/n_modes + 1
       imode = mod(i-1,n_modes) + 1
       write(ich,'(i2.2)') iper
       write(ichmode,'(i2.2)') imode

       days = T(i)/(24*3600)
       write(*,*) 'Computing the fields for period ',trim(ich),' mode ',trim(ichmode),': ',days,' days'

       ! Q/C-responses: a model property, once per period group
       if (cfg%qresponse_output .and. imode == 1) then
          if (solver == 'S1') then
             call qResponse1d(earth,lmax,T(i),Qresp,Cresp)
          else
             call qResponse1d_s2(earth,lmax,T(i),Qresp,Cresp)
          end if
          do lq = 1,lmax
             write(ioQRESP,'(es16.8,i5,4es18.9)') T(i), lq, real(Qresp(lq)), aimag(Qresp(lq)), &
                  real(Cresp(lq))/1.0d3, aimag(Cresp(lq))/1.0d3
          end do
       end if

       ! source coefficients into the target basis and radial scale
       call rescale_source_coeffs(coeff(icoeff+1:icoeff+ncoeff), lmax, target_conv)
       call rescale_source_radial(coeff(icoeff+1:icoeff+ncoeff), lmax, solver, eff_radial, earth%r0)

       if (output_format /= 'OFF') then
          if (solver == 'S1') then
             call sourceField1d(earth,lmax,coeff(icoeff+1:icoeff+ncoeff),T(i),grid,h1d,e1d)
          else
             call sourceField1d_s2(earth,lmax,coeff(icoeff+1:icoeff+ncoeff),T(i),grid,h1d,e1d)
          end if
       end if

       if (cfg%surface_output) then
          if (solver == 'S1') then
             call surfaceField1d(earth,lmax,coeff(icoeff+1:icoeff+ncoeff),T(i),grid,Hsurf,Esurf)
          else
             call surfaceField1d_s2(earth,lmax,coeff(icoeff+1:icoeff+ncoeff),T(i),grid,Hsurf,Esurf)
          end if
          if (native%time_convention /= target_conv%time_convention) then
             Hsurf = conjg(Hsurf); Esurf = conjg(Esurf)
          end if
          if (target_conv%modem_normalize) then
             d_air = grid%r(1)*1.0d3 - earth%r0
             Gnorm = 1.5d0 * sqrt(3.0d0/(4.0d0*PI)) * d_air
             msfac = 1.0d0 / dcmplx(0.0d0, (2.0d0*PI/T(i))*MU_0*Gnorm)
             Hsurf = msfac*Hsurf; Esurf = msfac*Esurf
          end if
       end if

       icoeff = icoeff + ncoeff

       if (output_format /= 'OFF') then
          call apply_output_convention(h1d, e1d, native, target_conv)
       end if
       if (output_format /= 'OFF' .and. target_conv%modem_normalize) then
          call apply_modem_normalization(h1d, e1d, 2.0d0*PI/T(i), grid%r(1)*1.0d3 - earth%r0)
       end if

       call reset_time(fwd1d_timer)

       if (output_format == 'MODEM') then
          omega_i = 2.0d0*PI/T(i)
          select case (trim(cfg%esoln_output))
          case ('ALL')
             call write_modem_efield_block(e1d, iper, imode, omega_i)
             write(*,*) 'Wrote period ',trim(ich),' mode ',trim(ichmode),' to ',trim(modem_file)
          case ('PER_PERIOD')
             if (imode == 1) then
                modem_file = tag_esoln_file(trim(fields_output_file)//'.'//trim(solver_tag)// &
                             '.'//trim(conv_name)//'.esoln', iper, 0)
                write(*,*) 'Writing ModEM-format E-field solution to: ',trim(modem_file)
                call write_modem_header(modem_file, grid, 1, n_modes)
             end if
             call write_modem_efield_block(e1d, iper, imode, omega_i)
             write(*,*) 'Wrote period ',trim(ich),' mode ',trim(ichmode),' to ',trim(modem_file)
             if (imode == n_modes) close(ioE)
          case ('PER_PERIOD_MODE')
             modem_file = tag_esoln_file(trim(fields_output_file)//'.'//trim(solver_tag)// &
                          '.'//trim(conv_name)//'.esoln', iper, imode)
             write(*,*) 'Writing ModEM-format E-field solution to: ',trim(modem_file)
             call write_modem_header(modem_file, grid, 1, 1)
             call write_modem_efield_block(e1d, iper, imode, omega_i)
             write(*,*) 'Wrote period ',trim(ich),' mode ',trim(ichmode),' to ',trim(modem_file)
             close(ioE)
          end select
       else if (output_format == 'GLOBAL') then
          cfile = trim(fields_output_file)//'.'//trim(solver_tag)//'.'//trim(conv_name)// &
                  '.'//primary_grid//'-grid.T'//trim(ich)//'.mode'//trim(ichmode)//'.hfield'
          write(*,*) 'Writing to H file: ',trim(cfile)
          open(ioWRITE,file=cfile,status='unknown',form='formatted',iostat=ios)
          write(period_str,'(f14.3)') T(i)
          hdr = "# FWD1D full EM field solution H output for period "//trim(adjustl(period_str))//" secs, mode "// &
                trim(ichmode)//". OUTPUT_CONVENTION="//trim(conv_name)//" SOLVER="//trim(solver)// &
                " time="//trim(target_conv%time_convention)//" norm="//trim(target_conv%harmonic_norm)// &
                " theta="//trim(target_conv%theta_convention)//" r="//trim(target_conv%r_convention)
          write(ioWRITE,'(a)') trim(hdr)
          write(ioWRITE,'(i3)') 1
          call write_cvector(ioWRITE,h1d)
          close(ioWRITE)

          cfile = trim(fields_output_file)//'.'//trim(solver_tag)//'.'//trim(conv_name)// &
                  '.'//primary_grid//'-grid.T'//trim(ich)//'.mode'//trim(ichmode)//'.efield'
          write(*,*) 'Writing to E file: ',trim(cfile)
          open(ioWRITE,file=cfile,status='unknown',form='formatted',iostat=ios)
          write(period_str,'(f14.3)') T(i)
          hdr = "# FWD1D full EM field solution E output for period "//trim(adjustl(period_str))//" secs, mode "// &
                trim(ichmode)//". OUTPUT_CONVENTION="//trim(conv_name)//" SOLVER="//trim(solver)// &
                " time="//trim(target_conv%time_convention)//" norm="//trim(target_conv%harmonic_norm)// &
                " theta="//trim(target_conv%theta_convention)//" r="//trim(target_conv%r_convention)
          write(ioWRITE,'(a)') trim(hdr)
          write(ioWRITE,'(i3)') 1
          call write_cvector(ioWRITE,e1d)
          close(ioWRITE)
       end if

       ! surface fields at r=R_earth, lateral cell centres
       if (cfg%surface_output) then
          sfile = trim(fields_output_file)//'.'//trim(solver_tag)//'.'//trim(conv_name)// &
                  '.T'//trim(ich)//'.mode'//trim(ichmode)//'.surface'
          write(*,*) 'Writing surface fields to: ',trim(sfile)
          open(ioWRITE,file=sfile,status='unknown',form='formatted',iostat=ios)
          write(period_str,'(f14.3)') T(i)
          hdr = "# FWD1D SURFACE fields (r=R_earth, cell centres) for period "//trim(adjustl(period_str))// &
                " secs, mode "//trim(ichmode)//". OUTPUT_CONVENTION="//trim(conv_name)// &
                " SOLVER="//trim(solver)//" time="//trim(target_conv%time_convention)
          write(ioWRITE,'(a)') trim(hdr)
          write(ioWRITE,'(a)') "# lat_deg lon_deg  Re(Hr) Im(Hr) Re(Hth) Im(Hth) Re(Hph) Im(Hph)"// &
                               "  Re(Er) Im(Er) Re(Eth) Im(Eth) Re(Eph) Im(Eph)"
          do js = 1,grid%ny
             th_mid = grid%th(js) + grid%dt(js)/2
             lat_deg = 90.0d0 - th_mid*R2D
             do is = 1,grid%nx
                ph_mid = grid%ph(is) + grid%dp(is)/2
                lon_deg = ph_mid*R2D
                write(ioWRITE,'(2f11.4,12es16.7)') lat_deg, lon_deg, &
                     real(Hsurf(is,js,1)), aimag(Hsurf(is,js,1)), &
                     real(Hsurf(is,js,2)), aimag(Hsurf(is,js,2)), &
                     real(Hsurf(is,js,3)), aimag(Hsurf(is,js,3)), &
                     real(Esurf(is,js,1)), aimag(Esurf(is,js,1)), &
                     real(Esurf(is,js,2)), aimag(Esurf(is,js,2)), &
                     real(Esurf(is,js,3)), aimag(Esurf(is,js,3))
             end do
          end do
          close(ioWRITE)
       end if

       write(*,*) 'Done writing to file: ',elapsed_time(fwd1d_timer),' secs'
    end do

    if (output_format == 'MODEM' .and. trim(cfg%esoln_output) == 'ALL') then
       close(ioE)
    end if
    if (cfg%qresponse_output) then
       close(ioQRESP)
       deallocate(Qresp, Cresp, STAT=istat)
    end if

    deallocate(depths,coeff,coeff_real,coeff_imag,logrho,T, STAT=istat)
    deallocate(earth%layer,earth%sigma, STAT=istat)
    if (cfg%surface_output) deallocate(Hsurf, Esurf, STAT=istat)
    call global_deall_modelParam(model)
    call global_deall_modelParam(source)
    call global_deall_modelParam(source_imag)
    call deall_cvector(h1d)
    call deall_cvector(e1d)
    write(*,*) 'Total time taken: ',saved_time(fwd1d_timer),' secs'

  end subroutine primary1d_run_fwd1d

  ! ***************************************************************************
  ! * native solver E (global layout, KELBERT2006 axes, r component positive
  ! * up, k = 1 at the top of the air) -> ModEM's MT layout (x = north,
  ! * y = east, z = down; index i = latitude S->N, j = longitude, k = 1 at the
  ! * top). Reproduces what FWD1D's .esoln output does to the field: its
  ! * apply_output_convention to EGBERTKELBERT2012 (theta and r reversed and
  ! * negated) followed by the writer's transpose_12_reverse_3, whose third-axis
  ! * reversal undoes the r-index reversal. Net: negate the r component, then
  ! * coordFlip KELBERT2006 -> MODEM_MT. The time convention is conjugated if
  ! * native and target differ. Normalization is not applied here.
  ! * eMT keeps a pointer to the global grid; point it at the ModEM grid
  ! * before using it with ModEM operators.
  subroutine primary1d_native_to_modem(eNative, eMT, native, target_conv)

    type(cvector), intent(in)              :: eNative
    type(cvector), intent(inout)           :: eMT
    type(output_convention_t), intent(in)  :: native, target_conv
    type(cvector)                          :: tmp

    tmp = eNative
    tmp%z = -tmp%z
    if (native%time_convention /= target_conv%time_convention) then
       tmp%x = conjg(tmp%x); tmp%y = conjg(tmp%y); tmp%z = conjg(tmp%z)
    end if
    call coordFlip(eMT, tmp, GC_KELBERT2006, GC_MODEM_MT, 'field')
    call deall_cvector(tmp)

  end subroutine primary1d_native_to_modem

  ! ***************************************************************************
  ! * Step 3: the internal primary for the SFF
  ! ***************************************************************************

  ! ***************************************************************************
  ! * centre of the region of a global-layout grid: the colatitude and
  ! * longitude (radians) of the midpoints of its theta and phi edge ranges
  subroutine primary1d_region_centre(ggrid, theta0, phi0)
    type(grid_t), intent(in) :: ggrid
    real(8), intent(out)     :: theta0, phi0
    theta0 = 0.5d0*(ggrid%th(1) + ggrid%th(ggrid%ny+1))
    phi0   = 0.5d0*(ggrid%ph(1) + ggrid%ph(ggrid%nx+1))
  end subroutine primary1d_region_centre

  ! ***************************************************************************
  ! * the MT preset (use a, design section 0.5): two l=1 modes rotated exactly
  ! * to the region centre (theta0, phi0). Mode 1 is a uniform inducing field
  ! * along local north at the centre, mode 2 along local west, with the same
  ! * amplitude. A uniform field along the unit vector n (Earth-centred, z on
  ! * the rotation axis) has c(1,0) = n_z, c(1,+1) = (-n_x + i n_y)/sqrt(2),
  ! * c(1,-1) = (n_x + i n_y)/sqrt(2) in the fully normalized Condon-Shortley
  ! * basis of EGBERTKELBERT2012[_MODEM]. At (90, 90) deg this is global1d's
  ! * MTsource.3per.prm with mode 2 at -+1/sqrt(2) instead of -+1/2.
  ! * coeff(:,imode) is in the solvers' order (0,0), (1,0), (1,1), (1,-1).
  subroutine primary1d_preset_coeffs(theta0, phi0, coeff)
    real(8), intent(in)     :: theta0, phi0
    complex(8), intent(out) :: coeff(4,2)
    real(8)                 :: n(3,2), s2
    integer                 :: imode
    s2 = sqrt(2.0d0)
    n(:,1) = (/ -cos(theta0)*cos(phi0), -cos(theta0)*sin(phi0), sin(theta0) /)  ! local north
    n(:,2) = (/  sin(phi0),             -cos(phi0),             0.0d0       /)  ! local west
    do imode = 1,2
       coeff(1,imode) = (0.0d0, 0.0d0)
       coeff(2,imode) = dcmplx(n(3,imode), 0.0d0)
       coeff(3,imode) = dcmplx(-n(1,imode), n(2,imode)) / s2
       coeff(4,imode) = dcmplx( n(1,imode), n(2,imode)) / s2
    end do
  end subroutine primary1d_preset_coeffs

  ! ***************************************************************************
  ! * write a source in global1d's .prm format (periods outer, modes inner,
  ! * periods in seconds), with full double precision so that it reads back
  ! * exactly. coeff(icoeff, imode, iper) in the solvers' order.
  subroutine primary1d_write_source_prm(fname, periods, coeff, comment)
    character(*), intent(in) :: fname, comment
    real(8), intent(in)      :: periods(:)
    complex(8), intent(in)   :: coeff(:,:,:)
    integer                  :: lmax, nper, nmodes, iper, imode, l, m, idx, ios, sgn

    lmax   = nint(sqrt(real(size(coeff,1),8))) - 1
    nmodes = size(coeff,2)
    nper   = size(coeff,3)
    open(ioWRITE, file=fname, status='unknown', form='formatted', iostat=ios)
    if (ios /= 0) call errStop('primary1d_write_source_prm: could not open '//trim(fname))
    write(ioWRITE,'(a,i0,a,i0,a,i0)') 'Format: harmonic periods ', nper, ' modes ', nmodes, ' degree ', lmax
    do iper = 1,nper
       do imode = 1,nmodes
          write(ioWRITE,'(a)') ''
          write(ioWRITE,'(a,i0,a,es24.16,a,i0)') 'linear degree ', lmax, ' period ', periods(iper), &
                                                ' secs mode ', imode
          write(ioWRITE,'(a)') 'l'//achar(9)//'m'//achar(9)//'real'//achar(9)//'imag'//achar(9)// &
                               'min'//achar(9)//'max'
          write(ioWRITE,'(i0,1x,i0,2(1x,es24.16),a)') 0, 0, real(coeff(1,imode,iper)), &
                                                     aimag(coeff(1,imode,iper)), '  -1.0  1.0  const'
          idx = 1
          do l = 1,lmax
             do m = 0,l
                do sgn = 1,-1,-2
                   if (m == 0 .and. sgn == -1) cycle
                   idx = idx + 1
                   write(ioWRITE,'(i0,1x,i0,2(1x,es24.16),a)') l, sgn*m, real(coeff(idx,imode,iper)), &
                        aimag(coeff(idx,imode,iper)), '  -1.0  1.0  const'
                end do
             end do
          end do
       end do
    end do
    close(ioWRITE)
    if (len_trim(comment) > 0) write(*,*) trim(comment)//' '//trim(fname)
  end subroutine primary1d_write_source_prm

  ! ***************************************************************************
  ! * write a layered 1D model in global1d's .prm format (layer bottom depths
  ! * in km, log10 resistivity), full double precision
  subroutine write_layered_prm(fname, depths_km, logrho)
    character(*), intent(in) :: fname
    real(8), intent(in)      :: depths_km(:), logrho(:)
    integer                  :: i, ios
    open(ioWRITE, file=fname, status='unknown', form='formatted', iostat=ios)
    if (ios /= 0) call errStop('write_layered_prm: could not open '//trim(fname))
    write(ioWRITE,'(a,i0,a)') 'Format: harmonic layers ', size(depths_km), ' degree 0'
    do i = 1,size(depths_km)
       write(ioWRITE,'(a)') ''
       write(ioWRITE,'(a,es24.16)') 'log degree 0 layer ', depths_km(i)
       write(ioWRITE,'(a)') 'l'//achar(9)//'m'//achar(9)//'value'//achar(9)//'min'//achar(9)//'max'
       write(ioWRITE,'(a,es24.16,a)') '0 0 ', logrho(i), '  -1.0  1.0  const'
    end do
    close(ioWRITE)
  end subroutine write_layered_prm

  ! ***************************************************************************
  ! * true if the file is in global1d's .prm format (first line 'Format:')
  logical function is_global_prm(fname)
    character(*), intent(in) :: fname
    character(len=256)       :: line
    integer                  :: iu, ios
    open(newunit=iu, file=fname, status='old', action='read', form='formatted', iostat=ios)
    if (ios /= 0) call errStop('Primary1D: cannot open the layered model file '//trim(fname))
    line = ''
    do
       read(iu,'(a)',iostat=ios) line
       if (ios /= 0) exit
       if (len_trim(line) > 0) exit
    end do
    close(iu)
    is_global_prm = (index(adjustl(line),'Format:') == 1)
  end function is_global_prm

  ! ***************************************************************************
  ! * the layered 1D model of a laterally uniform ModEM model m on grid (its
  ! * earth layers): sigmaPrimary is m (same paramType and air value); the 1D
  ! * model has one layer per earth layer and the core (1e5 S/m, as in FWD1D)
  ! * at the grid bottom. Stops if m is not laterally uniform (rel 1e-12).
  ! * Also returns the layers as bottoms (km) and log10 resistivity.
  subroutine uniform_model_to_1d(grid, m, what, earth, sigmaPrimary, depths_km, logrho)

    type(grid_t), target, intent(in)       :: grid
    type(modelParam_t), intent(in)         :: m
    character(*), intent(in)               :: what
    type(conf1d_t), intent(inout)          :: earth
    type(modelParam_t), intent(inout)      :: sigmaPrimary
    real(8), allocatable, intent(out)      :: depths_km(:), logrho(:)

    type(rscalar)                          :: v, v1, vs
    character(len=80)                      :: ptype
    real(kind=prec)                        :: vAir, ref, zs
    integer                                :: nL, k, nzA, nzE, istat
    character(len=300)                     :: msg

    nzA = grid%nzAir
    nzE = grid%nzEarth
    zs  = grid%zEdge(nzA+1)
    call getType_modelParam(m, ptype)
    call getValue_modelParam(m, ptype, v1, vAir)
    do k = 1,nzE
       ref = max(1.0d0, abs(v1%v(1,1,k)))
       if (maxval(abs(v1%v(:,:,k) - v1%v(1,1,k))) > 1.0d-12*ref) then
          write(msg,'(a,i0,a)') 'Primary1D: the layered model is not laterally uniform (earth layer ', &
               k,'): '//what//' -- the depth-averaged model is primary_model = ''average'''
          call errStop(trim(msg))
       end if
    end do
    call create_rscalar(grid, v, CELL_EARTH)
    v%v = v1%v
    call create_modelParam(grid, ptype, sigmaPrimary, v, vAir)
    call deall_rscalar(v)

    ptype = LINEAR
    call getValue_modelParam(m, ptype, vs)
    nL = nzE
    allocate(depths_km(nL), logrho(nL), STAT=istat)
    allocate(earth%layer(nL+1), earth%sigma(nL+1), STAT=istat)
    earth%layer(1) = 0.0d0
    do k = 1,nL
       earth%layer(k+1) = grid%zEdge(nzA+k+1) - zs
       earth%sigma(k)   = vs%v(1,1,k)
       depths_km(k)     = earth%layer(k+1)/1.0d3
       logrho(k)        = -log10(earth%sigma(k))
    end do
    earth%sigma(nL+1) = 10.0**( 5.0 ) ! core conductivity, at the grid bottom

    call deall_rscalar(v1)
    call deall_rscalar(vs)

  end subroutine uniform_model_to_1d

  ! ***************************************************************************
  ! * primary_model = 'average': the depth-averaged 1D model of the 3D model
  ! * sigma (design 6.3): in each earth layer, the volume-weighted mean of the
  ! * natural log of the conductivity, i.e. the volume-weighted geometric mean
  ! * of sigma. All cells of a layer have the same radial extent, so the volume
  ! * weights are the cell areas, (lon width) x (sin lat_top - sin lat_bottom).
  ! * The air is not averaged (its value is kept). The result avg is laterally
  ! * uniform, on the grid of sigma, in sigma's paramType; a layer that is
  ! * already uniform keeps its value exactly (so 'average' of a layered model
  ! * reproduces it bit for bit).
  subroutine primary1d_average_model(grid, sigma, avg, verbose)

    type(grid_t), target, intent(in)       :: grid
    type(modelParam_t), intent(in)         :: sigma
    type(modelParam_t), intent(inout)      :: avg
    logical, intent(in)                    :: verbose

    type(rscalar)                          :: v0, vl, va
    character(len=80)                      :: ptype, ptype_ln
    real(kind=prec)                        :: vAir, mln, wsum, spread
    real(kind=prec), allocatable           :: w(:,:)
    integer                                :: i, j, k, nzE, nuni, istat

    nzE = grid%nzEarth
    call getType_modelParam(sigma, ptype)
    call getValue_modelParam(sigma, ptype, v0, vAir)
    ptype_ln = LOGE
    call getValue_modelParam(sigma, ptype_ln, vl)

    allocate(w(grid%nx, grid%ny), STAT=istat)
    do j = 1,grid%ny
       do i = 1,grid%nx
          w(i,j) = (grid%dy(j)*D2R) * (sin(grid%xEdge(i+1)*D2R) - sin(grid%xEdge(i)*D2R))
       end do
    end do
    wsum = sum(w)

    call create_rscalar(grid, va, CELL_EARTH)
    nuni = 0
    spread = 0.0d0
    do k = 1,nzE
       if (maxval(v0%v(:,:,k)) == minval(v0%v(:,:,k))) then
          va%v(:,:,k) = v0%v(1,1,k)
          nuni = nuni + 1
       else
          mln = sum(w * vl%v(:,:,k)) / wsum
          spread = max(spread, (maxval(vl%v(:,:,k)) - minval(vl%v(:,:,k)))/log(10.0d0))
          select case (trim(ptype))
          case ('LOGE')
             va%v(:,:,k) = mln
          case ('LOG10')
             va%v(:,:,k) = mln / log(10.0d0)
          case ('LINEAR')
             va%v(:,:,k) = exp(mln)
          case default
             call errStop('primary1d_average_model: unknown paramType '//trim(ptype))
          end select
       end if
    end do
    call create_modelParam(grid, ptype, avg, va, vAir)

    if (verbose) then
       write(*,'(a,i0,a,i0,a,f8.3,a)') ' Primary1D: depth-averaged model: ', nzE, ' earth layers, ', &
            nzE-nuni, ' of them laterally varying (largest spread ', spread, ' in log10 sigma)'
    end if
    call deall_rscalar(v0)
    call deall_rscalar(vl)
    call deall_rscalar(va)
    deallocate(w, STAT=istat)

  end subroutine primary1d_average_model

  ! ***************************************************************************
  ! * the layered 1D model of the primary, from primary_model_file:
  ! *  - a global1d .prm (layer bottom depths in km, log10 resistivity): the
  ! *    model as given drives the 1D solver, as in FWD1D. sigmaPrimary is its
  ! *    projection on the ModEM grid; every layer interface above the grid
  ! *    bottom must lie on a grid depth (1 m tolerance), so that the
  ! *    projection is exact, and the core must not start above the bottom;
  ! *  - a ModEM model file (.rho etc.), laterally uniform, on the same grid as
  ! *    the 3D model: sigmaPrimary is the model as read; the 1D model has one
  ! *    layer per earth layer of the grid, and the core (1e5 S/m, as in FWD1D)
  ! *    starts at the grid bottom -- global1d's own .rho -> .prm convention.
  ! * Also returns the model as layer bottoms (km) and log10 resistivity, for
  ! * the diagnostic outputs. The surface must be at depth 0 (grid%oz = 0).
  ! * An empty model_file is primary_model = 'average': model3d (the 3D model)
  ! * averaged over each earth layer (primary1d_average_model), which then takes
  ! * the route of a laterally uniform ModEM model.
  subroutine primary1d_build_model(grid, airLayers, model_file, ggrid, earth, sigmaPrimary, &
                                   depths_km, logrho, verbose, model3d)

    type(grid_t), target, intent(in)       :: grid
    type(airLayers_t), intent(in)          :: airLayers
    character(*), intent(in)               :: model_file
    type(grid_t), intent(in)               :: ggrid
    type(conf1d_t), intent(inout)          :: earth
    type(modelParam_t), intent(inout)      :: sigmaPrimary
    real(8), allocatable, intent(out)      :: depths_km(:), logrho(:)
    logical, intent(in)                    :: verbose
    type(modelParam_t), intent(in), optional :: model3d

    type(global_modelParam_t)              :: gmodel
    type(grid_t), target                   :: g1
    type(airLayers_t)                      :: air1
    type(modelParam_t)                     :: m1
    type(rscalar)                          :: v
    character(len=80)                      :: ptype
    real(kind=prec)                        :: ztop, zbot, zmid, zs, zbot_grid, d, ref
    real(kind=prec), parameter             :: TOL_M = 1.0d0
    integer                                :: nL, i, k, il, nzA, nzE, istat
    character(len=300)                     :: msg

    if (abs(grid%oz) > 0.0d0) then
       call errStop('Primary1D: the model''s z origin must be 0 (the surface at the Earth radius)')
    end if
    nzA = grid%nzAir
    nzE = grid%nzEarth
    zs  = grid%zEdge(nzA+1)
    zbot_grid = grid%zEdge(grid%nz+1) - zs

    if (len_trim(model_file) == 0) then
       ! ---- primary_model = 'average': the 3D model averaged over each earth
       ! layer, then exactly the route of a laterally uniform ModEM model
       if (.not. present(model3d)) then
          call errStop('Primary1D: primary_model = ''average'' needs the 3D model')
       end if
       call primary1d_average_model(grid, model3d, m1, verbose)
       call uniform_model_to_1d(grid, m1, 'the depth-averaged 3D model', earth, sigmaPrimary, &
                                depths_km, logrho)
       call deall_modelParam(m1)
       if (verbose) then
          write(*,'(a,i0,a,f10.3,a)') ' Primary1D: layered model (the depth-averaged 3D model), ', nzE, &
               ' layers; core at the grid bottom, ', (grid%zEdge(grid%nz+1) - zs)/1.0d3, ' km'
       end if
    else if (is_global_prm(model_file)) then
       ! ---- global1d layered .prm: as FWD1D reads it
       call global_read_modelParam(gmodel, model_file)
       if (gmodel%nL /= gmodel%nc) then
          call errStop('Primary1D: the layered model file is not layered 1D: '//trim(model_file))
       end if
       nL = gmodel%nL
       allocate(depths_km(nL), logrho(nL), STAT=istat)
       do i = 1,nL
          depths_km(i) = gmodel%L(i)%depth
       end do
       call global_getParamValues(gmodel, logrho)
       call global_deall_modelParam(gmodel)

       allocate(earth%layer(nL+1), earth%sigma(nL+1), STAT=istat)
       earth%layer(1) = 0.0d0
       earth%layer(2:nL+1) = 1.0e3 * depths_km(1:nL)
       earth%sigma(1:nL) = 10.0**( -logrho(1:nL) )
       earth%sigma(nL+1) = 10.0**( 5.0 ) ! core conductivity

       if (zbot_grid > earth%layer(nL+1) + TOL_M) then
          write(msg,'(a,f12.4,a,f12.4,a)') 'Primary1D: the layered model ends (core at ', &
               earth%layer(nL+1)/1.0d3,' km) above the bottom of the grid (', zbot_grid/1.0d3, ' km)'
          call errStop(trim(msg))
       end if
       ! sigmaPrimary: the model on the grid's earth layers
       call create_rscalar(grid, v, CELL_EARTH)
       do k = 1,nzE
          ztop = grid%zEdge(nzA+k)   - zs
          zbot = grid%zEdge(nzA+k+1) - zs
          do i = 2,nL
             d = earth%layer(i)
             if (d > ztop + TOL_M .and. d < zbot - TOL_M) then
                write(msg,'(a,f14.6,a,i0,a,f14.6,a,f14.6,a)') 'Primary1D: a layer interface (', &
                     d/1.0d3,' km) lies inside grid layer ',k,' (',ztop/1.0d3,' - ',zbot/1.0d3, &
                     ' km); put the interfaces of the layered model on grid depths'
                call errStop(trim(msg))
             end if
          end do
          zmid = 0.5d0*(ztop + zbot)
          il = 1
          do i = 1,nL
             if (earth%layer(i) <= zmid) il = i
          end do
          v%v(:,:,k) = log(earth%sigma(il))
       end do
       ptype = LOGE
       call create_modelParam(grid, ptype, sigmaPrimary, v)
       call deall_rscalar(v)
       if (verbose) then
          write(*,'(a,i0,a,f10.3,a)') ' Primary1D: layered model (global1d .prm), ', nL, &
               ' layers; core at ', earth%layer(nL+1)/1.0d3, ' km'
       end if
    else
       ! ---- a ModEM model file on the same grid, laterally uniform. Read it
       ! with a deep copy of the air-layer settings (read_modelParam resets
       ! the Dz pointer of the structure it is given).
       air1%method    = airLayers%method
       air1%Nz        = airLayers%Nz
       air1%MaxHeight = airLayers%MaxHeight
       air1%MinTopDz  = airLayers%MinTopDz
       air1%alpha     = airLayers%alpha
       air1%allocated = .false.
       nullify(air1%Dz)
       if (airLayers%allocated .and. index(airLayers%method,'read from file') > 0) then
          allocate(air1%Dz(size(airLayers%Dz)), STAT=istat)
          air1%Dz = airLayers%Dz
          air1%allocated = .true.
       end if
       call read_modelParam(g1, air1, m1, model_file)

       if (g1%nx /= grid%nx .or. g1%ny /= grid%ny .or. g1%nzEarth /= nzE) then
          call errStop('Primary1D: the layered model file is not on the grid of the 3D model: '// &
                       trim(model_file))
       end if
       ref = max(maxval(abs(grid%dx)), maxval(abs(grid%dy)))
       if (maxval(abs(g1%dx - grid%dx)) > 1.0d-6*ref .or. maxval(abs(g1%dy - grid%dy)) > 1.0d-6*ref .or. &
           maxval(abs(g1%dz(g1%nzAir+1:g1%nz) - grid%dz(nzA+1:grid%nz))) > 1.0d-6*maxval(grid%dz) .or. &
           abs(g1%ox - grid%ox) > 1.0d-6*max(1.0d0,abs(grid%ox)) .or. &
           abs(g1%oy - grid%oy) > 1.0d-6*max(1.0d0,abs(grid%oy))) then
          call errStop('Primary1D: the layered model file is not on the grid of the 3D model: '// &
                       trim(model_file))
       end if

       call uniform_model_to_1d(grid, m1, trim(model_file), earth, sigmaPrimary, depths_km, logrho)
       call deall_modelParam(m1)
       call deall_grid(g1)
       if (air1%allocated) deallocate(air1%Dz, STAT=istat)
       if (verbose) then
          write(*,'(a,i0,a,f10.3,a)') ' Primary1D: layered model (laterally uniform ModEM model), ', nL, &
               ' layers; core at the grid bottom, ', earth%layer(nL+1)/1.0d3, ' km'
       end if
    end if

    ! earth radius and domain top radius (in metres); the same literals as FWD1D
    earth%r0  = 6371.0e3
    earth%rmax= 1.0e3 * ggrid%r(1)
    earth%tol = 1.e-9
    earth%tau = 0.0e0
    earth%allocated = .true.

  end subroutine primary1d_build_model

  ! ***************************************************************************
  ! * the internal 1D primary of the SFF: fills sigmaPrimary (the layered model
  ! * on the grid) and eAllPrimary(iTx)%pol(iMode) (the primary E on the edges
  ! * of the ModEM grid) for every transmitter of txDict.
  ! *  use (a), no external_source_file: the MT preset rotated to the region
  ! *    centre; every transmitter must have 2 polarizations. The coefficients
  ! *    are defined in the EGBERTKELBERT2012 basis.
  ! *  use (b), external_source_file: its coefficients as read (no rotation,
  ! *    no rescale), in source_convention; its periods must include every
  ! *    transmitter's period (rel 1e-6) with nPol modes each.
  ! * The field is put in ModEM's bookkeeping (EGBERTKELBERT2012: e^{-iwt},
  ! * latitude S->N, z down) in both uses; the 1/(i w mu0 G) rescale is applied
  ! * when primary_normalization resolves to 'modem' (the 'auto' default for
  ! * use a). With verbose, logs the choices and writes the outputs that
  ! * primary_surface_output, primary_qresponse_output and primary_output =
  ! * 'global' ask for (through primary1d_run_fwd1d, on the same model, source
  ! * and grid); primary_output = 'modem' (the eAllPrimary dump) is written by
  ! * the caller (primary1d_esoln_name).
  subroutine primary1d_compute(cfg, grid, airLayers, model_file, sigmaPrimary, eAllPrimary, verbose, model3d)

    type(primary1d_cfg_t), intent(in)      :: cfg
    type(grid_t), target, intent(in)       :: grid
    type(airLayers_t), intent(in)          :: airLayers
    character(*), intent(in)               :: model_file
    type(modelParam_t), intent(inout)      :: sigmaPrimary
    type(solnVectorMTX_t), intent(inout)   :: eAllPrimary
    logical, intent(in)                    :: verbose
    type(modelParam_t), intent(in), optional :: model3d

    type(grid_t), target                   :: ggrid, ggrid_out
    type(conf1d_t)                         :: earth
    type(output_convention_t)              :: native, target_conv
    type(global_modelParam_t)              :: source, source_imag
    type(cvector)                          :: h1d, e1d, eMT
    character(len=12)                      :: eff_radial
    character(len=24)                      :: conv_name
    character(len=20)                      :: solver
    real(8), allocatable                   :: depths_km(:), logrho(:), Tfile(:), Tsolve(:), cre(:), cim(:)
    complex(8), allocatable                :: coeffAll(:,:,:), cfile(:), c(:)
    complex(8)                             :: preset(4,2), factor
    real(8)                                :: theta0, phi0, d_air, Gnorm
    integer                                :: nTx, iTx, imode, nmodes, lmax, ncoeff, nblk, nper_file
    integer                                :: iper, ib, i, istat
    logical                                :: use_b, found, diag
    type(primary1d_cfg_t)                  :: dcfg
    character(len=256)                     :: layered_for_diag
    character(len=300)                     :: msg

    if (.not. primary1D_available()) call errStop(trim(primary1d_cartesian_message()))
    if (.not. associated(txDict)) call errStop('Primary1D: no transmitters (read the data file first)')
    nTx = size(txDict)
    solver = cfg%solver
    use_b = len_trim(cfg%source_file) > 0
    conv_name = primary1d_convention_name(cfg)
    if (.not. use_b) then
       select case (trim(conv_name))
       case ('EGBERTKELBERT2012', 'EGBERTKELBERT2012_MODEM')
       case default
          call errStop('Primary1D: the MT preset (no external_source_file) is defined in the '// &
                       'EGBERTKELBERT2012 basis; source_convention must be ''auto'', '// &
                       '''EGBERTKELBERT2012'' or ''EGBERTKELBERT2012_MODEM'' (got '''//trim(conv_name)//''')')
       end select
    end if
    call primary1d_resolve_conventions(cfg, native, target_conv, eff_radial)

    ! the global view of the ModEM grid, and the layered model
    call setup_global_grid(grid, ggrid)
    call primary1d_build_model(grid, airLayers, model_file, ggrid, earth, sigmaPrimary, &
                               depths_km, logrho, verbose, model3d)

    ! ---- the source coefficients per transmitter and mode
    allocate(Tsolve(nTx), STAT=istat)
    if (.not. use_b) then
       lmax = 1; ncoeff = 4; nmodes = 2
       do iTx = 1,nTx
          if (txDict(iTx)%nPol /= 2) then
             write(msg,'(a,i0,a,i0,a)') 'Primary1D: the MT preset has 2 modes, but transmitter ',iTx, &
                  ' has ',txDict(iTx)%nPol,' polarizations; give an external_source_file (use b)'
             call errStop(trim(msg))
          end if
       end do
       call primary1d_region_centre(ggrid, theta0, phi0)
       call primary1d_preset_coeffs(theta0, phi0, preset)
       allocate(coeffAll(ncoeff, nmodes, nTx), STAT=istat)
       do iTx = 1,nTx
          coeffAll(:,:,iTx) = preset
          Tsolve(iTx) = txDict(iTx)%period
       end do
       if (verbose) then
          write(*,'(a,f10.5,a,f11.5,a)') ' Primary1D: source = MT preset (use a), rotated to the region centre (lat ', &
               90.0d0 - theta0*R2D, ', lon ', phi0*R2D, ') deg'
          do imode = 1,2
             write(*,'(a,i0,a,3(a,2es14.6,a))') '   mode ', imode, ':', ' c(1,0) = (', preset(2,imode), ')', &
                  ' c(1,1) = (', preset(3,imode), ')', ' c(1,-1) = (', preset(4,imode), ')'
          end do
       end if
    else
       call global_read_modelParam(source, cfg%source_file, source_imag)
       nblk   = source%nL
       nmodes = source%nModes
       nper_file = nblk / nmodes
       lmax   = global_getDegree(source)
       ncoeff = (lmax + 1)**2
       allocate(cre(source%nc), cim(source%nc), cfile(source%nc), Tfile(nblk), STAT=istat)
       call global_getParamValues(source, cre)
       call global_getParamValues(source_imag, cim)
       cfile = dcmplx(cre, cim)
       do ib = 1,nblk
          Tfile(ib) = source%L(ib)%period * (24*3600)
       end do
       allocate(coeffAll(ncoeff, nmodes, nTx), STAT=istat)
       do iTx = 1,nTx
          found = .false.
          do iper = 1,nper_file
             ib = (iper-1)*nmodes + 1
             if (abs(Tfile(ib) - txDict(iTx)%period) <= 1.0d-6*txDict(iTx)%period) then
                found = .true.
                exit
             end if
          end do
          if (.not. found) then
             write(msg,'(a,i0,a,es14.6,a)') 'Primary1D: transmitter ',iTx,' (period ',txDict(iTx)%period, &
                  ' s) has no period block in the external_source_file '//trim(cfg%source_file)
             call errStop(trim(msg))
          end if
          ! as for a primary field file (read_solnVectorMTX), the source file
          ! is authoritative for SFF transmitters: adopt its mode count (the
          ! data reader sets nPol = 2); any other transmitter type must match
          if (txDict(iTx)%nPol /= nmodes .and. trim(txDict(iTx)%tx_type) == 'SFF') then
             if (verbose) write(*,'(a,i0,a,i0,a,i0,a)') ' Primary1D: transmitter ',iTx,': nPol ', &
                  txDict(iTx)%nPol,' -> ',nmodes,' (the modes of the external_source_file)'
             txDict(iTx)%nPol = nmodes
          end if
          if (txDict(iTx)%nPol /= nmodes) then
             write(msg,'(a,i0,a,i0,a,i0,a)') 'Primary1D: transmitter ',iTx,' has ',txDict(iTx)%nPol, &
                  ' polarizations, but the external_source_file has ',nmodes,' modes per period: '// &
                  trim(cfg%source_file)
             call errStop(trim(msg))
          end if
          do imode = 1,nmodes
             ib = (iper-1)*nmodes + imode
             coeffAll(:,imode,iTx) = cfile((ib-1)*ncoeff+1 : ib*ncoeff)
          end do
          Tsolve(iTx) = Tfile((iper-1)*nmodes + 1)
       end do
       if (verbose) then
          write(*,'(a,i0,a,i0,a)') ' Primary1D: source = '//trim(cfg%source_file)//' (use b): degree ', &
               lmax,', ',nmodes,' modes; coefficients used as read (no rotation, no rescale)'
       end if
       deallocate(cre, cim, cfile, Tfile, STAT=istat)
       call global_deall_modelParam(source)
       call global_deall_modelParam(source_imag)
    end if
    if (verbose) then
       write(*,'(a)') ' Primary1D: solver '//trim(solver)//', source convention '//trim(conv_name)// &
                      ', field in ModEM''s bookkeeping (EGBERTKELBERT2012)'
       if (target_conv%modem_normalize) then
          write(*,'(a)') ' Primary1D: normalization ''modem'': the field is rescaled by 1/(i omega mu0 G)'
       else
          write(*,'(a)') ' Primary1D: normalization ''none'': the field is not rescaled'
       end if
    end if

    ! ---- solve and fill
    call create_cvector(ggrid, e1d, EDGE)
    call create_cvector(ggrid, h1d, FACE)
    allocate(c(ncoeff), STAT=istat)
    call create_solnVectorMTX(nTx, eAllPrimary)
    do iTx = 1,nTx
       call create_solnVector(grid, iTx, eAllPrimary%solns(iTx), nPol=nmodes)
       do imode = 1,nmodes
          c = coeffAll(:,imode,iTx)
          call rescale_source_coeffs(c, lmax, target_conv)
          call rescale_source_radial(c, lmax, solver, eff_radial, earth%r0)
          if (solver == 'S1') then
             call sourceField1d(earth,lmax,c,Tsolve(iTx),ggrid,h1d,e1d)
          else
             call sourceField1d_s2(earth,lmax,c,Tsolve(iTx),ggrid,h1d,e1d)
          end if
          call primary1d_native_to_modem(e1d, eMT, native, EGBERTKELBERT2012)
          if (target_conv%modem_normalize) then
             ! apply_modem_normalization's factor; d_air as in FWD1D
             d_air = ggrid%r(1)*1.0d3 - earth%r0
             Gnorm = 1.5_prec * sqrt(3.0_prec/(4.0_prec*PI)) * d_air
             factor = 1.0_prec / dcmplx(0.0_prec, (2.0d0*PI/Tsolve(iTx))*MU_0*Gnorm)
             eMT%x = factor*eMT%x ; eMT%y = factor*eMT%y ; eMT%z = factor*eMT%z
          end if
          ! east-west edges on a pole row have no length: not unknowns
          do i = 1,grid%nx+1
             if (abs(abs(grid%xEdge(i)) - 90.0d0) < 1.0d-10) eMT%y(i,:,:) = C_ZERO
          end do
          if (any(eMT%x /= eMT%x) .or. any(eMT%y /= eMT%y) .or. any(eMT%z /= eMT%z)) then
             write(msg,'(a,i0,a,i0)') 'Primary1D: the primary field has NaN values, transmitter ',iTx, &
                                      ', mode ',imode
             call errStop(trim(msg))
          end if
          eMT%grid => grid
          eAllPrimary%solns(iTx)%pol(imode) = eMT
       end do
       if (verbose) then
          write(*,'(a,i0,a,es13.6,a,i0,a)') ' Primary1D: transmitter ',iTx,' (',Tsolve(iTx),' s): ', &
               nmodes,' modes'
       end if
    end do
    call deall_cvector(e1d)
    call deall_cvector(h1d)
    call deall_cvector(eMT)
    deallocate(c, STAT=istat)

    ! ---- diagnostic outputs (rank 0): FWD1D's, on the same model, source and grid
    diag = verbose .and. (cfg%surface_output .or. cfg%qresponse_output .or. trim(cfg%output) /= 'off')
    if (diag) then
       if (.not. use_b) then
          call primary1d_write_source_prm(PRIMARY1D_OUTPUT_BASE//'.source.prm', Tsolve, coeffAll, &
               ' Primary1D: the rotated MT preset is written to')
       end if
       ! the layered model as a global1d .prm, unless it was given as one (the
       ! .rho route, or the depth-averaged model)
       ! (nested: Fortran need not short-circuit .and., and ifx does not)
       layered_for_diag = ''
       if (len_trim(model_file) > 0) then
          if (is_global_prm(model_file)) layered_for_diag = model_file
       end if
       if (len_trim(layered_for_diag) == 0) then
          layered_for_diag = PRIMARY1D_OUTPUT_BASE//'.model.prm'
          call write_layered_prm(layered_for_diag, depths_km, logrho)
          write(*,'(a)') ' Primary1D: the layered model is written to '//trim(layered_for_diag)
       end if
       if (cfg%surface_output .or. cfg%qresponse_output .or. trim(cfg%output) == 'global') then
          dcfg = cfg
          if (trim(cfg%output) /= 'global') dcfg%output = 'off'
          dcfg%fake_center = .false.
          call copy_grid(ggrid_out, ggrid)
          if (use_b) then
             call primary1d_run_fwd1d(dcfg, layered_for_diag, cfg%source_file, ggrid_out, PRIMARY1D_OUTPUT_BASE)
          else
             call primary1d_run_fwd1d(dcfg, layered_for_diag, PRIMARY1D_OUTPUT_BASE//'.source.prm', &
                                      ggrid_out, PRIMARY1D_OUTPUT_BASE)
          end if
          call deall_grid(ggrid_out)
       end if
    end if

    ! the S1 solver caches its Legendre values for one grid
    call legendre_deallocate_at_nodes()
    call legendre_deallocate_at_edges()
    deallocate(coeffAll, Tsolve, depths_km, logrho, STAT=istat)
    deallocate(earth%layer, earth%sigma, STAT=istat)
    call deall_grid(ggrid)

  end subroutine primary1d_compute

  ! ***************************************************************************
  ! * FWD1D's "fake pole" recentering: an additive shift of every theta and
  ! * phi node, so that the grid centre lands on (lat,lon). Not a rotation.
  ! * Test-only: reached from primary1d_run_fwd1d with cfg%fake_center, which
  ! * no namelist key sets (design section 0.5).
  subroutine recenter_grid_fake_pole(grid_arg, center_lat_deg, center_lon_deg)
    type(grid_t), intent(inout) :: grid_arg
    real(8), intent(in)         :: center_lat_deg, center_lon_deg
    real(8) :: theta_c_old, phi_c_old, theta_c_new, phi_c_new, dtheta, dphi
    integer :: ii

    if (abs(center_lat_deg) >= 90.0d0) then
       call errStop('recenter_grid_fake_pole: centre latitude must be in (-90,90)')
    end if
    theta_c_old = (minval(grid_arg%th(1:grid_arg%ny+1)) + maxval(grid_arg%th(1:grid_arg%ny+1))) / 2.0d0
    phi_c_old   = (minval(grid_arg%ph(1:grid_arg%nx+1)) + maxval(grid_arg%ph(1:grid_arg%nx+1))) / 2.0d0
    theta_c_new = (90.0d0 - center_lat_deg) * D2R
    phi_c_new   = modulo(center_lon_deg, 360.0d0) * D2R
    dtheta = theta_c_new - theta_c_old
    dphi   = phi_c_new - phi_c_old
    do ii = 1, grid_arg%ny+1
       grid_arg%th(ii) = grid_arg%th(ii) + dtheta
    end do
    do ii = 1, grid_arg%nx+1
       grid_arg%ph(ii) = modulo(grid_arg%ph(ii) + dphi, 2.0d0*PI)
    end do

    write(*,*)
    write(*,*) 'Applying fake-pole grid recentering (diagnostic; not a rotation):'
    write(*,'(a,f9.4,a,f9.4,a)') '   original grid center (colat,lon) = (', theta_c_old*R2D, ', ', phi_c_old*R2D, ') deg'
    write(*,'(a,f9.4,a,f9.4,a)') '   requested center (lat,lon)       = (', center_lat_deg, ', ', center_lon_deg, ') deg'
    write(*,'(a,f9.4,a,f9.4,a)') '   shift applied (dtheta,dphi)      = (', dtheta*R2D, ', ', dphi*R2D, ') deg'
    write(*,*)

    if (minval(grid_arg%th(1:grid_arg%ny+1)) <= 0.0d0 .or. maxval(grid_arg%th(1:grid_arg%ny+1)) >= PI) then
       call errStop('recenter_grid_fake_pole: requested center pushes the grid across a pole &
                     &(theta out of the open interval (0,180) deg) -- choose a fake center &
                     &farther from the poles, or a smaller/narrower grid extent')
    end if
  end subroutine recenter_grid_fake_pole

  ! ***************************************************************************
  ! * FWD1D's .esoln header (ModEM's FileWriteInit format) on unit ioE
  subroutine write_modem_header(fname, grid_arg, nper_arg, nmode_arg)
    character(*), intent(in)       :: fname
    type(grid_t), intent(in)       :: grid_arg
    integer, intent(in)            :: nper_arg, nmode_arg
    real(8), allocatable           :: modem_dx(:), modem_dy(:), modem_dz(:)
    integer                        :: ios2, modem_nx, modem_ny, modem_nz
    character(len=20)              :: modem_version

    modem_nx = grid_arg%ny   ! latitude cells  = theta cells
    modem_ny = grid_arg%nx   ! longitude cells = phi cells
    modem_nz = grid_arg%nz
    allocate(modem_dx(modem_nx), modem_dy(modem_ny), modem_dz(modem_nz))
    modem_dx(1:modem_nx) = grid_arg%dt(modem_nx:1:-1) * R2D   ! latitude S->N
    modem_dy = grid_arg%dp(1:modem_ny) * R2D
    modem_dz = grid_arg%dr(1:modem_nz) * 1.0d3                ! top first, metres

    modem_version = 'GLOBAL1D'
    open(ioE, file=fname, status='unknown', form='unformatted', iostat=ios2)
    if (ios2 /= 0) call errStop('write_modem_header: could not open '//trim(fname))
    write(ioE) modem_version, int(nper_arg,4), int(nmode_arg,4), int(modem_nx,4), int(modem_ny,4), &
               int(modem_nz,4), int(grid_arg%nzAir,4), &
               90.0d0 - grid_arg%th(grid_arg%ny+1)*R2D, grid_arg%ph(1)*R2D, 0.0d0, 0.0d0
    write(ioE) modem_dx
    write(ioE) modem_dy
    write(ioE) modem_dz
    deallocate(modem_dx, modem_dy, modem_dz)
  end subroutine write_modem_header

  ! ***************************************************************************
  ! * one FWD1D .esoln period/mode block (ModEM's EfileWrite format) on ioE:
  ! * ModEM's Ex <- e%y, Ey <- e%x, Ez <- e%z, transposed, r axis reversed
  subroutine write_modem_efield_block(e1d_arg, ifreq, imode_arg, omega)
    type(cvector), intent(in)  :: e1d_arg
    integer, intent(in)        :: ifreq, imode_arg
    real(8), intent(in)        :: omega
    character(len=20)          :: mode_name

    write(mode_name,'(a,i0)') 'GLOBAL1D', imode_arg
    write(ioE) omega, int(ifreq,4), int(imode_arg,4), mode_name
    write(ioE) transpose_12_reverse_3(e1d_arg%y)   ! ModEM's Ex (north)
    write(ioE) transpose_12_reverse_3(e1d_arg%x)   ! ModEM's Ey (east)
    write(ioE) transpose_12_reverse_3(e1d_arg%z)   ! ModEM's Ez (down)
  end subroutine write_modem_efield_block

  ! ***************************************************************************
  ! * '.perN' (imode==0) or '.perN.modeM' before the extension; the same as
  ! * FWD1D's and ModEM's own (ioAscii.f90) tag_esoln_file
  function tag_esoln_file(cfile,iper,imode) result(tagged)
    character(*), intent(in) :: cfile
    integer, intent(in)      :: iper, imode
    character(260)           :: tagged
    character(260)           :: base, ext
    character(20)            :: perstr, modestr
    character(40)            :: tagpart
    integer                  :: dotpos

    dotpos = index(cfile,'.',back=.true.)
    if (dotpos > 0) then
       base = cfile(1:dotpos-1)
       ext  = cfile(dotpos:)
    else
       base = cfile
       ext  = ''
    end if
    write(perstr,'(i6.2)') iper
    perstr = adjustl(perstr)
    if (imode > 0) then
       write(modestr,'(i6.2)') imode
       modestr = adjustl(modestr)
       tagpart = '.per'//trim(perstr)//'.mode'//trim(modestr)
    else
       tagpart = '.per'//trim(perstr)
    end if
    tagged = trim(base)//trim(tagpart)//trim(ext)
  end function tag_esoln_file

  ! ***************************************************************************
  ! * B(j,i,n3+1-k) = A(i,j,k)
  function transpose_12_reverse_3(A) result(B)
    complex(8), intent(in)  :: A(:,:,:)
    complex(8), allocatable :: B(:,:,:)
    integer :: n1, n2, n3, i1, i2, i3
    n1 = size(A,1); n2 = size(A,2); n3 = size(A,3)
    allocate(B(n2,n1,n3))
    do i3 = 1,n3
       do i2 = 1,n2
          do i1 = 1,n1
             B(i2,i1,n3+1-i3) = A(i1,i2,i3)
          end do
       end do
    end do
  end function transpose_12_reverse_3
#endif

  ! ***************************************************************************
  ! * helpers
  logical function is_none(s)
    character(*), intent(in) :: s
    character(len=len(s))    :: t
    t = lower(adjustl(s))
    is_none = (len_trim(t) == 0 .or. trim(t) == 'n' .or. trim(t) == 'none')
  end function is_none

  function upper(s) result(t)
    character(*), intent(in) :: s
    character(len=len(s))    :: t
    integer                  :: i, c
    t = s
    do i = 1, len(s)
       c = iachar(s(i:i))
       if (c >= iachar('a') .and. c <= iachar('z')) t(i:i) = achar(c - 32)
    end do
  end function upper

  function lower(s) result(t)
    character(*), intent(in) :: s
    character(len=len(s))    :: t
    integer                  :: i, c
    t = s
    do i = 1, len(s)
       c = iachar(s(i:i))
       if (c >= iachar('A') .and. c <= iachar('Z')) t(i:i) = achar(c + 32)
    end do
  end function lower

end module Primary1D
