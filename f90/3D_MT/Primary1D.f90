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
! Step 2 (this version) provides the configuration, the run-time banner, an
! FWD1D-equivalent driver (primary1d_run_fwd1d, for testing against FWD1D) and
! the remap of a native solver field into ModEM's MT layout
! (primary1d_native_to_modem). It does not yet feed the SFF; that is Step 3.
! *****************************************************************************
module Primary1D

  use math_constants
  use utilities
  use file_units
  use UserCtrl,  only: userdef_control
  use GridDef
  use GridCalc,  only: gridCoords
#ifdef BUILD_SPHERICAL
  use sg_vector
  use sg_spherical, only: coordFlip, GC_KELBERT2006, GC_MODEM_MT
  use field1d,      only: conf1d_t, fwd1d_timer, sourceField1d, surfaceField1d, qResponse1d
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
     character(len=256) :: model_file        = ''   ! layered 1D model (.prm); empty = 'average'
     character(len=256) :: source_file       = ''   ! arbitrary source (.prm); empty = MT preset
  end type primary1d_cfg_t

  ! the configuration of this run
  type(primary1d_cfg_t), public, save :: p1d_cfg

  public :: primary1D_available
  public :: primary1d_configure, primary1d_banner
  public :: primary1d_convention_name
#ifdef BUILD_SPHERICAL
  public :: primary1d_run_fwd1d
  public :: primary1d_native_to_modem
  public :: primary1d_resolve_conventions
#endif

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
    c%model_file        = ''
    if (.not. is_none(ctrl%primary_model_file)) c%model_file = adjustl(ctrl%primary_model_file)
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
       write(*,'(a)') '   secondary field formulation (SFF) with an internally computed 1D primary'
       write(*,'(a)') '   (in development: not yet available).'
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
