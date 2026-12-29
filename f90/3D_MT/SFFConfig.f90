! *****************************************************************************
! SFFConfig: the forward configuration of each transmitter type in the run --
! the secondary field formulation (SFF) or not, and where its primary comes
! from -- resolved from explicit inputs only, checked, and reported.
!
! Inputs: the -E command line (its primary model and E-field), or the namelist
! groups (UserCtrl.f90):
!   &forward          applies to every transmitter type in the run
!   &forward_mt, &forward_csem, &forward_tide, &forward_global, &forward_sff
!                     apply to one transmitter type each
! with the keys SFF, preset, primary_model, primary_model_file, primary_field,
! primary_field_file, primary_source_file, primary_normalization.
!
! Rules (docs/SFF_internal_primary_notes.md, Step 5):
!  * A type takes its group &forward_<type> if that sets any key, else &forward
!    if that does, else the default below. Keys in both &forward and a
!    &forward_<type> group are an error: one place says what applies.
!  * preset = 'spherical_mt' (in &forward_mt, or in &forward when every type in
!    the data is MT): SFF on; primary_model = 'average', primary_field =
!    'compute', the MT plane-wave source (no primary_source_file),
!    primary_normalization = 'auto'. Keys set with it override those values,
!    except SFF = .false. and primary_source_file (errors). An error in the
!    Cartesian build.
!  * Without a preset a group must set SFF. SFF = .true. needs primary_model and
!    primary_field; a computed primary of a non-MT type needs an
!    primary_source_file (use b). With SFF = .false. the other keys are
!    ignored (with a warning).
!  * The default, when no group sets anything: MT transmitters get the
!    spherical_mt preset in the spherical build, in the jobs that run forward
!    solves (DEFAULT_JOBS: -F, -I, -J, -M, -T, -x, -g, -A, -S) without
!    boundary conditions from a file; otherwise the legacy boundary
!    conditions, and the report says why. CSEM, TIDE and GLOBAL keep their own source. Type SFF
!    (raw-field "+ SFF" blocks) needs a primary: an error.
!  * -E: every type takes the command-line primary (file model, file field);
!    the namelist must not set the forward configuration.
! The coordinate system is the build's (gridCoords); nothing here infers it.
!
! sff_resolve sets ForwardSolver's SFF_ON per type. sff_report prints the
! result: per type in the data, every key, its value and where it came from;
! sff_write_resolved writes the same as namelist groups, which reproduce the
! configuration when used as namelist.modem.nl.
! *****************************************************************************
module SFFConfig

  use utilities
  use UserCtrl
  use GridDef,       only: grid_t
  use transmitters,  only: txDict
  use ForwardSolver, only: SFF_ON
  use Primary1D,     only: primary1d_cfg_t, p1d_cfg, primary1D_available, &
                           primary1d_cartesian_message, primary1d_convention_name, &
                           primary1d_normalization_name

  implicit none
  private

  ! the keys of sff_keys_t%key, by index
  integer, parameter, public :: K_PRESET = 1, K_MODEL = 2, K_MODEL_FILE = 3, K_FIELD = 4, &
                                K_FIELD_FILE = 5, K_SOURCE = 6, K_NORM = 7

  ! the resolved configuration of one transmitter type
  type, public :: sff_type_cfg_t
     integer        :: ntx = 0                  ! transmitters of this type in the data
     logical        :: on = .false.             ! computed with the SFF
     character(64)  :: mechanism = ''           ! in words, for the report
     character(160) :: why = ''                 ! where the decision came from
     integer        :: group = -1               ! namelist group used; -1 none, -2 command line
     logical        :: preset = .false.         ! the spherical_mt preset applies
     character(256) :: value(SFF_NKEYS) = ''    ! the resolved keys (SFF on only)
     character(64)  :: origin(SFF_NKEYS) = ''   ! where each value came from
     character(160) :: note = ''                ! a warning or remark for the report
  end type sff_type_cfg_t

  type(sff_type_cfg_t), public, save, target :: sffCfg(SFF_NGROUPS)

  ! the spherical_mt preset values (preset, primary_model, primary_model_file,
  ! primary_field, primary_field_file, primary_source_file, primary_normalization)
  ! the jobs that run forward solves, where MT data get the spherical_mt default
  ! (-b and -d read their field from a file; -C and -R have no data)
  character(len=*), parameter  :: DEFAULT_JOBS = 'FIJMTxgAS'
  character(len=16), parameter :: PRESET_VALUE(SFF_NKEYS) = &
       [character(len=16) :: 'spherical_mt', 'average', 'none', 'compute', 'none', 'none', 'auto']

  character(len=*), parameter, public :: SFF_RESOLVED_NAMELIST = 'namelist.resolved.nl'

  public :: sff_resolve, sff_report, sff_write_resolved, sff_primary_cfg, sff_output_tag
  public :: sff_check_grid, sff_esoln_tag

contains

  ! ***************************************************************************
  ! * resolve every transmitter type in the data (txDict); sets SFF_ON
  ! *  job           : the job letter (-E: the primary is on the command line,
  ! *                  model1d and emsoln; DEFAULT_JOBS: the spherical_mt default)
  ! *  bc_from_file  : boundary conditions come from a file (nested, RHS, E0)
  subroutine sff_resolve(ctrl, job, bc_from_file, model1d, emsoln)

    type(userdef_control), intent(in) :: ctrl
    character(*), intent(in)          :: job
    logical, intent(in)               :: bc_from_file
    character(*), intent(in)          :: model1d, emsoln
    integer                           :: t, g, iTx
    logical                           :: set(0:SFF_NGROUPS), only_mt, job_E
    character(len=400)                :: msg

    job_E = (trim(job) == 'E')

    if (.not. associated(txDict)) call errStop('SFFConfig: no transmitters (read the data file first)')
    sffCfg(:) = sff_type_cfg_t()
    do iTx = 1, size(txDict)
       t = type_index(txDict(iTx)%tx_type)
       sffCfg(t)%ntx = sffCfg(t)%ntx + 1
    end do
    do g = 0, SFF_NGROUPS
       set(g) = group_sets(ctrl%sff_keys(g))
    end do
    only_mt = all(sffCfg(2:)%ntx == 0)

    if (set(0) .and. any(set(1:))) then
       msg = 'Namelist: &forward sets the forward configuration of every transmitter type, so the '// &
             '&forward_<type> groups must not set it too (found in'
       do g = 1, SFF_NGROUPS
          if (set(g)) msg = trim(msg)//' &'//trim(SFF_GROUP_NAME(g))
       end do
       call errStop(trim(msg)//'). Keep one of the two.')
    end if
    if (job_E .and. any(set)) then
       call errStop('Namelist: the -E job takes its primary from the command line; '// &
                    'remove the forward configuration keys (SFF, preset and the primary_* keys)'// &
                    ' from &forward and &forward_<type>.')
    end if

    do t = 1, SFF_NGROUPS
       if (sffCfg(t)%ntx == 0) then
          if (set(t)) sffCfg(t)%note = '&'//trim(SFF_GROUP_NAME(t))//' is ignored: no '// &
                                       trim(SFF_GROUP_TYPE(t))//' transmitters in the data'
          cycle
       end if
       if (job_E) then
          call from_command_line(t, model1d, emsoln)
       else if (set(t)) then
          call from_group(ctrl, t, t, only_mt)
       else if (set(0)) then
          call from_group(ctrl, t, 0, only_mt)
       else
          call from_default(t, job, bc_from_file)
       end if
       if (sffCfg(t)%on) call check_on(t)
       SFF_ON(t) = sffCfg(t)%on
    end do

  end subroutine sff_resolve

  ! ***************************************************************************
  ! * -E: the command-line primary for every type. The third argument is the
  ! * primary E-field (an .esoln), or a source .prm (a global1d harmonic source
  ! * file, "Format: harmonic ..."): then the primary is computed from it (use
  ! * b). The second argument is the primary 1D model file (.rho or global1d
  ! * .prm), or 'average' (the depth average of the 3D model; with a source
  ! * only, as a field file comes with its own 1D model).
  subroutine from_command_line(t, model1d, emsoln)
    integer, intent(in)      :: t
    character(*), intent(in) :: model1d, emsoln
    type(sff_type_cfg_t), pointer :: c
    logical :: source, average
    c => sffCfg(t)
    source = is_source_prm(emsoln)
    average = (lower(adjustl(model1d)) == 'average')
    c%on = .true.; c%group = -2
    c%mechanism = 'secondary field formulation (SFF)'
    c%origin = 'command line (-E)'
    c%origin(K_PRESET) = 'not used'
    if (source) then
       c%why = 'the -E job: the primary 1D model and the source (.prm) are command-line arguments; '// &
               'the primary is computed from the source (use b)'
       c%value = [character(len=256) :: 'none', 'file', model1d, 'compute', 'none', emsoln, 'auto']
       c%origin(K_FIELD) = 'command line (-E): a source .prm'
       c%origin(K_FIELD_FILE) = 'not used (field computed)'
       c%origin(K_NORM) = 'not set (default)'
    else
       c%why = 'the -E job: the primary 1D model and E-field are command-line arguments'
       c%value = [character(len=256) :: 'none', 'file', model1d, 'file', emsoln, 'none', 'auto']
       c%origin(K_SOURCE) = 'not used (field from a file)'
       c%origin(K_NORM) = 'not used (field from a file)'
    end if
    if (average) then
       if (.not. source) call errStop('-E: ''average'' as the primary 1D model needs a source .prm '// &
            'as the third argument; a primary E-field file comes with its own 1D model: give that '// &
            'model file instead ('//trim(emsoln)//' is not a source .prm)')
       c%value(K_MODEL) = 'average'; c%value(K_MODEL_FILE) = 'none'
       c%origin(K_MODEL) = 'command line (-E): ''average'''
       c%origin(K_MODEL_FILE) = 'not used (the average of the 3D model)'
    end if
  end subroutine from_command_line

  ! ***************************************************************************
  ! * a global1d harmonic source file: the first non-blank line is
  ! * "Format: harmonic periods P modes M ..." (an .esoln is binary; a layered
  ! * model .prm says "Format: harmonic layers N ...")
  logical function is_source_prm(fname)
    character(*), intent(in) :: fname
    character(len=200) :: line
    integer :: u, ios
    is_source_prm = .false.
    open(newunit=u, file=trim(fname), status='old', action='read', form='formatted', iostat=ios)
    if (ios /= 0) return
    do
       read(u, '(a)', iostat=ios) line
       if (ios /= 0) exit
       if (len_trim(line) == 0) cycle
       line = lower(adjustl(line))
       if (line(1:7) == 'format:') is_source_prm = (index(line(8:), 'harmonic') > 0 .and. &
                                                    index(line(8:), 'periods') > 0)
       exit
    end do
    close(u)
  end function is_source_prm

  ! ***************************************************************************
  ! * a global1d .prm (any "Format: ..." first line), not a ModEM model file
  logical function is_global1d_prm(fname)
    character(*), intent(in) :: fname
    character(len=200) :: line
    integer :: u, ios
    is_global1d_prm = .false.
    open(newunit=u, file=trim(fname), status='old', action='read', form='formatted', iostat=ios)
    if (ios /= 0) return
    do
       read(u, '(a)', iostat=ios) line
       if (ios /= 0) exit
       if (len_trim(line) == 0) cycle
       line = lower(adjustl(line))
       is_global1d_prm = (line(1:7) == 'format:')
       exit
    end do
    close(u)
  end function is_global1d_prm

  ! ***************************************************************************
  ! * the default: no group sets the forward configuration
  subroutine from_default(t, job, bc_from_file)
    integer, intent(in) :: t
    character(*), intent(in) :: job
    logical, intent(in) :: bc_from_file
    type(sff_type_cfg_t), pointer :: c
    logical :: default_job
    c => sffCfg(t)
    default_job = (len_trim(job) == 1 .and. index(DEFAULT_JOBS, trim(job)) > 0)
    c%group = -1
    select case (trim(SFF_GROUP_TYPE(t)))
    case ('MT')
       if (primary1D_available() .and. default_job .and. .not. bc_from_file) then
          call apply_preset(t, 'default: MT data, spherical coordinates (this build), -'//trim(job)//' job')
          c%why = 'default for MT data in spherical coordinates in a -'//trim(job)//' job: the spherical_mt '// &
                  'preset (no namelist group sets the forward configuration)'
       else
          c%on = .false.
          c%mechanism = 'legacy quasi-1D boundary conditions (no SFF)'
          if (.not. primary1D_available()) then
             c%why = 'default of the Cartesian build (no namelist group sets the forward configuration)'
          else if (bc_from_file) then
             c%why = 'boundary conditions from a file (nested or RHS); the spherical_mt default does '// &
                     'not apply'
          else
             c%why = 'the -'//trim(job)//' job runs no forward solves of its own; the spherical_mt '// &
                     'default does not apply'
          end if
       end if
    case ('SFF')
       call errStop('Namelist: the data have transmitters of type SFF ("+ SFF" blocks), which are always '// &
                    'computed with the SFF and need a primary: set &forward_sff (or &forward) with '// &
                    'SFF = .true., primary_model and primary_field, or run the -E job.')
    case default
       c%on = .false.
       c%mechanism = 'its own source (no SFF)'
       c%why = 'default for '//trim(SFF_GROUP_TYPE(t))//' transmitters: the SFF of a non-MT type is never '// &
               'assumed (set &'//trim(SFF_GROUP_NAME(t))//' to use it)'
    end select
  end subroutine from_default

  ! ***************************************************************************
  ! * a namelist group g sets the forward configuration of type t
  subroutine from_group(ctrl, t, g, only_mt)
    type(userdef_control), intent(in), target :: ctrl
    integer, intent(in)  :: t, g
    logical, intent(in)  :: only_mt
    type(sff_type_cfg_t), pointer :: c
    type(sff_keys_t), pointer     :: k
    character(len=24)  :: gname
    character(len=80)  :: preset
    character(len=400) :: msg
    integer            :: j

    c => sffCfg(t); k => ctrl%sff_keys(g)
    c%group = g
    gname = '&'//trim(SFF_GROUP_NAME(g))
    preset = ''
    if (is_set(k%key(K_PRESET))) preset = lower(adjustl(k%key(K_PRESET)))

    if (len_trim(preset) > 0 .and. trim(preset) /= 'none') then
       if (trim(preset) /= 'spherical_mt') then
          call errStop(trim(gname)//": preset must be 'spherical_mt' or 'none' (got '"// &
                       trim(k%key(K_PRESET))//"')")
       end if
       if (g /= 0 .and. trim(SFF_GROUP_TYPE(g)) /= 'MT') then
          call errStop(trim(gname)//": preset = 'spherical_mt' is for MT transmitters: it is allowed in "// &
                       "&forward_mt, or in &forward when all transmitters are MT")
       end if
       if (g == 0 .and. .not. only_mt) then
          call errStop("&forward: preset = 'spherical_mt' is for MT transmitters, and &forward applies to "// &
                       "every type, but the data also have "//trim(non_mt_types())//" transmitters. Set "// &
                       "it in &forward_mt, and configure the other types in their own groups.")
       end if
       if (.not. primary1D_available()) then
          call errStop(trim(gname)//": preset = 'spherical_mt' needs spherical coordinates, but this "// &
                       "is a Cartesian build of ModEM (use the spherical build, Mod3DMT_*_SPH).")
       end if
       if (k%SFF_set .and. .not. k%SFF) then
          call errStop(trim(gname)//": SFF = .false. contradicts preset = 'spherical_mt' (the preset is "// &
                       "the SFF); leave one of them out")
       end if
       if (is_set(k%key(K_SOURCE))) then
          if (.not. is_none(k%key(K_SOURCE))) then
             call errStop(trim(gname)//": preset = 'spherical_mt' uses the MT plane-wave source, so "// &
                          "primary_source_file must be left out (set preset = 'none' and SFF = .true. "// &
                          "for a source file)")
          end if
       end if
       call apply_preset(t, trim(gname)//' preset')
       c%why = trim(gname)//": preset = 'spherical_mt'"
       if (k%SFF_set) c%why = trim(c%why)//' (with SFF = .true.)'
       ! keys set with the preset override its values
       do j = 2, SFF_NKEYS
          if (is_set(k%key(j))) then
             if (same(k%key(j), c%value(j))) then
                c%origin(j) = trim(gname)//' (= preset)'
             else
                c%value(j) = adjustl(k%key(j))
                c%origin(j) = trim(gname)//', overrides the preset'
             end if
          end if
       end do
       return
    end if

    ! no preset (or preset = 'none'): SFF must be set
    if (.not. k%SFF_set) then
       msg = trim(gname)//' sets'
       do j = 1, SFF_NKEYS
          if (is_set(k%key(j))) msg = trim(msg)//' '//trim(SFF_KEY_NAME(j))
       end do
       call errStop(trim(msg)//' but not SFF: say SFF = .true. or SFF = .false.'// &
                    " (or preset = 'spherical_mt' for MT transmitters in the spherical build)")
    end if
    if (.not. k%SFF) then
       if (trim(SFF_GROUP_TYPE(t)) == 'SFF') then
          call errStop(trim(gname)//': transmitters of type SFF ("+ SFF" blocks) are always computed with '// &
                       'the SFF; SFF = .false. cannot apply to them')
       end if
       c%on = .false.
       if (trim(SFF_GROUP_TYPE(t)) == 'MT') then
          c%mechanism = 'legacy quasi-1D boundary conditions (no SFF)'
       else
          c%mechanism = 'its own source (no SFF)'
       end if
       c%why = trim(gname)//': SFF = .false.'
       msg = ''
       do j = 1, SFF_NKEYS
          if (is_set(k%key(j))) msg = trim(msg)//' '//trim(SFF_KEY_NAME(j))
       end do
       if (len_trim(msg) > 0) c%note = 'ignored with SFF = .false.:'//trim(msg)
       return
    end if

    ! SFF = .true.: primary_model and primary_field are needed
    c%on = .true.
    c%mechanism = 'secondary field formulation (SFF)'
    c%why = trim(gname)//': SFF = .true.'
    msg = ''
    if (.not. is_set(k%key(K_MODEL))) msg = trim(msg)//' primary_model'
    if (.not. is_set(k%key(K_FIELD))) msg = trim(msg)//' primary_field'
    if (len_trim(msg) > 0) then
       msg = trim(gname)//': SFF = .true. needs'//trim(msg)//" ('average' | 'file', 'compute' | 'file')"
       if (trim(SFF_GROUP_TYPE(t)) == 'MT' .and. primary1D_available()) &
          msg = trim(msg)//", or preset = 'spherical_mt' for all of them"
       call errStop(trim(msg))
    end if
    do j = 1, SFF_NKEYS
       if (is_set(k%key(j))) then
          c%value(j) = adjustl(k%key(j)); c%origin(j) = trim(gname)
       end if
    end do
    c%value(K_PRESET) = 'none'
    if (.not. is_set(k%key(K_PRESET))) c%origin(K_PRESET) = 'not set (no preset)'
    call default_key(K_MODEL_FILE, 'none', 'not set')
    call default_key(K_FIELD_FILE, 'none', 'not set')
    call default_key(K_SOURCE, 'none', 'not set (no source file)')
    call default_key(K_NORM, 'auto', 'not set (default)')

  contains

    subroutine default_key(j, v, o)
      integer, intent(in)      :: j
      character(*), intent(in) :: v, o
      if (.not. is_set(k%key(j))) then
         c%value(j) = v; c%origin(j) = o
      end if
    end subroutine default_key

  end subroutine from_group

  ! ***************************************************************************
  ! * the spherical_mt preset for type t, every value from the preset
  subroutine apply_preset(t, origin)
    integer, intent(in)      :: t
    character(*), intent(in) :: origin
    integer                  :: j
    sffCfg(t)%on = .true.
    sffCfg(t)%preset = .true.
    sffCfg(t)%mechanism = 'secondary field formulation (SFF)'
    do j = 1, SFF_NKEYS
       sffCfg(t)%value(j) = PRESET_VALUE(j)
       sffCfg(t)%origin(j) = origin
    end do
  end subroutine apply_preset

  ! ***************************************************************************
  ! * the checks of a type computed with the SFF
  subroutine check_on(t)
    integer, intent(in) :: t
    type(sff_type_cfg_t), pointer :: c
    character(len=80)  :: pm, pf, pn, who
    logical            :: exists
    c => sffCfg(t)
    who = trim(SFF_GROUP_TYPE(t))//' transmitters'
    pm = lower(c%value(K_MODEL)); pf = lower(c%value(K_FIELD)); pn = lower(c%value(K_NORM))
    c%value(K_MODEL) = pm; c%value(K_FIELD) = pf; c%value(K_NORM) = pn
    select case (trim(pm))
    case ('file', 'average')
    case default
       call errStop(trim(who)//": primary_model must be 'file' or 'average' (got '"//trim(pm)//"')")
    end select
    select case (trim(pf))
    case ('file', 'compute')
    case default
       call errStop(trim(who)//": primary_field must be 'file' or 'compute' (got '"//trim(pf)//"')")
    end select
    select case (trim(pn))
    case ('auto', 'modem', 'none', 'surface')
    case default
       call errStop(trim(who)//": primary_normalization must be 'auto', 'modem', 'none' or 'surface' (got '"// &
                    trim(pn)//"')")
    end select
    if (trim(pm) == 'average' .and. trim(pf) == 'file') then
       call errStop(trim(who)//': primary_model = ''average'' with primary_field = ''file'' is not '// &
                    'supported (the field file comes with its own 1D model: give it as primary_model_file)')
    end if
    if (trim(pf) == 'compute' .and. .not. primary1D_available()) then
       call errStop(trim(primary1d_cartesian_message()))
    end if
    if (trim(pm) == 'file') call need_file(K_MODEL_FILE, 'primary_model_file')
    if (trim(pf) == 'file') call need_file(K_FIELD_FILE, 'primary_field_file')
    ! with a field file, the 1D model is read as a ModEM model (read_modelParam);
    ! a global1d .prm is read only for a computed primary (Primary1D)
    if (trim(pm) == 'file' .and. trim(pf) == 'file') then
       if (is_global1d_prm(c%value(K_MODEL_FILE))) call errStop(trim(who)//': the primary 1D model '// &
            trim(c%value(K_MODEL_FILE))//' is a global1d .prm; with a primary field file it must be a '// &
            'ModEM model file (.rho, on the grid). A global1d .prm is read for a computed primary only.')
    end if
    if (.not. is_none(c%value(K_SOURCE))) then
       inquire(file=trim(c%value(K_SOURCE)), exist=exists)
       if (.not. exists) call errStop(trim(who)//': primary_source_file not found: '//trim(c%value(K_SOURCE)))
    end if
    ! the MT preset source is a plane wave: for MT transmitters (and the
    ! raw-field SFF type) only
    if (trim(pf) == 'compute' .and. is_none(c%value(K_SOURCE))) then
       select case (trim(SFF_GROUP_TYPE(t)))
       case ('MT', 'SFF')
       case default
          call errStop(trim(who)//': a computed primary needs a primary_source_file (use b); the MT '// &
                       'plane-wave source applies to MT transmitters only. Or give primary_field = ''file''.')
       end select
    end if
  contains
    subroutine need_file(j, key)
      integer, intent(in)      :: j
      character(*), intent(in) :: key
      if (is_none(c%value(j))) call errStop(trim(who)//': '//key//' is needed')
      inquire(file=trim(c%value(j)), exist=exists)
      if (.not. exists) call errStop(trim(who)//': '//key//' not found: '//trim(c%value(j)))
    end subroutine need_file
  end subroutine check_on

  ! ***************************************************************************
  ! * the spherical build: a computed primary needs a model in degrees
  subroutine sff_check_grid(grid)
    type(grid_t), intent(in) :: grid
    integer                  :: t
    logical                  :: computed
    computed = .false.
    do t = 1, SFF_NGROUPS
       if (sffCfg(t)%ntx > 0 .and. sffCfg(t)%on) then
          if (trim(sffCfg(t)%value(K_FIELD)) == 'compute') computed = .true.
       end if
    end do
    if (.not. computed) return
    if (sum(grid%dx) > 180.0d0 + 1.0d-6 .or. sum(grid%dy) > 360.0d0 + 1.0d-6) then
       call errStop('SFF: the model''s horizontal cells add up to more than 180 degrees of latitude or '// &
                    '360 degrees of longitude, so it is not a spherical-coordinates model (cell sizes '// &
                    'in metres?); the internal primary needs one in degrees.')
    end if
  end subroutine sff_check_grid

  ! ***************************************************************************
  ! * the Primary1D configuration of type t: &primary1d's options (p1d_cfg)
  ! * with the type's layered model, source file and normalization
  function sff_primary_cfg(t) result(c)
    integer, intent(in)   :: t
    type(primary1d_cfg_t) :: c
    c = p1d_cfg
    c%average_model = (trim(sffCfg(t)%value(K_MODEL)) == 'average')
    c%model_file = ''
    if (.not. c%average_model) c%model_file = adjustl(sffCfg(t)%value(K_MODEL_FILE))
    c%source_file = ''
    if (.not. is_none(sffCfg(t)%value(K_SOURCE))) c%source_file = adjustl(sffCfg(t)%value(K_SOURCE))
    c%normalization = sffCfg(t)%value(K_NORM)
  end function sff_primary_cfg

  ! ***************************************************************************
  ! * the tag of transmitter iTx's fields in an .esoln header (the 20-character
  ! * version field, which no reader uses; ModEM writes it blank): where the
  ! * primary came from and its normalization, for a transmitter computed with
  ! * the SFF. 'SFF preset <norm>' (the MT preset, use a), 'SFF source <norm>'
  ! * (a source file, use b), 'SFF field file'; <norm> is 'modem', 'none' or
  ! * 'surface'. Blank otherwise, as before.
  function sff_esoln_tag(iTx) result(tag)
    integer, intent(in) :: iTx
    character(len=20)   :: tag
    integer             :: t
    tag = ''
    if (.not. associated(txDict)) return
    if (iTx < 1 .or. iTx > size(txDict)) return
    t = type_index(txDict(iTx)%tx_type)
    if (.not. sffCfg(t)%on) return
    if (trim(sffCfg(t)%value(K_FIELD)) == 'file') then
       tag = 'SFF field file'
    else if (is_none(sffCfg(t)%value(K_SOURCE))) then
       tag = 'SFF preset '//trim(primary1d_normalization_name(sff_primary_cfg(t)))
    else
       tag = 'SFF source '//trim(primary1d_normalization_name(sff_primary_cfg(t)))
    end if
  end function sff_esoln_tag

  ! ***************************************************************************
  ! * '' when one type at most has a computed primary (the output file names of
  ! * Primary1D are then as before); otherwise the type's name
  function sff_output_tag(t) result(tag)
    integer, intent(in) :: t
    character(len=8)    :: tag
    integer             :: u, n
    n = 0
    do u = 1, SFF_NGROUPS
       if (sffCfg(u)%ntx > 0 .and. sffCfg(u)%on) then
          if (trim(sffCfg(u)%value(K_FIELD)) == 'compute') n = n + 1
       end if
    end do
    tag = ''
    if (n > 1) tag = SFF_GROUP_TYPE(t)
  end function sff_output_tag

  ! ***************************************************************************
  ! * the report (rank 0): per transmitter type in the data, what is computed,
  ! * why, and every key with its origin
  subroutine sff_report(ctrl)
    type(userdef_control), intent(in) :: ctrl
    integer                :: t, j
    type(primary1d_cfg_t)  :: pc
    character(len=300)     :: line
    character(len=24)      :: cname

    write(*,'(a)') ' Forward configuration, per transmitter type in the data'// &
                   ' (namelist &forward, &forward_<type>):'
    do t = 1, SFF_NGROUPS
       if (sffCfg(t)%ntx == 0) cycle
       write(line,'(a,a,i0,a)') '   ', trim(SFF_GROUP_TYPE(t))//': ', sffCfg(t)%ntx, &
            ' transmitter(s) -> '//trim(sffCfg(t)%mechanism)
       write(*,'(a)') trim(line)
       write(*,'(a)') '       why: '//trim(sffCfg(t)%why)
       if (sffCfg(t)%on) then
          do j = 1, SFF_NKEYS
             line = '       '//SFF_KEY_NAME(j)//'= '''//trim(sffCfg(t)%value(j))//''''
             if (j == K_NORM .and. trim(sffCfg(t)%value(K_NORM)) == 'auto' .and. &
                 trim(sffCfg(t)%value(K_FIELD)) == 'compute') then
                line = trim(line)//' (-> '''//trim(primary1d_normalization_name(sff_primary_cfg(t)))//''')'
             end if
             if (len_trim(line) < 56) then
                line = line(1:56)//' '//trim(sffCfg(t)%origin(j))
             else
                line = trim(line)//'  '//trim(sffCfg(t)%origin(j))
             end if
             write(*,'(a)') trim(line)
          end do
          if (trim(sffCfg(t)%value(K_FIELD)) == 'compute') then
             pc = sff_primary_cfg(t)
             cname = primary1d_convention_name(pc)
             write(*,'(a)') '       &primary1d (every computed primary): primary_solver = '''// &
                  trim(ctrl%primary_solver)//''' '//trim(origin_p1d(ctrl%primary_solver, 'S1'))
             write(*,'(a)') '         source_convention = '''//trim(ctrl%source_convention)//''' (-> '// &
                  trim(cname)//') '//trim(origin_p1d(ctrl%source_convention, 'auto'))
             if (pc%average_model) write(*,'(a)') '         average_rule = '''//trim(ctrl%average_rule)// &
                  ''' '//trim(origin_p1d(ctrl%average_rule, 'boundary'))
             if (is_none(sffCfg(t)%value(K_SOURCE))) then
                write(*,'(a)') '       source: the MT plane-wave preset (use a), rotated to the model centre'
             else
                write(*,'(a)') '       source: '//trim(sffCfg(t)%value(K_SOURCE))//' (use b, taken unmodified)'
             end if
          end if
       end if
       if (len_trim(sffCfg(t)%note) > 0) write(*,'(a)') '       note: '//trim(sffCfg(t)%note)
    end do
    do t = 1, SFF_NGROUPS
       if (sffCfg(t)%ntx == 0 .and. len_trim(sffCfg(t)%note) > 0) write(*,'(a)') '   note: '//trim(sffCfg(t)%note)
    end do
    write(*,'(a)') '   The resolved configuration is written to '//SFF_RESOLVED_NAMELIST// &
                   '; used as namelist.modem.nl, it gives the same.'

  end subroutine sff_report

  ! ***************************************************************************
  ! * the resolved configuration as namelist groups (rank 0)
  subroutine sff_write_resolved(ctrl, fname)
    type(userdef_control), intent(in) :: ctrl
    character(*), intent(in)          :: fname
    integer                           :: u, t, j, ios
    open(newunit=u, file=fname, status='replace', action='write', iostat=ios)
    if (ios /= 0) then
       call warning('SFFConfig: could not write '//fname)
       return
    end if
    write(u,'(a)') '! The forward configuration this run used, written by ModEM (SFFConfig).'
    write(u,'(a)') '! Every key is explicit; used as namelist.modem.nl it gives the same configuration.'
    write(u,'(a)') '&forward'
    write(u,'(a)') '  esoln_output = '''//trim(ctrl%esoln_output)//''''
    write(u,'(a)') '  surface_output = '//trim(ltext(ctrl%surface_output))
    write(u,'(a)') '/'
    do t = 1, SFF_NGROUPS
       if (sffCfg(t)%ntx == 0) cycle
       write(u,'(a)') '&'//trim(SFF_GROUP_NAME(t))
       write(u,'(a)') '  ! '//trim(sffCfg(t)%why)
       if (.not. sffCfg(t)%on) then
          write(u,'(a)') '  SFF = .false.'
       else
          if (sffCfg(t)%preset) then
             write(u,'(a)') '  preset = ''spherical_mt'''
          else
             write(u,'(a)') '  SFF = .true.'
          end if
          do j = 2, SFF_NKEYS
             write(u,'(a)') '  '//trim(SFF_KEY_NAME(j))//' = '''//trim(sffCfg(t)%value(j))//''''
          end do
       end if
       write(u,'(a)') '/'
    end do
    write(u,'(a)') '&primary1d'
    write(u,'(a)') '  primary_solver = '''//trim(ctrl%primary_solver)//''''
    write(u,'(a)') '  source_convention = '''//trim(ctrl%source_convention)//''''
    write(u,'(a)') '  primary_output = '''//trim(ctrl%primary_output)//''''
    write(u,'(a)') '  primary_surface_output = '//trim(ltext(ctrl%primary_surface_output))
    write(u,'(a)') '  primary_qresponse_output = '//trim(ltext(ctrl%primary_qresponse_output))
    write(u,'(a)') '  average_rule = '''//trim(ctrl%average_rule)//''''
    write(u,'(a)') '/'
    close(u)
  end subroutine sff_write_resolved

  ! ***************************************************************************
  ! * helpers

  integer function type_index(name)
    character(*), intent(in) :: name
    do type_index = 1, SFF_NGROUPS
       if (trim(name) == trim(SFF_GROUP_TYPE(type_index))) return
    end do
    call errStop('SFFConfig: unknown transmitter type '//trim(name))
  end function type_index

  logical function group_sets(k)
    type(sff_keys_t), intent(in) :: k
    integer :: j
    group_sets = k%SFF_set
    do j = 1, SFF_NKEYS
       group_sets = group_sets .or. is_set(k%key(j))
    end do
  end function group_sets

  logical function is_set(v)
    character(*), intent(in) :: v
    is_set = (trim(v) /= SFF_UNSET)
  end function is_set

  logical function is_none(v)
    character(*), intent(in) :: v
    character(len=len(v)) :: w
    w = lower(adjustl(v))
    is_none = (len_trim(w) == 0 .or. trim(w) == 'none' .or. trim(w) == 'n' .or. trim(v) == SFF_UNSET)
  end function is_none

  logical function same(a, b)
    character(*), intent(in) :: a, b
    same = (trim(lower(adjustl(a))) == trim(lower(adjustl(b))))
  end function same

  function non_mt_types() result(s)
    character(len=80) :: s
    integer           :: t
    s = ''
    do t = 2, SFF_NGROUPS
       if (sffCfg(t)%ntx > 0) s = trim(s)//' '//trim(SFF_GROUP_TYPE(t))
    end do
    s = adjustl(s)
  end function non_mt_types

  function origin_p1d(v, dflt) result(s)
    character(*), intent(in) :: v, dflt
    character(len=24)        :: s
    if (same(v, dflt)) then
       s = '(default)'
    else
       s = '(&primary1d)'
    end if
  end function origin_p1d

  function ltext(v) result(s)
    logical, intent(in) :: v
    character(len=8)    :: s
    s = '.false.'
    if (v) s = '.true.'
  end function ltext

  function lower(str) result(low)
    character(*), intent(in) :: str
    character(len(str))      :: low
    integer                  :: i, ic
    low = str
    do i = 1, len(str)
       ic = iachar(str(i:i))
       if (ic >= iachar('A') .and. ic <= iachar('Z')) low(i:i) = achar(ic + 32)
    end do
  end function lower

end module SFFConfig
