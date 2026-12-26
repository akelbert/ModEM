! Step 3 unit tests, linked against a spherical ModEM build.
!
!   test_step3 rotation [MTsource.3per.prm]
!       T3.1 the rotated MT preset (primary1d_preset_coeffs):
!         - centre (90, 90) deg: mode 1 c(1,0) = 1; mode 2 c(1,+1) = -1/sqrt2,
!           c(1,-1) = +1/sqrt2; all other coefficients 0
!         - the real-field condition c(1,-1) = -conj(c(1,+1)), exactly
!         - for random centres: |n| = 1 for both modes, n1 . n2 = 0, both
!           horizontal at the centre, n1 = local north, n2 = local west
!       T3.4 (with the file) at (90, 90) the preset equals global1d's
!         MTsource.3per.prm for every period, with mode 2 scaled by sqrt2
!
!   test_step3 anchor <dump.esoln> <layered.prm> <source.prm> <out prefix> [key=value ...]
!       T3.2/T3.3 equivalence anchor: reads the ModEM grid from the header of a
!       Primary1D dump (primary_output = 'modem'), takes its global view
!       (setup_global_grid), and runs the FWD1D-equivalent driver on it with
!       the same layered model and source (key=value: solver,
!       source_convention, normalization, as test_step2). Writes
!       <prefix>.<s1|s2>.<convention>.esoln for compare_fwd1d.py --values.
!
!   test_step3 bc2rhs <dump.esoln> <out.rhs>
!       T3.6 helper: the boundary values of the primary in a dump, as an RHS
!       file (getBC_solnVectorMTX, write_rhsVectorMTX), for a total-field
!       -F solve on the layered model with the primary's exact boundary values
!       (Mod3DMT -F model data out.dat out.esoln fwd.ctrl <out.rhs>).
!
! Prints PASS/FAIL per check; exit status 1 if any check fails.
program test_step3
  use math_constants
  use GridDef
  use GridCalc, only: setup_global_grid
  use ioAscii,  only: FileReadInit, read_solnVectorMTX, write_rhsVectorMTX
  use SolnSpace
  use transmitters, only: txDict, setup_txDict
  use file_units
  use Primary1D
  use GlobalModelSpace, only: global_modelParam_t     => modelParam_t, &
                              global_read_modelParam  => read_modelParam, &
                              global_getParamValues   => getParamValues_modelParam
  implicit none

  character(len=512) :: what
  integer            :: nfail = 0

  call get_command_argument(1, what)
  select case (trim(what))
  case ('rotation')
     call t_rotation()
  case ('anchor')
     call t_anchor()
  case ('bc2rhs')
     call t_bc2rhs()
  case default
     write(0,*) 'usage: test_step3 rotation [MTsource.3per.prm] | '// &
                'anchor <dump.esoln> <layered.prm> <source.prm> <prefix> [key=value ...]'
     call exit(2)
  end select

  if (nfail > 0) then
     write(*,'(a,i0,a)') 'test_step3: ', nfail, ' check(s) FAILED'
     call exit(1)
  end if
  write(*,'(a)') 'test_step3: all checks passed'

contains

  subroutine check(name, ok, val)
    character(*), intent(in)       :: name
    logical, intent(in)            :: ok
    real(8), intent(in), optional  :: val
    character(len=40)              :: v
    v = ''
    if (present(val)) write(v,'(a,es10.3)') '  max ', val
    if (ok) then
       write(*,'(a,a,a)') 'PASS  ', name, trim(v)
    else
       write(*,'(a,a,a)') 'FAIL  ', name, trim(v)
       nfail = nfail + 1
    end if
  end subroutine check

  ! the field direction n of a preset mode, from its coefficients
  function n_of(c) result(n)
    complex(8), intent(in) :: c(4)
    real(8)                :: n(3)
    n(1) = real(c(4) - c(3)) / sqrt(2.0d0)
    n(2) = aimag(c(4) + c(3)) / sqrt(2.0d0)
    n(3) = real(c(2))
  end function n_of

  subroutine t_rotation()
    complex(8)              :: c(4,2), cf(4,2)
    real(8)                 :: th, ph, n1(3), n2(3), rhat(3), north(3), west(3), err, s2
    real(8)                 :: e_norm, e_orth, e_horiz, e_dir, e_real
    integer                 :: k, iper, nper, nc
    character(len=512)      :: mtfile
    type(global_modelParam_t) :: src, srci
    real(8), allocatable    :: cr(:), ci(:)

    s2 = sqrt(2.0d0)
    ! centre (90, 90) deg
    call primary1d_preset_coeffs(acos(0.0d0), acos(0.0d0), c)
    err = maxval(abs(c(:,1) - (/ (0d0,0d0), (1d0,0d0), (0d0,0d0), (0d0,0d0) /)))
    call check('T3.1 centre (90,90): mode 1 is c(1,0) = 1', err < 1.0d-15, err)
    err = maxval(abs(c(:,2) - (/ (0d0,0d0), (0d0,0d0), dcmplx(-1d0/s2,0d0), dcmplx(1d0/s2,0d0) /)))
    call check('T3.1 centre (90,90): mode 2 is c(1,+1) = -1/sqrt2, c(1,-1) = +1/sqrt2', err < 1.0d-15, err)

    ! random centres
    call random_seed()
    e_norm = 0; e_orth = 0; e_horiz = 0; e_dir = 0; e_real = 0
    do k = 1, 10000
       call random_number(th); call random_number(ph)
       th = th*PI; ph = ph*2*PI
       call primary1d_preset_coeffs(th, ph, c)
       n1 = n_of(c(:,1)); n2 = n_of(c(:,2))
       rhat  = (/ sin(th)*cos(ph), sin(th)*sin(ph), cos(th) /)
       north = (/ -cos(th)*cos(ph), -cos(th)*sin(ph), sin(th) /)
       west  = (/ sin(ph), -cos(ph), 0.0d0 /)
       e_norm  = max(e_norm, abs(sqrt(sum(n1**2)) - 1), abs(sqrt(sum(n2**2)) - 1))
       e_orth  = max(e_orth, abs(sum(n1*n2)))
       e_horiz = max(e_horiz, abs(sum(n1*rhat)), abs(sum(n2*rhat)))
       e_dir   = max(e_dir, maxval(abs(n1 - north)), maxval(abs(n2 - west)))
       e_real  = max(e_real, abs(c(4,1) + conjg(c(3,1))), abs(c(4,2) + conjg(c(3,2))), &
                     abs(aimag(c(2,1))), abs(aimag(c(2,2))))
    end do
    call check('T3.1 real-field condition c(1,-1) = -conj(c(1,+1)), c(1,0) real (exact)', e_real == 0.0d0, e_real)
    call check('T3.1 |n| = 1 for both modes (10000 random centres)', e_norm < 1.0d-15, e_norm)
    call check('T3.1 n1 . n2 = 0', e_orth < 1.0d-15, e_orth)
    call check('T3.1 both modes horizontal at the centre', e_horiz < 1.0d-15, e_horiz)
    call check('T3.1 mode 1 = local north, mode 2 = local west', e_dir < 1.0d-15, e_dir)

    ! T3.4: global1d's MTsource.3per.prm, at (90, 90)
    if (command_argument_count() < 2) return
    call get_command_argument(2, mtfile)
    call global_read_modelParam(src, trim(mtfile), srci)
    allocate(cr(src%nc), ci(src%nc))
    call global_getParamValues(src, cr)
    call global_getParamValues(srci, ci)
    nper = src%nL / src%nModes
    nc = 4
    call primary1d_preset_coeffs(acos(0.0d0), acos(0.0d0), c)
    err = 0
    do iper = 1, nper
       cf(:,1) = dcmplx(cr((2*iper-2)*nc+1:(2*iper-1)*nc), ci((2*iper-2)*nc+1:(2*iper-1)*nc))
       cf(:,2) = dcmplx(cr((2*iper-1)*nc+1:(2*iper)*nc),   ci((2*iper-1)*nc+1:(2*iper)*nc))
       err = max(err, maxval(abs(c(:,1) - cf(:,1))), maxval(abs(c(:,2) - s2*cf(:,2))))
    end do
    call check('T3.4 at (90,90) the preset = MTsource.3per.prm (mode 2 x sqrt2), all periods', &
               err < 1.0d-15, err)
  end subroutine t_rotation

  subroutine t_anchor()
    character(len=512)     :: dump, layered, source, prefix, arg, key, val
    character(len=80)      :: fn80
    character(len=20)      :: version
    type(grid_t), target   :: g, gg
    type(primary1d_cfg_t)  :: cfg
    integer                :: i, eq, nper, nmode, ios

    call get_command_argument(2, dump)
    call get_command_argument(3, layered)
    call get_command_argument(4, source)
    call get_command_argument(5, prefix)
    cfg%source_file = source
    cfg%output      = 'modem'
    do i = 6, command_argument_count()
       call get_command_argument(i, arg)
       eq = index(arg, '=')
       if (eq == 0) then
          write(0,*) 'test_step3: expected key=value, got ', trim(arg); call exit(2)
       end if
       key = arg(1:eq-1); val = arg(eq+1:)
       select case (trim(key))
       case ('solver');            cfg%solver = val
       case ('source_convention'); cfg%source_convention = val
       case ('normalization');     cfg%normalization = val
       case ('esoln_output');      cfg%esoln_output = val
       case default
          write(0,*) 'test_step3: unknown key ', trim(key); call exit(2)
       end select
    end do

    ! the ModEM grid as the dump's header has it (the grid of the run)
    fn80 = dump
    call FileReadInit(fn80, ioE, g, nper, nmode, version, ios)
    if (ios /= 0) then
       write(0,*) 'test_step3: cannot read ', trim(dump); call exit(2)
    end if
    close(ioE)
    call setup_grid(g)
    call setup_global_grid(g, gg)
    call primary1d_run_fwd1d(cfg, trim(layered), trim(source), gg, trim(prefix))
    call check('T3.2 FWD1D-equivalent run on the global view of the dump''s grid completed', .true.)
  end subroutine t_anchor

  subroutine t_bc2rhs()
    character(len=512)      :: dump, out
    character(len=80)       :: fn80
    character(len=20)       :: version, mname
    type(grid_t), target    :: g
    type(solnVectorMTX_t)   :: eAll
    type(rhsVectorMTX_t)    :: bAll
    real(kind=prec), allocatable :: periods(:)
    real(kind=prec)         :: omega
    integer                 :: nper, nmode, ios, j, k
    integer(kind=4)         :: if4, im4

    call get_command_argument(2, dump)
    call get_command_argument(3, out)
    ! the periods, from the block headers of the dump
    fn80 = dump
    call FileReadInit(fn80, ioE, g, nper, nmode, version, ios)
    if (ios /= 0) then
       write(0,*) 'test_step3: cannot read ', trim(dump); call exit(2)
    end if
    allocate(periods(nper))
    do j = 1, nper
       do k = 1, nmode
          read(ioE) omega, if4, im4, mname
          read(ioE); read(ioE); read(ioE)
          periods(j) = 2*PI/omega
       end do
    end do
    close(ioE)
    call deall_grid(g)
    call setup_txDict(nper, periods, nmode)
    do j = 1, nper
       txDict(j)%tx_type = 'MT'
    end do
    call read_solnVectorMTX(g, eAll, trim(dump))
    call getBC_solnVectorMTX(eAll, bAll)
    call write_rhsVectorMTX(bAll, trim(out))
    call check('T3.6 boundary values of the primary written to '//trim(out), .true.)
  end subroutine t_bc2rhs

end program test_step3
