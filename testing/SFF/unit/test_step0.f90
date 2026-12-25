! Step 0 unit tests, linked against a spherical ModEM build.
!   T0.3  setup_global_grid(ModEM grid) == read_grid(global1d grid file)
!   T0.5  convention-driven coordFlip (rvector, rscalar, cvector)
!   T0.7  ModEM's ModelSpace and GlobalModelSpace used in one program
! usage: test_step0 <ModEM model.rho> <global1d grid.grd> <global1d layered.prm>
! Prints PASS/FAIL per check; exit status 1 if any check fails.
program test_step0
  use math_constants
  use GridDef
  use sg_vector
  use sg_scalar
  use sg_spherical
  use GridCalc,         only: setup_global_grid
  use ModelSpace,       only: modelParam_t, read_modelParam
  use GlobalModelSpace, only: global_modelParam_t => modelParam_t, &
                              global_read_modelParam => read_modelParam, &
                              global_getParamValues => getParamValues_modelParam
  use output_convention
  implicit none

  type(grid_t)              :: grid, gs, g1, g2
  type(airLayers_t)         :: airLayers
  type(modelParam_t)        :: sigma
  type(global_modelParam_t) :: layered
  character(len=512)        :: rhofile, grdfile, prmfile
  integer                   :: nfail = 0, nAir
  real(8), allocatable      :: v(:)

  call get_command_argument(1, rhofile)
  call get_command_argument(2, grdfile)
  call get_command_argument(3, prmfile)

  ! --- T0.7 coexistence: ModEM model and grid, then a global .prm ---------
  call read_modelParam(grid, airLayers, sigma, trim(rhofile))
  call global_read_modelParam(layered, trim(prmfile))
  allocate(v(count(layered%c%exists)))
  call global_getParamValues(layered, v)
  call check('T0.7 ModelSpace + GlobalModelSpace in one program', size(v) > 0 .and. grid%nx > 0)
  write(*,'(a,i0,a,3i5)') '     global layered params: ', size(v), '; ModEM grid: ', grid%nx, grid%ny, grid%nz

  ! --- T0.3 global grid view ------------------------------------------------
  ! The solver works on a copy_grid of the grid read here (modelOperator3D),
  ! and copy_grid reruns setup_grid. read_modelParam_ws runs setup_grid BEFORE
  ! it reads the origin line, so the grid as read has xEdge(1) = 0, not ox
  ! (pre-existing; reported, not changed in Step 0). Build the view from the
  ! solver's copy.
  write(*,'(a,2f14.8)') 'INFO  grid as read: ox, xEdge(1) = ', grid%ox, grid%xEdge(1)
  call copy_grid(gs, grid)
  write(*,'(a,2f14.8)') 'INFO  solver copy:  ox, xEdge(1) = ', gs%ox, gs%xEdge(1)
  call setup_global_grid(gs, g1)
  call read_grid(g2, trim(grdfile))
  call check('T0.3 dims nx ny nz', g1%nx == g2%nx .and. g1%ny == g2%ny .and. g1%nz == g2%nz)
  call check('T0.3 nzAir nzEarth', g1%nzAir == g2%nzAir .and. g1%nzEarth == g2%nzEarth)
  call check('T0.3 coords_convention', trim(g1%coords_convention) == trim(g2%coords_convention))
  nAir = g1%nzAir
  ! tolerances are those of the grid file: angles written to 1e-6 degree,
  ! radii rounded to the metre by read_grid (nearest_meter); ModEM's own
  ! geometry is kept exactly, so the view is not rounded.
  call cmpa('T0.3 x  (dphi)  [rad]', g1%x, g2%x, 1d-6*D2R)
  call cmpa('T0.3 y  (colat) [rad]', g1%y, g2%y, 1d-6*D2R)
  call cmpa('T0.3 ph [rad]', g1%ph, g2%ph, 1d-6*D2R)
  call cmpa('T0.3 th [rad]', g1%th, g2%th, 1d-6*D2R)
  call cmpa('T0.3 dp [rad]', g1%dp, g2%dp, 2d-6*D2R)
  call cmpa('T0.3 dt [rad]', g1%dt, g2%dt, 2d-6*D2R)
  call cmpa('T0.3 r  (Earth) [km]', g1%r(nAir+1:), g2%r(nAir+1:), 0.5d-3)
  call cmpa('T0.3 z  (Earth) [m]', g1%z(nAir+1:), g2%z(nAir+1:), 0.5d0)
  call cmpa('T0.3 dr (Earth) [km]', g1%dr(nAir+1:), g2%dr(nAir+1:), 1d-3)
  ! the air layers depend on ModEM's airLayers settings, not on the mesh
  call cmpa('T0.3 r  (air) [km]', g1%r(1:nAir), g2%r(1:nAir), 0.5d-3)
  ! physical points: regional edge latitude xEdge(i) <-> colatitude th(ny+2-i)
  call check('T0.3 th(1) is the northern edge', abs(g1%th(1) - (90d0-gs%xEdge(gs%nx+1))*D2R) < 1d-14)
  call check('T0.3 th(ny+1) is the southern edge', abs(g1%th(g1%ny+1) - (90d0-gs%ox)*D2R) < 1d-13)

  ! --- T0.5 coordFlip -----------------------------------------------------
  call t05_rvector(EDGE)
  call t05_rvector(FACE)
  call t05_rscalar(CORNER)
  call t05_rscalar(CENTER)
  call t05_cvector_vs_output_convention(EDGE)
  call t05_cvector_vs_output_convention(FACE)

  if (nfail > 0) then
     write(*,'(a,i0,a)') 'test_step0: ', nfail, ' check(s) FAILED'
     call exit(1)
  end if
  write(*,'(a)') 'test_step0: all checks passed'

contains

  subroutine check(name, ok)
    character(*), intent(in) :: name
    logical, intent(in)      :: ok
    if (ok) then
       write(*,'(a,a)') 'PASS  ', name
    else
       write(*,'(a,a)') 'FAIL  ', name
       nfail = nfail + 1
    end if
  end subroutine check

  subroutine cmp(name, a, b, tol, info)
    character(*), intent(in)      :: name
    real(8), intent(in)           :: a(:), b(:), tol
    logical, intent(in), optional :: info
    real(8)                       :: e
    if (size(a) /= size(b)) then
       call check(name//' (size)', .false.); return
    end if
    e = maxval(abs(a-b)/max(abs(b),tiny(1d0)))
    if (present(info)) then
       write(*,'(a,a,a,es10.3)') 'INFO  ', name, ': max rel diff ', e
    else
       call check(name, e <= tol)
       write(*,'(a,es10.3)') '        max rel diff ', e
    end if
  end subroutine cmp

  subroutine cmpa(name, a, b, tol)
    character(*), intent(in)      :: name
    real(8), intent(in)           :: a(:), b(:), tol
    real(8)                       :: e
    if (size(a) /= size(b)) then
       call check(name//' (size)', .false.); return
    end if
    e = maxval(abs(a-b))
    call check(name, e <= tol)
    write(*,'(a,es10.3,a,es10.3)') '        max abs diff ', e, '  tol ', tol
  end subroutine cmpa

  logical function same_r(a, b)
    real(kind=prec), intent(in) :: a(:,:,:), b(:,:,:)
    same_r = all(shape(a) == shape(b))
    if (same_r) same_r = all(a == b)
  end function same_r

  logical function same_c(a, b)
    complex(kind=prec), intent(in) :: a(:,:,:), b(:,:,:)
    same_c = all(shape(a) == shape(b))
    if (same_c) same_c = all(a == b)
  end function same_c

  ! transpose of each k slice
  function tr(a) result(b)
    real(kind=prec), intent(in)  :: a(:,:,:)
    real(kind=prec), allocatable :: b(:,:,:)
    integer :: k
    allocate(b(size(a,2),size(a,1),size(a,3)))
    do k = 1, size(a,3)
       b(:,:,k) = transpose(a(:,:,k))
    end do
  end function tr

  subroutine t05_rvector(gtype)
    character(*), intent(in)  :: gtype
    type(rvector)             :: E1, E2, E3
    type(grid_convention_t)   :: rup
    character(len=40)         :: t
    t = ' ('//trim(gtype)//')'
    call create_rvector(grid, E1, gtype)
    call random_number(E1%x); call random_number(E1%y); call random_number(E1%z)

    ! legacy GridCalcS frame: a plain transpose with swapped components
    call coordFlip(E2, E1, GC_MODEM_MT, GC_GRIDCALCS, 'metric')
    call check('T0.5 MT->GRIDCALCS metric = transpose only'//t, &
         same_r(E2%x, tr(E1%y)) .and. same_r(E2%y, tr(E1%x)) .and. same_r(E2%z, tr(E1%z)))

    ! round trips
    call coordFlip(E3, E2, GC_GRIDCALCS, GC_MODEM_MT, 'metric')
    call check('T0.5 MT->GRIDCALCS->MT identity'//t, &
         same_r(E3%x, E1%x) .and. same_r(E3%y, E1%y) .and. same_r(E3%z, E1%z))
    call coordFlip(E2, E1, GC_MODEM_MT, GC_KELBERT2006, 'field')
    call coordFlip(E3, E2, GC_KELBERT2006, GC_MODEM_MT, 'field')
    call check('T0.5 MT->K2006->MT field identity'//t, &
         same_r(E3%x, E1%x) .and. same_r(E3%y, E1%y) .and. same_r(E3%z, E1%z))

    ! MT -> KELBERT2006: x = phi (no sign), y = theta S (negated), both reversed in theta
    call coordFlip(E2, E1, GC_MODEM_MT, GC_KELBERT2006, 'field')
    call check('T0.5 MT->K2006 field: phi comp, theta comp negated, z kept'//t, &
         same_r(E2%x, rev2(tr(E1%y))) .and. same_r(E2%y, -rev2(tr(E1%x))) .and. same_r(E2%z, rev2(tr(E1%z))))
    call coordFlip(E2, E1, GC_MODEM_MT, GC_KELBERT2006, 'metric')
    call check('T0.5 MT->K2006 metric: no negation'//t, &
         same_r(E2%x, rev2(tr(E1%y))) .and. same_r(E2%y, rev2(tr(E1%x))) .and. same_r(E2%z, rev2(tr(E1%z))))

    ! r reversal only
    rup = GC_MODEM_MT; rup%name = 'MT_R_UP'; rup%r = GC_R_UP
    call coordFlip(E2, E1, GC_MODEM_MT, rup, 'field')
    call check('T0.5 R_DOWN->R_UP field: z reversed and negated'//t, &
         same_r(E2%x, rev3(E1%x)) .and. same_r(E2%y, rev3(E1%y)) .and. same_r(E2%z, -rev3(E1%z)))
    call coordFlip(E2, E1, GC_MODEM_MT, rup, 'metric')
    call check('T0.5 R_DOWN->R_UP metric: z reversed only'//t, same_r(E2%z, rev3(E1%z)))

    call deall_rvector(E1); call deall_rvector(E2); call deall_rvector(E3)
  end subroutine t05_rvector

  function rev2(a) result(b)
    real(kind=prec), intent(in)  :: a(:,:,:)
    real(kind=prec), allocatable :: b(:,:,:)
    b = a(:, size(a,2):1:-1, :)
  end function rev2

  function rev3(a) result(b)
    real(kind=prec), intent(in)  :: a(:,:,:)
    real(kind=prec), allocatable :: b(:,:,:)
    b = a(:, :, size(a,3):1:-1)
  end function rev3

  subroutine t05_rscalar(gtype)
    character(*), intent(in)  :: gtype
    type(rscalar)             :: S1, S2, S3
    character(len=40)         :: t
    t = ' ('//trim(gtype)//')'
    call create_rscalar(grid, S1, gtype)
    call random_number(S1%v)
    call coordFlip(S2, S1, GC_MODEM_MT, GC_GRIDCALCS)
    call check('T0.5 rscalar MT->GRIDCALCS = transpose'//t, same_r(S2%v, tr(S1%v)))
    call coordFlip(S2, S1, GC_MODEM_MT, GC_KELBERT2006)
    call check('T0.5 rscalar MT->K2006 = transpose + theta reversal'//t, same_r(S2%v, rev2(tr(S1%v))))
    call coordFlip(S3, S2, GC_KELBERT2006, GC_MODEM_MT)
    call check('T0.5 rscalar round trip'//t, same_r(S3%v, S1%v))
    call deall_rscalar(S1); call deall_rscalar(S2); call deall_rscalar(S3)
  end subroutine t05_rscalar

  ! coordFlip_cvector(kind='field') on the global layout reproduces
  ! apply_output_convention's geometric steps (theta and r), bitwise.
  subroutine t05_cvector_vs_output_convention(gtype)
    character(*), intent(in)          :: gtype
    type(cvector)                     :: H, E, E0, E2, E3
    type(output_convention_t)         :: native, target
    type(grid_convention_t)           :: from, to
    real(kind=prec), allocatable      :: re(:,:,:), im(:,:,:)
    character(len=40)                 :: t
    t = ' ('//trim(gtype)//')'
    call create_cvector(g1, E, gtype)
    call fill(E%x); call fill(E%y); call fill(E%z)
    H = E; E0 = E

    native = native_convention('S1')                ! COLAT_N2S, R_UP
    target = native                                 ! same time convention
    target%theta_convention = EGBERTKELBERT2012_MODEM%theta_convention
    target%r_convention     = EGBERTKELBERT2012_MODEM%r_convention
    call apply_output_convention(H, E, native, target)

    from = grid_convention_t('NATIVE_S1', GC_AXES_PHI_THETA, native%theta_convention, native%r_convention)
    to   = grid_convention_t('TARGET',    GC_AXES_PHI_THETA, target%theta_convention, target%r_convention)
    call coordFlip(E2, E0, from, to, 'field')
    call check('T0.5 cvector field == apply_output_convention geometry'//t, &
         same_c(E2%x, E%x) .and. same_c(E2%y, E%y) .and. same_c(E2%z, E%z))

    ! and on to the regional MT layout and back
    call coordFlip(E3, E2, to, GC_MODEM_MT, 'field')
    call coordFlip(E2, E3, GC_MODEM_MT, from, 'field')
    call check('T0.5 cvector native->MT->native identity'//t, &
         same_c(E2%x, E0%x) .and. same_c(E2%y, E0%y) .and. same_c(E2%z, E0%z))
    call deall_cvector(E); call deall_cvector(H); call deall_cvector(E0)
    call deall_cvector(E2); call deall_cvector(E3)
  end subroutine t05_cvector_vs_output_convention

  subroutine fill(c)
    complex(kind=prec), intent(inout) :: c(:,:,:)
    real(kind=prec), allocatable      :: a(:,:,:), b(:,:,:)
    allocate(a(size(c,1),size(c,2),size(c,3)), b(size(c,1),size(c,2),size(c,3)))
    call random_number(a); call random_number(b)
    c = cmplx(a, b, kind=prec)
  end subroutine fill

end program test_step0
