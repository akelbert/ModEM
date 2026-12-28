! Operator tests of the MF forward operator module (modelOperator3D: the
! Cartesian FWD/modelOperator3D.f90 or the generic FWD_CtC/modelOperator3D.f90),
! on the grid and conductivity of a ModEM model, at one period, with random
! vectors (a fixed seed, so that two builds use the same vectors).
!   t_mfop <model.rho> <period s> <out.bin> [<ref.bin>]
! Checks:
!   O1  V_E A symmetric:        <y, MultA_N x> = <x, MultA_N y>          (bilinear)
!   O2  the adjoint:            <y, MultA_N x> = <MultA_N^H y, x>        (Hermitian; adjt = .true.)
!   O3  AdjtBC:                 <x, A_IB b> = <AdjtBC(x), b>             (b on the boundary only)
!   O4  DivCgrad symmetric:     <psi, DivCgrad phi> = <phi, DivCgrad psi>
!   O5  DivCgrad definite:      <phi, DivCgrad phi> < 0 for real phi    (the sign of the code)
!   O6  consistency:            DivCgrad phi = V_N DivC(Grad phi)
!   O7  M1solve, M2solve:       <y, M x> = <M^H y, x>                    (adjt = .true.)
!   O8  DivCgradILU symmetric:  <psi, P phi> = <phi, P psi>
! x, y, phi, psi are zero on the boundary. The outputs (MultA_N x, M1 x, M2 x,
! DivCgrad phi, DivCgradILU phi, DivC x, AdjtBC x) are written to out.bin; with
! ref.bin (the same program, another build) they are compared: max |a-b|/max|b|.
! Prints "t_mfop: PASS" or "t_mfop: FAIL".
program t_mfop
  use math_constants
  use GridDef
  use sg_vector
  use sg_scalar
  use sg_boundary
  use ModelSpace
  use GridCalc
  use sg_diff_oper, only: Grad
  use modelOperator3D
  use EMsolve3D, only: ModelOperatorSetup
  implicit none
  type(grid_t)          :: grid0
  type(grid_t), target  :: grid
  type(airLayers_t)     :: airLayers
  type(modelParam_t)    :: sigma
  type(cvector)         :: x, y, Ax, Ay, b, Ab, t, M1x, M2x, Mty
  type(cscalar)         :: phi, psi, Dphi, Dpsi, Pphi, Ppsi, s
  type(cboundary)       :: BC
  character(len=512)    :: cfile, arg, ofile, rfile
  real(kind=prec)       :: period, tol, r
  complex(kind=prec)    :: a1, a2
  integer               :: nx, ny, nz, n, i
  integer, allocatable  :: seed(:)
  logical               :: ok, have_ref

  call get_command_argument(1, cfile)
  call get_command_argument(2, arg); read(arg, *) period
  call get_command_argument(3, ofile)
  call get_command_argument(4, rfile)
  have_ref = len_trim(rfile) > 0

  call read_modelParam(grid0, airLayers, sigma, trim(cfile))
  call copy_grid(grid, grid0)
  nx = grid%nx; ny = grid%ny; nz = grid%nz
  write(*,'(a,3i6,a,i4,a,es10.3,a)') 't_mfop: grid nx ny nz = ', nx, ny, nz, &
       '  nzAir', grid%nzAir, '  period', period, ' s'

  call ModelDataInit(grid)
  call ModelOperatorSetup()
  call UpdateCond(sigma)
  call UpdateFreq(2.0_prec*PI/period)

  call random_seed(size=n); allocate(seed(n))
  seed = [(12345 + 7*i, i = 1, n)]
  call random_seed(put=seed)

  call create_cvector(grid, x, EDGE);   call create_cvector(grid, y, EDGE)
  call create_cvector(grid, Ax, EDGE);  call create_cvector(grid, Ay, EDGE)
  call create_cvector(grid, b, EDGE);   call create_cvector(grid, Ab, EDGE)
  call create_cvector(grid, t, EDGE);   call create_cvector(grid, M1x, EDGE)
  call create_cvector(grid, M2x, EDGE); call create_cvector(grid, Mty, EDGE)
  call create_cscalar(grid, phi, CORNER);  call create_cscalar(grid, psi, CORNER)
  call create_cscalar(grid, Dphi, CORNER); call create_cscalar(grid, Dpsi, CORNER)
  call create_cscalar(grid, Pphi, CORNER); call create_cscalar(grid, Ppsi, CORNER)
  call create_cscalar(grid, s, CORNER)
  call create_cboundary(grid, BC)

  call rand_v(x); call zero_bdry_edges(x)
  call rand_v(y); call zero_bdry_edges(y)
  call rand_s(phi); call zero_bdry_nodes(phi)
  call rand_s(psi); call zero_bdry_nodes(psi)
  call rand_v(b); call zero_interior_edges(b)

  ok = .true.
  tol = 1.0e-10_prec

  ! O1, O2
  call MultA_N(x, .false., Ax)
  call MultA_N(y, .false., Ay)
  a1 = vdot(y, Ax); a2 = vdot(x, Ay)
  call report('O1 V_E A symmetric', abs(a1-a2)/abs(a1), tol)
  call MultA_N(y, .true., t)
  a1 = sum(conjg(y%x)*Ax%x) + sum(conjg(y%y)*Ax%y) + sum(conjg(y%z)*Ax%z)
  a2 = sum(conjg(t%x)*x%x) + sum(conjg(t%y)*x%y) + sum(conjg(t%z)*x%z)
  call report('O2 MultA_N(adjt) is the adjoint', abs(a1-a2)/abs(a1), tol)

  ! O3: A_IB b (the interior rows of the unweighted operator, b on the boundary)
  call zero(Ab)
  call Maxwell(b, .false., Ab)
  call zero_bdry_edges(Ab)
  a1 = vdot(x, Ab)
  call AdjtBC(x, BC)
  call zero(t)
  call setBC(BC, t)
  a2 = vdot(t, b)
  call report('O3 AdjtBC = transpose of A_IB', abs(a1-a2)/abs(a1), tol)

  ! O4, O5, O6
  call zero(Dphi); call DivCgrad(phi, Dphi)
  call zero(Dpsi); call DivCgrad(psi, Dpsi)
  a1 = sum(psi%v*Dphi%v); a2 = sum(phi%v*Dpsi%v)
  call report('O4 DivCgrad symmetric', abs(a1-a2)/abs(a1), tol)
  s%v = cmplx(real(phi%v), 0.0, kind=prec)
  call zero(Pphi); call DivCgrad(s, Pphi)
  a1 = sum(s%v*Pphi%v)
  write(*,'(2x,a,t44,es10.3,2x,a)') 'O5 <phi, DivCgrad phi>, real phi', real(a1), &
       merge('ok  ', 'FAIL', real(a1) < 0.0_prec)
  if (.not. real(a1) < 0.0_prec) ok = .false.
  call zero(t); call Grad(phi, t)
  call zero(s); call DivC(t, s)
  s%v = s%v*V_N%v
  r = maxval(abs(s%v(2:nx,2:ny,2:nz) - Dphi%v(2:nx,2:ny,2:nz)))/maxval(abs(Dphi%v))
  call report('O6 DivCgrad = V_N DivC(Grad)', r, tol)

  ! O7
  call zero(M1x); call M1solve(x, .false., M1x)
  call zero(Mty); call M1solve(y, .true., Mty)
  a1 = sum(conjg(y%x)*M1x%x) + sum(conjg(y%y)*M1x%y) + sum(conjg(y%z)*M1x%z)
  a2 = sum(conjg(Mty%x)*x%x) + sum(conjg(Mty%y)*x%y) + sum(conjg(Mty%z)*x%z)
  call report('O7 M1solve(adjt) is the adjoint', abs(a1-a2)/abs(a1), tol)
  call zero(M2x); call M2solve(x, .false., M2x)
  call zero(Mty); call M2solve(y, .true., Mty)
  a1 = sum(conjg(y%x)*M2x%x) + sum(conjg(y%y)*M2x%y) + sum(conjg(y%z)*M2x%z)
  a2 = sum(conjg(Mty%x)*x%x) + sum(conjg(Mty%y)*x%y) + sum(conjg(Mty%z)*x%z)
  call report('O7 M2solve(adjt) is the adjoint', abs(a1-a2)/abs(a1), tol)

  ! O8
  call DivCgradILU(phi, Pphi)
  call DivCgradILU(psi, Ppsi)
  a1 = sum(psi%v*Pphi%v); a2 = sum(phi%v*Ppsi%v)
  call report('O8 DivCgradILU symmetric', abs(a1-a2)/abs(a1), tol)

  ! the outputs, and the comparison with another build
  call zero(s); call DivC(x, s)
  call zero(t); call setBC(BC, t)
  open(10, file=trim(ofile), access='stream', form='unformatted', status='replace')
  call wv(Ax); call wv(M1x); call wv(M2x); call ws(Dphi); call ws(Pphi); call ws(s); call wv(t)
  close(10)
  if (have_ref) call compare_ref()

  if (ok) then
     write(*,'(a)') 't_mfop: PASS'
  else
     write(*,'(a)') 't_mfop: FAIL'
     stop 1
  endif

contains

  complex(kind=prec) function vdot(u, v)
    type(cvector), intent(in) :: u, v
    vdot = sum(u%x*v%x) + sum(u%y*v%y) + sum(u%z*v%z)
  end function vdot

  subroutine report(name, err, tolerance)
    character(len=*), intent(in) :: name
    real(kind=prec), intent(in)  :: err, tolerance
    character(len=4)             :: verdict
    if (err <= tolerance) then
       verdict = 'ok'
    else
       verdict = 'FAIL'
       ok = .false.
    endif
    write(*,'(2x,a,t44,es10.3,a,es8.1,2x,a)') name, err, '  tol', tolerance, verdict
  end subroutine report

  subroutine wv(V)
    type(cvector), intent(in) :: V
    write(10) V%x, V%y, V%z
  end subroutine wv
  subroutine ws(S)
    type(cscalar), intent(in) :: S
    write(10) S%v
  end subroutine ws

  subroutine compare_ref()
    ! the same outputs from another build: max |a - b| / max |b| per output
    character(len=24), parameter :: names(7) = [character(len=24) :: 'MultA_N x', &
         'M1solve x', 'M2solve x', 'DivCgrad phi', 'DivCgradILU phi', 'DivC x', 'AdjtBC x']
    type(cvector) :: RV
    type(cscalar) :: Q
    integer       :: k
    call create_cvector(grid, RV, EDGE); call create_cscalar(grid, Q, CORNER)
    write(*,'(a)') '  against the reference build (max |a-b| / max |b|):'
    open(11, file=trim(rfile), access='stream', form='unformatted', status='old')
    do k = 1, 7
       select case (k)
       case (1, 2, 3, 7)
          read(11) RV%x, RV%y, RV%z
          select case (k)
          case (1); r = vdiff(Ax, RV)
          case (2); r = vdiff(M1x, RV)
          case (3); r = vdiff(M2x, RV)
          case (7); r = vdiff(t, RV)
          end select
       case default
          read(11) Q%v
          select case (k)
          case (4); r = maxval(abs(Dphi%v - Q%v))/maxval(abs(Q%v))
          case (5); r = maxval(abs(Pphi%v - Q%v))/maxval(abs(Q%v))
          case (6); r = maxval(abs(s%v - Q%v))/maxval(abs(Q%v))
          end select
       end select
       call report('R  '//trim(names(k)), r, 1.0e-12_prec)
    enddo
    close(11)
  end subroutine compare_ref

  real(kind=prec) function vdiff(u, v)
    type(cvector), intent(in) :: u, v
    vdiff = max(maxval(abs(u%x-v%x)), maxval(abs(u%y-v%y)), maxval(abs(u%z-v%z))) / &
         max(maxval(abs(v%x)), maxval(abs(v%y)), maxval(abs(v%z)))
  end function vdiff

  subroutine rand_v(V)
    type(cvector), intent(inout) :: V
    V%x = crand3(shape(V%x)); V%y = crand3(shape(V%y)); V%z = crand3(shape(V%z))
  end subroutine rand_v

  subroutine rand_s(S)
    type(cscalar), intent(inout) :: S
    S%v = crand3(shape(S%v))
  end subroutine rand_s

  function crand3(m) result(c)
    integer, intent(in)        :: m(3)
    complex(kind=prec)         :: c(m(1),m(2),m(3))
    real(kind=prec)            :: re(m(1),m(2),m(3)), im(m(1),m(2),m(3))
    call random_number(re); call random_number(im)
    c = cmplx(re - 0.5_prec, im - 0.5_prec, kind=prec)
  end function crand3

  subroutine zero_bdry_edges(V)
    type(cvector), intent(inout) :: V
    V%x(:,1,:) = C_ZERO; V%x(:,ny+1,:) = C_ZERO; V%x(:,:,1) = C_ZERO; V%x(:,:,nz+1) = C_ZERO
    V%y(1,:,:) = C_ZERO; V%y(nx+1,:,:) = C_ZERO; V%y(:,:,1) = C_ZERO; V%y(:,:,nz+1) = C_ZERO
    V%z(1,:,:) = C_ZERO; V%z(nx+1,:,:) = C_ZERO; V%z(:,1,:) = C_ZERO; V%z(:,ny+1,:) = C_ZERO
  end subroutine zero_bdry_edges

  subroutine zero_interior_edges(V)
    type(cvector), intent(inout) :: V
    V%x(:,2:ny,2:nz) = C_ZERO
    V%y(2:nx,:,2:nz) = C_ZERO
    V%z(2:nx,2:ny,:) = C_ZERO
  end subroutine zero_interior_edges

  subroutine zero_bdry_nodes(S)
    type(cscalar), intent(inout) :: S
    S%v(1,:,:) = C_ZERO; S%v(nx+1,:,:) = C_ZERO
    S%v(:,1,:) = C_ZERO; S%v(:,ny+1,:) = C_ZERO
    S%v(:,:,1) = C_ZERO; S%v(:,:,nz+1) = C_ZERO
  end subroutine zero_bdry_nodes

end program t_mfop
