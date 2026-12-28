! Unit test of the generic difference operators (f90/FIELDS/FiniteDiff3D/
! sg_diff_oper_generic.f90) on the grid of a ModEM model, with random vectors.
! Built against a Cartesian or a spherical ModEM build (GridCalc or GridCalcS).
!   t_diffop <model.rho> <cart|sph>
! Checks (bilinear forms, no conjugates):
!   A1  <Curl E, H>_{V_F} = <E, Curl H>_{V_E}        E zero on the boundary edges
!   A2  <Grad phi, J>_{V_E} = -<phi, Div J>_{V_N}    phi zero on the boundary nodes
!   A3  <Grad psi, F>_{V_F} = -<psi, Div F>_{V_C}    F zero on the boundary faces
!   Z1  Div(Curl E) = 0 in every cell                (faces to cells)
!   Z2  Curl(Grad phi) = 0 on every face             phi zero on the boundary nodes
!   Z3  Div(Curl H) = 0 at every interior node       (faces to edges to nodes)
!   cart only: equal to the Cartesian operators of sg_diff_oper.f90
!   C1  Grad, nodes to edges: identical (same division)
!   C2  Div, edges to nodes; C3, C4 Curl both ways: to round-off
! Prints one line per check and "t_diffop: PASS" or "t_diffop: FAIL".
program t_diffop
  use math_constants
  use GridDef
  use sg_vector
  use sg_scalar
  use ModelSpace
  use GridCalc
  use sg_diff_oper
  implicit none
  type(grid_t)          :: grid0, grid
  type(airLayers_t)     :: airLayers
  type(modelParam_t)    :: sigma
  ! V_F is the public array of GridCalc
  type(cvector)         :: E, H, CE, CH, J, GP, F, GS, W
  type(cscalar)         :: phi, dJ, psi, dF, dN
  character(len=512)    :: cfile, geom
  integer               :: nx, ny, nz, ix, iy, iz
  logical               :: ok
  real(kind=prec)       :: r, tol
  complex(kind=prec)    :: a, b

  call get_command_argument(1, cfile)
  call get_command_argument(2, geom)
  call read_modelParam(grid0, airLayers, sigma, trim(cfile))
  call copy_grid(grid, grid0)
  nx = grid%nx; ny = grid%ny; nz = grid%nz
  write(*,'(a,3i6,2a)') 't_diffop: grid nx ny nz = ', nx, ny, nz, '  ', trim(geom)

  ! the grid elements in GridCalc, as ModelDataInit of the generic module sets them up
  call EdgeLength(grid, l_E)
  call FaceArea(grid, S_F)
  call FaceLength(grid, l_F)
  call EdgeVolume(grid, V_E)
  call NodeVolume(grid, V_N)
  call CellVolume(grid, V_C)
  call FaceVolume(grid, V_F)

  call create_cvector(grid, E, EDGE);  call create_cvector(grid, CH, EDGE)
  call create_cvector(grid, J, EDGE);  call create_cvector(grid, GP, EDGE)
  call create_cvector(grid, H, FACE);  call create_cvector(grid, CE, FACE)
  call create_cvector(grid, F, FACE);  call create_cvector(grid, GS, FACE)
  call create_cvector(grid, W, FACE)
  call create_cscalar(grid, phi, CORNER); call create_cscalar(grid, dJ, CORNER)
  call create_cscalar(grid, dN, CORNER)
  call create_cscalar(grid, psi, CENTER); call create_cscalar(grid, dF, CENTER)

  ok = .true.
  tol = 1.0e-12_prec

  ! A1: the two Curls are adjoint
  call rand_v(E); call zero_bdry_edges(E)
  call rand_v(H)
  call Curl(E, CE)
  call zero(CH); call Curl(H, CH)
  a = sum(V_F%x*CE%x*H%x) + sum(V_F%y*CE%y*H%y) + sum(V_F%z*CE%z*H%z)
  b = sum(V_E%x*E%x*CH%x) + sum(V_E%y*E%y*CH%y) + sum(V_E%z*E%z*CH%z)
  call report('A1 <Curl E,H>_VF = <E,Curl H>_VE', abs(a-b)/abs(a), tol)

  ! A2: Grad and -Div (edges, nodes) are adjoint
  call rand_s(phi); call zero_bdry_nodes(phi)
  call rand_v(J)
  call zero(GP); call Grad(phi, GP)
  call zero(dJ); call Div(J, dJ)
  a = sum(V_E%x*GP%x*J%x) + sum(V_E%y*GP%y*J%y) + sum(V_E%z*GP%z*J%z)
  b = -sum(V_N%v*phi%v*dJ%v)
  call report('A2 <Grad phi,J>_VE = -<phi,Div J>_VN', abs(a-b)/abs(a), tol)

  ! A3: Grad and -Div (faces, cells) are adjoint
  call rand_s(psi)
  call rand_v(F); call zero_bdry_faces(F)
  call zero(GS); call Grad(psi, GS)
  call Div(F, dF)
  a = sum(V_F%x*GS%x*F%x) + sum(V_F%y*GS%y*F%y) + sum(V_F%z*GS%z*F%z)
  b = -sum(V_C%v*psi%v*dF%v)
  call report('A3 <Grad psi,F>_VF = -<psi,Div F>_VC', abs(a-b)/abs(a), tol)

  ! N1 (negative control, not gated): A2 with the divergence of the old
  ! sg_diff_oper.f90_new, (J(i) - J(i-1)) / l_F. Equal in Cartesian
  ! coordinates; in spherical coordinates the identity fails.
  call zero(dN)
  do iz = 2, nz; do iy = 2, ny; do ix = 2, nx
     dN%v(ix,iy,iz) = (J%x(ix,iy,iz) - J%x(ix-1,iy,iz))/l_F%x(ix,iy,iz) + &
          (J%y(ix,iy,iz) - J%y(ix,iy-1,iz))/l_F%y(ix,iy,iz) + &
          (J%z(ix,iy,iz) - J%z(ix,iy,iz-1))/l_F%z(ix,iy,iz)
  enddo; enddo; enddo
  a = sum(V_E%x*GP%x*J%x) + sum(V_E%y*GP%y*J%y) + sum(V_E%z*GP%z*J%z)
  b = -sum(V_N%v*phi%v*dN%v)
  write(*,'(2x,a,t44,es10.3,a)') 'N1 A2 with the old Div (control)', abs(a-b)/abs(a), &
       '  (not gated)'

  ! Z1: Div Curl = 0 (cells): net flux over the largest face flux
  call rand_v(E)
  call Curl(E, CE)
  call Div(CE, dF)
  r = maxval(abs(dF%v*V_C%v)) / max(maxval(abs(CE%x*S_F%x)), &
       maxval(abs(CE%y*S_F%y)), maxval(abs(CE%z*S_F%z)))
  call report('Z1 Div(Curl E) = 0 in the cells', r, tol)

  ! Z2: Curl Grad = 0 (faces): circulation over the largest edge term
  call rand_s(phi); call zero_bdry_nodes(phi)
  call zero(GP); call Grad(phi, GP)
  call Curl(GP, CE)
  r = max(maxval(abs(CE%x*S_F%x)), maxval(abs(CE%y*S_F%y)), maxval(abs(CE%z*S_F%z))) &
       / max(maxval(abs(GP%x*l_E%x)), maxval(abs(GP%y*l_E%y)), maxval(abs(GP%z*l_E%z)))
  call report('Z2 Curl(Grad phi) = 0 on the faces', r, tol)

  ! Z3: Div Curl = 0 (interior nodes), faces to edges to nodes
  call rand_v(H)
  call zero(CH); call Curl(H, CH)
  call zero(dN); call Div(CH, dN)
  r = maxval(abs(dN%v*V_N%v)) / max(maxval(abs(CH%x*V_E%x/l_E%x)), &
       maxval(abs(CH%y*V_E%y/l_E%y)), maxval(abs(CH%z*V_E%z/l_E%z)))
  call report('Z3 Div(Curl H) = 0 at the nodes', r, tol)

  if (trim(geom) == 'cart') then
     ! C1: Grad, nodes to edges, against the Cartesian formula
     call rand_s(phi)
     call zero(GP); call Grad(phi, GP)
     call zero(J)
     do iz = 2, nz; do iy = 2, ny; do ix = 1, nx
        J%x(ix,iy,iz) = (phi%v(ix+1,iy,iz) - phi%v(ix,iy,iz))/grid%dx(ix)
     enddo; enddo; enddo
     do iz = 2, nz; do iy = 1, ny; do ix = 2, nx
        J%y(ix,iy,iz) = (phi%v(ix,iy+1,iz) - phi%v(ix,iy,iz))/grid%dy(iy)
     enddo; enddo; enddo
     do iz = 1, nz; do iy = 2, ny; do ix = 2, nx
        J%z(ix,iy,iz) = (phi%v(ix,iy,iz+1) - phi%v(ix,iy,iz))/grid%dz(iz)
     enddo; enddo; enddo
     r = max(maxval(abs(GP%x-J%x)), maxval(abs(GP%y-J%y)), maxval(abs(GP%z-J%z)))
     call report('C1 Grad = Cartesian Grad (identical)', r, 0.0_prec)

     ! C2: Div, edges to nodes
     call rand_v(J)
     call zero(dJ); call Div(J, dJ)
     call zero(dN)
     do iz = 2, nz; do iy = 2, ny; do ix = 2, nx
        dN%v(ix,iy,iz) = (J%x(ix,iy,iz) - J%x(ix-1,iy,iz))/grid%delX(ix) + &
             (J%y(ix,iy,iz) - J%y(ix,iy-1,iz))/grid%delY(iy) + &
             (J%z(ix,iy,iz) - J%z(ix,iy,iz-1))/grid%delZ(iz)
     enddo; enddo; enddo
     r = maxval(abs(dJ%v-dN%v))/maxval(abs(dN%v))
     call report('C2 Div = Cartesian Div', r, tol)

     ! C3: Curl, edges to faces
     call rand_v(E)
     call Curl(E, CE)
     do iz = 1, nz; do iy = 1, ny
        W%x(:,iy,iz) = (E%z(:,iy+1,iz)-E%z(:,iy,iz))*grid%dYinv(iy) &
             - (E%y(:,iy,iz+1)-E%y(:,iy,iz))*grid%dZinv(iz)
     enddo; enddo
     do iz = 1, nz; do ix = 1, nx
        W%y(ix,:,iz) = (E%x(ix,:,iz+1)-E%x(ix,:,iz))*grid%dZinv(iz) &
             - (E%z(ix+1,:,iz)-E%z(ix,:,iz))*grid%dXinv(ix)
     enddo; enddo
     do iy = 1, ny; do ix = 1, nx
        W%z(ix,iy,:) = (E%y(ix+1,iy,:)-E%y(ix,iy,:))*grid%dXinv(ix) &
             - (E%x(ix,iy+1,:)-E%x(ix,iy,:))*grid%dYinv(iy)
     enddo; enddo
     r = max(maxval(abs(CE%x-W%x)), maxval(abs(CE%y-W%y)), maxval(abs(CE%z-W%z))) &
          / max(maxval(abs(W%x)), maxval(abs(W%y)), maxval(abs(W%z)))
     call report('C3 Curl E = Cartesian Curl E', r, tol)

     ! C4: Curl, faces to edges (interior edges)
     call rand_v(H)
     call zero(CH); call Curl(H, CH)
     call zero(J)
     do iz = 2, nz; do iy = 2, ny
        J%x(:,iy,iz) = (H%z(:,iy,iz)-H%z(:,iy-1,iz))*grid%delYinv(iy) &
             - (H%y(:,iy,iz)-H%y(:,iy,iz-1))*grid%delZinv(iz)
     enddo; enddo
     do iz = 2, nz; do ix = 2, nx
        J%y(ix,:,iz) = (H%x(ix,:,iz)-H%x(ix,:,iz-1))*grid%delZinv(iz) &
             - (H%z(ix,:,iz)-H%z(ix-1,:,iz))*grid%delXinv(ix)
     enddo; enddo
     do iy = 2, ny; do ix = 2, nx
        J%z(ix,iy,:) = (H%y(ix,iy,:)-H%y(ix-1,iy,:))*grid%delXinv(ix) &
             - (H%x(ix,iy,:)-H%x(ix,iy-1,:))*grid%delYinv(iy)
     enddo; enddo
     r = max(maxval(abs(CH%x-J%x)), maxval(abs(CH%y-J%y)), maxval(abs(CH%z-J%z))) &
          / max(maxval(abs(J%x)), maxval(abs(J%y)), maxval(abs(J%z)))
     call report('C4 Curl H = Cartesian Curl H', r, tol)
  endif

  if (ok) then
     write(*,'(a)') 't_diffop: PASS'
  else
     write(*,'(a)') 't_diffop: FAIL'
     stop 1
  endif

contains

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

  subroutine rand_v(V)
    type(cvector), intent(inout) :: V
    V%x = crand3(shape(V%x)); V%y = crand3(shape(V%y)); V%z = crand3(shape(V%z))
  end subroutine rand_v

  subroutine rand_s(S)
    type(cscalar), intent(inout) :: S
    S%v = crand3(shape(S%v))
  end subroutine rand_s

  function crand3(n) result(c)
    integer, intent(in)        :: n(3)
    complex(kind=prec)         :: c(n(1),n(2),n(3))
    real(kind=prec)            :: re(n(1),n(2),n(3)), im(n(1),n(2),n(3))
    call random_number(re); call random_number(im)
    c = cmplx(re - 0.5_prec, im - 0.5_prec, kind=prec)
  end function crand3

  subroutine zero_bdry_edges(V)
    type(cvector), intent(inout) :: V
    V%x(:,1,:) = C_ZERO; V%x(:,ny+1,:) = C_ZERO; V%x(:,:,1) = C_ZERO; V%x(:,:,nz+1) = C_ZERO
    V%y(1,:,:) = C_ZERO; V%y(nx+1,:,:) = C_ZERO; V%y(:,:,1) = C_ZERO; V%y(:,:,nz+1) = C_ZERO
    V%z(1,:,:) = C_ZERO; V%z(nx+1,:,:) = C_ZERO; V%z(:,1,:) = C_ZERO; V%z(:,ny+1,:) = C_ZERO
  end subroutine zero_bdry_edges

  subroutine zero_bdry_faces(V)
    type(cvector), intent(inout) :: V
    V%x(1,:,:) = C_ZERO; V%x(nx+1,:,:) = C_ZERO
    V%y(:,1,:) = C_ZERO; V%y(:,ny+1,:) = C_ZERO
    V%z(:,:,1) = C_ZERO; V%z(:,:,nz+1) = C_ZERO
  end subroutine zero_bdry_faces

  subroutine zero_bdry_nodes(S)
    type(cscalar), intent(inout) :: S
    S%v(1,:,:) = C_ZERO; S%v(nx+1,:,:) = C_ZERO
    S%v(:,1,:) = C_ZERO; S%v(:,ny+1,:) = C_ZERO
    S%v(:,:,1) = C_ZERO; S%v(:,:,nz+1) = C_ZERO
  end subroutine zero_bdry_nodes

end program t_diffop
