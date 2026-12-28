! *****************************************************************************
! The quasi-static Maxwell operator of the matrix-free forward formulation (MF),
! in grid elements: the same module as FWD/modelOperator3D.f90, with the same
! public interface, written with the generic Curl, Div and Grad of
! sg_diff_oper_generic.f90 and the grid elements of GridCalc/GridCalcS. It
! holds no geometry of its own, so the same code works in Cartesian and
! spherical coordinates. CMake compiles it, with sg_diff_oper_generic.f90,
! instead of FWD/modelOperator3D.f90 and sg_diff_oper.f90 (spherical MF, or
! Cartesian MF with -DMF_GENERIC=ON).
!
! In grid elements (T topological curl, G topological gradient; see
! sg_diff_oper_generic.f90 for the element names), the operators are:
!   Maxwell   C E + ISIGN i omega mu_0 sigma E,  C E = Curl(Curl(E))
!             = S_E^{-1} T^T (l_F/S_F) T (l_E E)      (interior edges)
!   MultA_N   V_E (C E + ISIGN i omega mu_0 sigma E)  (symmetric)
!   DivC      Div(sigma' E)
!   DivCgrad  V_N Div(sigma' Grad phi) = - G^T (sigma' S_E/l_E) G phi (symmetric)
!   AdjtBC    the transpose of the interior-to-boundary block of Maxwell
! with sigma' the edge conductivity with SIGMA_AIR in the air, as in the
! Cartesian module. The D-ILU preconditioners (M1solve, M2solve,
! DivCgradILU) are sequential sweeps, with the structure of the Cartesian
! module; their coefficients are computed in the loops from the elements.
!
! Memory: the module stores sigma_E, sigma_C, the edge volumes V_E, the node
! volumes V_N, the dual-edge lengths l_F, the D-ILU diagonals Dilu and d, and
! one complex work vector. It shares the edge lengths l_E and face areas S_F
! with EMfieldInterp (GridCalc). It does not store iωμσ (Adiag) or the
! divergence correction coefficients (db1, db2, c): they are computed from
! sigma_E and the elements where they are needed. The work vector serves as a
! face vector in Maxwell and AdjtBC, and as an edge vector in DivC and
! DivCgrad: these are never active at the same time.

module modelOperator3D

  use math_constants
  use utilities
  use gridcalc             ! the grid elements
  use sg_diff_oper         ! the generic Curl, Div, Grad (sg_diff_oper_generic.f90)
  use sg_vector
  use sg_boundary
  use ModelSpace
  use boundary_ws          ! sets the boundary conditions
  use nestedEM

  implicit none

  save

  !!!!!!!>>>>>>>>> conductivities in cells and edges (private)
  type(rvector), private    :: sigma_E ! edges (zero in the air)
  type(rscalar), private    :: sigma_C ! cells - needed for boundary conditions

  type(grid_t), private, target   :: mGrid   ! THE model grid
  real(kind=prec), private        :: omega   ! THE (active) frequency

  ! inverse diagonals of the D-ILU preconditioners: for the Maxwell operator
  ! (edges) and for the divergence correction operator (nodes)
  type (cvector), private         :: Dilu
  type (rscalar), private         :: d

  ! the work vector: one buffer, seen as a face vector (wF) or as an edge
  ! vector (wE); never deallocate wF or wE themselves
  complex (kind=prec), allocatable, target, private :: wbuf(:)
  type (cvector), private         :: wF, wE

  ! *****************************************************************************
  public                                :: UpdateFreq, UpdateCond
  public                                :: UpdateFreqCond
  public                                :: ModelDataInit, ModelDataCleanUp
  public                                :: ComputeBC
  public                                :: CurlcurleSetUp, CurlcurleCleanUp
  public                                :: AdiagInit, AdiagSetUp, deall_Adiag, Maxwell
  public                                :: MultA_N, AdjtBC
  public                                :: DiluInit, DiluSetUp, DeallocateDilu
  public                                :: M1Solve, M2Solve
  public                                :: DivCorrInit, DivCorrSetUp, Deallocate_DivCorr
  public                                :: DivCgradILU, DivCgrad, DivC

Contains

!**********************************************************************
  subroutine ModelDataInit(inGrid)
  ! Copies the grid to mGrid and computes the grid elements in GridCalc
  ! that the operators use: V_E, V_N, l_F, and l_E, S_F (shared with
  ! EMfieldInterp, which computes them if they are not there yet).

    implicit none
    type (grid_t), intent(in)       :: inGrid

    call copy_grid(mGrid,inGrid)

    Call create(mGrid, V_E, EDGE)
    Call EdgeVolume(mGrid, V_E)
    Call NodeVolume(mGrid, V_N)
    Call EdgeLength(mGrid, l_E)
    Call FaceArea(mGrid, S_F)
    Call FaceLength(mGrid, l_F)

    Call create_rvector(mGrid, sigma_E, EDGE)

    omega = 0.0

  end subroutine ModelDataInit

  subroutine ModelDataCleanUp

    call deall_grid(mGrid)

    ! the grid elements of this module (l_E and S_F stay, for EMfieldInterp)
    call deall_rvector(V_E)
    call deall_rscalar(V_N)
    call deall_rvector(l_F)

    call deall_rvector(sigma_E)
    call deall_rscalar(sigma_C)

  end subroutine ModelDataCleanUp

  ! **************************************************************************
  ! * UpdateFreq updates the frequency that is currently being used
  subroutine UpdateFreq(inOmega, nproc)

    implicit none
    real (kind=prec), intent (in)             :: inOmega
    integer, optional :: nproc

    omega = inOmega
    Call DiluSetUp()

  end subroutine UpdateFreq

  ! ***************************************************************************
  ! * UpdateCond updates the conductivity values on the edges
  subroutine UpdateCond(CondParam)

    implicit none
    type(modelParam_t), intent(in)      :: CondParam

    Call ModelParamToEdge(CondParam, sigma_E)
    Call ZeroAirCond()
    Call DivCorrSetUp()

    ! TEMPORARY; REQUIRED FOR BOUNDARY CONDITIONS
    call ModelParamToCell(CondParam, sigma_C)

  end subroutine UpdateCond

  ! ***************************************************************************
  ! * UpdateFreqCond updates the frequency and the conductivity on the edges
  subroutine UpdateFreqCond(inOmega, CondParam)

    implicit none
    real(kind=prec)                         :: inOmega
    type(modelParam_t), intent(in)          :: CondParam

    omega = inOmega

    Call ModelParamToEdge(CondParam, sigma_E)
    Call ZeroAirCond()
    Call DiluSetUp()
    Call DivCorrSetUp()

    call ModelParamToCell(CondParam,sigma_C)

  end subroutine UpdateFreqCond

  ! ***************************************************************************
  ! * ZeroAirCond sets the edge conductivity in the air to zero, on the edges
  ! * the Cartesian module resets in DivCorrSetUp (ix <= nx, iy <= ny,
  ! * iz <= nzAir): the Maxwell operator has no conduction in the air.
  subroutine ZeroAirCond()

    integer :: nzA

    nzA = mGrid%nzAir
    sigma_E%x(1:mGrid%nx, 1:mGrid%ny, 1:nzA) = R_ZERO
    sigma_E%y(1:mGrid%nx, 1:mGrid%ny, 1:nzA) = R_ZERO
    sigma_E%z(1:mGrid%nx, 1:mGrid%ny, 1:nzA) = R_ZERO

  end subroutine ZeroAirCond

!**********************************************************************
! Sets boundary conditions. Currently a wrapper for BC_x0_WS.
  Subroutine ComputeBC(iTx,imode,E0,BC)

    integer, intent(in)     :: imode
    integer, intent(in)     :: iTx
    type(cvector), intent(inout)    :: E0
    type(cboundary), intent(inout)  :: BC
    real(kind=prec) :: period

    period = (2*PI)/omega ! period in seconds
    call BC_x0_WS(imode,period,mGrid,sigma_C,E0,BC)

  end subroutine ComputeBC

! ****************************************************************************
! The curl-curl operator

  ! ***************************************************************************
  ! * CurlcurleSetUp allocates the work vector. The operator itself needs only
  ! * the grid elements of ModelDataInit.
  subroutine CurlcurleSetUp()

    implicit none
    integer :: nx, ny, nz, nEdge, nFace

    nx = mGrid%nx; ny = mGrid%ny; nz = mGrid%nz
    nEdge = nx*(ny+1)*(nz+1) + (nx+1)*ny*(nz+1) + (nx+1)*(ny+1)*nz
    nFace = (nx+1)*ny*nz + nx*(ny+1)*nz + nx*ny*(nz+1)

    if (allocated(wbuf)) deallocate(wbuf)
    allocate(wbuf(max(nEdge, nFace)))
    wbuf = C_ZERO
    call WorkView(FACE, wF)
    call WorkView(EDGE, wE)

  end subroutine CurlcurleSetUp

  subroutine CurlcurleCleanUp()

    implicit none

    nullify(wF%x, wF%y, wF%z, wE%x, wE%y, wE%z)
    wF%allocated = .false.
    wE%allocated = .false.
    if (allocated(wbuf)) deallocate(wbuf)

  end subroutine CurlcurleCleanUp

  ! ***************************************************************************
  ! * WorkView makes V a face or edge vector whose components point into wbuf
  subroutine WorkView(gridType, V)

    character (len=80), intent(in)          :: gridType
    type (cvector), intent(inout)           :: V
    integer :: nx, ny, nz, n1, n2, n3

    nx = mGrid%nx; ny = mGrid%ny; nz = mGrid%nz
    V%grid => mGrid
    V%nx = nx; V%ny = ny; V%nz = nz
    V%gridType = gridType
    V%place_holder = .false.
    V%temporary = .false.
    if (gridType == EDGE) then
       n1 = nx*(ny+1)*(nz+1); n2 = (nx+1)*ny*(nz+1); n3 = (nx+1)*(ny+1)*nz
       V%x(1:nx, 1:ny+1, 1:nz+1) => wbuf(1:n1)
       V%y(1:nx+1, 1:ny, 1:nz+1) => wbuf(n1+1:n1+n2)
       V%z(1:nx+1, 1:ny+1, 1:nz) => wbuf(n1+n2+1:n1+n2+n3)
    else
       n1 = (nx+1)*ny*nz; n2 = nx*(ny+1)*nz; n3 = nx*ny*(nz+1)
       V%x(1:nx+1, 1:ny, 1:nz) => wbuf(1:n1)
       V%y(1:nx, 1:ny+1, 1:nz) => wbuf(n1+1:n1+n2)
       V%z(1:nx, 1:ny, 1:nz+1) => wbuf(n1+n2+1:n1+n2+n3)
    endif
    V%allocated = .true.

  end subroutine WorkView

  ! ***************************************************************************
  ! * There is no Adiag (iωμσ is applied from sigma_E in Maxwell): these are
  ! * kept for the interface of EMsolve3D.
  subroutine AdiagInit()
  end subroutine AdiagInit

  subroutine AdiagSetUp()
  end subroutine AdiagSetUp

  subroutine deall_Adiag()
  end subroutine deall_Adiag

  ! ***************************************************************************
  ! * Maxwell computes C E +/- i*omega*mu*conductivity*E in unsymmetrical
  ! * form, on the interior edges; the boundary edges of outE are not changed.
  ! * It uses the contribution from the boundary edges of inE.
  subroutine Maxwell(inE, adjt, outE)

    implicit none
    type (cvector), intent(in)               :: inE
    logical, intent (in)                     :: adjt
    type (cvector), target, intent(inout)    :: outE
    complex (kind=prec)                      :: c
    integer                                  :: ix, iy, iz, nx, ny, nz

    if (.not.inE%allocated) then
      call errStop('inE in Maxwell not allocated yet')
    end if
    if (.not.outE%allocated) then
      call errStop('outE in Maxwell not allocated yet')
    end if

    if (adjt) then
       c = -ISIGN*cmplx(0.0, 1.0, kind=prec)*omega*MU_0
    else
       c = ISIGN*cmplx(0.0, 1.0, kind=prec)*omega*MU_0
    end if
    nx = inE%nx; ny = inE%ny; nz = inE%nz

    call Curl(inE, wF)
    call Curl(wF, outE)

    do iz = 2, nz
       do iy = 2, ny
          outE%x(:,iy,iz) = outE%x(:,iy,iz) + c*sigma_E%x(:,iy,iz)*inE%x(:,iy,iz)
       enddo
    enddo
    do iz = 2, nz
       do iy = 1, ny
          outE%y(2:nx,iy,iz) = outE%y(2:nx,iy,iz) + c*sigma_E%y(2:nx,iy,iz)*inE%y(2:nx,iy,iz)
       enddo
    enddo
    do iz = 1, nz
       do iy = 2, ny
          outE%z(2:nx,iy,iz) = outE%z(2:nx,iy,iz) + c*sigma_E%z(2:nx,iy,iz)*inE%z(2:nx,iy,iz)
       enddo
    enddo

  end subroutine Maxwell

  ! ***************************************************************************
  ! * MultA_N: the Maxwell operator in the symmetric form, multiplied by the
  ! * edge volumes.
  subroutine MultA_N(inE, adjt, outE)

    implicit none
    type (cvector), intent (in)              :: inE
    logical, intent (in)                     :: adjt
    type (cvector), intent (inout)           :: outE

    Call Maxwell(inE, adjt, outE)
    Call diagMult(outE, V_E, outE)

  end subroutine MultA_N

  ! ***************************************************************************
  ! * AdjtBC uses the (adjoint) interior solution to compute the boundary
  ! * values of the adjoint (or transpose) solution: adjt(A_IB) E_I, with A
  ! * the unweighted Maxwell operator (as in the Cartesian module). Since
  ! * A = S_E^{-1} T^T (l_F/S_F) T l_E on the interior rows, its transpose
  ! * restricted to a boundary edge b is
  ! *    l_E(b) [T^T (l_F H)]_b,   H = Curl(E_I / V_E),  E_I zero on the boundary.
  ! * On a boundary edge, only one face of T^T is inside the domain and not
  ! * on the boundary (H on the boundary faces is zero), so each value is one
  ! * term. This routine can be used for both the complex conjugate transpose
  ! * and the transpose cases (the off-diagonal part of the operator is real).
  subroutine AdjtBC(eIn, BC)

    implicit none
    type (cvector), intent(in)              :: eIn
    type (cboundary), intent(inout)         :: BC
    type (cvector)                          :: y
    integer                                 :: nx, ny, nz

    nx = eIn%nx; ny = eIn%ny; nz = eIn%nz

    ! y = E_I / V_E on the interior edges, zero on the boundary edges
    ! (a temporary vector: AdjtBC runs once per adjoint solve)
    Call create_cvector(mGrid, y, EDGE)
    y%x(:,2:ny,2:nz) = eIn%x(:,2:ny,2:nz)/V_E%x(:,2:ny,2:nz)
    y%y(2:nx,:,2:nz) = eIn%y(2:nx,:,2:nz)/V_E%y(2:nx,:,2:nz)
    y%z(2:nx,2:ny,:) = eIn%z(2:nx,2:ny,:)/V_E%z(2:nx,2:ny,:)
    call Curl(y, wF)
    call deall_cvector(y)

    BC%xYmin = C_ZERO; BC%xYmax = C_ZERO
    BC%zYmin = C_ZERO; BC%zYmax = C_ZERO
    BC%yXmin = C_ZERO; BC%yXmax = C_ZERO
    BC%zXmin = C_ZERO; BC%zXmax = C_ZERO
    BC%xZmin = C_ZERO; BC%xZmax = C_ZERO
    BC%yZmin = C_ZERO; BC%yZmax = C_ZERO

    ! Ex in the x/z planes (iy = 1, ny+1): through the z-faces
    BC%xYmin(:,2:nz) =  l_E%x(:,1,2:nz)*l_F%z(:,1,2:nz)*wF%z(:,1,2:nz)
    BC%xYmax(:,2:nz) = -l_E%x(:,ny+1,2:nz)*l_F%z(:,ny,2:nz)*wF%z(:,ny,2:nz)
    ! Ez in the x/z planes (iy = 1, ny+1): through the x-faces
    BC%zYmin(2:nx,:) = -l_E%z(2:nx,1,:)*l_F%x(2:nx,1,:)*wF%x(2:nx,1,:)
    BC%zYmax(2:nx,:) =  l_E%z(2:nx,ny+1,:)*l_F%x(2:nx,ny,:)*wF%x(2:nx,ny,:)
    ! Ey in the y/z planes (ix = 1, nx+1): through the z-faces
    BC%yXmin(:,2:nz) = -l_E%y(1,:,2:nz)*l_F%z(1,:,2:nz)*wF%z(1,:,2:nz)
    BC%yXmax(:,2:nz) =  l_E%y(nx+1,:,2:nz)*l_F%z(nx,:,2:nz)*wF%z(nx,:,2:nz)
    ! Ez in the y/z planes (ix = 1, nx+1): through the y-faces
    BC%zXmin(2:ny,:) =  l_E%z(1,2:ny,:)*l_F%y(1,2:ny,:)*wF%y(1,2:ny,:)
    BC%zXmax(2:ny,:) = -l_E%z(nx+1,2:ny,:)*l_F%y(nx,2:ny,:)*wF%y(nx,2:ny,:)
    ! Ex in the x/y planes (iz = 1, nz+1): through the y-faces
    BC%xZmin(:,2:ny) = -l_E%x(:,2:ny,1)*l_F%y(:,2:ny,1)*wF%y(:,2:ny,1)
    BC%xZmax(:,2:ny) =  l_E%x(:,2:ny,nz+1)*l_F%y(:,2:ny,nz)*wF%y(:,2:ny,nz)
    ! Ey in the x/y planes (iz = 1, nz+1): through the x-faces
    BC%yZmin(2:nx,:) =  l_E%y(2:nx,:,1)*l_F%x(2:nx,:,1)*wF%x(2:nx,:,1)
    BC%yZmax(2:nx,:) = -l_E%y(2:nx,:,nz+1)*l_F%x(2:nx,:,nz)*wF%x(2:nx,:,nz)

  end subroutine AdjtBC

! ****************************************************************************
! The D-ILU preconditioner of the Maxwell operator. The same-component
! couplings of the unweighted operator: for a row edge r and its neighbour n
! across the face f between them,
!    a(r,n) = - (l_E(r)/V_E(r)) (l_F(f)/S_F(f)) l_E(n),
! zero unless r is an interior edge (as the Cartesian coefficient arrays).
! ax_ym(ix,iy,iz) is the coupling of Ex(ix,iy,iz) to Ex(ix,iy-1,iz)
! (Cartesian xXY(iy,1)), ax_yp to Ex(ix,iy+1,iz) (xXY(iy,2)), and so on.

  pure logical function inX(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    inX = (iy >= 2) .and. (iy <= mGrid%ny) .and. (iz >= 2) .and. (iz <= mGrid%nz)
  end function inX
  pure logical function inY(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    inY = (ix >= 2) .and. (ix <= mGrid%nx) .and. (iz >= 2) .and. (iz <= mGrid%nz)
  end function inY
  pure logical function inZ(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    inZ = (ix >= 2) .and. (ix <= mGrid%nx) .and. (iy >= 2) .and. (iy <= mGrid%ny)
  end function inZ

  ! Ex rows: across the z-faces (y neighbours) and the y-faces (z neighbours)
  pure real(kind=prec) function ax_ym(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ax_ym = R_ZERO
    if (inX(ix,iy,iz)) ax_ym = -l_E%x(ix,iy,iz)/V_E%x(ix,iy,iz) &
         * l_F%z(ix,iy-1,iz)/S_F%z(ix,iy-1,iz) * l_E%x(ix,iy-1,iz)
  end function ax_ym
  pure real(kind=prec) function ax_yp(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ax_yp = R_ZERO
    if (inX(ix,iy,iz)) ax_yp = -l_E%x(ix,iy,iz)/V_E%x(ix,iy,iz) &
         * l_F%z(ix,iy,iz)/S_F%z(ix,iy,iz) * l_E%x(ix,iy+1,iz)
  end function ax_yp
  pure real(kind=prec) function ax_zm(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ax_zm = R_ZERO
    if (inX(ix,iy,iz)) ax_zm = -l_E%x(ix,iy,iz)/V_E%x(ix,iy,iz) &
         * l_F%y(ix,iy,iz-1)/S_F%y(ix,iy,iz-1) * l_E%x(ix,iy,iz-1)
  end function ax_zm
  pure real(kind=prec) function ax_zp(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ax_zp = R_ZERO
    if (inX(ix,iy,iz)) ax_zp = -l_E%x(ix,iy,iz)/V_E%x(ix,iy,iz) &
         * l_F%y(ix,iy,iz)/S_F%y(ix,iy,iz) * l_E%x(ix,iy,iz+1)
  end function ax_zp

  ! Ey rows: across the x-faces (z neighbours) and the z-faces (x neighbours)
  pure real(kind=prec) function ay_zm(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ay_zm = R_ZERO
    if (inY(ix,iy,iz)) ay_zm = -l_E%y(ix,iy,iz)/V_E%y(ix,iy,iz) &
         * l_F%x(ix,iy,iz-1)/S_F%x(ix,iy,iz-1) * l_E%y(ix,iy,iz-1)
  end function ay_zm
  pure real(kind=prec) function ay_zp(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ay_zp = R_ZERO
    if (inY(ix,iy,iz)) ay_zp = -l_E%y(ix,iy,iz)/V_E%y(ix,iy,iz) &
         * l_F%x(ix,iy,iz)/S_F%x(ix,iy,iz) * l_E%y(ix,iy,iz+1)
  end function ay_zp
  pure real(kind=prec) function ay_xm(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ay_xm = R_ZERO
    if (inY(ix,iy,iz)) ay_xm = -l_E%y(ix,iy,iz)/V_E%y(ix,iy,iz) &
         * l_F%z(ix-1,iy,iz)/S_F%z(ix-1,iy,iz) * l_E%y(ix-1,iy,iz)
  end function ay_xm
  pure real(kind=prec) function ay_xp(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ay_xp = R_ZERO
    if (inY(ix,iy,iz)) ay_xp = -l_E%y(ix,iy,iz)/V_E%y(ix,iy,iz) &
         * l_F%z(ix,iy,iz)/S_F%z(ix,iy,iz) * l_E%y(ix+1,iy,iz)
  end function ay_xp

  ! Ez rows: across the y-faces (x neighbours) and the x-faces (y neighbours)
  pure real(kind=prec) function az_xm(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    az_xm = R_ZERO
    if (inZ(ix,iy,iz)) az_xm = -l_E%z(ix,iy,iz)/V_E%z(ix,iy,iz) &
         * l_F%y(ix-1,iy,iz)/S_F%y(ix-1,iy,iz) * l_E%z(ix-1,iy,iz)
  end function az_xm
  pure real(kind=prec) function az_xp(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    az_xp = R_ZERO
    if (inZ(ix,iy,iz)) az_xp = -l_E%z(ix,iy,iz)/V_E%z(ix,iy,iz) &
         * l_F%y(ix,iy,iz)/S_F%y(ix,iy,iz) * l_E%z(ix+1,iy,iz)
  end function az_xp
  pure real(kind=prec) function az_ym(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    az_ym = R_ZERO
    if (inZ(ix,iy,iz)) az_ym = -l_E%z(ix,iy,iz)/V_E%z(ix,iy,iz) &
         * l_F%x(ix,iy-1,iz)/S_F%x(ix,iy-1,iz) * l_E%z(ix,iy-1,iz)
  end function az_ym
  pure real(kind=prec) function az_yp(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    az_yp = R_ZERO
    if (inZ(ix,iy,iz)) az_yp = -l_E%z(ix,iy,iz)/V_E%z(ix,iy,iz) &
         * l_F%x(ix,iy,iz)/S_F%x(ix,iy,iz) * l_E%z(ix,iy+1,iz)
  end function az_yp

  ! the diagonal of the curl-curl operator on an interior edge:
  ! (l_E^2/V_E) times the sum of l_F/S_F over the four faces of the edge
  pure real(kind=prec) function ax_o(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ax_o = l_E%x(ix,iy,iz)**2/V_E%x(ix,iy,iz) * ( &
         l_F%z(ix,iy-1,iz)/S_F%z(ix,iy-1,iz) + l_F%z(ix,iy,iz)/S_F%z(ix,iy,iz) + &
         l_F%y(ix,iy,iz-1)/S_F%y(ix,iy,iz-1) + l_F%y(ix,iy,iz)/S_F%y(ix,iy,iz) )
  end function ax_o
  pure real(kind=prec) function ay_o(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    ay_o = l_E%y(ix,iy,iz)**2/V_E%y(ix,iy,iz) * ( &
         l_F%x(ix,iy,iz-1)/S_F%x(ix,iy,iz-1) + l_F%x(ix,iy,iz)/S_F%x(ix,iy,iz) + &
         l_F%z(ix-1,iy,iz)/S_F%z(ix-1,iy,iz) + l_F%z(ix,iy,iz)/S_F%z(ix,iy,iz) )
  end function ay_o
  pure real(kind=prec) function az_o(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    az_o = l_E%z(ix,iy,iz)**2/V_E%z(ix,iy,iz) * ( &
         l_F%y(ix-1,iy,iz)/S_F%y(ix-1,iy,iz) + l_F%y(ix,iy,iz)/S_F%y(ix,iy,iz) + &
         l_F%x(ix,iy-1,iz)/S_F%x(ix,iy-1,iz) + l_F%x(ix,iy,iz)/S_F%x(ix,iy,iz) )
  end function az_o

  !****************************************************************************
  subroutine DiluInit()

    implicit none

    Call create(mGrid, Dilu, EDGE)

  end subroutine DiluInit

  !****************************************************************************
  ! sets up the inverse diagonal of the D-ILU preconditioner
  subroutine DiluSetUp()

    implicit none
    integer                                 :: ix, iy, iz
    complex (kind=prec)                     :: c

    if (.not.Dilu%allocated) then
       call errStop('Dilu not allocated yet')
    end if

    c = ISIGN*cmplx(0.0, 1.0, kind=prec)*omega*MU_0

    ! only the interior edge values are really used
    Dilu%x(:,1,:) = C_ONE
    Dilu%x(:,:,1) = C_ONE
    Dilu%y(1,:,:) = C_ONE
    Dilu%y(:,:,1) = C_ONE
    Dilu%z(1,:,:) = C_ONE
    Dilu%z(:,1,:) = C_ONE

    do ix = 1, mGrid%nx
       do iy = 2, mGrid%ny
          do iz = 2, mGrid%nz
             Dilu%x(ix, iy, iz) = ax_o(ix,iy,iz) + c*sigma_E%x(ix, iy, iz) &
                  - ax_ym(ix,iy,iz)*ax_yp(ix,iy-1,iz)*Dilu%x(ix,iy-1,iz) &
                  - ax_zm(ix,iy,iz)*ax_zp(ix,iy,iz-1)*Dilu%x(ix,iy,iz-1)
             Dilu%x(ix, iy, iz) = C_ONE/ Dilu%x(ix, iy, iz)
          enddo
       enddo
    enddo

    do iy = 1, mGrid%ny
       do iz = 2, mGrid%nz
          do ix = 2, mGrid%nx
             Dilu%y(ix, iy, iz) = ay_o(ix,iy,iz) + c*sigma_E%y(ix, iy, iz) &
                  - ay_zm(ix,iy,iz)*ay_zp(ix,iy,iz-1)*Dilu%y(ix,iy,iz-1) &
                  - ay_xm(ix,iy,iz)*ay_xp(ix-1,iy,iz)*Dilu%y(ix-1,iy,iz)
             Dilu%y(ix, iy, iz) = C_ONE/ Dilu%y(ix, iy, iz)
          enddo
       enddo
    enddo

    do iz = 1, mGrid%nz
       do ix = 2, mGrid%nx
          do iy = 2, mGrid%ny
             Dilu%z(ix, iy, iz) = az_o(ix,iy,iz) + c*sigma_E%z(ix, iy, iz) &
                  - az_xm(ix,iy,iz)*az_xp(ix-1,iy,iz)*Dilu%z(ix-1,iy,iz) &
                  - az_ym(ix,iy,iz)*az_yp(ix,iy-1,iz)*Dilu%z(ix,iy-1,iz)
             Dilu%z(ix, iy, iz) = C_ONE/ Dilu%z(ix, iy, iz)
          enddo
       enddo
    enddo

  end subroutine DiluSetUp

  subroutine DeallocateDilu()
    call deall_cvector(Dilu)
  end subroutine DeallocateDilu

  !****************************************************************************
  ! solves the lower triangular system (or its adjoint) of the D-ILU
  ! preconditioner; the loops are those of the Cartesian module
  subroutine M1solve(inE, adjt, outE)

    implicit none
    type (cvector), intent(in)          :: inE
    logical, intent(in)                 :: adjt
    type (cvector), intent(inout)       :: outE
    integer                             :: ix, iy, iz

    if (.not.inE%allocated) then
      call errStop('inE in M1solve not allocated yet')
    end if
    if (.not.outE%allocated) then
      call errStop('outE in M1solve not allocated yet')
    end if

    if (.not.adjt) then

       Call diagDiv(inE, V_E, outE)

       do ix = 1, inE%nx
          do iz = 2, inE%nz
             do iy = 2, inE%ny
                outE%x(ix, iy, iz) = (outE%x(ix, iy, iz) - &
                     outE%x(ix, iy-1, iz)*ax_ym(ix,iy,iz) - &
                     outE%x(ix, iy, iz-1)*ax_zm(ix,iy,iz))* &
                     Dilu%x(ix, iy, iz)
             enddo
          enddo
       enddo

       do iy = 1, inE%ny
          do iz = 2, inE%nz
             do ix = 2, inE%nx
                outE%y(ix, iy, iz) = (outE%y(ix, iy, iz) - &
                     outE%y(ix, iy, iz-1)*ay_zm(ix,iy,iz) - &
                     outE%y(ix-1, iy, iz)*ay_xm(ix,iy,iz))* &
                     Dilu%y(ix, iy, iz)
             enddo
          enddo
       enddo

       do iz = 1, inE%nz
          do iy = 2, inE%ny
             do ix = 2, inE%nx
                outE%z(ix, iy, iz) = (outE%z(ix, iy, iz) - &
                     outE%z(ix-1, iy, iz)*az_xm(ix,iy,iz) - &
                     outE%z(ix, iy-1, iz)*az_ym(ix,iy,iz))* &
                     Dilu%z(ix, iy, iz)
             enddo
          enddo
       enddo

    else

       do ix = 1, inE%nx
          do iy = inE%ny, 2, -1
             do iz = inE%nz, 2, -1
                outE%x(ix, iy, iz) = (inE%x(ix, iy, iz) - &
                     outE%x(ix, iy+1, iz)*ax_ym(ix,iy+1,iz) - &
                     outE%x(ix, iy, iz+1)*ax_zm(ix,iy,iz+1))* &
                     conjg(Dilu%x(ix, iy, iz))
             enddo
          enddo
       enddo

       do iy = 1, inE%ny
          do ix = inE%nx, 2, -1
             do iz = inE%nz, 2, -1
                outE%y(ix, iy, iz) = (inE%y(ix, iy, iz) - &
                     outE%y(ix, iy, iz+1)*ay_zm(ix,iy,iz+1) - &
                     outE%y(ix+1, iy, iz)*ay_xm(ix+1,iy,iz))* &
                     conjg(Dilu%y(ix, iy, iz))
             enddo
          enddo
       enddo

       do iz = 1, inE%nz
          do ix = inE%nx, 2, -1
             do iy = inE%ny, 2, -1
                outE%z(ix, iy, iz) = (inE%z(ix, iy, iz) - &
                     outE%z(ix+1, iy, iz)*az_xm(ix+1,iy,iz) - &
                     outE%z(ix, iy+1, iz)*az_ym(ix,iy+1,iz))* &
                     conjg(Dilu%z(ix, iy, iz))
             enddo
          enddo
       enddo

       Call diagDiv(outE, V_E, outE)

    end if

  end subroutine M1solve

  !****************************************************************************
  ! solves the upper triangular system (or its adjoint) of the D-ILU
  ! preconditioner; the loops are those of the Cartesian module
  subroutine M2solve(inE, adjt, outE)

    implicit none
    type (cvector), intent(in)      :: inE
    logical, intent(in)             :: adjt
    type (cvector), intent(inout)   :: outE
    integer                         :: ix, iy, iz

    if (.not.inE%allocated) then
      call errStop('inE in M2solve not allocated yet')
    end if
    if (.not.outE%allocated) then
      call errStop('outE in M2solve not allocated yet')
    end if

    if (.not.adjt) then

       do ix = 1, inE%nx
          do iz = inE%nz, 2, -1
             do iy = inE%ny, 2, -1
                outE%x(ix, iy, iz) = inE%x(ix, iy, iz) - &
                     ( outE%x(ix, iy+1, iz)*ax_yp(ix,iy,iz) &
                     + outE%x(ix, iy, iz+1)*ax_zp(ix,iy,iz))* &
                     Dilu%x(ix, iy, iz)
             enddo
          enddo
       enddo

       do iy = 1, inE%ny
          do iz = inE%nz, 2, -1
             do ix = inE%nx, 2, -1
                outE%y(ix, iy, iz) = inE%y(ix, iy, iz) - &
                     ( outE%y(ix, iy, iz+1)*ay_zp(ix,iy,iz) &
                     + outE%y(ix+1, iy, iz)*ay_xp(ix,iy,iz))* &
                     Dilu%y(ix, iy, iz)
             enddo
          enddo
       enddo

       do iz = 1, inE%nz
          do iy = inE%ny, 2, -1
             do ix = inE%nx, 2, -1
                outE%z(ix, iy, iz) = inE%z(ix, iy, iz) - &
                     ( outE%z(ix+1, iy, iz)*az_xp(ix,iy,iz) &
                     + outE%z(ix, iy+1, iz)*az_yp(ix,iy,iz))* &
                     Dilu%z(ix, iy, iz)
             enddo
          enddo
       enddo

    else

       do ix = 1, inE%nx
          do iz = 2, inE%nz
             do iy = 2, inE%ny
                outE%x(ix, iy, iz) = inE%x(ix, iy, iz) &
                     - outE%x(ix, iy-1, iz)*ax_yp(ix,iy-1,iz) &
                     * conjg(Dilu%x(ix,iy-1,iz))   &
                     - outE%x(ix, iy, iz-1)*ax_zp(ix,iy,iz-1) &
                     * conjg(Dilu%x(ix, iy, iz-1))
             enddo
          enddo
       enddo

       do iy = 1, inE%ny
          do iz = 2, inE%nz
             do ix = 2, inE%nx
                outE%y(ix, iy, iz) = inE%y(ix, iy, iz) &
                     - outE%y(ix, iy, iz-1)*ay_zp(ix,iy,iz-1) &
                     * conjg(Dilu%y(ix,iy,iz-1)) &
                     - outE%y(ix-1, iy, iz)*ay_xp(ix-1,iy,iz) &
                     * conjg(Dilu%y(ix-1, iy, iz))
             enddo
          enddo
       enddo

       do iz = 1, inE%nz
          do iy = 2, inE%ny
             do ix = 2, inE%nx
                outE%z(ix, iy, iz) = inE%z(ix, iy, iz) &
                     - outE%z(ix-1, iy, iz)*az_xp(ix-1,iy,iz) &
                     * conjg(Dilu%z(ix-1,iy,iz)) &
                     - outE%z(ix, iy-1, iz)*az_yp(ix,iy-1,iz) &
                     * conjg(Dilu%z(ix, iy-1, iz))
             enddo
          enddo
       enddo

    end if

  end subroutine M2solve

! *****************************************************************************
! The divergence correction: (1) the divergence of the currents,
! rho = Div(sigma' E); (2) the operator V_N Div(sigma' Grad phi); (3) its D-ILU
! preconditioner. The potential phi is zero on the boundary nodes (PCG keeps
! the boundary nodes of its vectors at zero), so the tangential components of
! the correction field are zero on the boundary.

  ! sigma' on the edges: SIGMA_AIR in the air (the edges the Cartesian module
  ! sets to SIGMA_AIR in DivCorrSetUp), sigma_E elsewhere
  subroutine SigmaPrimeMult(E)

    type (cvector), intent(inout)       :: E
    integer :: nzA

    nzA = mGrid%nzAir
    E%x(:,:,nzA+1:) = E%x(:,:,nzA+1:)*sigma_E%x(:,:,nzA+1:)
    E%y(:,:,nzA+1:) = E%y(:,:,nzA+1:)*sigma_E%y(:,:,nzA+1:)
    E%z(:,:,nzA+1:) = E%z(:,:,nzA+1:)*sigma_E%z(:,:,nzA+1:)
    E%x(:,:,1:nzA) = E%x(:,:,1:nzA)*SIGMA_AIR
    E%y(:,:,1:nzA) = E%y(:,:,1:nzA)*SIGMA_AIR
    E%z(:,:,1:nzA) = E%z(:,:,1:nzA)*SIGMA_AIR

  end subroutine SigmaPrimeMult

  ! W = sigma' S_E / l_E = sigma' V_E / l_E^2 on an edge: the coupling of
  ! the divergence correction operator between the two nodes of the edge
  pure real(kind=prec) function Wx(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    if (iz <= mGrid%nzAir) then
       Wx = SIGMA_AIR*V_E%x(ix,iy,iz)/l_E%x(ix,iy,iz)**2
    else
       Wx = sigma_E%x(ix,iy,iz)*V_E%x(ix,iy,iz)/l_E%x(ix,iy,iz)**2
    endif
  end function Wx
  pure real(kind=prec) function Wy(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    if (iz <= mGrid%nzAir) then
       Wy = SIGMA_AIR*V_E%y(ix,iy,iz)/l_E%y(ix,iy,iz)**2
    else
       Wy = sigma_E%y(ix,iy,iz)*V_E%y(ix,iy,iz)/l_E%y(ix,iy,iz)**2
    endif
  end function Wy
  pure real(kind=prec) function Wz(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    if (iz <= mGrid%nzAir) then
       Wz = SIGMA_AIR*V_E%z(ix,iy,iz)/l_E%z(ix,iy,iz)**2
    else
       Wz = sigma_E%z(ix,iy,iz)*V_E%z(ix,iy,iz)/l_E%z(ix,iy,iz)**2
    endif
  end function Wz

  ! the stencil of the operator at an interior node (ix,iy,iz): the
  ! couplings to the node below (b*m, Cartesian db1) and above (b*p, db2) in
  ! each direction, zero for a boundary neighbour (phi = 0 there)
  pure real(kind=prec) function bxm(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    bxm = R_ZERO
    if (ix > 2) bxm = Wx(ix-1,iy,iz)
  end function bxm
  pure real(kind=prec) function bxp(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    bxp = R_ZERO
    if (ix < mGrid%nx) bxp = Wx(ix,iy,iz)
  end function bxp
  pure real(kind=prec) function bym(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    bym = R_ZERO
    if (iy > 2) bym = Wy(ix,iy-1,iz)
  end function bym
  pure real(kind=prec) function byp(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    byp = R_ZERO
    if (iy < mGrid%ny) byp = Wy(ix,iy,iz)
  end function byp
  pure real(kind=prec) function bzm(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    bzm = R_ZERO
    if (iz > 2) bzm = Wz(ix,iy,iz-1)
  end function bzm
  pure real(kind=prec) function bzp(ix,iy,iz)
    integer, intent(in) :: ix, iy, iz
    bzp = R_ZERO
    if (iz < mGrid%nz) bzp = Wz(ix,iy,iz)
  end function bzp

  !**********************************************************************
  subroutine DivCorrInit()

    implicit none

    ! d contains the inverse of the diagonal elements of the D-ILU of DivCgrad
    Call create_rscalar(mGrid, d, CORNER)
    d%v(1,:,:) = 1.0
    d%v(:,1,:) = 1.0
    d%v(:,:,1) = 1.0

  end subroutine DivCorrInit

  !**********************************************************************
  ! DivCorrSetUp must be called once for each conductivity distribution:
  ! the inverse diagonal of the D-ILU of DivCgrad
  subroutine DivCorrSetUp()

    implicit none
    integer                               :: ix, iy, iz
    real (kind=prec)                      :: c

    if (.not.sigma_E%allocated) then
        call errStop('sigma_E not allocated yet: DivCorrSetUp')
    end if
    if (.not.d%allocated) then
      call errStop('d not allocated yet: DivCorrSetUp')
    end if

    d%v(1,:,:) = 1.0
    d%v(:,1,:) = 1.0
    d%v(:,:,1) = 1.0
    do iz = 2, mGrid%nz
       do iy = 2, mGrid%ny
          do ix = 2, mGrid%nx
             ! the diagonal: minus the sum over the six edges of the node,
             ! the boundary ones included
             c = - (Wx(ix-1,iy,iz) + Wx(ix,iy,iz) + Wy(ix,iy-1,iz) + Wy(ix,iy,iz) &
                  + Wz(ix,iy,iz-1) + Wz(ix,iy,iz))
             d%v(ix, iy, iz) = c - &
                  bxm(ix,iy,iz)*bxp(ix-1,iy,iz)*d%v(ix-1,iy,iz) - &
                  bym(ix,iy,iz)*byp(ix,iy-1,iz)*d%v(ix,iy-1,iz) - &
                  bzm(ix,iy,iz)*bzp(ix,iy,iz-1)*d%v(ix,iy,iz-1)
             d%v(ix, iy, iz) = 1.0/ d%v(ix, iy, iz)
          enddo
       enddo
    enddo

  end subroutine DivCorrSetUp

  subroutine Deallocate_DivCorr()

    Call deall_rscalar(d)

  end subroutine Deallocate_DivCorr

  !**********************************************************************
  ! applies the D-ILU preconditioner of DivCgrad: lower, then upper
  ! triangular solve (the loops of the Cartesian module)
  subroutine DivCgradILU(inPhi, outPhi)

    implicit none
    type (cscalar), intent(in)                :: inPhi
    type (cscalar), intent(inout)             :: outPhi
    integer                                   :: ix, iy, iz

    if (.not.inPhi%allocated) then
       call errStop('inPhi not allocated in DivCgradILU')
    end if
    if (.not.outPhi%allocated) then
       call errStop('outPhi not allocated in DivCgradILU')
    end if

    outPhi%v = 0.0
    do iz = 2, inPhi%nz
       do iy = 2, inPhi%ny
          do ix = 2, inPhi%nx
             outPhi%v(ix, iy, iz) = inPhi%v(ix, iy, iz) &
                  - outPhi%v(ix-1,iy,iz)*bxm(ix,iy,iz)*d%v(ix-1,iy,iz) &
                  - outPhi%v(ix,iy-1,iz)*bym(ix,iy,iz)*d%v(ix,iy-1,iz) &
                  - outPhi%v(ix,iy,iz-1)*bzm(ix,iy,iz)*d%v(ix,iy,iz-1)
          enddo
       enddo
    enddo

    do iz = inPhi%nz,2,-1
       do iy = inPhi%ny,2,-1
          do ix = inPhi%nx,2,-1
             outPhi%v(ix, iy, iz) = (outPhi%v(ix, iy, iz)  &
                  - outPhi%v(ix+1, iy, iz)*bxp(ix, iy, iz)  &
                  - outPhi%v(ix, iy+1, iz)*byp(ix, iy, iz)  &
                  - outPhi%v(ix, iy, iz+1)*bzp(ix, iy, iz)) &
                  *d%v(ix, iy, iz)
          enddo
       enddo
    enddo

  end subroutine DivCgradILU

  !**********************************************************************
  ! applies V_N Div(sigma' Grad phi) to a scalar on the nodes (interior
  ! nodes; the boundary nodes of outPhi are not changed). Called by PCG.
  subroutine DivCgrad(inPhi, outPhi)

    implicit none
    type (cscalar), intent(in)                :: inPhi
    type (cscalar), intent(inout)             :: outPhi

    if (.not.inPhi%allocated) then
      call errStop('inPhi not allocated in DivCgrad')
    end if
    if (.not.outPhi%allocated) then
      call errStop('outPhi not allocated in DivCgrad')
    end if

    call Grad(inPhi, wE)
    call SigmaPrimeMult(wE)
    call Div(wE, outPhi)
    outPhi%v(2:mGrid%nx, 2:mGrid%ny, 2:mGrid%nz) = &
         outPhi%v(2:mGrid%nx, 2:mGrid%ny, 2:mGrid%nz) * V_N%v(2:mGrid%nx, 2:mGrid%ny, 2:mGrid%nz)

  end subroutine DivCgrad

  !**********************************************************************
  ! the divergence of the currents, Div(sigma' E), on the interior nodes
  subroutine DivC(inE, outSc)

    implicit none
    type (cvector), intent(in)               :: inE
    type (cscalar), intent(inout)            :: outSc

    if (.not.inE%allocated) then
       call errStop('inE not allocated in DivC')
    end if
    if (.not.outSc%allocated) then
      call errStop('outSc not allocated in DivC')
    end if

    wE%x = inE%x
    wE%y = inE%y
    wE%z = inE%z
    call SigmaPrimeMult(wE)
    call Div(wE, outSc)

  end subroutine DivC

end module modelOperator3D
