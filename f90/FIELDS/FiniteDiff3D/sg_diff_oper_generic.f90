! ****************************************************************************
! Generic differential operators Div, Grad and Curl on a staggered grid, in
! any orthogonal coordinates (Cartesian or spherical): the topological
! difference operators weighted with the grid elements of GridCalc/GridCalcS.
! It defines module sg_diff_oper, like sg_diff_oper.f90 (the Cartesian version,
! with the metric built in): CMake compiles one of the two files. This one is
! for the grid-elements forward operator (FWD_CtC/modelOperator3D.f90).
!
! Notation: T is the topological curl (edges to faces, entries +-1), G the
! topological gradient (nodes to edges), D the topological divergence (faces
! to cells). The grid elements are the public arrays of GridCalc:
!   l_E edge length, S_E dual-face area around an edge, V_E = l_E S_E,
!   S_F face area, l_F dual-edge length through a face, V_F = l_F S_F,
!   V_N node (dual-cell) volume, V_C cell volume.
!
!   Curl, edges to faces:            H = S_F^{-1} T (l_E E)
!   Curl, faces to edges (interior): E = S_E^{-1} T^T (l_F H)
!   Grad, nodes to edges (interior): E = l_E^{-1} G phi
!   Grad, cells to faces (interior): F = l_F^{-1} (phi difference across the face)
!   Div,  edges to nodes (interior): phi = - V_N^{-1} G^T (S_E E)
!   Div,  faces to cells:            phi = V_C^{-1} D (S_F F)
!
! The two Curls are adjoint, and Grad and -Div are adjoint, in the volume
! weighted inner products: <Curl E, H>_{V_F} = <E, Curl H>_{V_E} for E zero
! on the boundary edges, and <Grad phi, J>_{V_E} = - <phi, Div J>_{V_N} for
! phi zero on the boundary nodes. This makes the forward operator and the
! divergence correction operator Div(sigma Grad) symmetric. Both Divs are
! conservative (net flux out of the dual cell or cell, over its volume).
!
! S_E is not stored: it is evaluated as V_E / l_E, its definition in
! EdgeVolume. The operators allocate nothing: the grid elements they use must
! be set up first (by ModelDataInit); a missing element stops the program.
! The weights are applied inside the difference loops, with no temporary
! vectors. Elements an operator does not compute (boundary edges and nodes for
! the interior operators) are left unchanged, as in sg_diff_oper.f90.

module sg_diff_oper

  use math_constants
  use utilities
  use sg_vector
  use sg_scalar
  use gridcalc
  implicit none

  ! default public, as in sg_diff_oper.f90 (its users may rely on the
  ! re-exported entities of the modules above)
  public                                :: Div, Grad
  public                                :: Curl
  private                               :: need

Contains

  ! ***************************************************************************
  ! * Div computes the divergence of a complex vector
  subroutine Div(inV, outSc)

    implicit none
    type (cvector), intent(in)                      :: inV
    type (cscalar), intent(inout)                   :: outSc
    integer                                         :: ix, iy, iz

    if (.not.inV%allocated) then
       call errStop('inV not allocated in Div')
    endif

    if (.not.outSc%allocated) then
       call errStop('outSc not allocated in Div')
    endif

    ! Check whether all the inputs/ outputs involved
    ! are even of the same size
    if ((inV%nx == outSc%nx).and.&
         (inV%ny == outSc%ny).and.&
         (inV%nz == outSc%nz)) then

       if ((inV%gridType == EDGE).and.(outSc%gridType == CORNER)) then

          call need(V_E%allocated .and. l_E%allocated .and. V_N%allocated, &
               'Div (edges to nodes) needs V_E, l_E and V_N')

          ! computation done only for internal nodes; the flux through the
          ! dual face around an edge is E S_E = E V_E / l_E
          do iz = 2, outSc%nz
             do iy = 2, outSc%ny
                do ix = 2, outSc%nx
                   outSc%v(ix, iy, iz) = ( &
                        inV%x(ix, iy, iz)*V_E%x(ix, iy, iz)/l_E%x(ix, iy, iz) - &
                        inV%x(ix-1, iy, iz)*V_E%x(ix-1, iy, iz)/l_E%x(ix-1, iy, iz) + &
                        inV%y(ix, iy, iz)*V_E%y(ix, iy, iz)/l_E%y(ix, iy, iz) - &
                        inV%y(ix, iy-1, iz)*V_E%y(ix, iy-1, iz)/l_E%y(ix, iy-1, iz) + &
                        inV%z(ix, iy, iz)*V_E%z(ix, iy, iz)/l_E%z(ix, iy, iz) - &
                        inV%z(ix, iy, iz-1)*V_E%z(ix, iy, iz-1)/l_E%z(ix, iy, iz-1) ) &
                        / V_N%v(ix, iy, iz)
                enddo   ! ix
             enddo      ! iy
          enddo         ! iz

       else if ((inV%gridType == FACE).and.(outSc%gridType == CENTER)) then

          call need(S_F%allocated .and. V_C%allocated, &
               'Div (faces to cells) needs S_F and V_C')

          do iz = 1, outSc%nz
             do iy = 1, outSc%ny
                do ix = 1, outSc%nx
                   outSc%v(ix, iy, iz) = ( &
                        inV%x(ix+1, iy, iz)*S_F%x(ix+1, iy, iz) - &
                        inV%x(ix, iy, iz)*S_F%x(ix, iy, iz) + &
                        inV%y(ix, iy+1, iz)*S_F%y(ix, iy+1, iz) - &
                        inV%y(ix, iy, iz)*S_F%y(ix, iy, iz) + &
                        inV%z(ix, iy, iz+1)*S_F%z(ix, iy, iz+1) - &
                        inV%z(ix, iy, iz)*S_F%z(ix, iy, iz) ) &
                        / V_C%v(ix, iy, iz)
                enddo   ! ix
             enddo      ! iy
          enddo         ! iz

       else
          call errStop('Div: not compatible usage for existing data types')
       end if

    else
       call errStop('Div: input and output are not the same size')
    endif

  end subroutine Div  ! Div


  ! ***************************************************************************
  ! * Grad computes the gradient of a complex scalar
  subroutine Grad(inSc, outV)

    implicit none
    type (cscalar), intent(in)            :: inSc
    type (cvector), intent(inout)         :: outV
    integer                               :: ix, iy, iz

    if (.not.inSc%allocated) then
       call errStop('inSc not allocated in Grad')
    endif

    if (.not.outV%allocated) then
       call errStop('outV not allocated in Grad')
    endif

    if ((inSc%nx == outV%nx).and.&
         (inSc%ny == outV%ny).and.&
         (inSc%nz == outV%nz)) then

       if ((outV%gridType == EDGE).and.(inSc%gridType == CORNER)) then

          call need(l_E%allocated, 'Grad (nodes to edges) needs l_E')

          ! the conversion in Grad is only done for interior edges
          do iz = 2, outV%nz
             do iy = 2, outV%ny
                do ix = 1, outV%nx
                   outV%x(ix, iy, iz) = (inSc%v(ix+1, iy, iz) - &
                        inSc%v(ix, iy, iz))/ l_E%x(ix, iy, iz)
                enddo
             enddo
          enddo

          do iz = 2, outV%nz
             do iy = 1, outV%ny
                do ix = 2, outV%nx
                   outV%y(ix, iy, iz) = (inSc%v(ix, iy+1, iz) - &
                        inSc%v(ix, iy, iz))/ l_E%y(ix, iy, iz)
                enddo
             enddo
          enddo

          do iz = 1, outV%nz
             do iy = 2, outV%ny
                do ix = 2, outV%nx
                   outV%z(ix, iy, iz) = (inSc%v(ix, iy, iz+1) - &
                        inSc%v(ix, iy, iz))/ l_E%z(ix, iy, iz)
                enddo
             enddo
          enddo

       else if ((outV%gridType == FACE).and.(inSc%gridType == CENTER)) then

          call need(l_F%allocated, 'Grad (cells to faces) needs l_F')

          ! the conversion in Grad is only done for interior faces
          do iz = 1, outV%nz
             do iy = 1, outV%ny
                do ix = 2, outV%nx
                   outV%x(ix, iy, iz) = (inSc%v(ix, iy, iz) - &
                        inSc%v(ix-1, iy, iz))/ l_F%x(ix, iy, iz)
                enddo
             enddo
          enddo

          do iz = 1, outV%nz
             do iy = 2, outV%ny
                do ix = 1, outV%nx
                   outV%y(ix, iy, iz) = (inSc%v(ix, iy, iz) - &
                        inSc%v(ix, iy-1, iz))/ l_F%y(ix, iy, iz)
                enddo
             enddo
          enddo

          do iz = 2, outV%nz
             do iy = 1, outV%ny
                do ix = 1, outV%nx
                   outV%z(ix, iy, iz) = (inSc%v(ix, iy, iz) - &
                        inSc%v(ix, iy, iz-1))/ l_F%z(ix, iy, iz)
                enddo
             enddo
          enddo

       else
          call errStop('Grad: not compatible usage for existing data types')
       end if

    else
       call errStop('Grad: input and output are not the same size')
    endif

  end subroutine Grad  ! Grad


  ! ***************************************************************************
  ! * Curl computes the curl of the vector V1 with results in V2 for complex
  ! * vectors: edges to faces (all faces), or faces to edges (interior edges)
  subroutine Curl(V1, V2)

    implicit none
    type(cvector), intent(in)               :: V1
    type(cvector), intent(inout)            :: V2
    ! local
    integer                                 :: nx,ny,nz,ix,iy,iz

    if (.not.V1%allocated) then
       call errStop('V1 not allocated in Curl')
    endif

    if (.not.V2%allocated) then
       call errStop('V2 not allocated in Curl')
    endif

    Nx = V1%nx
    Ny = V1%ny
    Nz = V1%nz

    if((V1%gridType .eq. EDGE).and.(V2%gridType .eq. FACE)) then

       !   H = S_F^{-1} T (l_E E), on all faces
       call need(l_E%allocated .and. S_F%allocated, &
            'Curl (edges to faces) needs l_E and S_F')

       !  Hx
       do iz = 1,Nz
          do iy = 1,Ny
             V2%x(:,iy,iz) =  &
                  ( l_E%z(:,iy+1,iz)*V1%z(:,iy+1,iz) - l_E%z(:,iy,iz)*V1%z(:,iy,iz) &
                  - l_E%y(:,iy,iz+1)*V1%y(:,iy,iz+1) + l_E%y(:,iy,iz)*V1%y(:,iy,iz) ) &
                  / S_F%x(:,iy,iz)
          enddo
       enddo

       !  Hy (the loops run over the first index innermost, for all components)
       do iz = 1,Nz
          do iy = 1,Ny+1
             V2%y(:,iy,iz) = &
                  ( l_E%x(:,iy,iz+1)*V1%x(:,iy,iz+1) - l_E%x(:,iy,iz)*V1%x(:,iy,iz) &
                  - l_E%z(2:Nx+1,iy,iz)*V1%z(2:Nx+1,iy,iz) + l_E%z(1:Nx,iy,iz)*V1%z(1:Nx,iy,iz) ) &
                  / S_F%y(:,iy,iz)
          enddo
       enddo

       !  Hz
       do iz = 1,Nz+1
          do iy = 1,Ny
             V2%z(:,iy,iz) = &
                  ( l_E%y(2:Nx+1,iy,iz)*V1%y(2:Nx+1,iy,iz) - l_E%y(1:Nx,iy,iz)*V1%y(1:Nx,iy,iz) &
                  - l_E%x(:,iy+1,iz)*V1%x(:,iy+1,iz) + l_E%x(:,iy,iz)*V1%x(:,iy,iz) ) &
                  / S_F%z(:,iy,iz)
          enddo
       enddo

    elseif((V2%gridType .eq. EDGE).and.(V1%gridType .eq. FACE)) then

       !   E = S_E^{-1} T^T (l_F H), S_E^{-1} = l_E / V_E
       !   NOTE: for this case boundary edges are not computed
       call need(l_F%allocated .and. l_E%allocated .and. V_E%allocated, &
            'Curl (faces to edges) needs l_F, l_E and V_E')

       !  Ex
       do iz = 2,Nz
          do iy = 2,Ny
             V2%x(:,iy,iz) =  &
                  ( l_F%z(:,iy,iz)*V1%z(:,iy,iz) - l_F%z(:,iy-1,iz)*V1%z(:,iy-1,iz) &
                  - l_F%y(:,iy,iz)*V1%y(:,iy,iz) + l_F%y(:,iy,iz-1)*V1%y(:,iy,iz-1) ) &
                  * l_E%x(:,iy,iz) / V_E%x(:,iy,iz)
          enddo
       enddo

       !  Ey
       do iz = 2,Nz
          do iy = 1,Ny
             V2%y(2:Nx,iy,iz) = &
                  ( l_F%x(2:Nx,iy,iz)*V1%x(2:Nx,iy,iz) - l_F%x(2:Nx,iy,iz-1)*V1%x(2:Nx,iy,iz-1) &
                  - l_F%z(2:Nx,iy,iz)*V1%z(2:Nx,iy,iz) + l_F%z(1:Nx-1,iy,iz)*V1%z(1:Nx-1,iy,iz) ) &
                  * l_E%y(2:Nx,iy,iz) / V_E%y(2:Nx,iy,iz)
          enddo
       enddo

       !  Ez
       do iz = 1,Nz
          do iy = 2,Ny
             V2%z(2:Nx,iy,iz) = &
                  ( l_F%y(2:Nx,iy,iz)*V1%y(2:Nx,iy,iz) - l_F%y(1:Nx-1,iy,iz)*V1%y(1:Nx-1,iy,iz) &
                  - l_F%x(2:Nx,iy,iz)*V1%x(2:Nx,iy,iz) + l_F%x(2:Nx,iy-1,iz)*V1%x(2:Nx,iy-1,iz) ) &
                  * l_E%z(2:Nx,iy,iz) / V_E%z(2:Nx,iy,iz)
          enddo
       enddo

    else

       !  incompatible grids ...
       call errStop('Curl: vector types not compatible for curl operator')
    endif

  end subroutine Curl  ! Curl


  ! ***************************************************************************
  ! * need stops the program with msg if a grid element is missing
  subroutine need(ok, msg)

    logical, intent(in)                     :: ok
    character(len=*), intent(in)            :: msg

    if (.not. ok) then
       call errStop(msg//' (set up the grid elements first)')
    endif

  end subroutine need

end module sg_diff_oper
