! *****************************************************************************
! initializes and does basic calculations for the grid. Computes basic derived
! grid parameters and are used repeatedly by other routines.
! Belongs to SG_Basics class: staggered cartesian grid, data
! types defined on this grid, and operations defined on these data types. Not
! specific to EM problem, no dependency on outside (from other classes) modules.
!
! This module is shared with the global spherical codes (ModEM-global1d and the
! global branch of ModEM, grid conventions KELBERT2006). grid_t is a SUPERSET:
!  * the regional / Cartesian (MT-notation) description used throughout ModEM:
!    x = north (latitude S->N in the spherical build), y = east, z = down;
!    dx, dy, dz, xEdge, ..., origin ox/oy/oz (spherical build: SW corner, degrees);
!  * the global (KELBERT2006) description used by ModEM-global1d (field1d,
!    field1d_s2) and the global model parametrization (f90/GLOBAL): x = phi
!    (longitude), y = theta (co-latitude N->S), z = radius from the Earth's
!    centre, decreasing downward; ph, th in radians, r in km, dp, dt, dr, the
!    Mackie-format x, y, z, and nzCrust.
! A grid_t is in ONE of these conventions at a time (recorded in
! coords_convention); GridCalcS's setup_global_grid builds the global view of a
! regional spherical grid. Merged from ModEM-global1d EARTH/GridDef.f90 at
! bb4af1b0 (create_grid -> generic, read_grid added) [AK with Claude, 2026-12-25].
module GridDef

  use math_constants
  ! only what read_grid needs: GridDef exports everything, so keep these narrow
  use file_units, only: ioGrd, node_info
  use utilities, only: nearest_meter, clean
  implicit none

  ! Very important: '=' sign has to be overloaded, since by default it is
  ! legal in fortran to say y = x for data types, but that doesn't copy
  ! allocatable or pointer arrays
  INTERFACE ASSIGNMENT (=)
     MODULE PROCEDURE copy_grid
  END INTERFACE

  ! create_grid is generic: the regional/MT-notation grid takes
  ! (Nx,Ny,NzAir,NzEarth,grid); the global (KELBERT2006) grid takes (nx,ny,nz,grid)
  INTERFACE create_grid
     MODULE PROCEDURE create_grid_regional
     MODULE PROCEDURE create_grid_global
  END INTERFACE

  ! Initialization routines
  public                            :: create_grid, deall_grid
  public                            :: copy_grid, setup_grid, valid_grid
  public                            :: read_grid

  ! Values of grid_t%coords_convention ('' means a regional grid in the build's own
  ! MT notation, which is everything ModEM itself creates)
  character(len=24), parameter      :: GRID_MT_NOTATION = ''
  character(len=24), parameter      :: GRID_KELBERT2006 = 'KELBERT2006'

  ! Possible grid types for EMfield, storing the intention of use for types
  ! such as cvector, cscalar, rvector, rscalar, sparsevecc.
  character(len=80), parameter		:: FACE = 'FACE'
  character(len=80), parameter		:: EDGE = 'EDGE'
  character(len=80), parameter		:: CENTER = 'CELL'
  character(len=80), parameter		:: CORNER = 'NODE'
  character(len=80), parameter		:: CELL_EARTH = 'CELL EARTH'

  ! ***************************************************************************
  ! type grid_t consists of parameters that define the basic grid geometry
  ! used for three dimensional numerical modeling
  type :: grid_t

     ! Grid geometry:
     ! regional or global grid geometry; important - used in EMfield
     ! This only refers to full sphere vs cube (region). The coordinates
     ! (either cartesian or spherical) are given by a global variable
     ! gridCoords, defined in GridCalc module.
     character (len=80)			:: geometry = REGION

     ! Grid Dimensions:
     ! nx is grid dimension (number of cells) in the x-direction
     ! ny is grid dimension (number of cells) in the y-direction
     ! nzEarth is number of earth layers used in the grid modeling
     ! nzAir is number of air layers
     ! nz is grid dimension (number of cells) in the z-direction:
     ! nz = nzAir + nzEarth
     integer               :: nx, ny, nz, nzEarth, nzAir

     ! the origin of the model, by default set to zero
     real (kind=prec)			:: ox = 0.0, oy = 0.0, oz = 0.0
     !  the rotation angle in degrees, by default set to zero
     real (kind=prec)			:: rotdeg = 0.0

     ! Grid geometry:
     ! dx,delX are arrays of grid spacings in x-direction
     ! dx denotes spacings betgween cell edges: dimension: dx(nx)
     ! dxinv  = 1/ dx
     ! delX denotes spacings between cell centers: dimension: delX(nx+1)
     ! why dimensions: delX(nx+1) (delX(2) is distance between centers of cells
     ! 2 and 1)
     ! delXinv = 1/ delX
     ! dy,delY, dz, delZ are analagous arrays for other directions
     ! similarly, are dyinv and delYinv
     ! Note that the arrays are allocated dynamically
     real (kind=prec), pointer, dimension(:)        :: dx => null(), dy => null(), dz => null()
     real (kind=prec), pointer, dimension(:)        :: dxinv => null(), dyinv => null(), dzinv => null()
     real (kind=prec), pointer, dimension(:)        :: delX => null(), delY => null(), delZ => null()
     real (kind=prec), pointer, dimension(:)        :: delXinv => null(), delYinv => null(), &
     delZinv => null()

     ! Book-keeping on cumulative distances
     ! xEdge is the array for cumulative distance of the edge faces from the
     ! coordinate axis with dimensions nx+1
     ! xCenter is the array for cumulative distance of the edge center from
     ! the coordinate axis with dimensions nx
     ! yEdge, yCenter, zEdge, zCenter are analagous arrays for other directions
     ! Note that the arrays are allocated dynamically
     real (kind=prec), pointer, dimension(:)        :: xEdge => null(), yEdge => null(), zEdge => null()
     real (kind=prec), pointer, dimension(:)        :: xCenter => null(), yCenter => null(), &
     zCenter => null()

     ! total thickness of the air above
     real (kind=prec)				     :: zAirThick

     ! ---- global (KELBERT2006) description; from ModEM-global1d EARTH/GridDef.f90 ----
     ! nzCrust is the number of layers that define the thin sheet (global codes);
     ! nz = nzAir + nzCrust + nzEarth there. Zero for every regional grid.
     integer                                         :: nzCrust = 0
     ! the grid in Randie Mackie's format: x(nx) intervals in longitude (radians),
     ! y(ny+1) co-latitudes (radians), z(nz+1) radii (m); input/output only
     real(8), pointer, dimension(:)                  :: x => null(), y => null(), z => null()
     ! cell node coordinates, in radians (ph,th) and km (r): ph(nx+1), th(ny+1), r(nz+1)
     real(8), pointer, dimension(:)                  :: ph => null(), th => null(), r => null()
     ! distances between cell nodes: dp(nx), dt(ny), dr(nz)
     real(8), pointer, dimension(:)                  :: dp => null(), dt => null(), dr => null()

     ! which description this grid holds: GRID_MT_NOTATION or GRID_KELBERT2006
     character(len=24)                               :: coords_convention = GRID_MT_NOTATION

     ! allocated:  .true.  all the arrays have been allocated
     logical		                             :: allocated = .false.

  end type grid_t

  type :: airLayers_t
    ! details needed to unambiguosly compute and/or store the air layers;
    ! method options are: mirror; fixed height; read from file
    ! for backwards compatibility, all of the defaults are set to what
    ! was previously hard coded (AK; May 19, 2017)
    ! For backwards compatibility, default is 'mirror 10 3. 30.'
    ! but the use of 'fixed height 12 1000' is recommended
    ! NEW DEFAULT of 'fixed height 12 1000' as of Feb 28, 2023 [AK]
    character (len=80)        ::      method = 'fixed height'
    integer                   ::      Nz = 12
    !character (len=80)        ::      method = 'mirror'
    !integer                   ::      Nz = 10
    real(kind = 8)            ::      MaxHeight = 1000000.
    real(kind = 8)            ::      MinTopDz = 30000., alpha = 3.
    real(kind = 8), pointer, dimension(:)   :: Dz
    logical                                 :: allocated = .false.
  end type airLayers_t



Contains

  !************************************************************************
  subroutine create_grid_regional(Nx,Ny,NzAir,NzEarth,grid)
    !  creates finite differences grid_t structure of
    !  size  Nx x Ny Nz, allocates arrays (regional / MT notation)
    !
    implicit none
    integer, intent(in)				    :: Nx,Ny,NzAir,NzEarth
    type (grid_t) , intent(inout)		:: grid

    !local variables
    integer					:: Nz

    Nz = NzEarth+NzAir
    grid%NzAir = NzAir
    grid%Nx = Nx
    grid%Ny = Ny
    grid%NzEarth = NzEarth
    grid%Nz = Nz
    allocate(grid%Dx(Nx))
    allocate(grid%Dy(Ny))
    allocate(grid%Dz(Nz))

    ! dxinv  = 1/ dx and similarly for dyinv and dzinv
    allocate(grid%dxinv(Nx))
    allocate(grid%dyinv(Ny))
    allocate(grid%dzinv(Nz))

    ! delX, delY, and delZ are the distances between the electrical field
    ! defined on the center of the edges in x, y, and z axes, respectively.
    allocate(grid%delX(Nx+1))
    allocate(grid%delY(Ny+1))
    allocate(grid%delZ(Nz+1))

    ! delXinv = 1/ delX and similarly for delYinv and delZinv
    allocate(grid%delXinv(Nx+1))
    allocate(grid%delYinv(Ny+1))
    allocate(grid%delZinv(Nz+1))

    ! xEdge is the array for cumulative distance of the edge for each
    ! grid (starting from the coordinate axes) with dimensions nx+1
    ! xCenter is the array for cumulative distance of the center for each
    ! grid (starting from the coordinate axes) with dimension n
    ! yEdge, yCenter, zEdge, zCenter are analagous arrays for other directions
    allocate(grid%xEdge(Nx+1))
    allocate(grid%yEdge(Ny+1))
    allocate(grid%zEdge(Nz+1))
    allocate(grid%xCenter(Nx))
    allocate(grid%yCenter(Ny))
    allocate(grid%zCenter(Nz))

    grid%allocated = .true.

  end subroutine create_grid_regional

  !************************************************************************
  subroutine create_grid_global(nx,ny,nz,grid)
    !  creates the global (KELBERT2006) grid_t structure of size nx x ny x nz
    !  (nx = longitude, ny = co-latitude, nz = radial), allocates arrays.
    !  From ModEM-global1d EARTH/GridDef.f90 (create_grid).
    implicit none
    integer, intent(in)		        :: nx,ny,nz
    type (grid_t), intent(inout)	    :: grid
    integer                          :: istat

    grid%nx = nx
    grid%ny = ny
    grid%nz = nz
    allocate(grid%x(nx), grid%y(ny+1), grid%z(nz+1), STAT=istat)
    allocate(grid%ph(nx+1), grid%th(ny+1), grid%r(nz+1), STAT=istat)
    allocate(grid%dp(nx), grid%dt(ny), grid%dr(nz), STAT=istat)
    grid%coords_convention = GRID_KELBERT2006
    grid%allocated = .true.

  end subroutine create_grid_global

  !************************************************************************
  subroutine update_airlayers(grid,NzAir,DzAir)
    ! update_airlayers assumes that the grid is already defined, and merely
    ! includes the new air layers in the grid
    !
    implicit none
    integer, intent(in)                         :: NzAir
    real(kind=prec), pointer, intent(in)        :: DzAir(:)
    type (grid_t) , intent(inout)               :: grid
    ! local
    type (grid_t)                               :: oldgrid

    ! first save the Earth part of the grid
    call copy_grid(oldgrid,grid)

    ! deallocate the grid and make a new one with the correct NzAir
    call deall_grid(grid)
    call create_grid(oldgrid%Nx,oldgrid%Ny,NzAir,oldgrid%NzEarth,grid)

    ! set air layers to DzAir values and copy the rest
    grid%Dz(1:NzAir) = DzAir
    grid%Dz(NzAir+1:grid%Nz) = oldgrid%Dz(oldgrid%NzAir+1:oldgrid%Nz)
    grid%Dy = oldgrid%Dy
    grid%Dx = oldgrid%Dx
    grid%ox = oldgrid%ox
    grid%oy = oldgrid%oy
    grid%oz = oldgrid%oz

    grid%rotdeg = oldgrid%rotdeg
    grid%geometry = oldgrid%geometry

    ! setup the rest of the grid from scratch
    call setup_grid(grid)

    ! clean up the local variable oldgrid
    call deall_grid(oldgrid)

  end subroutine update_airlayers

  ! **************************************************************************
  subroutine copy_grid(gridOut,gridIn)

  !  copies gridIn to gridOut; cannot overwrite, of course!

  type(grid_t),intent(in)		    :: gridIn
  type(grid_t),intent(inout)		:: gridOut

     if(gridOut%allocated) then
        !  just deallocate, and start over cleanly
        call deall_grid(gridOut)
     endif

     ! regional / MT-notation description
     if (associated(gridIn%dx)) then
        call create_grid_regional(gridIn%Nx,gridIn%Ny,gridIn%NzAir, &
             gridIn%NzEarth,gridOut)

        gridOut%Dz = gridIn%Dz
        gridOut%Dy = gridIn%Dy
        gridOut%Dx = gridIn%Dx
        gridOut%ox = gridIn%ox
        gridOut%oy = gridIn%oy
        gridOut%oz = gridIn%oz

        gridOut%rotdeg = gridIn%rotdeg

        call setup_grid(gridOut)
     end if

     ! global (KELBERT2006) description
     if (associated(gridIn%ph)) then
        if (.not. associated(gridIn%dx)) then
           call create_grid_global(gridIn%nx,gridIn%ny,gridIn%nz,gridOut)
           gridOut%nzEarth = gridIn%nzEarth
           gridOut%nzAir = gridIn%nzAir
        else
           allocate(gridOut%x(size(gridIn%x)), gridOut%y(size(gridIn%y)), gridOut%z(size(gridIn%z)))
           allocate(gridOut%ph(size(gridIn%ph)), gridOut%th(size(gridIn%th)), gridOut%r(size(gridIn%r)))
           allocate(gridOut%dp(size(gridIn%dp)), gridOut%dt(size(gridIn%dt)), gridOut%dr(size(gridIn%dr)))
        end if
        gridOut%x = gridIn%x
        gridOut%y = gridIn%y
        gridOut%z = gridIn%z
        gridOut%ph = gridIn%ph
        gridOut%th = gridIn%th
        gridOut%r = gridIn%r
        gridOut%dp = gridIn%dp
        gridOut%dt = gridIn%dt
        gridOut%dr = gridIn%dr
     end if

     gridOut%geometry = gridIn%geometry
     gridOut%nzCrust = gridIn%nzCrust
     gridOut%coords_convention = gridIn%coords_convention
     gridOut%allocated = gridIn%allocated

  end subroutine copy_grid

  ! **************************************************************************
  logical function valid_grid(grid)
    ! basic sanity check for grid manipulations - can be expanded in the future [AK]
  
    type (grid_t), intent(inout) 	:: grid
    
    valid_grid = .true.
    
    if ((grid%Nx <= 0) .or. (grid%Ny <= 0) .or. (grid%Nz <= 0)) then
    	write(0,*) 'Grid information: Nx=',grid%Nx,' Ny=',grid%Ny,' Nz=',grid%Nz
    	valid_grid = .false.
    end if
    
  end function valid_grid

  ! **************************************************************************
  subroutine deall_grid(grid)

    type (grid_t) , intent(inout)	:: grid

    ! regional / MT-notation arrays
    call deall_ptr(grid%Dx);      call deall_ptr(grid%Dy);      call deall_ptr(grid%Dz)
    call deall_ptr(grid%dxinv);   call deall_ptr(grid%dyinv);   call deall_ptr(grid%dzinv)
    call deall_ptr(grid%delX);    call deall_ptr(grid%delY);    call deall_ptr(grid%delZ)
    call deall_ptr(grid%delXinv); call deall_ptr(grid%delYinv); call deall_ptr(grid%delZinv)
    call deall_ptr(grid%xEdge);   call deall_ptr(grid%yEdge);   call deall_ptr(grid%zEdge)
    call deall_ptr(grid%xCenter); call deall_ptr(grid%yCenter); call deall_ptr(grid%zCenter)

    ! global (KELBERT2006) arrays
    call deall_ptr(grid%x);  call deall_ptr(grid%y);  call deall_ptr(grid%z)
    call deall_ptr(grid%ph); call deall_ptr(grid%th); call deall_ptr(grid%r)
    call deall_ptr(grid%dp); call deall_ptr(grid%dt); call deall_ptr(grid%dr)

    grid%allocated = .false.
    grid%NzAir = 0
    grid%Nx = 0
    grid%Ny = 0
    grid%NzEarth = 0
    grid%Nz = 0
    grid%nzCrust = 0
    grid%coords_convention = GRID_MT_NOTATION

  contains

    subroutine deall_ptr(p)
      real(kind=prec), pointer, dimension(:) :: p
      if (associated(p)) deallocate(p)
      nullify(p)
    end subroutine deall_ptr

 end subroutine deall_grid

  ! **************************************************************************
  ! setup_grid does calculations for grid geometry, which cannot be done
  ! until dx, dy, dz, and the origin are set.
  ! Normal usage is to first call create_grid to set grid dimensions
  ! and allocate arrays, read dx, dy, dz and set these elements of the grid,
  ! then call setup_grid to do all other computations.  By including the optional
  ! origin argument, grid centers and edges are given in absolute coordinates
  ! (i.e., the origin of the grid at the Earth surface is set to the origin,
  ! and variables like xCenter, yEdge, etc. are given in the same coordinate
  ! system).  If argument origin is not present, whatever is set already in the grid
  ! origin is used; by default this is initialized to zero.
  ! AK: as of May 19, 2017 the air layers are set up separately while maintaining
  ! backwards compatibility. If we update the air layers, run this again.
  subroutine setup_grid(grid, origin)

    implicit none
    type(grid_t), target, intent(inout)    :: grid
    real(kind=prec), intent(in), optional	  :: origin(3)

    integer                               :: ix,iy,iz,i,j
    integer                               :: status
    real (kind=prec)                         :: xCum, yCum, zCum

    grid%dxinv = 1/ grid%dx
    grid%dyinv = 1/ grid%dy
    grid%dzinv = 1/ grid%dz

    grid%rotdeg = grid%rotdeg
    if (present(origin)) then
    	grid%ox = origin(1)
    	grid%oy = origin(2)
    	grid%oz = origin(3)
    end if

    grid%xEdge(1) = grid%ox
    grid%yEdge(1) = grid%oy
    grid%zEdge(1) = grid%oz
    xCum = 0.0
    yCum = 0.0
    zCum = 0.0
    do ix = 1, grid%nx
       xCum = xCum + grid%dx(ix)
       grid%xEdge(ix+1) = xCum + grid%ox
    enddo
    do iy = 1, grid%ny
       yCum = yCum + grid%dy(iy)
       grid%yEdge(iy+1) = yCum + grid%oy
    enddo
    !  NOTE: adjust for origin later to get airthickness, reference to origin
    !    at Earth's surface correct!
    do iz = 1, grid%nz
       zCum = zCum + grid%dz(iz)
       grid%zEdge(iz+1) = zCum
    enddo
    grid%zAirThick = grid%zEdge(grid%nzAir+1)

    ! distance between center of the grids
    grid%delX(1) = grid%dx(1)
    DO ix = 2,grid%nx
       grid%delX(ix) = grid%dx(ix-1) + grid%dx(ix)
    ENDDO
    grid%delX(grid%nx+1) = grid%dx(grid%nx)
    grid%delX = grid%delX/2.0

    grid%delY(1)    = grid%dy(1)
    DO iy = 2,grid%ny
       grid%delY(iy) = grid%dy(iy-1) + grid%dy(iy)
    ENDDO
    grid%delY(grid%ny+1) = grid%dy(grid%ny)
    grid%delY = grid%delY/2.0

    grid%delZ(1)    = grid%dz(1)
    DO iz = 2,grid%nz
       grid%delZ(iz) = grid%dz(iz-1) + grid%dz(iz)
    ENDDO
    grid%delZ(grid%nz+1) = grid%dz(grid%nz)
    grid%delZ = grid%delZ/ 2.0

    grid%delXinv = 1/ grid%delX
    grid%delYinv = 1/ grid%delY
    grid%delZinv = 1/ grid%delZ

    xCum = 0.0
    yCum = 0.0
    zCum = 0.0
    ! cumulative distance between the centers, adjusted to model origin
    do ix = 1, grid%nx
       xCum = xCum + grid%delX(ix)
       grid%xCenter(ix) = xCum + grid%ox
    enddo
    do iy = 1, grid%ny
       yCum = yCum + grid%delY(iy)
       grid%yCenter(iy) = yCum + grid%oy
    enddo
    do iz = 1, grid%nz
       zCum = zCum + grid%delZ(iz)
       grid%zCenter(iz) = zCum
    enddo

    !  need to be careful here ... grid origin is given at Earth's surface,
    !   not top of model domain!
    do iz = 1, grid%nz
       grid%zCenter(iz) = grid%zCenter(iz)-grid%zAirThick+grid%oz
       grid%zEdge(iz) = grid%zEdge(iz)-grid%zAirThick+grid%oz
    enddo
    grid%zEdge(grid%nz+1) = grid%zEdge(grid%nz+1)-grid%zAirThick+grid%oz

    !write (*,'(a34,3i4,a11)') 'Earth grid setup of size (',grid%nx,grid%ny,grid%nz,' ) complete'
    !write(*,*) 'The top of the air layers is at ', grid%zAirThick/1000,' km'


  end subroutine setup_grid

  ! **************************************************************************
  ! setup_airlayers computes the Dz in the airlayers structure using the grid
  ! to get the top layers Dz; all values expected in km on input
  ! For backwards compatibility, default is 'mirror 10 3. 30.'
  ! but the use of 'fixed height 12 1000' is recommended
  subroutine setup_airlayers(airlayers, grid, method, NzAir, MaxHeight, MinTopDz, alpha, DzAir)

    implicit none
    type(airLayers_t), intent(inout)        :: airlayers
    type(grid_t), intent(in)                :: grid
    character(80), intent(in), optional     :: method
    integer, intent(in), optional           :: NzAir
    real(kind=prec), intent(in), optional   :: MaxHeight,MinTopDz,alpha
    real(kind=prec), pointer, intent(in), optional :: DzAir
    ! local
    integer                               :: ix,iy,iz,i,j
    integer                               :: status
    real (kind=prec)                      :: z1_log,dlogz,z_log

    if (present(method)) then
        airlayers%method = method
    end if

    if (present(NzAir)) then
        airlayers%Nz = NzAir
    end if

    if (.not.(index(airlayers%method,'read from file')>0)) then
        if (airlayers%allocated) then
            deallocate(airlayers%Dz, STAT=status)
        end if
        allocate(airlayers%Dz(airlayers%Nz), STAT=status)
        airlayers%allocated = .true.
    end if

    if (present(MaxHeight)) then
        airlayers%MaxHeight = 1000.*MaxHeight
    end if

    if (present(MinTopDz)) then
        airlayers%MinTopDz = 1000.*MinTopDz
    end if

    if (present(alpha)) then
        airlayers%alpha = alpha
    end if

    if (index(airlayers%method,'mirror')>0) then

        !   Following is Kush's approach to setting air layers:
        ! mirror imaging the dz values in the air layer with respect to
        ! earth layer as far as we can using the following formulation
        ! air layer(bottom:top) = (alpha)^(j-1) * earth layer(top:bottom)
        do iz = airlayers%Nz, 1, -1
            j = airlayers%Nz - iz + 1
            airlayers%Dz(iz) = ((airlayers%alpha)**(j-1))*grid%Dz(grid%NzAir+j)
        end do

        ! the topmost air layer has to be at least 30 km
        if (airlayers%Dz(1).lt.airlayers%MinTopDz) then
            airlayers%Dz(1) = airlayers%MinTopDz
        end if

    else if (index(airlayers%method,'fixed height')>0) then

        z1_log = log10(grid%Dz(grid%NzAir+1))
        dlogz = (log10(airlayers%MaxHeight)-z1_log)/(airlayers%Nz)

        z_log = z1_log
        do iz = airlayers%Nz, 1, -1
            airlayers%Dz(iz) = 10.**(z_log+dlogz) - 10.**(z_log)
            z_log = z_log+dlogz
        end do

    else if (index(airlayers%method,'read from file')>0) then
        ! air layers have been read from file and are already stored in Dz
        ! so only need to reallocate if passing a new array to it
        if (present(DzAir)) then
            if (airlayers%allocated) then
                deallocate(airlayers%Dz, STAT=status)
            end if
            allocate(airlayers%Dz(airlayers%Nz), STAT=status)
            airlayers%Dz = DzAir
        end if
    end if

    write (*,'(a60,a20)') 'Air layers setup complete according to the method : ',adjustl(airlayers%method)
    write (*,'(a40,f15.3,a3)') 'The top of the air layers is at ', sum(airlayers%Dz)/1000,' km'


  end subroutine setup_airlayers

  ! **************************************************************************
  subroutine deall_airlayers(airlayers)

    type (airlayers_t) , intent(inout)   :: airlayers
    ! local
    integer     :: status

    deallocate(airlayers%Dz, STAT=status)

  end subroutine deall_airlayers

  ! ***************************************************************************
  ! * read_grid reads the modelfile cfile to store the grid only.
  ! * Global (KELBERT2006) grid; from ModEM-global1d EARTH/GridDef.f90 at bb4af1b0.
  ! * Changes there: calls create_grid_global; sets geometry = SPHERE explicitly
  ! * (the merged grid_t defaults to REGION); grid is intent(inout) and is
  ! * deallocated first, so that pointer components are released safely.
  ! * Traditionally, for global spherical grid, assume the following directions:
  ! * x -> phi (longitude, varies from 0 to 360)
  ! * y -> theta (co-latitude = 90 - latitude; varies from 0 to 180)
  ! * z -> -r (radius from Earth's centre, r=2871.0 at CMB,
  ! *                                        6371.0 at Earth/air interface)
  ! *
  ! * For consistency with the original Randy Mackie, 06-27-85, 3-D model, and
  ! * also for consistency with the current forward solver subroutines, we are
  ! * keeping the following grid structure in this forward solver:
  ! *      line 1: dimensions of model (x,y,z)
  ! *      line 2: x(*) in degrees (interval)
  ! *      line 3: y(*) in degrees (position from n-pole)
  ! *      line 4: z(*) in km (distance from center of the earth, decreasing)

  subroutine read_grid(grid,cfile)

    character(*), intent(in)                        :: cfile
    type (grid_t) , intent(inout)                   :: grid
    integer                                         :: nx,ny,nz,nzAir,nzCrust,nzEarth
    real(8), dimension(:), allocatable              :: x,y,z,ph,th,r
    integer                                         :: ios,istat,i
    logical                                         :: exists
    character(len=200)                              :: header_line
    real(8)                                         :: corner_lon
    real(8)                                         :: phi_shift

    inquire(FILE=trim(cfile),EXIST=exists)
    if(exists) then
      open(ioGrd,file=cfile,status='old',form='formatted',iostat=ios)
      write(6,*) node_info,'Reading from the grid file ',trim(cfile)
    else
      write(0,*) node_info,'Error: (read_grid) input file does not exist'
      stop
    end if

    ! header line: "nx ny nzAir nzCrust nzEarth [corner_lon]" -- the OPTIONAL
    ! trailing corner_lon (degrees) is the absolute longitude of the grid's
    ! lower-left corner (i=1, minimum longitude/westernmost); co-latitude
    ! (y, below) and radius (z, below) are ALREADY absolute in the file, so
    ! no separate anchor is needed for those. Read the line as a string
    ! first and parse it with IOSTAT so its absence (older grid files) is
    ! not an error -- corner_lon then defaults to 0, exactly reproducing
    ! the previous hardcoded ph(1)=0 behavior.
    read(ioGrd,'(A)') header_line
    read(header_line,*,IOSTAT=ios) nx,ny,nzAir,nzCrust,nzEarth,corner_lon
    if (ios /= 0) then
        read(header_line,*) nx,ny,nzAir,nzCrust,nzEarth
        corner_lon = 0.0d0
    end if

    nz = nzAir + nzCrust + nzEarth

    ! model grid and resistivity memory allocation
    allocate(x(nx+1),y(ny+1),z(nz+1), STAT=istat)

    ! read the x-intervals and y in degrees, z in km from the top of the air layer down
    read(ioGrd,*) x(1:nx)
    read(ioGrd,*) y(1:ny+1)
    read(ioGrd,*) z(1:nz+1)

    close(ioGrd)

    ! round vertical grid values to nearest meter to prevent precision errors
    do i=1,nz+1
      z(i)=nearest_meter(z(i))
    end do

    ! check that the Earth boundary in the grid file matches the internal Earth radius
    if ((clean(z(nzAir+1)) > EARTH_R + EPS_GRID) .or. (clean(z(nzAir+1)) < EARTH_R - EPS_GRID)) then
        write(6,*) node_info,'Warning: Earth radius in the grid file ',z(nzAir+1),' does not match EARTH_R'
    end if

    ! fill in the grid structure
    call deall_grid(grid)
    call create_grid_global(nx,ny,nz,grid)
    grid%geometry = SPHERE
    grid%nx = nx
    grid%ny = ny
    grid%nz = nz
    grid%nzAir = nzAir
    grid%nzCrust = nzCrust
    grid%nzEarth = nzEarth
    grid%x(1:nx)   = x(1:nx)*d2r
    grid%y(1:ny+1) = y(1:ny+1)*d2r
    grid%z(1:nz+1) = z(1:nz+1)*1000.0D0
    grid%allocated = .true.

    ! now, define ph,th,r in radians and km
    allocate(ph(nx+1),th(ny+1),r(nz+1), STAT=istat)

    ! anchor phi at the corner's true longitude (mod 360), instead of the
    ! historical hardcoded ph(1)=0.0d0 (corner_lon defaults to 0 above when
    ! absent from the file, exactly reproducing the previous behavior).
    phi_shift = modulo(corner_lon, 360.0d0) * d2r

    ph(1) = phi_shift
    do i=1,nx
      ph(i+1) = ph(i)+x(i)*d2r
    end do
    !ph(nx+1) = ph(1) ! don't do that - problems with interpolation!!!!
    th(1:ny+1) = y(1:ny+1)*d2r   ! already absolute co-latitude, no shift needed
    r(1:nz+1) = z(1:nz+1)

    ! save the cell nodes and distances in radians and km, respectively
    grid%ph(1) = ph(1)
    do i=2,nx+1
      grid%ph(i) = ph(i)
      grid%dp(i-1) = ph(i) - ph(i-1)
    end do

    grid%th(1) = th(1)
    do i=2,ny+1
      grid%th(i) = th(i)
      grid%dt(i-1) = th(i) - th(i-1)
    end do

    grid%r(1) = r(1) ! note: r is decreasing from top to bottom
    do i=2,nz+1
      grid%r(i) = r(i)
      grid%dr(i-1) = r(i-1) - r(i)
    end do

    deallocate(x,y,z)

    return

  end subroutine read_grid


end module GridDef
