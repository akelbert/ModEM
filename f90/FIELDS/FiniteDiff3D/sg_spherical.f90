! *****************************************************************************
module sg_spherical
  ! This module contains additional subroutines required to adapt the general
  ! SG_Basics scheme specifically to the Staggered Spherical grid. In these
  ! subroutines we assume that our model domain is enclosed between two spheres
  ! and has an upper and lower boundaries at k=1 and k=nz+1, respectively.
  ! The vectors defined in module sg_vector are reconsidered with this domain
  ! in mind. In particular, the North and South poles and the surrounding vector
  ! components, and the zero meridian has to be viewed as special cases and
  ! dealt with separately to make physical sense.

  use math_constants
  use sg_vector
  use sg_scalar
  use utilities
  implicit none

  ! Generic interfaces are done through subroutines
  ! creates edge/ face nodes
  INTERFACE validate
     module procedure validate_rvector
     module procedure validate_cvector
  END INTERFACE

  public		::   validate_rvector, validate_cvector

  ! Grid conventions for coordFlip (see the comment block before coordFlip_rvector)
  character (len=16), parameter :: GC_AXES_THETA_PHI = 'THETA_PHI'
  character (len=16), parameter :: GC_AXES_PHI_THETA = 'PHI_THETA'
  character (len=16), parameter :: GC_THETA_LAT      = 'LAT_S2N'
  character (len=16), parameter :: GC_THETA_COLAT    = 'COLAT_N2S'
  character (len=16), parameter :: GC_R_DOWN         = 'R_DOWN'
  character (len=16), parameter :: GC_R_UP           = 'R_UP'

  type :: grid_convention_t
     character (len=16) :: name  = ''
     character (len=16) :: axes  = GC_AXES_THETA_PHI
     character (len=16) :: theta = GC_THETA_LAT
     character (len=16) :: r     = GC_R_DOWN
  end type grid_convention_t

  type (grid_convention_t), parameter :: GC_MODEM_MT = &
       grid_convention_t('MODEM_MT', GC_AXES_THETA_PHI, GC_THETA_LAT, GC_R_DOWN)
  type (grid_convention_t), parameter :: GC_KELBERT2006 = &
       grid_convention_t('KELBERT2006', GC_AXES_PHI_THETA, GC_THETA_COLAT, GC_R_DOWN)
  type (grid_convention_t), parameter :: GC_GRIDCALCS = &
       grid_convention_t('GRIDCALCS', GC_AXES_PHI_THETA, GC_THETA_LAT, GC_R_DOWN)

  INTERFACE coordFlip
     module procedure coordFlip_rvector
     module procedure coordFlip_cvector
     module procedure coordFlip_rscalar
  END INTERFACE

  public :: grid_convention_t, coordFlip, coordFlip_rvector, coordFlip_cvector, coordFlip_rscalar
  public :: GC_AXES_THETA_PHI, GC_AXES_PHI_THETA, GC_THETA_LAT, GC_THETA_COLAT, GC_R_DOWN, GC_R_UP
  public :: GC_MODEM_MT, GC_KELBERT2006, GC_GRIDCALCS

Contains
  ! VALIDATE GRID_edge/ face VECTORS
  ! * subroutine validate_rvector(igrid, E, gridType)
  ! * subroutine validate_cvector(igrid, E, gridType)


  ! ***************************************************************************
  ! validate_rvector corrects the vector if necessary to make physical sense
  ! when used in the context of a Spherical Staggered grid. Draw pictures to
  ! make sure everything makes sense.
  ! gridType is a character string to describe intended usage

  subroutine validate_rvector(E,verbose)

    implicit none
	logical, intent(in), optional		:: verbose
    type (rvector), intent(inout)        :: E
    type (rvector)						 :: inE,diffE
    character (len=80)					:: gridType

	logical								:: identical
    integer                            :: nx,ny,nz
	integer								:: i,j,k


    if(.not.E%allocated) then
        ! output an error and exit
        call errStop('Error: (validate_cvector) E not allocated')
    end if

    ! Grid dimensions
    nx = E%nx
    ny = E%ny
    nz = E%nz

    ! gridType
    gridType = E%gridType

	! save the input vector
	inE = E

	! Assuming the vector has been correctly allocated, we now check
	! if it makes physical sense in the context of spherical grid.
	! If a value is undefined but included in the vector, we check that
	! it has been set to zero. This is used extensively in the program
	! to simplify special cases. If a value is repetitious, we check
	! that the relevant entries are identical.
    if (gridType == EDGE) then
	   ! North pole (j=1):
	   ! phi component: undefined
	   ! theta component: defined
	   ! r component: 1 edge
	   E%x(:,1,:) = R_ZERO
	   do k=1,nz
		do i=2,nx
		  E%z(i,1,k) = E%z(1,1,k)
		end do
	   end do

	   ! South pole (j=ny+1):
	   ! phi component: undefined
	   ! theta component: not included
	   ! r component: 1 edge
	   E%x(:,ny+1,:) = R_ZERO
	   do k=1,nz
		do i=2,nx
		  E%z(i,ny+1,k) = E%z(1,ny+1,k)
		end do
	   end do

	   ! Zero meridian (i=nx+1):
	   ! phi component: not included
	   ! theta component: duplicated
	   ! r component: duplicated
	   E%y(nx+1,:,:) = E%y(1,:,:)
	   E%z(nx+1,:,:) = E%z(1,:,:)


    else if (gridType == FACE) then
	   ! North pole (j=1):
	   ! phi component: defined
	   ! theta component: undefined
	   ! r component: defined
	   E%y(:,1,:) = R_ZERO

	   ! South pole (j=ny+1):
	   ! phi component: not included
	   ! theta component: undefined
	   ! r component: not included
	   E%y(:,ny+1,:) = R_ZERO

	   ! Zero meridian (i=nx+1):
	   ! phi component: duplicated
	   ! theta component: not included
	   ! r component: not included
	   E%x(nx+1,:,:) = E%x(1,:,:)

    else
       write (0, *) 'not a known tag'
    end if

	if (present(verbose)) then

	  ! Compare the resultant vector to the original. If not identical,
	  ! output a warning. diffE = E - inE
	  diffE = E
	  call linComb_rvector(ONE,E,MinusONE,inE,diffE)

	  if (gridType == EDGE) then
		! North pole
		identical = (sum(abs(diffE%x(:,1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) North pole x-components corrected'
		end if
		identical = (sum(abs(diffE%z(:,1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) North pole z-components corrected'
		end if
		! South pole
		identical = (sum(abs(diffE%x(:,ny+1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) South pole x-components corrected'
		end if
		identical = (sum(abs(diffE%z(:,ny+1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) South pole z-components corrected'
		end if
		! Zero meridian
		identical = (sum(abs(diffE%y(nx+1,:,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) Zero meridian y-components corrected'
		end if
		identical = (sum(abs(diffE%z(nx+1,:,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) Zero meridian z-components corrected'
		end if

	  else if (gridType == FACE) then
		! North pole
		identical = (sum(abs(diffE%y(:,1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) North pole y-components corrected'
		end if
		! South pole
		identical = (sum(abs(diffE%y(:,ny+1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) South pole y-components corrected'
		end if
		! Zero meridian
		identical = (sum(abs(diffE%x(nx+1,:,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) Zero meridian x-components corrected'
		end if
	  end if

	end if


  end subroutine validate_rvector  ! validate_rvector


  ! ***************************************************************************
  ! validate_cvector corrects the vector if necessary to make physical sense
  ! when used in the context of a Spherical Staggered grid. Draw pictures to
  ! make sure everything makes sense.
  ! gridType is a character string to describe intended usage
  subroutine validate_cvector(E,verbose)

    implicit none
	logical, intent(in), optional		  :: verbose
    type (cvector), intent(inout)         :: E
	type (cvector)						  :: inE,diffE
    character (len=80)					  :: gridType

	logical								:: identical
    integer                            :: nx,ny,nz
	integer								:: i,j,k


    if(.not.E%allocated) then
        ! output an error and exit
        call errStop('Error: (validate_cvector) E not allocated')
    end if

    ! Grid dimensions
    nx = E%nx
    ny = E%ny
    nz = E%nz

    ! gridType
    gridType = E%gridType

	! save the input vector
	inE = E

	! Assuming the vector has been correctly allocated, we now check
	! if it makes physical sense in the context of spherical grid.
	! If a value is undefined but included in the vector, we check that
	! it has been set to zero. This is used extensively in the program
	! to simplify special cases. If a value is repetitious, we check
	! that the relevant entries are identical.
    if (gridType == EDGE) then
	   ! North pole (j=1):
	   ! phi component: undefined
	   ! theta component: defined
	   ! r component: 1 edge
	   E%x(:,1,:) = C_ZERO
	   do k=1,nz
		do i=2,nx
		  E%z(i,1,k) = E%z(1,1,k)
		end do
	   end do

	   ! South pole (j=ny+1):
	   ! phi component: undefined
	   ! theta component: not included
	   ! r component: 1 edge
	   E%x(:,ny+1,:) = C_ZERO
	   do k=1,nz
		do i=2,nx
		  E%z(i,ny+1,k) = E%z(1,ny+1,k)
		end do
	   end do

	   ! Zero meridian (i=nx+1):
	   ! phi component: not included
	   ! theta component: duplicated
	   ! r component: duplicated
	   E%y(nx+1,:,:) = E%y(1,:,:)
	   E%z(nx+1,:,:) = E%z(1,:,:)


    else if (gridType == FACE) then
	   ! North pole (j=1):
	   ! phi component: defined
	   ! theta component: undefined
	   ! r component: defined
	   E%y(:,1,:) = C_ZERO

	   ! South pole (j=ny+1):
	   ! phi component: not included
	   ! theta component: undefined
	   ! r component: not included
	   E%y(:,ny+1,:) = C_ZERO

	   ! Zero meridian (i=nx+1):
	   ! phi component: duplicated
	   ! theta component: not included
	   ! r component: not included
	   E%x(nx+1,:,:) = E%x(1,:,:)

    else
       write (0, *) 'not a known tag'
    end if


	if (present(verbose)) then

	  ! Compare the resultant vector to the original. If not identical,
	  ! output a warning. diffE = E - inE
	  diffE = E
	  call linComb_cvector(C_ONE,E,C_MinusONE,inE,diffE)

	  if (gridType == EDGE) then
		! North pole
		identical = (sum(abs(diffE%x(:,1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) North pole x-components corrected'
		end if
		identical = (sum(abs(diffE%z(:,1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) North pole z-components corrected'
		end if
		! South pole
		identical = (sum(abs(diffE%x(:,ny+1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) South pole x-components corrected'
		end if
		identical = (sum(abs(diffE%z(:,ny+1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) South pole z-components corrected'
		end if
		! Zero meridian
		identical = (sum(abs(diffE%y(nx+1,:,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) Zero meridian y-components corrected'
		end if
		identical = (sum(abs(diffE%z(nx+1,:,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) Zero meridian z-components corrected'
		end if

	  else if (gridType == FACE) then
		! North pole
		identical = (sum(abs(diffE%y(:,1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) North pole y-components corrected'
		end if
		! South pole
		identical = (sum(abs(diffE%y(:,ny+1,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) South pole y-components corrected'
		end if
		! Zero meridian
		identical = (sum(abs(diffE%x(nx+1,:,:))) == R_ZERO)
		if (.not.identical) then
			write(0,*) 'Warning: (validate_cvector) Zero meridian x-components corrected'
		end if
	  end if

	end if

	call deall_cvector(inE)
	call deall_cvector(diffE)

  end subroutine validate_cvector  ! validate_cvector


  !****************************************************************************
  ! Grid and field conventions, and the convention-driven coordFlip.
  !
  ! The regional spherical ModEM (MT notation) and the global codes (the global
  ! branch of ModEM and ModEM-global1d, grid conventions KELBERT2006) store the
  ! same staggered spherical grid with different index layouts. A
  ! grid_convention_t names a layout by its GEOMETRIC properties only, using the
  ! same vocabulary as ModEM-global1d's output_convention_t (theta_convention,
  ! r_convention), plus the horizontal axis order:
  !   axes  : GC_AXES_THETA_PHI  x = theta direction (north/south), y = phi (east)
  !           GC_AXES_PHI_THETA  x = phi (east), y = theta direction
  !   theta : GC_THETA_LAT   'LAT_S2N'   theta index runs South->North, and the
  !                                      theta component points North
  !           GC_THETA_COLAT 'COLAT_N2S' theta index runs North->South, and the
  !                                      theta component points South
  !   r     : GC_R_DOWN 'R_DOWN' / GC_R_UP 'R_UP', with output_convention's meaning:
  !           changing it reverses the vertical index and the vertical component.
  ! The string values equal output_convention's, so a grid_convention_t can be
  ! built from an output_convention_t's theta_convention and r_convention.
  !
  ! Presets:
  !   GC_MODEM_MT    regional ModEM grid in MT notation: x = North (latitude S->N),
  !                  y = East, z = Down.
  !   GC_KELBERT2006 global ModEM / ModEM-global1d grid: x = phi (East),
  !                  y = theta (co-latitude N->S, component South), z = Down.
  !   GC_GRIDCALCS   the frame in which GridCalcS computes the grid elements with
  !                  the global element routines: axes as KELBERT2006, but the
  !                  latitude order of the regional grid is kept (as decided when
  !                  GridCalcS was written: the element routines use abs()
  !                  differences, so the order need not be reversed).
  !
  ! coordFlip(E, E1, from, to [, kind]) makes a copy of E1 in convention 'to',
  ! E1 being in convention 'from'. NOTE: first argument is output; it must not be
  ! the input. Steps, applied only where 'from' and 'to' differ:
  !   1) axes:  swap the horizontal components and transpose the first two indices;
  !   2) theta: reverse the theta index of every component;
  !   3) r:     reverse the vertical index of every component.
  ! For vectors, kind = 'field' (E, H, ...: components have a direction) also
  ! negates the theta component in step 2 and the vertical component in step 3,
  ! exactly as output_convention's apply_output_convention does; kind = 'metric'
  ! (lengths, areas, volumes) never negates anything. Scalars have no kind.
  ! This does NOTHING to the underlying grid: the output keeps a pointer to the
  ! input's grid, whose shape it no longer matches, so use it only for local
  ! computations (or with a grid in the matching convention).
  ! [AK with Claude, 2026-12-25; generalizes the original transpose-only coordFlip]

  subroutine coordFlip_rvector(E, E1, from, to, kind)

    implicit none
    type (rvector), intent(in)            :: E1
    type (rvector), intent(inout)         :: E
    type (grid_convention_t), intent(in)  :: from, to
    character(*), intent(in)              :: kind
    logical                               :: swap, rev_r, field
    integer                               :: rev_theta, sgn_theta, sgn_r

    if(.not.E1%allocated) then
       call errStop('(coordFlip_rvector) input not allocated')
    end if
    call flip_steps(from, to, kind, swap, rev_theta, rev_r, field)
    if(E%allocated) then
       call deall_rvector(E)
    end if

    if (swap) then
       allocate(E%x(size(E1%y,2),size(E1%y,1),size(E1%y,3)))
       allocate(E%y(size(E1%x,2),size(E1%x,1),size(E1%x,3)))
       allocate(E%z(size(E1%z,2),size(E1%z,1),size(E1%z,3)))
       E%nx = E1%ny; E%ny = E1%nx
       call flip_comp_r(E%x, E1%y, swap, rev_theta, rev_r)
       call flip_comp_r(E%y, E1%x, swap, rev_theta, rev_r)
    else
       allocate(E%x(size(E1%x,1),size(E1%x,2),size(E1%x,3)))
       allocate(E%y(size(E1%y,1),size(E1%y,2),size(E1%y,3)))
       allocate(E%z(size(E1%z,1),size(E1%z,2),size(E1%z,3)))
       E%nx = E1%nx; E%ny = E1%ny
       call flip_comp_r(E%x, E1%x, swap, rev_theta, rev_r)
       call flip_comp_r(E%y, E1%y, swap, rev_theta, rev_r)
    end if
    call flip_comp_r(E%z, E1%z, swap, rev_theta, rev_r)
    E%nz = E1%nz
    E%gridType = E1%gridType
    E%grid => E1%grid
    E%allocated = .true.

    if (field) then
       call flip_signs(from, to, sgn_theta, sgn_r)
       if (sgn_theta < 0) then
          if (trim(to%axes) == trim(GC_AXES_THETA_PHI)) then
             E%x = -E%x
          else
             E%y = -E%y
          end if
       end if
       if (sgn_r < 0) E%z = -E%z
    end if

    ! if the input was a temporary function output, deallocate
    if (E1%temporary) then
        call deall_rvector(E1)
    end if

  end subroutine coordFlip_rvector

  !****************************************************************************
  ! coordFlip_cvector: as coordFlip_rvector, for complex vectors (fields).
  subroutine coordFlip_cvector(E, E1, from, to, kind)

    implicit none
    type (cvector), intent(in)            :: E1
    type (cvector), intent(inout)         :: E
    type (grid_convention_t), intent(in)  :: from, to
    character(*), intent(in)              :: kind
    logical                               :: swap, rev_r, field
    integer                               :: rev_theta, sgn_theta, sgn_r

    if(.not.E1%allocated) then
       call errStop('(coordFlip_cvector) input not allocated')
    end if
    call flip_steps(from, to, kind, swap, rev_theta, rev_r, field)
    if(E%allocated) then
       call deall_cvector(E)
    end if

    if (swap) then
       allocate(E%x(size(E1%y,2),size(E1%y,1),size(E1%y,3)))
       allocate(E%y(size(E1%x,2),size(E1%x,1),size(E1%x,3)))
       allocate(E%z(size(E1%z,2),size(E1%z,1),size(E1%z,3)))
       E%nx = E1%ny; E%ny = E1%nx
       call flip_comp_c(E%x, E1%y, swap, rev_theta, rev_r)
       call flip_comp_c(E%y, E1%x, swap, rev_theta, rev_r)
    else
       allocate(E%x(size(E1%x,1),size(E1%x,2),size(E1%x,3)))
       allocate(E%y(size(E1%y,1),size(E1%y,2),size(E1%y,3)))
       allocate(E%z(size(E1%z,1),size(E1%z,2),size(E1%z,3)))
       E%nx = E1%nx; E%ny = E1%ny
       call flip_comp_c(E%x, E1%x, swap, rev_theta, rev_r)
       call flip_comp_c(E%y, E1%y, swap, rev_theta, rev_r)
    end if
    call flip_comp_c(E%z, E1%z, swap, rev_theta, rev_r)
    E%nz = E1%nz
    E%gridType = E1%gridType
    E%grid => E1%grid
    E%allocated = .true.

    if (field) then
       call flip_signs(from, to, sgn_theta, sgn_r)
       if (sgn_theta < 0) then
          if (trim(to%axes) == trim(GC_AXES_THETA_PHI)) then
             E%x = -E%x
          else
             E%y = -E%y
          end if
       end if
       if (sgn_r < 0) E%z = -E%z
    end if

    if (E1%temporary) then
        call deall_cvector(E1)
    end if

  end subroutine coordFlip_cvector

  !****************************************************************************
  ! coordFlip_rscalar: as coordFlip_rvector, for real scalars (no kind: a scalar
  ! has no direction, so only the index steps apply).
  subroutine coordFlip_rscalar(E, E1, from, to)

    implicit none
    type (rscalar), intent(in)            :: E1
    type (rscalar), intent(inout)         :: E
    type (grid_convention_t), intent(in)  :: from, to
    logical                               :: swap, rev_r, field
    integer                               :: rev_theta

    if(.not.E1%allocated) then
       call errStop('(coordFlip_rscalar) input not allocated')
    end if
    call flip_steps(from, to, 'metric', swap, rev_theta, rev_r, field)
    if(E%allocated) then
       call deall_rscalar(E)
    end if

    if (swap) then
       allocate(E%v(size(E1%v,2),size(E1%v,1),size(E1%v,3)))
       E%nx = E1%ny; E%ny = E1%nx
    else
       allocate(E%v(size(E1%v,1),size(E1%v,2),size(E1%v,3)))
       E%nx = E1%nx; E%ny = E1%ny
    end if
    call flip_comp_r(E%v, E1%v, swap, rev_theta, rev_r)
    E%nz = E1%nz
    E%gridType = E1%gridType
    E%grid => E1%grid
    E%allocated = .true.

    if (E1%temporary) then
        call deall_rscalar(E1)
    end if

  end subroutine coordFlip_rscalar

  !****************************************************************************
  ! flip_steps: which of the three steps convert 'from' to 'to'. rev_theta is the
  ! index (1 or 2) of the theta dimension in the OUTPUT layout, or 0 for none.
  subroutine flip_steps(from, to, kind, swap, rev_theta, rev_r, field)

    type (grid_convention_t), intent(in)  :: from, to
    character(*), intent(in)              :: kind
    logical, intent(out)                  :: swap, rev_r, field
    integer, intent(out)                  :: rev_theta

    call check_convention(from); call check_convention(to)
    select case (trim(kind))
    case ('field');  field = .true.
    case ('metric'); field = .false.
    case default
       call errStop('(coordFlip) kind must be ''field'' or ''metric'', got '''//trim(kind)//'''')
    end select
    swap = trim(from%axes) /= trim(to%axes)
    rev_theta = 0
    if (trim(from%theta) /= trim(to%theta)) then
       if (trim(to%axes) == trim(GC_AXES_THETA_PHI)) then
          rev_theta = 1
       else
          rev_theta = 2
       end if
    end if
    rev_r = trim(from%r) /= trim(to%r)

  end subroutine flip_steps

  !****************************************************************************
  ! flip_signs: the sign of the theta and vertical components after the flip
  subroutine flip_signs(from, to, sgn_theta, sgn_r)

    type (grid_convention_t), intent(in)  :: from, to
    integer, intent(out)                  :: sgn_theta, sgn_r

    sgn_theta = 1; sgn_r = 1
    if (trim(from%theta) /= trim(to%theta)) sgn_theta = -1
    if (trim(from%r) /= trim(to%r)) sgn_r = -1

  end subroutine flip_signs

  !****************************************************************************
  subroutine check_convention(c)

    type (grid_convention_t), intent(in)  :: c

    if ((trim(c%axes) /= trim(GC_AXES_THETA_PHI)) .and. (trim(c%axes) /= trim(GC_AXES_PHI_THETA))) &
       call errStop('(coordFlip) unknown axes '''//trim(c%axes)//''' in convention '//trim(c%name))
    if ((trim(c%theta) /= trim(GC_THETA_LAT)) .and. (trim(c%theta) /= trim(GC_THETA_COLAT))) &
       call errStop('(coordFlip) unknown theta convention '''//trim(c%theta)//''' in convention '//trim(c%name))
    if ((trim(c%r) /= trim(GC_R_DOWN)) .and. (trim(c%r) /= trim(GC_R_UP))) &
       call errStop('(coordFlip) unknown r convention '''//trim(c%r)//''' in convention '//trim(c%name))

  end subroutine check_convention

  !****************************************************************************
  ! flip_comp_r / flip_comp_c: one component, out = steps(in); out is pre-shaped.
  ! The transpose is done slice by slice exactly as in the original coordFlip.
  subroutine flip_comp_r(A, A1, swap, rev_theta, rev_r)

    real (kind=prec), dimension(:,:,:), intent(out) :: A
    real (kind=prec), dimension(:,:,:), intent(in)  :: A1
    logical, intent(in)                             :: swap, rev_r
    integer, intent(in)                             :: rev_theta
    integer                                         :: k

    if (swap) then
       do k = 1, size(A1,3)
          A(:,:,k) = transpose(A1(:,:,k))
       end do
    else
       A = A1
    end if
    if (rev_theta == 1) A = A(size(A,1):1:-1, :, :)
    if (rev_theta == 2) A = A(:, size(A,2):1:-1, :)
    if (rev_r)          A = A(:, :, size(A,3):1:-1)

  end subroutine flip_comp_r

  subroutine flip_comp_c(A, A1, swap, rev_theta, rev_r)

    complex (kind=prec), dimension(:,:,:), intent(out) :: A
    complex (kind=prec), dimension(:,:,:), intent(in)  :: A1
    logical, intent(in)                                :: swap, rev_r
    integer, intent(in)                                :: rev_theta
    integer                                            :: k

    if (swap) then
       do k = 1, size(A1,3)
          A(:,:,k) = transpose(A1(:,:,k))
       end do
    else
       A = A1
    end if
    if (rev_theta == 1) A = A(size(A,1):1:-1, :, :)
    if (rev_theta == 2) A = A(:, size(A,2):1:-1, :)
    if (rev_r)          A = A(:, :, size(A,3):1:-1)

  end subroutine flip_comp_c


end module sg_spherical	! sg_spherical
