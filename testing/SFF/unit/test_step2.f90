! Step 2 unit tests, linked against a spherical ModEM build.
!
!   test_step2 remap <grid.grd>
!       T2.5 primary1d_native_to_modem == FWD1D's .esoln path
!       (apply_output_convention native -> EGBERTKELBERT2012, then the writer's
!       transpose_12_reverse_3 with Ex <- e%y, Ey <- e%x, Ez <- e%z), bitwise,
!       on random data; and its time conjugation (target KELBERT2006).
!
!   test_step2 run <layered.prm> <source.prm> <grid.grd> <out prefix> [key=value ...]
!       primary1d_run_fwd1d with the options given, which are the fields of
!       primary1d_cfg_t: solver, source_convention, normalization, output,
!       esoln_output, surface_output, qresponse_output, fake_center (lat,lon).
!       Writes the files FWD1D writes, under the same names (T2.2-T2.4).
!
! Prints PASS/FAIL per check; exit status 1 if any check fails.
program test_step2
  use math_constants
  use GridDef
  use sg_vector
  use output_convention
  use Primary1D
  implicit none

  character(len=512) :: what
  integer            :: nfail = 0

  call get_command_argument(1, what)
  select case (trim(what))
  case ('remap')
     call t_remap()
  case ('run')
     call t_run()
  case default
     write(0,*) 'usage: test_step2 remap <grid.grd> | run <layered.prm> <source.prm> <grid.grd> <prefix> [key=value ...]'
     call exit(2)
  end select

  if (nfail > 0) then
     write(*,'(a,i0,a)') 'test_step2: ', nfail, ' check(s) FAILED'
     call exit(1)
  end if
  write(*,'(a)') 'test_step2: all checks passed'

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

  logical function same_c(a, b)
    complex(kind=prec), intent(in) :: a(:,:,:), b(:,:,:)
    same_c = all(shape(a) == shape(b))
    if (same_c) same_c = all(a == b)
  end function same_c

  ! FWD1D's transpose_12_reverse_3: B(j,i,n3+1-k) = A(i,j,k)
  function t12r3(A) result(B)
    complex(8), intent(in)  :: A(:,:,:)
    complex(8), allocatable :: B(:,:,:)
    integer :: i1, i2, i3, n3
    n3 = size(A,3)
    allocate(B(size(A,2),size(A,1),n3))
    do i3 = 1,n3
       do i2 = 1,size(A,2)
          do i1 = 1,size(A,1)
             B(i2,i1,n3+1-i3) = A(i1,i2,i3)
          end do
       end do
    end do
  end function t12r3

  subroutine fill(c)
    complex(kind=prec), intent(inout) :: c(:,:,:)
    real(kind=prec), allocatable      :: a(:,:,:), b(:,:,:)
    allocate(a(size(c,1),size(c,2),size(c,3)), b(size(c,1),size(c,2),size(c,3)))
    call random_number(a); call random_number(b)
    c = cmplx(a - 0.5d0, b - 0.5d0, kind=prec)
  end subroutine fill

  subroutine t_remap()
    character(len=512)        :: grdfile
    type(grid_t), target      :: g
    type(cvector)             :: E0, E, H, Emt
    type(output_convention_t) :: native, target_conv
    ! create_cvector's gridType is character(len=80), not assumed length
    character(len=80)         :: gtype(2)
    integer                   :: it

    call get_command_argument(2, grdfile)
    call read_grid(g, trim(grdfile))
    native = native_convention('S1')
    gtype(1) = EDGE; gtype(2) = FACE

    do it = 1, 2
       call create_cvector(g, E0, gtype(it))
       call fill(E0%x); call fill(E0%y); call fill(E0%z)

       ! FWD1D: apply_output_convention to EGBERTKELBERT2012, then the writer
       target_conv = EGBERTKELBERT2012
       E = E0; H = E0
       call apply_output_convention(H, E, native, target_conv)
       call primary1d_native_to_modem(E0, Emt, native, target_conv)
       call check('T2.5 remap == FWD1D .esoln path, Ex ('//trim(gtype(it))//')', same_c(Emt%x, t12r3(E%y)))
       call check('T2.5 remap == FWD1D .esoln path, Ey ('//trim(gtype(it))//')', same_c(Emt%y, t12r3(E%x)))
       call check('T2.5 remap == FWD1D .esoln path, Ez ('//trim(gtype(it))//')', same_c(Emt%z, t12r3(E%z)))
       call check('T2.5 remap dims nx,ny,nz ('//trim(gtype(it))//')', &
            Emt%nx == E0%ny .and. Emt%ny == E0%nx .and. Emt%nz == E0%nz)

       ! a target with the other time convention: conjugated as well
       target_conv = EGBERTKELBERT2012; target_conv%time_convention = TIME_POSITIVE
       E = E0; H = E0
       call apply_output_convention(H, E, native, target_conv)
       call primary1d_native_to_modem(E0, Emt, native, target_conv)
       call check('T2.5 remap conjugates for PLUS_IWT ('//trim(gtype(it))//')', &
            same_c(Emt%x, t12r3(E%y)) .and. same_c(Emt%y, t12r3(E%x)) .and. same_c(Emt%z, t12r3(E%z)))

       call deall_cvector(E0); call deall_cvector(E); call deall_cvector(H); call deall_cvector(Emt)
    end do
  end subroutine t_remap

  subroutine t_run()
    character(len=512)     :: layered, source, grdfile, prefix, arg, key, val
    type(grid_t), target   :: g
    type(primary1d_cfg_t)  :: cfg
    integer                :: i, eq

    call get_command_argument(2, layered)
    call get_command_argument(3, source)
    call get_command_argument(4, grdfile)
    call get_command_argument(5, prefix)
    cfg%source_file = source           ! a source file: 'auto' resolves to LWS
    cfg%output      = 'modem'
    do i = 6, command_argument_count()
       call get_command_argument(i, arg)
       eq = index(arg, '=')
       if (eq == 0) then
          write(0,*) 'test_step2: expected key=value, got ', trim(arg); call exit(2)
       end if
       key = arg(1:eq-1); val = arg(eq+1:)
       select case (trim(key))
       case ('solver');            cfg%solver = val
       case ('source_convention'); cfg%source_convention = val
       case ('normalization');     cfg%normalization = val
       case ('output');            cfg%output = val
       case ('esoln_output');      cfg%esoln_output = val
       case ('surface_output');    read(val,*) cfg%surface_output
       case ('qresponse_output');  read(val,*) cfg%qresponse_output
       case ('fake_center')
          cfg%fake_center = .true.
          read(val,*) cfg%fake_center_lat, cfg%fake_center_lon
       case default
          write(0,*) 'test_step2: unknown key ', trim(key); call exit(2)
       end select
    end do

    call read_grid(g, trim(grdfile))
    call primary1d_run_fwd1d(cfg, trim(layered), trim(source), g, trim(prefix))
    call check('T2.2 primary1d_run_fwd1d completed', .true.)
  end subroutine t_run

end program test_step2
