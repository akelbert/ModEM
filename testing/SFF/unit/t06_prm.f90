! T0.6: read global1d .prm files and print every parameter value.
! Built twice by build_unit_gnu.sh: inside ModEM (GlobalModelSpace) and against
! the standalone ModEM-global1d sources (-DGLOBAL1D_REF, module ModelSpace).
! The two outputs must be identical.
! usage: t06_prm <layered|source> <file.prm> <out.txt>
program t06_prm
#ifdef GLOBAL1D_REF
  use ModelSpace
#else
  use GlobalModelSpace
#endif
  implicit none
  type(modelParam_t)   :: P, Pimag
  character(len=512)   :: kind, cfile, ofile
  real(8), allocatable :: v(:), vi(:)
  integer              :: n, i

  call get_command_argument(1, kind)
  call get_command_argument(2, cfile)
  call get_command_argument(3, ofile)

  if (trim(kind) == 'source') then
     call read_modelParam(P, trim(cfile), Pimag)
  else
     call read_modelParam(P, trim(cfile))
  end if
  n = count(P%c%exists)
  allocate(v(n))
  call getParamValues_modelParam(P, v)
  open(10, file=trim(ofile), status='replace')
  write(10,'(a,i0)') 'n = ', n
  if (trim(kind) == 'source') then
     allocate(vi(n))
     call getParamValues_modelParam(Pimag, vi)
     do i = 1, n
        write(10,'(i6,2es26.17)') i, v(i), vi(i)
     end do
  else
     do i = 1, n
        write(10,'(i6,es26.17)') i, v(i)
     end do
  end if
  close(10)
end program t06_prm
