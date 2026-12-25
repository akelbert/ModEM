! T0.4: compute every GridCalc metric element for a ModEM model grid and dump
! them, unformatted stream, to a file. Built against the pristine baseline and
! against the working tree; the two dumps must be identical (cmp).
! usage: t04_metrics <model.rho> <out.bin>
program t04_metrics
  use GridDef
  use sg_vector
  use sg_scalar
  use ModelSpace
  use GridCalc
  implicit none
  type(grid_t)          :: grid0, grid
  type(airLayers_t)     :: airLayers
  type(modelParam_t)    :: sigma
  type(rvector)         :: vE, lE, sE, vF, lF, sF
  type(rscalar)         :: vN, vC
  character(len=512)    :: cfile, ofile

  call get_command_argument(1, cfile)
  call get_command_argument(2, ofile)
  call read_modelParam(grid0, airLayers, sigma, trim(cfile))
  ! the solver computes the elements on its copy_grid of the grid as read
  call copy_grid(grid, grid0)

  call EdgeLength(grid, lE)
  call FaceLength(grid, lF)
  call EdgeArea(grid, sE)
  call FaceArea(grid, sF)
  call EdgeVolume(grid, vE)
  call FaceVolume(grid, vF)
  call NodeVolume(grid, vN)
  call CellVolume(grid, vC)

  open(10, file=trim(ofile), access='stream', form='unformatted', status='replace')
  call dumpv(lE); call dumpv(lF); call dumpv(sE); call dumpv(sF)
  call dumpv(vE); call dumpv(vF)
  write(10) shape(vN%v), vN%v
  write(10) shape(vC%v), vC%v
  close(10)
  write(*,'(a,3i6)') 't04_metrics: grid nx ny nz = ', grid%nx, grid%ny, grid%nz

contains

  subroutine dumpv(V)
    type(rvector), intent(in) :: V
    write(10) shape(V%x), V%x, shape(V%y), V%y, shape(V%z), V%z
  end subroutine dumpv

end program t04_metrics
