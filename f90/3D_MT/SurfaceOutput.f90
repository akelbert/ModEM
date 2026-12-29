! *****************************************************************************
! SurfaceOutput: the E and H fields of every transmitter at the Earth's
! surface, written as ASCII files in the 14-column format of the 1D primary's
! surface files (primary_surface_output in &primary1d; FWD1D.f90 in global1d).
!
! Turned on by surface_output = .true. in &forward (UserCtrl.f90). One file
! per period and mode:
!
!     <stem>.T<iTx, 2 digits>.mode<iPol, 2 digits>.surface
!
! where <stem> is the EM solution file name (wFile_EMsoln) without its
! extension, or the predicted data file name if no EM solution file is named.
! Each file has two header lines and one line per lateral cell, north to south
! and west to east (the order of the primary's surface files):
!
!     lat_deg lon_deg  Re(Hr) Im(Hr) Re(Hth) Im(Hth) Re(Hph) Im(Hph)
!                      Re(Er) Im(Er) Re(Eth) Im(Eth) Re(Eph) Im(Eph)
!
! The fields are those of the solution vector (the total field of a -F or -E
! run), in its units and in the time convention of the build (ISIGN). They are
! evaluated at the centre of each surface cell (z = 0) by the interpolation
! the data functionals use (EMfieldInterp.f90), so that a site placed at a
! cell centre predicts the same values:
!
!   * Eth, Eph: EinterpSetUp at z = 0, the mean of the two surface edges of the
!     cell (Eth = -Ex, Eph = +Ey: x points north, y east).
!   * Er: EinterpSetUp at the centre of the top Earth layer, the mean of the
!     four vertical edges of the cell (Er = -Ez: z points down). It is the
!     Earth-side value, small for an induced field; the air-side Er is not
!     written. (The 1D primary writes Er = 0 at the surface.)
!   * Hr, Hth, Hph: BfromESetUp at z = 0 (the field data's B), divided by
!     MU_0: Hr = -Bz/MU_0, Hth = -Bx/MU_0, Hph = +By/MU_0.
!     Hr is the flux through the surface face; Hth and Hph are averaged over
!     the faces half a cell above and below the surface (in a halfspace they
!     differ from the 1D primary's, exact at r = R_earth, by ~1e-3).
!
! Spherical build only: the lateral coordinates are written as latitude and
! longitude in degrees.
! *****************************************************************************
module SurfaceOutput

  use math_constants
  use utilities,       only: errStop, FindStr
  use GridCalc,        only: gridCoords
  use GridDef,         only: grid_t
  use sg_sparse_vector
  use EMfieldInterp,   only: EinterpSetUp, BfromESetUp
  use SolnSpace,       only: solnVectorMTX_t
  use transmitters,    only: txDict

  implicit none
  private

  public :: write_surface_fields, surface_file_stem

contains

  ! the stem of the surface file names: the EM solution file name without its
  ! extension, else the predicted data file name without its extension
  function surface_file_stem(esoln_file, data_file) result(stem)
    character(*), intent(in) :: esoln_file, data_file
    character(len=len(esoln_file)+len(data_file)) :: stem
    integer :: idot, islash

    if (len_trim(esoln_file) > 1) then
       stem = esoln_file
    else
       stem = data_file
    end if
    idot = index(stem, '.', back=.true.)
    islash = max(index(stem, '/', back=.true.), index(stem, '\', back=.true.))
    if (idot > islash + 1) stem = stem(1:idot-1)
  end function surface_file_stem


  ! write the surface fields of every transmitter and mode of eAll; tags
  ! (optional) are the transmitters' .esoln header tags, copied to the header
  subroutine write_surface_fields(eAll, stem, tags)
    type(solnVectorMTX_t), intent(in)       :: eAll
    character(*), intent(in)                :: stem
    character(len=20), intent(in), optional :: tags(:)

    type(grid_t), pointer :: grid
    type(sparsevecc)      :: Lex, Ley, Lez, Lbx, Lby, Lbz
    complex(kind=prec), allocatable :: F(:,:,:,:)   ! (nx, ny, 6, nPol): Hr Hth Hph Er Eth Eph
    real(kind=prec)       :: x(3), xz(3), omega
    integer               :: iTx, iPol, nPol, ix, iy, k, ios, iou
    character(len=512)    :: fname
    character(len=20)     :: tag
    character(len=14)     :: period_str
    character(len=16)     :: tconv

    if (FindStr(gridCoords, SPHERICAL) <= 0) then
       call errStop('surface_output = .true. requires the spherical build (-DBUILD_SPHERICAL=ON)')
    end if
    if (.not. eAll%allocated) then
       call errStop('surface_output: there is no EM solution to write')
    end if
    if (ISIGN > 0) then
       tconv = 'exp(+i\omega t)'
    else
       tconv = 'exp(-i\omega t)'
    end if

    do iTx = 1, eAll%nTx
       if (.not. eAll%solns(iTx)%allocated) then
          call errStop('surface_output: the EM solution of a transmitter is not available on this process')
       end if
       grid => eAll%solns(iTx)%grid
       nPol = eAll%solns(iTx)%nPol
       omega = txDict(iTx)%omega
       allocate(F(grid%nx, grid%ny, 6, nPol))

       ! the interpolation coefficients of each cell, once for all modes
       do iy = 1, grid%ny
          do ix = 1, grid%nx
             x  = (/ grid%xCenter(ix), grid%yCenter(iy), grid%zEdge(grid%nzAir+1) /)
             xz = (/ grid%xCenter(ix), grid%yCenter(iy), grid%zCenter(grid%nzAir+1) /)
             call BfromESetUp(grid, omega, x, 3, Lbz)
             call BfromESetUp(grid, omega, x, 1, Lbx)
             call BfromESetUp(grid, omega, x, 2, Lby)
             call EinterpSetUp(grid, xz, 3, Lez)
             call EinterpSetUp(grid, x, 1, Lex)
             call EinterpSetUp(grid, x, 2, Ley)
             do iPol = 1, nPol
                F(ix,iy,1,iPol) = -dotProd_noConj_scvector_f(Lbz, eAll%solns(iTx)%pol(iPol))/MU_0
                F(ix,iy,2,iPol) = -dotProd_noConj_scvector_f(Lbx, eAll%solns(iTx)%pol(iPol))/MU_0
                F(ix,iy,3,iPol) =  dotProd_noConj_scvector_f(Lby, eAll%solns(iTx)%pol(iPol))/MU_0
                F(ix,iy,4,iPol) = -dotProd_noConj_scvector_f(Lez, eAll%solns(iTx)%pol(iPol))
                F(ix,iy,5,iPol) = -dotProd_noConj_scvector_f(Lex, eAll%solns(iTx)%pol(iPol))
                F(ix,iy,6,iPol) =  dotProd_noConj_scvector_f(Ley, eAll%solns(iTx)%pol(iPol))
             end do
          end do
       end do

       tag = ''
       if (present(tags)) then
          if (iTx <= size(tags)) tag = tags(iTx)
       end if
       write(period_str,'(f14.3)') txDict(iTx)%period
       do iPol = 1, nPol
          write(fname,'(a,a,i2.2,a,i2.2,a)') trim(stem), '.T', iTx, '.mode', iPol, '.surface'
          open(newunit=iou, file=trim(fname), status='replace', form='formatted', iostat=ios)
          if (ios /= 0) call errStop('surface_output: cannot open '//trim(fname))
          write(iou,'(a)') '# ModEM SURFACE fields (r=R_earth, cell centres) for period '// &
               trim(adjustl(period_str))//' secs, mode '//trim(itoa2(iPol))// &
               '. FIELD=solution time='//trim(tconv)//' SOURCE='//trim(adjustl(tag))
          write(iou,'(a)') '# lat_deg lon_deg  Re(Hr) Im(Hr) Re(Hth) Im(Hth) Re(Hph) Im(Hph)'// &
               '  Re(Er) Im(Er) Re(Eth) Im(Eth) Re(Eph) Im(Eph)'
          do ix = grid%nx, 1, -1
             do iy = 1, grid%ny
                write(iou,'(2f11.4,12es16.7)') grid%xCenter(ix), grid%yCenter(iy), &
                     (real(F(ix,iy,k,iPol)), aimag(F(ix,iy,k,iPol)), k = 1, 6)
             end do
          end do
          close(iou)
       end do
       write(*,'(a,i0,a,i0,a)') ' Wrote the surface fields of period ', iTx, ' (', nPol, &
            ' modes) to '//trim(stem)//'.T*.mode*.surface'
       deallocate(F)
    end do

    call deall_sparsevecc(Lex); call deall_sparsevecc(Ley); call deall_sparsevecc(Lez)
    call deall_sparsevecc(Lbx); call deall_sparsevecc(Lby); call deall_sparsevecc(Lbz)

  contains

    function itoa2(n) result(s)
      integer, intent(in) :: n
      character(len=8)    :: s
      write(s,'(i2.2)') n
    end function itoa2

  end subroutine write_surface_fields

end module SurfaceOutput
