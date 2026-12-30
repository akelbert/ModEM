!   Derived from file_io.f90, with some additions to make
!   this more like Modular2D IO, but at the same time to allow
!   previously used 3D files formats to be handled.
!   Modified by Egbert, Nov. 2007, following previous modifications
!    to codes originally written by Kush Tandon.
!
!   Comments following are from file_io:
!   CHANGES FROM KUSH VERION:
!    1) Input is input, does not ever compare to
!   expected array sizes etc.  (as it was the input routine can only be
!    used when you already know sizes; it's useful to be able to just read the
!    file;  any consistency checking is kept separate.
!    2)  comments cleaned up
!    3) nMode is fixed at 2 ... if we get more general, this will all
!      have to be changed anyway.
!    4)  order of arguments changed most places
!    5)  got rid of routine for closing files: one executable stmt, make no sense
!    6)  BC IO only supported for BC data type: these routines don't
!        need to know about type excite
!    7) eliminate skipping and rewinding for output routines: in general
!         this makes no sense for writing a sequential binary file!
!      NOTE: we might want to at least allow the option to just read the next
!       records, assuming that the file is positioned correctly (as it will
!        be in all applications we now have)
!    8) format of impedance file changed: all site locations are in a second header
!          record, all impedances for one frequency are in one sequential record
!
!   Modified by Kelbert, Apr. 2018 to add IO routines for RHS E-fields.
!   To achieve joint inversion generality in the future, replaced ModeNames
!   which were hardcoded to Ex, Ey by Pol_name(:), now stored in EMsoln & EMrhs.
!   And of course we can and should now use read_cvector/write_cvector instead
!   (this is not fixed yet). Ideally, convert everything to NetCDF or similar.

! *****************************************************************************
module ioAscii
  ! This module contains io routines for boundary nodes,
  ! electric field solutions, impedances, and solver diagnostics

  use griddef
  use math_constants
  use emsolve3d
  use dataspace
  use datafunc ! for data types
  use ForwardSolver, only: solnVectorMTX_t
  use transmitters
  use receivers
  use datatypes

  implicit none

  public                   :: FileReadInit, FileWriteInit
  public                   :: ZfileReadInit, ZfileWriteInit
  public                   :: BCfileRead, BCfileWrite
  public                   :: EfileRead, EfileWrite
  public                   :: DfileWrite
  public                   :: ZfileRead, ZfileWrite
  public                   :: write_solnVectorMTX
  public                   :: read_solnVectorMTX

Contains

  ! ***************************************************************************
  ! open file, read header record; used for reading header of
  !     all output files except impedance ... this just reads, returns
  !     what is in header.  Check consistency elsewhere if desired.
  !    If you don't want to check consistency, or get the header info,
  !    just open the file directly, don't use this routine!
   subroutine FileReadInit(inFile,ioNum,fileGrid,filePer,fileMode,fileVersion,ios)

    implicit none
    !  file name and iouint
    character (len=80), intent(in)              :: inFile
    integer, intent(in)                 	:: ioNum

    !  file header contents
    character (len=20), intent(out)             :: fileVersion
    type (grid_t), intent(inout)             :: fileGrid
    integer, intent(out)                        :: filePer
    integer, intent(out)                        :: fileMode
    integer, intent(out)                        :: ios
    integer (kind=4)                            :: filePer4,fileMode4,nx,ny,nz,nzAir

    open (unit=ioNum,file=inFile,status='old', form ='unformatted',iostat=ios)

    IF( ios/=0) THEN
       WRITE(0,*) 'Error opening file: ', inFile
    else
       ! read the header
       read(ioNum) fileVersion, filePer4, fileMode4, &
	nx, ny, nz, nzAir, &
	fileGrid%ox, fileGrid%oy, fileGrid%oz, fileGrid%rotdeg

	   ! convert integer*4 to default integer precision
	   filePer = int(filePer4)
	   fileMode = int(fileMode4)
	   fileGrid%nx = int(nx)
	   fileGrid%ny = int(ny)
	   fileGrid%nz = int(nz)
	   fileGrid%nzAir = int(nzAir)

       ! the basic grid information is also stored in the header
       ! (don't we need to allocate first???)
       ! NM: Yes we do

       call create_grid(fileGrid%nx,fileGrid%ny,fileGrid%nzAir,fileGrid%nz-fileGrid%nzAir,fileGrid)
       
       read(ioNum) fileGrid%dx
       read(ioNum) fileGrid%dy
       read(ioNum) fileGrid%dz

       ! the time convention of the fields: ISIGN_TAG in the last 2 characters of the
       ! version field ('+1'); none = e^{-i*omega*t} (every file older than the tag)
       call check_file_isign(fileVersion(19:20), inFile)

    endif
    return
    end subroutine FileReadInit

  ! ***************************************************************************
  ! the time convention of a field file, from its tag: '+1' is e^{+i*omega*t};
  ! no tag (blank) is e^{-i*omega*t}. A file in the other convention than this
  ! build's ISIGN stops the run: regenerate it with this build.
  function file_isign(tag) result(s)
    character(len=*), intent(in) :: tag
    integer                      :: s
    if (trim(adjustl(tag)) == '+1') then
       s = +1
    else
       s = -1
    end if
  end function file_isign

  subroutine check_file_isign(tag, fname)
    character(len=*), intent(in) :: tag, fname
    character(len=200)           :: msg
    if (file_isign(tag) /= ISIGN) then
       write(msg,'(a,i0,a,i0,a)') 'the fields are in e^{', file_isign(tag), &
           ' i omega t} but this build uses ISIGN = ', ISIGN, '; regenerate the file with this build'
       write(0,*) 'Error reading ', trim(fname), ': ', trim(msg)
       call errStop('time convention (ISIGN) of '//trim(fname)//' differs from this build''s')
    end if
  end subroutine check_file_isign

  !**********************************************************************
  ! check consistency between grids, number of periods
  subroutine CheckgridConsist(runGrid, fileGrid, nPer, filePer, ier)
    type (grid_t), intent(in)         :: fileGrid, runGrid
    integer, intent(in)			:: nPer, filePer
    integer, intent(out)		:: ier
    logical				:: ok = .true.

    ier = 0
    ok = ok .and. fileGrid%nx .eq. runGrid%nx
    ok = ok .and. fileGrid%ny .eq. runGrid%ny
    ok = ok .and. fileGrid%nz .eq. runGrid%nz
    ok = ok .and. fileGrid%nzAir .eq. runGrid%nzAir
    if(.not. ok) then
       write(0,*) 'Mismatch in grid size '
       ier = -1
    endif
    ok = ok .and. fileGrid%ox .eq. runGrid%ox
    ok = ok .and. fileGrid%oy .eq. runGrid%oy
    ok = ok .and. fileGrid%oz .eq. runGrid%oz
    if(.not. ok) then
       write(0,*) 'Mismatch in grid origin'
       ier = -1
    endif

    if(fileGrid%rotdeg /= runGrid%rotdeg) then
       write(0,*) 'Mismatch in grid rotation'
       ier = -1
    endif

    if(nPer /= filePer) then
       write(0,*) 'Mismatch in number of periods'
       ier = -1
    endif

  end subroutine CheckGridConsist

  ! ***************************************************************************
  !  open MT impedance file and read header (no reason for consistency check!)
  subroutine ZfileReadInit(inFile, ioNum, nPer, nSites, sites, ifBzTF,ios)

    implicit none
    !  input file name and io unit number
    character (len=80), intent(in)		:: inFile
    integer, intent(in)				:: ioNum

    ! output info from header
    integer, intent(out)			:: nPer
    integer, intent(out)			:: nSites
    integer, intent(out)			:: ios
    logical, intent(out)			:: ifBzTF
    real(kind=prec), pointer, dimension(:,:) :: sites

    integer		:: k

    open (unit=ioNum,file=inFile,status='old', form ='unformatted',&
         iostat=ios)

    if( ios/=0) then
       write(0,*) 'Error opening file in ZfileReadInit: ', inFile
    endif

    ! read the header  ... why no version here?????
    read(ioNum) nPer, nSites, ifBzTF

    !  read in site locations
    allocate(sites(3,nSites))
    read(ioNum) (sites(:,k),k=1,nSites)

  end subroutine ZfileReadInit

  ! ***************************************************************************
  ! write header for MT_fwd output files (except impedance file)
  subroutine FileWriteInit(version, outFile, ioNum, inGrid, nPer, nMode,ios)

    implicit none
    character (len=20), intent(in)		:: version
    ! the version of the software in use
    character (len=80), intent(in)		:: outFile
    ! the filename
    type(grid_t), intent(in)			:: inGrid
    integer, intent(in)				:: nPer
    integer, intent(in)				:: nMode
    integer, intent(in)				:: ioNum
    integer, intent(out)			:: ios
    character (len=20)				:: v

    ! the time convention: ISIGN = +1 is tagged '+1' in the last 2 characters of
    ! the version field (ISIGN = -1 is untagged, so those files are as before)
    v = version
    if (ISIGN > 0) v(19:20) = '+1'

    open (unit=ioNum,file=outFile,STATUS='unknown', form ='unformatted',&
         iostat=ios)

    if( ios/=0) then
       write(0,*) 'Error opening file in FileWriteInit: ', outFile
    else
       ! write the header (contains the basic information for the forward
       ! modeling). the header is 4 lines
       write(ioNum) v,int(nPer,4),int(nMode,4),int(inGrid%nx,4),int(inGrid%ny,4),int(inGrid%nz,4),int(inGrid%nzAir,4), &
       inGrid%ox, inGrid%oy, inGrid%oz, inGrid%rotdeg
       write(ioNum) inGrid%dx
       write(ioNum) inGrid%dy
       write(ioNum) inGrid%dz
    endif
  end subroutine FileWriteInit

  ! ***************************************************************************
  ! write header for MT impedance file ... why no version?????
  subroutine ZfileWriteInit(inFile, ioNum, nPer, nSites, sites, ifBzTF,ios)

    implicit none
    ! file name and io unit
    character (len=80), intent(in)		:: inFile
    integer, intent(in)				:: ioNum

    ! header contents
    integer, intent(in)				:: nPer,nSites
    logical, intent(in)				:: ifBzTF
    real(kind=prec), intent(inout)	:: sites(3,nSites)

    !  iostatus
    integer, intent(out)			:: ios

    ! local variables
    integer	:: k

    open (unit=ioNum,file=inFile,status='unknown', form ='unformatted',&
         iostat=ios)

    if( ios/=0) then
       write(0,*) 'Error opening file in ZfileWriteInit: ', inFile
    else
       ! write the header
       write(ioNum) nPer, nSites, ifBzTF
    endif

    write(ioNum) (sites(:,k),k=1,nSites)

  end subroutine ZfileWriteInit

  ! ***************************************************************************
  ! read BCs for one mode, frequency; open unit ioNum first ...
  subroutine BCfileRead(ioNum, ifreq, imode, fileOmega, inBC)

    implicit none
    integer, intent(in)				:: ioNum,ifreq,imode

    real (kind=prec), intent(out)			:: fileOmega
    type (cboundary), intent(inout)		:: inBC

    !  local variables
    integer					:: nRecSkip, iskip
!    integer					:: iskip

    !  following could be optional oututs
    integer				:: fileIfreq, fileMode
    character (len = 20)            	:: ModeName

    !  hard code number of modes for now
    integer		:: nMode = 2

    ! calculate number of records before the header for this frequency/mode
    nRecSkip = ((ifreq-1)*nMode+(imode-1))*13+4

    ! rewind file, and skip to header record
    rewind(ioNum)
    do iskip = 1,nRecSkip
       read(ioNum)
    enddo

    ! read the frequency header - 1 record
    read(ioNum) fileOmega, fileIfreq, fileMode, ModeName

    ! read BC data for one frequency/mode - 12 records
    read(ioNum) inBC%xYMax
    read(ioNum) inBC%zYMax
    read(ioNum) inBC%xYMin
    read(ioNum) inBC%zYMin
    read(ioNum) inBC%yXMax
    read(ioNum) inBC%zXMax
    read(ioNum) inBC%yXMin
    read(ioNum) inBC%zXMin
    read(ioNum) inBC%xZMin
    read(ioNum) inBC%yZMin
    read(ioNum) inBC%xZMax
    read(ioNum) inBC%yZMax

  end subroutine BCfileRead

  ! ***************************************************************************
  ! write BCs for one mode, frequency; open unit ioNum first ...
  !  Note: for a sequential binary file skipping around makes no sense in general
  !   Just write next record (only thing that works, as far as I know!)
  subroutine BCfileWrite(ioNum, Omega, iFreq, iMode, ModeName, outBC)

    implicit none
    real (kind=prec), intent(in)	:: Omega
    integer, intent(in)				:: ioNum
    integer, intent(in)				:: ifreq,imode
    character (len=20), intent(in)		:: ModeName
    type (cboundary), intent(inout)		:: outBC

    ! write the frequency header - 1 record
    write(ioNum) Omega, iFreq, iMode, ModeName

    ! write the BC data - 12 records
    write(ioNum) outBC%xYMax
    write(ioNum) outBC%zYMax
    write(ioNum) outBC%xYMin
    write(ioNum) outBC%zYMin
    write(ioNum) outBC%yXMax
    write(ioNum) outBC%zXMax
    write(ioNum) outBC%yXMin
    write(ioNum) outBC%zXMin
    write(ioNum) outBC%xZMin
    write(ioNum) outBC%yZMin
    write(ioNum) outBC%xZMax
    write(ioNum) outBC%yZMax

  end subroutine BCfileWrite

  ! ***************************************************************************
  ! read electric field solution for one mode, frequency; open unit ioNum first ...
  subroutine EfileRead(ioNum, nRecSkip, fileOmega, inE)

    implicit none
    integer, intent(in)             :: ioNum,nRecSkip !ifreq,imode
    type (cvector), intent(inout)       :: inE
    real (kind=prec), intent(out)   :: fileOmega

    !  local variables
    !integer                 :: nRecSkip, iskip
    integer                    :: iskip

    !  following could be optional oututs
    integer (kind=4)        :: fileIfreq, fileMode
    character (len = 20)                :: ModeName

    !  hard code number of modes for now
    !integer     :: nMode = 2

    ! calculate number of records before the header for this frequency/mode
    !nRecSkip = ((ifreq-1)*nMode+(imode-1))*4+4

    ! rewind the file, skip to header record
    rewind(ioNum)
    do iskip = 1,nRecSkip
       read(ioNum)
    enddo

    ! read frequency header - 1 record
    read(ioNum) fileOmega, fileIfreq, fileMode, ModeName
    write(0,*) fileOmega, fileIfreq, fileMode, ModeName

    ! read electrical field data - 3 records
    read(ioNum) inE%x
    read(ioNum) inE%y
    read(ioNum) inE%z

  end subroutine EfileRead


  ! ***************************************************************************
  ! write electrical field solution for one frequency/mode
  !    ... again no sense to skipping, rewinding for sequential binary write
  subroutine EfileWrite(ioNum,Omega, iFreq, iMode, ModeName, outE)

    implicit none
    real (kind=prec), intent(in)	:: Omega
    integer, intent(in)				:: ioNum,iFreq,iMode
    character (len=20), intent(in)		:: ModeName
    type (cvector), intent(in)			:: outE

    ! write the frequency header - 1 record
    write(ioNum) Omega, int(iFreq,4), int(iMode,4),ModeName

    ! write the electrical field data - 3 records
    write(ioNum) outE%x
    write(ioNum) outE%y
    write(ioNum) outE%z

  end subroutine EfileWrite

  ! ***************************************************************************
  ! read impedances for nSites for one frequency
  subroutine ZfileRead(ioNum,ifreq,ifBzTF,nSites,Z,fileOmega)

    implicit none
    integer, intent(in)				:: ioNum,iFreq
    logical, intent(in)				:: ifBzTF
    integer, intent(in)				:: nSites
    complex (kind=prec), intent(out)	:: Z(3,2,nSites)
    real (kind=prec), intent(out)	:: fileOmega

    integer					:: nRecSkip,fileIfreq
    integer					:: iskip,i,j,k

    ! rewind file, skip past records for other frequencies
    nRecSkip = ifreq*2
    rewind(ioNum)
    do iskip = 1,nRecSkip
       read(ioNum)
    enddo

    ! read the frequency header - 1 record
    read(ioNum) fileOmega, fileIfreq

    if (ifBzTF) then
        read(ioNum) Z
    else
        read(ioNum)(((Z(i,j,k),i=1,2),j=1,2),k=1,nSites)
    end if

  end subroutine ZfileRead

  ! ***************************************************************************
  ! writes impedances for nSites for one frequency
  subroutine ZfileWrite(ioNum,Omega,ifreq,nSites,Z,ifBzTF)
  !   NOTE: impedances are stored in real dataVec structure:
  !    first dimension is mode, second component (real/imag for
  !     two impedance components + BzTF  ... rows and
  !     columns are switched compared to usual impedance
  !     storage.  Output in the usual way


    implicit none
    integer, intent(in)				:: ioNum
    real (kind=prec), intent(in)	:: Omega
    integer, intent(in)				:: ifreq
    integer, intent(in)				:: nSites
    real (kind=prec), intent(in)	:: Z(2,6,nSites)
    logical, intent(in)				:: ifBzTF
    integer					:: i,j,k,nComp

    ! write the frequency header - 1 record
    write(ioNum) Omega, iFreq

    if (ifBzTF) then
       nComp = 6
    else
       nComp = 4
    endif

    write(ioNum) (((Z(i,j,k),j=1,nComp),i=1,2),k=1,nSites)

  end subroutine ZfileWrite

  ! ***************************************************************************
  ! writes solution diagnostics from unit opened by FileWriteInit. The prefix D
  ! is for diagnostics.
  subroutine DfileWrite(ioNum,Omega, iFreq, iMode, ModeName,solverDiag)

    implicit none
    real (kind=prec), intent(in)		:: Omega
    integer, intent(in)				:: ifreq,imode
    character (len=20), intent(in)		:: ModeName
    integer, intent(in)				:: ioNum
    type(emsolve_diag), intent(in)		:: solverDiag
    integer					:: nRecSkip, nMode
    integer					:: iskip
    integer					:: i, j

    ! write the frequency header - 1 record
    write(ioNum) Omega, iFreq, iMode, ModeName

    ! write the solution diagnostics - 3 records
    write(ioNum) solverDiag%nIterTotal, solverDiag%nDivCor
    write(ioNum) (solverDiag%EMrelErr(i),i = 1,solverDiag%nIterTotal)
    write(ioNum) ((solverDiag%divJ(i,j), i = 1,2), j = 1,solverDiag%nDivCor)

    !  why no output of divcor convergence?

  end subroutine DfileWrite ! DfileWrite

!*******************************************************************************
!*******************************************************************************
!*******************************************************************************
!   Addtional routines, to allow greater compatability with Modular2D
!    code structure
!*******************************************************************************
!*******************************************************************************
!*******************************************************************************
!******************************************************************
      subroutine read_solnVectorMTX(Larg_Grid,eAll,cfile)

      ! reads an array of solution vectors for all transmitters & subgrids
      ! currently uses the old binary format; will switch to NetCDF when
      ! time allows
      ! this SHOULD initialize the transmitter dictionary and the grids, as needed
      ! but currently it can only work if these are pre-allocated and the same
	  
	  !NM: "this SHOULD initialize the ...", That will not work for the nested modelling and in case of Joint inversion.
	  ! Also, the large_grid is initialized based on what we have in the E-file. Thus, the first thing to do is to read the meta data from the file,
	  ! initialize both the large_grid and corrsponding solution vectors based on the number of Tx present in the file and NOT in the txDic!

      character(*), intent(in)                    :: cfile
      type(solnVectorMTX_t), intent(inout)        :: eAll
      type(grid_t), intent(inout)            :: Larg_Grid

      !   local variables
      integer           :: j,k,nMode = 2, ios,ig,cdot,filePer
      integer           :: iTx,nTx,nRecSkip
      character (len=3)         :: igchar
      character (len=20)        :: version = ''
      character (len=200)       :: fn_input
      real (kind=prec)   :: omega

      fn_input = trim(cfile)

      write(*,*) 'Reading E-fields from file: ',trim(fn_input)
      call FileReadInit(fn_input,ioE,Larg_Grid,filePer,nMode,version,ios)
      call setup_grid(Larg_Grid)
      nTx = filePer   ! Get nTx from the file

       ! Test that the grid is read properly, at least on a basic level
      if (.not. Larg_Grid%allocated) then
          write(0,*) 'WARNING: grid is not allocated in read_solnVectorMTX'
      else if ((Larg_Grid%Nx <= 0) .or. (Larg_Grid%Ny <= 0) .or. (Larg_Grid%Nz <= 0)) then
          write(0,*) 'Grid information: Nx=',Larg_Grid%Nx,' Ny=',Larg_Grid%Ny,' Nz=',Larg_Grid%Nz
          write(0,*) 'WARNING: grid is not set up properly in read_solnVectorMTX'
      end if

      ! cross-check the number of periods (data file / txDict vs E-field file)
      if (nTx /= size(txDict)) then
          write(0,'(a,i5,a,i5,a)') &
              'WARNING (read_solnVectorMTX): E-field file has ',nTx, &
              ' period(s) but the transmitter dictionary has ',size(txDict),'.'
      end if

      call create_solnVectorMTX(nTx,eAll)
      do iTx=1,nTx
          ! Size each solution to the number of modes actually stored in the
          ! FILE (nMode, from the header via FileReadInit) rather than assuming
          ! txDict's value -- lets -E/SFF read N>=1 polarizations. Warn if the
          ! file's mode count disagrees with what the run set up (e.g. data file
          ! expected 2, E-field file has N). For SFF the primary field file is
          ! authoritative, so adopt its mode count into txDict as well, so the
          ! secondary solve (e0, sized from txDict) runs the same N modes.
          if (nMode /= txDict(iTx)%nPol) then
              write(0,'(a,i4,a,i2,a,i2,a)') &
                  'WARNING (read_solnVectorMTX): transmitter ',iTx, &
                  ' expects nPol=',txDict(iTx)%nPol,' but E-field file has ',nMode, &
                  ' mode(s); using the file value.'
              if (trim(txDict(iTx)%tx_type) == 'SFF') then
                  txDict(iTx)%nPol = nMode
              end if
          end if
          call create_solnVector(Larg_Grid,iTx,eAll%solns(iTx),nMode)
      end do
		  
		  
          nRecSkip = 0

          do j = 1,nTx
       
             do k = 1,eAll%solns(j)%nPol

               nRecSkip = nRecSkip+4

               call EfileRead(ioE, nRecSkip, omega, eAll%solns(j)%pol(k))

               if (abs((omega - txDict(eAll%solns(j)%tx)%omega)/omega) > TOL6) then
                    write(0,*) 'Warning: frequencies don''t match on E-field input ',j
               endif

             enddo
          enddo
          close(ioE)

      end subroutine read_solnVectorMTX

!******************************************************************
      subroutine write_solnVectorMTX(eAll,cfile,esoln_output,tags)

      !  open cfile on unit fid, writes out object of
      !   type cvector in standard format (readable by matlab
      !   routine readcvector.m), closes file
      !  NOT coded at present to specifically write out TE/TM
      !    solutions, periods, etc. (can get this info from
      !    eAll%solns(j)%tx, but only with access to TXdict.
      !
      !  esoln_output (optional, default 'ALL') controls output granularity:
      !    'ALL'             -- one combined file with every transmitter and
      !                         polarization (the original, only, behavior).
      !    'PER_PERIOD'      -- one file per transmitter (period), bundling
      !                         all of its polarizations (modes) together.
      !    'PER_PERIOD_MODE' -- one file per individual (period,mode) pair.
      !  Split files are tagged '.perN' / '.perN.modeM' (see tag_esoln_file),
      !  N/M being the transmitter/polarization's GLOBAL 1-based index (not
      !  renumbered to 1 per file), so each file stays traceable to its
      !  position in the original problem; the block header's iFreq/iMode
      !  fields carry the same global index for the same reason. This
      !  applies to whatever eAll contains -- not only SFF transmitters --
      !  since the file-writing level has no other reason to distinguish
      !  transmitter types.

      character(*), intent(in)          :: cfile
      type(solnVectorMTX_t), intent(in)               :: eAll
      character(*), intent(in), optional :: esoln_output
      !  tags (optional): per transmitter (eAll%solns(j)), the 20-character
      !  version field of the file header, which no reader uses (blank
      !  without tags, as before). A split file takes its transmitter's
      !  tag; the 'ALL' file takes the common tag, or 'mixed' if they differ.
      character(len=20), intent(in), optional :: tags(:)

      !   local variables
      integer           :: j,k,nMode = 2, ios,ig,cdot
      character (len=3)         :: igchar
      character (len=20) 		:: version = ''
      character (len=200)       :: fn_output
      character (len=80)        :: granularity
      real (kind=prec)   :: omega

          if (present(esoln_output)) then
              granularity = esoln_output
          else
              granularity = 'ALL'
          end if

           ! Test that the output grid is well-defined, at least on a basic level
          if (.not. eAll%solns(1)%grid%allocated) then
              write(0,*) 'WARNING: E-field grid is not allocated in write_solnVectorMTX'
          else if ((eAll%solns(1)%grid%Nx <= 0) .or. (eAll%solns(1)%grid%Ny <= 0) .or. (eAll%solns(1)%grid%Nz <= 0)) then
              write(0,*) 'Grid information: Nx=',eAll%solns(1)%grid%Nx,' Ny=',eAll%solns(1)%grid%Ny,' Nz=',eAll%solns(1)%grid%Nz
              write(0,*) 'WARNING: E-field grid is not output properly in write_solnVectorMTX'
          end if

          select case (trim(granularity))

          case ('ALL')
              fn_output = trim(cfile)
              write(*,*) 'E-fields written to ',trim(fn_output)

              ! write the ACTUAL number of polarizations into the header (was
              ! hardcoded nMode=2). SFF may carry N>=1; MT is unchanged (nPol=2).
              nMode = eAll%solns(1)%nPol
              version = header_tag(0)
              call FileWriteInit(version,fn_output,ioE,eAll%solns(1)%grid,eAll%nTX,nMode,ios)
              do j = 1,eAll%nTx
                 do k = 1,eAll%solns(j)%nPol
                   omega = txDict(eAll%solns(j)%tx)%omega

                   call EfileWrite(ioE, omega, j,  k, eAll%solns(j)%Pol_name(k), eAll%solns(j)%pol(k))

                 enddo
              enddo
              close(ioE)

          case ('PER_PERIOD')
              do j = 1,eAll%nTx
                 fn_output = tag_esoln_file(cfile,j,0)
                 write(*,*) 'E-fields written to ',trim(fn_output)
                 nMode = eAll%solns(j)%nPol
                 version = header_tag(j)
                 call FileWriteInit(version,fn_output,ioE,eAll%solns(j)%grid,1,nMode,ios)
                 do k = 1,eAll%solns(j)%nPol
                    omega = txDict(eAll%solns(j)%tx)%omega
                    call EfileWrite(ioE, omega, j, k, eAll%solns(j)%Pol_name(k), eAll%solns(j)%pol(k))
                 enddo
                 close(ioE)
              enddo

          case ('PER_PERIOD_MODE')
              do j = 1,eAll%nTx
                 do k = 1,eAll%solns(j)%nPol
                    fn_output = tag_esoln_file(cfile,j,k)
                    write(*,*) 'E-fields written to ',trim(fn_output)
                    version = header_tag(j)
                    call FileWriteInit(version,fn_output,ioE,eAll%solns(j)%grid,1,1,ios)
                    omega = txDict(eAll%solns(j)%tx)%omega
                    call EfileWrite(ioE, omega, j, k, eAll%solns(j)%Pol_name(k), eAll%solns(j)%pol(k))
                    close(ioE)
                 enddo
              enddo

          case default
              call errStop('write_solnVectorMTX: unknown esoln_output value "'//trim(granularity)// &
                            '"; valid options are ALL, PER_PERIOD, PER_PERIOD_MODE')

          end select

      contains

        ! the header tag of transmitter j (0: of the whole file)
        function header_tag(j) result(t)
          integer, intent(in) :: j
          character(len=20)   :: t
          integer             :: i
          t = ''
          if (.not. present(tags)) return
          if (j > 0) then
             if (j <= size(tags)) t = tags(j)
             return
          end if
          if (size(tags) < eAll%nTx .or. eAll%nTx < 1) return
          t = tags(1)
          do i = 2, eAll%nTx
             if (tags(i) /= t) then
                t = 'mixed'
                return
             end if
          end do
        end function header_tag

      end subroutine write_solnVectorMTX

      !**********************************************************************
      ! Inserts a '.perN' (imode==0) or '.perN.modeM' (imode>0) tag into cfile,
      ! before the file's own extension (text after the LAST '.') if it has
      ! one, else appended at the end. N/M are zero-padded to at least 2
      ! digits ('.per03.mode01'; see below).
      function tag_esoln_file(cfile,iper,imode) result(tagged)
        character(*), intent(in) :: cfile
        integer, intent(in)      :: iper, imode
        character(200)           :: tagged
        character(200)           :: base, ext
        character(20)            :: perstr, modestr
        character(40)            :: tagpart
        integer                  :: dotpos

        dotpos = index(cfile,'.',back=.true.)
        if (dotpos > 0) then
            base = cfile(1:dotpos-1)
            ext  = cfile(dotpos:)
        else
            base = cfile
            ext  = ''
        end if

        ! zero-padded to (at least) 2 digits -- e.g. period 3 -> "03", period
        ! 12 -> "12" -- so files sort correctly on disk for the common case
        ! of up to 99 periods/modes; a wide field width (not just the m=2
        ! minimum) means 3+ digit values are shown in full, not overflowed.
        write(perstr,'(i6.2)') iper
        perstr = adjustl(perstr)
        if (imode > 0) then
            write(modestr,'(i6.2)') imode
            modestr = adjustl(modestr)
            tagpart = '.per'//trim(perstr)//'.mode'//trim(modestr)
        else
            tagpart = '.per'//trim(perstr)
        end if

        tagged = trim(base)//trim(tagpart)//trim(ext)

      end function tag_esoln_file

      !******************************************************************
      subroutine read_rhsVectorMTX(grid,bAll,cfile,format)

          ! reads an array of solution vectors for all transmitters & subgrids
          ! currently uses the old binary format; will switch to NetCDF when
          ! time allows
          ! will allocate the grid from a full format file. for sparse files,
          ! this will only work if the grid is preallocated and compatible

          character(*), intent(in)                    :: cfile
          type(rhsVectorMTX_t), intent(inout)         :: bAll
          type(grid_t), intent(inout)                 :: grid
          character(*), optional, intent(in)          :: format

          !   local variables
          integer           :: j,k,jj,kk,nMode = 2, ios,istat,ig,cdot,filePer, nPol
          integer           :: iTx,nTx,nRecSkip
          character (len=3)         :: igchar
          character (len=20)        :: version = '',source_type,tx_type,mode
          character (len=30)        :: str
          character (len=200)       :: fn_input
          logical                   :: sparse
          real (kind=prec)   :: omega, period

          sparse = .true.

          if (present(format)) then
            if (trim(format) .eq. 'full') then
                sparse = .false.
            end if
          end if

          if (.not. sparse) then

              fn_input = trim(cfile)

              write(*,*) 'Reading RHS E-fields from file: ',trim(fn_input)
              call FileReadInit(fn_input,ioE,grid,filePer,nMode,version,ios)
              call setup_grid(grid)
              nTx = filePer   ! Get nTx from the file

              call create_rhsVectorMTX(nTx,bAll)
              do iTx=1,nTx
                  bAll%combs(iTx)%nonzero_BC = .false.
                  bAll%combs(iTx)%nonzero_Source = .true.
                  bAll%combs(iTx)%sparse_Source = .false.
                  call create_rhsVector(grid,iTx,bAll%combs(iTx))
              end do

              nRecSkip = 0

              do j = 1,nTx

                  do k = 1,bAll%combs(j)%nPol

                      nRecSkip = nRecSkip+4

                      call EfileRead(ioE, nRecSkip, omega, bAll%combs(j)%b(k)%s)

                      if (abs(omega - txDict(bAll%combs(j)%tx)%omega) > R_TINY) then
                          write(0,*) 'Warning: frequencies don''t match on E-field input ',j
                      endif

                  enddo
              enddo
              close(ioE)

          else

              open (unit=ioE,file=cfile,STATUS='unknown', form ='formatted', iostat=ios)

              if( ios/=0) then
                  write(0,*) 'Error opening sparse vector output file in read_rhsVectorMTX: ', cfile
              else
                  read(ioE,'(a30,i5,a10)',iostat=istat) str,nTx,str
                  ! the time convention tag after nTx (ISIGN = +1 only): ' ISIGN=+1'
                  if (index(str,'ISIGN=+1') > 0) then
                      call check_file_isign('+1', cfile)
                  else
                      call check_file_isign('', cfile)
                  end if
                  call create_rhsVectorMTX(nTx,bAll)
                  do iTx=1,nTx
                      bAll%combs(iTx)%nonzero_BC = .true.
                      bAll%combs(iTx)%nonzero_Source = .true.
                      bAll%combs(iTx)%sparse_Source = .true.
                      call create_rhsVector(grid,iTx,bAll%combs(iTx))
                  end do


                  do j = 1,bAll%nTx

                      ! now that everything is allocated, set them both to false
                      ! because one of them could be missing from file...
                      bAll%combs(j)%nonzero_BC = .false.
                      bAll%combs(j)%nonzero_Source = .false.

                      do k = 1,bAll%combs(j)%nPol
                          ! now that everything is allocated, set them both to false
                          ! because one of them could be missing from file...
                          bAll%combs(j)%b(k)%nonzero_BC = .false.
                          bAll%combs(j)%b(k)%nonzero_Source = .false.

                          read(ioE,'(a30,a4,a10,i5)',iostat=istat) str, str, tx_type, nPol
                          if ((trim(txDict(bAll%combs(j)%tx)%tx_type) .ne. trim(tx_type)) &
                              .or. (bAll%combs(j)%nPol .ne. nPol)) then
                              write(0,*) 'Warning: transmitter types don''t match on RHS E-field input ',j
                          end if
                          read(ioE,'(a30,i5,es14.6)',iostat=istat) str, jj, period
                          write(*,*) str,jj,period
                          read(ioE,'(a30,i5,a5,a20)',iostat=istat) str, kk, str, mode
                          bAll%combs(j)%Pol_name(k) = mode
                          if (abs((period - txDict(bAll%combs(j)%tx)%period)/period) > TOL6) then
                              write(0,*) 'Warning: periods don''t match on RHS E-field input ',j
                              write(0,*) period, txDict(bAll%combs(j)%tx)%period
                          end if

                          read(ioE,*,iostat=istat) source_type
                          write(*,*) 'Reading... ',source_type

                          if (trim(adjustl(source_type)) .eq. 'BC') then
                              call read_cboundary(ioE,bAll%combs(j)%b(k)%bc,grid)
                              bAll%combs(j)%b(k)%nonzero_BC = .true.
                              bAll%combs(j)%nonzero_BC = .true.
                              write(*,'(a34,i5,a6,a20)') 'Completed reading BC for period #',jj,' mode ',mode
                          end if

                          if (trim(adjustl(source_type)) .eq. 'SOURCE') then
                              call read_sparsevecc(ioE,bAll%combs(j)%b(k)%sSparse,grid)
                              bAll%combs(j)%b(k)%nonzero_Source = .true.
                              bAll%combs(j)%nonzero_Source = .true.
                              write(*,'(a38,i5,a6,a20)') 'Completed reading SOURCE for period #',jj,' mode ',mode
                          end if

                      enddo
                  enddo
                  close(ioE)
              end if

          end if

      end subroutine read_rhsVectorMTX

      !******************************************************************
      subroutine write_rhsVectorMTX(bAll,cfile,format)

          !  open cfile on unit fid, writes out object of
          !   type cvector in standard format (readable by matlab
          !   routine readcvector.m), closes file
          !  NOT coded at present to specifically write out TE/TM
          !    solutions, periods, etc. (can get this infor from
          !    eAll%solns(j)%tx, but only with access to TXdict.

          character(*), intent(in)                    :: cfile
          type(rhsVectorMTX_t), intent(in)            :: bAll
          character(*), intent(in), optional          :: format

          !   local variables
          type (cvector)    :: rhsFull
          type (sparsevecc) :: rhsSparse
          integer           :: j,k,nMode = 2, ios,istat,ig,cdot
          character (len=3)         :: igchar
          character (len=20)        :: version = ''
          character (len=200)       :: fn_output
          logical            :: sparse
          real (kind=prec)   :: omega,period

          sparse = .true.

          if (present(format)) then
            if (trim(format) .eq. 'full') then
                sparse = .false.
            end if
          end if

          fn_output = trim(cfile)

          if (.not. sparse) then

              call FileWriteInit(version,fn_output,ioE,bAll%combs(1)%grid,bAll%nTX,nMode,ios)
              do j = 1,bAll%nTx
                  do k = 1,bAll%combs(j)%nPol
                      omega = txDict(bAll%combs(j)%tx)%omega

                      if (bAll%combs(j)%b(k)%nonzero_Source) then
                        call copy_cvector(rhsFull, bAll%combs(j)%b(k)%s)
                      elseif (bAll%combs(j)%b(k)%sparse_Source) then
                        call add_scvector(C_ONE, bAll%combs(j)%b(k)%sSparse, rhsFull)
                      elseif (bAll%combs(j)%b(k)%nonzero_BC) then
                        call copy_bcvector(bAll%combs(j)%b(k)%bc, rhsFull)
                      end if

                      call EfileWrite(ioE, omega, j,  k, bAll%combs(j)%Pol_name(k), rhsFull)

                  enddo
              enddo
              close(ioE)

          else

              open (unit=ioE,file=cfile,STATUS='unknown', form ='formatted', iostat=ios)

              if( ios/=0) then
                  write(0,*) 'Error opening sparse vector output file in write_solnVectorMTX: ', cfile
              else
                  if (ISIGN > 0) then
                      write(ioE,'(a30,i5,a10)',iostat=istat) 'Number of transmitters      : ',bAll%nTx,' ISIGN=+1'
                  else
                      write(ioE,'(a30,i5)',iostat=istat) 'Number of transmitters      : ',bAll%nTx
                  end if
                  do j = 1,bAll%nTx
                      do k = 1,bAll%combs(j)%nPol
                          omega = txDict(bAll%combs(j)%tx)%omega
                          period = txDict(bAll%combs(j)%tx)%period
                          write(ioE,'(a30,a4,a10,i5)',iostat=istat) 'Transmitter type & nPol     : ','',txDict(bAll%combs(j)%tx)%tx_type, bAll%combs(j)%nPol
                          write(ioE,'(a30,i5,es14.6)',iostat=istat) 'Period number & value (secs): ',j,period
                          write(ioE,'(a30,i5,a5,a20)',iostat=istat) 'Polarization number & name  : ',k, '', bAll%combs(j)%Pol_name(k)

                          if (bAll%combs(j)%b(k)%nonzero_BC) then
                              write(ioE,'(a10)',iostat=istat) 'BC'
                              call write_cboundary(ioE,bAll%combs(j)%b(k)%bc)
                          end if

                          if (bAll%combs(j)%b(k)%nonzero_Source .and. bAll%combs(j)%b(k)%sparse_Source) then
                              write(ioE,'(a10)',iostat=istat) 'SOURCE'
                              call write_sparsevecc(ioE,bAll%combs(j)%b(k)%sSparse)
                          end if

                      enddo
                  enddo
                  close(ioE)
              end if

          end if

          write(*,*) 'RHS E-fields written to ',trim(fn_output)

      end subroutine write_rhsVectorMTX

end module ioAscii
