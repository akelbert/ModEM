! *****************************************************************************
program Mod3DMT
! Program for running 3D MT forward, sensitivity and inverse modelling
! Copyright (c) 2004-2014 Oregon State University
!              AUTHORS  Gary Egbert, Anna Kelbert & Naser Meqbel
!              College of Earth, Ocean and Atmospheric Sciences

     use ModEM_timers
     use SensComp
     use SymmetryTest
     use Main
     use NLCG
     use NLCG_dist
     use DCG
     use LBFGS
     use utilities
     use ModelSpace
     use Primary1D, only: primary1d_compute, primary1d_esoln_name, primary1d_cfg_t
     use SurfaceOutput, only: write_surface_fields, surface_file_stem
     use SFFConfig, only: sffCfg, sff_report, sff_write_resolved, sff_primary_cfg, sff_output_tag, &
                          SFF_RESOLVED_NAMELIST, K_MODEL, K_MODEL_FILE, K_FIELD, K_FIELD_FILE, &
                          sff_esoln_tag
     !use mtinvsetup

#ifdef MPI
     Use Main_MPI
#endif

     implicit none

     ! Character-based information specified by the user
     type (userdef_control) :: cUserDef

     ! Variable required for storing the date and time
     type (timer_t)         :: timer

     ! Output variable
     character(80)          :: header
     integer                :: ios

     ! the SFF primary, per transmitter type (SFFConfig.f90)
     type(primary1d_cfg_t)  :: pcfg
     type(solnVectorMTX_t)  :: eFile
     integer                :: it, iTx
     logical                :: rank0, fill_now
     type(timer_t)          :: ptimer
     character(8)           :: ptag
     character(256)         :: mfile
     ! the .esoln header tags, per transmitter (SFFConfig's sff_esoln_tag)
     character(len=20), allocatable :: etags(:)

#ifdef MPI
      call  constructor_MPI
#endif

#ifdef MPI
     if (taskid == 0) then
         call ModEM_timers_create("Total Time", .true.)
     endif
#else
     call ModEM_timers_create("Total Time", .true.)
#endif


#ifdef MPI
      if (taskid==0) then
          call parseArgs('Mod3DMT',cUserDef)  
          ! OR readStartup(rFile_Startup,cUserDef)
          write(6,*)'I am a PARALLEL version'
          write(6,'(a,sp,i2,a)') ' Time convention: ISIGN = ',ISIGN,' (exp(ISIGN*i*omega*t))'
          call process_optional_namelist(cUserDef)
          call Master_job_Distribute_userdef_control(cUserDef)
          open(ioMPI,file=cUserDef%wFile_MPI)
          write(ioMPI,*) 'Total Number of nodes= ', number_of_workers
      else
          call RECV_cUserDef(cUserDef)
      end if
#else
      call parseArgs('Mod3DMT',cUserDef) ! OR readStartup(rFile_Startup,cUserDef)
      call process_optional_namelist(cUserDef)
      write(6,*)'I am a SERIAL version'
      write(6,'(a,sp,i2,a)') ' Time convention: ISIGN = ',ISIGN,' (exp(ISIGN*i*omega*t))'
#endif
 
      call ModEM_setup_IO(cUserDef % data_input_format, cUserDef % data_output_format, & ! Data Type
                          cUserDef % model_input_format, cUserDef % model_output_format) ! Model Type

      call initGlobalData(cUserDef)
      ! the forward configuration of each transmitter type: what, why, and
      ! every key with its origin; and the same as namelist groups (SFFConfig)
      rank0 = .true.
#ifdef MPI
      rank0 = (taskid == 0)
#endif
      if (rank0 .and. associated(txDict)) then
          call sff_report(cUserDef)
          call sff_write_resolved(cUserDef, SFF_RESOLVED_NAMELIST)
      end if
      ! set the grid for the numerical computations
#ifdef MPI
    call setGrid_MPI(grid)

    call EsMgr_init(grid, context=modem_ctx, &
                          save_in_file=cUserDef % storeSolnsInFile, &
                          prefix=cUserDef % prefix, &
                          ftype=FTYPE_BINARY)

    ! Check if a large grid file with E field is defined:
    ! NOTE: right now both grids share the same transmitters.
    ! This why, reading and setting the large grid and its E solution comes after setting the trasnmitters Dictionary.
    if (NESTED_BC) then
      if (taskid==0) then
            !call read_Efield_from_file(solverParams)
            nestedEM_initialized = .false.
            call read_solnVectorMTX(Larg_Grid,eAll_larg,solverParams%E0fileName)
            call interpolate_BC_from_E_soln(eAll_larg,Larg_Grid,grid,nTx_nPol)
            call Master_job_Distribute_nTx_nPol(nTx_nPol)
            nestedEM_initialized = .true.
      else
            call RECV_nTx_nPol
            call init_BC_from_file(grid,nTx_nPol)
            call RECV_BC_form_Master
            call unpack_BC_from_file(grid,bAll)
      end if    
    end if
    ! No interpolation, just fetch the boundary conditions from a RHS file
    ! still want to store in BC_from_file to enable MPI communication [AK]
    if (BC_FROM_RHS_FILE) then
        if (taskid==0) then
            call read_rhsVectorMTX(grid,bAll,cUserDef%rFile_EMrhs)
            call pack_BC_from_file(grid,bAll,nTx_nPol)
            call Master_job_Distribute_nTx_nPol(nTx_nPol)
        else
            call RECV_nTx_nPol
            call init_BC_from_file(grid,nTx_nPol)
            call RECV_BC_form_Master
            call unpack_BC_from_file(grid,bAll)
            ! -A S solves with the whole RHS of the file (Master_job_Stest), not
            ! only its boundary values: the workers read the file themselves
            if (cUserDef%job == TEST_ADJ .and. trim(cUserDef%option) == 'S') then
                call deall_rhsVectorMTX(bAll)
                call read_rhsVectorMTX(grid,bAll,cUserDef%rFile_EMrhs)
            end if
        end if
    end if
    ! No interpolation, just fetch the boundary conditions from a RHS file
    ! still want to store in BC_from_file to enable MPI communication [AK]
    if (BC_FROM_E0_FILE) then
        if (taskid==0) then
            call read_solnVectorMTX(grid,eAll,cUserDef%rFile_EMsoln)
            call getBC_solnVectorMTX(eAll,bAll)
            call pack_BC_from_file(grid,bAll,nTx_nPol)
            call Master_job_Distribute_nTx_nPol(nTx_nPol)
        else
            call RECV_nTx_nPol
            call init_BC_from_file(grid,nTx_nPol)
            call RECV_BC_form_Master
            call unpack_BC_from_file(grid,bAll)
        end if
    end if
#else
    call setGrid(grid)
    if (NESTED_BC) then
            nestedEM_initialized = .false.
            call read_solnVectorMTX(Larg_Grid,eAll_larg,solverParams%E0fileName)
            call interpolate_BC_from_E_soln(eAll_larg,Larg_Grid,grid,nTx_nPol)
            call unpack_BC_from_file(grid,bAll)
            nestedEM_initialized = .true.
    end if
    if (BC_FROM_RHS_FILE) then
            call read_rhsVectorMTX(grid,bAll,cUserDef%rFile_EMrhs)
    end if
    if (BC_FROM_E0_FILE) then
            call read_solnVectorMTX(grid,eAll,cUserDef%rFile_EMsoln)
            call getBC_solnVectorMTX(eAll,bAll)
    end if
#endif

    ! ---------------------------------------------------------------------
    ! Load the SFF primary: the 1D background model (sigmaPrimary) and the
    ! primary E-field (eAllPrimary). Under MPI every rank reads the files
    ! itself (there is no master->worker broadcast of the primary). The
    ! internal primary is set up on every rank (the layered model, the source,
    ! and every check that can stop the run); its fields are computed
    !  - serially: all at once, here;
    !  - under MPI: by each worker, on demand, for the (transmitter, mode)
    !    tasks the master hands it (ForwardSolver's sff_ensure_primary), once
    !    each; the master solves nothing and computes them all only when it
    !    writes them out (primary_output = 'modem').
    ! A file primary needs a file 1D model (SFFConfig refuses 'average'
    ! with primary_field='file'); the internal primary also averages the 3D
    ! model (sigma0: the -F model, or the -I prior) when primary_model='average'.
    ! ---------------------------------------------------------------------
    do it = 1, size(sffCfg)
        if (sffCfg(it)%ntx == 0 .or. .not. sffCfg(it)%on) cycle
        if (.not. eAllPrimary%allocated) call create_solnVectorMTX(size(txDict), eAllPrimary)
        if (trim(sffCfg(it)%value(K_FIELD)) == 'file') then
            ! primary 1D model sigma1D (primary_model = 'file': SFFConfig checks it)
            call read_modelParam(grid,airLayers,sigmaPrimary(it),sffCfg(it)%value(K_MODEL_FILE))
            ! primary E-field: the file lists the data file's transmitters in
            ! order; this type takes its own
            call read_solnVectorMTX(grid,eFile,sffCfg(it)%value(K_FIELD_FILE))
            do iTx = 1, size(txDict)
                if (trim(txDict(iTx)%tx_type) /= trim(SFF_GROUP_TYPE(it))) cycle
                if (iTx > eFile%nTx) call errStop('SFF: the primary_field_file '// &
                    trim(sffCfg(it)%value(K_FIELD_FILE))//' has fewer transmitters than the data file')
                eAllPrimary%solns(iTx) = eFile%solns(iTx)
            end do
            call deall_solnVectorMTX(eFile)
            if (rank0) write(0,*) 'Read the primary electric field solutions of the '// &
                trim(SFF_GROUP_TYPE(it))//' transmitters from ',trim(sffCfg(it)%value(K_FIELD_FILE))
        else
            ! internally computed primary (Primary1D): the layered model and
            ! the primary E-field on the grid, for this type's transmitters
            ! (primary_model = 'average': the 3D model sigma0 is averaged)
            pcfg = sff_primary_cfg(it)
            ptag = sff_output_tag(it)
            mfile = ''
            if (trim(sffCfg(it)%value(K_MODEL)) == 'file') mfile = sffCfg(it)%value(K_MODEL_FILE)
            fill_now = .true.
#ifdef MPI
            fill_now = rank0 .and. (trim(pcfg%output) == 'modem')
#endif
            call reset_time(ptimer)
            call primary1d_compute(pcfg, grid, airLayers, trim(mfile), sigmaPrimary(it), eAllPrimary, &
                                   rank0, sigma0, SFF_GROUP_TYPE(it), ptag, slot=it, fill=fill_now)
            if (rank0) then
                if (fill_now) then
                    write(0,'(a,f9.3,a)') ' Computed the primary electric field solutions of the '// &
                        trim(SFF_GROUP_TYPE(it))//' transmitters in ', elapsed_time(ptimer), ' s'
                else
                    write(0,'(a,f9.3,a)') ' Set up the primary of the '//trim(SFF_GROUP_TYPE(it))// &
                        ' transmitters in ', elapsed_time(ptimer), ' s; the workers compute the fields on demand'
                end if
                if (trim(pcfg%output) == 'modem') then
                    call esoln_tags(eAllPrimary%nTx)
                    call write_solnVectorMTX(eAllPrimary, trim(primary1d_esoln_name(pcfg, ptag)), &
                                             pcfg%esoln_output, etags)
                end if
            end if
        end if
    end do
    ! the other transmitters keep a zero entry: eAllPrimary stays whole
    if (eAllPrimary%allocated) then
        do iTx = 1, size(txDict)
            if (.not. eAllPrimary%solns(iTx)%allocated) &
                call create_solnVector(grid, iTx, eAllPrimary%solns(iTx), nPol=txDict(iTx)%nPol)
        end do
    end if
    ! from here on the primaries are fixed for the run (an inversion included)
    call sff_lock_primary()

#ifdef MPI
      ! for debug
      ! write(6,*)'Reporting from Node #', taskid
      if (taskid.gt.0) then
          call Worker_job(sigma0,allData)
          if (trim(worker_job_task%what_to_do) .eq. 'Job Completed')  then
              call deallGlobalData()
              call cleanUp_MPI()
              call destructor_MPI
              stop
          end if
      end if
#endif
      ! Start the (portable) clock
      call reset_time(timer)

      select case (cUserDef%job)
      case (READ_WRITE)
        if (output_level > 3) then
            call print_txDict()
            call print_rxDict()
        end if
        if (write_model .and. write_data) then
            write(*,*) 'Writing model and data files and exiting...'
            call write_modelParam(sigma0,cUserDef%wFile_Model)
            call write_dataVectorMTX(allData,cUserDef%wFile_Data)
        else if (write_model) then
            write(*,*) 'Writing model and exiting...'
            call write_modelParam(sigma0,cUserDef%wFile_Model)
        end if
      case (FORWARD,SECONDARY_FIELD)
        write(6,*) 'Calculating predicted data...'
        call ModEM_timers_start("Forward")
#ifdef MPI
        call Master_job_fwdPred(sigma0,allData,eAll)
#else
        call fwdPred(sigma0,allData,eAll)
#endif
        call ModEM_timers_stop("Forward")


        ! write out all impedances
        call write_dataVectorMTX(allData,cUserDef%wFile_Data)

     case (COMPUTE_J)
        write(*,*) 'Calculating the full sensitivity matrix...'
#ifdef MPI
        call Master_job_fwdPred(sigma0,allData,eAll)
        call Master_job_calcJ(allData,sigma0,sens,eAll)
#else
        call calcJ(allData,sigma0,sens)
#endif
        call write_sensMatrixMTX(sens,cUserDef%wFile_Sens)

     case (MULT_BY_J)
        write(*,*) 'Multiplying by J...'

#ifdef MPI
        call Master_job_Jmult(dsigma,sigma0,allData)
#else
        call Jmult(dsigma,sigma0,allData)
#endif


        call write_dataVectorMTX(allData,cUserDef%wFile_Data)

     case (MULT_BY_J_T)
         write(*,*) 'Multiplying by J^T...'
#ifdef MPI
         !call Master_job_fwdPred(sigma0,allData,eAll)
         call Master_job_JmultT(sigma0,allData,dsigma)
#else
         call JmultT(sigma0,allData,dsigma)
#endif

         call write_modelParam(dsigma,cUserDef%wFile_dModel)
         
     case (MULT_BY_J_T_multi_Tx)
         write(*,*) 'Multiplying by J^T...output multi-Tx model vectors'
#ifdef MPI
         call Master_job_fwdPred(sigma0,allData,eAll)
         call Master_job_JmultT(sigma0,allData,dsigma,eAll,JT_multi_Tx_vec)
#else
         call fwdPred(sigma0,allData,eAll)
         call JmultT(sigma0,allData,dsigma,eAll,JT_multi_Tx_vec)
#endif
         open(unit=ioSens, file=cUserDef%wFile_dModel, form='unformatted', iostat=ios)
         write(0,*) 'Output JT_multi_Tx_vec...'
         write(header,*) 'JT multi_Tx vectors'
         write(ioSens) header
         call writeVec_modelParam(size(JT_multi_Tx_vec),JT_multi_Tx_vec,header,cUserDef%wFile_dModel)
         close(ioSens)

      case (INVERSE)
         call ModEM_timers_start("Total Inverse")
         if (trim(cUserDef%search) == 'NLCG') then
            ! sigma1 contains mHat on input (zero = starting from the prior)
             write(*,*) 'Starting the NLCG search...'
             sigma1 = dsigma
             call NLCGsolver(allData,cUserDef%lambda,sigma0,sigma1,       &
      &            cUserDef%rFile_invCtrl)

         elseif (trim(cUserDef%search) == 'NLCG_DIST') then
            write(*,*) 'Starting the NLCG_DIST search (joint distortion)...'
            sigma1 = dsigma
            call setup_distortion_for_inversion(allData, distC)
            call NLCGsolver_dist(allData, cUserDef%lambda, sigma0, sigma1, &
                 distC, cUserDef%rFile_invCtrl)

         elseif (trim(cUserDef%search) == 'DCG') then
             write(*,*) 'Starting the DCG search...'
             sigma1 = dsigma
             call DCGsolver(allData,sigma0,sigma1,cUserDef%lambda,        &
     &            cUserDef%rFile_invCtrl)
            !call Marquardt_M_space(allData,sigma0,sigma1,cUserDef%lambda)
         elseif (trim(cUserDef%search) == 'LBFGS') then
            ! sigma1 contains mHat on input (zero = starting from the prior)
             write(*,*) 'Starting the LBFGS search...'
             sigma1 = dsigma
             call LBFGSsolver(allData,cUserDef%lambda,sigma0,sigma1,       &
     &            cUserDef%rFile_invCtrl)

         else
           write(*,*) 'Inverse search ',trim(cUserDef%search),            &
     &          ' not yet implemented. Exiting...'
            call ModEM_abort()
         end if
         if (write_model) then
             call write_modelParam(sigma1,cUserDef%wFile_Model)
         end if
         if (write_data) then
             call write_dataVectorMTX(allData,cUserDef%wFile_Data)
         end if
         call ModEM_timers_stop("Total Inverse")
 
      case (APPLY_COV)
#ifdef MPI
       write(0,*) 'Covariance options can be run in serial only.'
#else
        select case (cUserDef%option)
            case('FWD')
                write(*,*) 'Multiplying input model parameter by square root of the covariance ...'
                sigma1 = multBy_CmSqrt(dsigma)
                call linComb(ONE,sigma1,ONE,sigma0,sigma1)
            case('INV')
                write(*,*) 'Multiplying input model parameter by inverse square root of the covariance ...'
                call linComb(ONE,dsigma,MinusONE,sigma0,dsigma)
                sigma1 = multBy_CmSqrtInv(dsigma)
            case default
               write(0,*) 'Unknown covariance option ',trim(cUserDef%option),'; please use FWD or INV.'
               call ModEM_abort()
        end select
        call write_modelParam(sigma1,cUserDef%wFile_Model)
#endif

     case (DATA_FROM_E)
        ! no need to run the forward solution to compute the data functionals
        ! from the initial electric field
        ! note also that BC_FROM_E0_FILE is already activated and bAll computed;
        ! as written, dataFunc will not work with MPI since eAll has not been
        ! transferred to the workers; only bAll
        call dataOnly(sigma0,allData,eAll)
        call write_dataVectorMTX(allData,cUserDef%wFile_Data)

     case (EXTRACT_BC)
        ! no need to run the forward solution to extract the boundary
        ! conditions from the initial electric field
        ! should duplicate BC_FROM_E0_FILE functionality but recomputes bAll
        ! here for debugging of initSolver and fwdSetup
        call dryRun(sigma0,allData,bAll,eAll)

     case (TEST_GRAD)
        ! note that on input, dsigma is the non-smoothed model parameter
        sigma1 = sigma0
        call zero_modelParam(sigma1)
        alpha = 0.0d0

        write(0,*) '  Compute f(m0)'
        call func(cUserDef%lambda,allData,sigma0,sigma1,f1,mNorm,predData,eAll,rms)
        !call printf('f(m0)',lambda,alpha,f1,mNorm,rms)
        write(0,'(a10)',advance='no') 'f(m0)'//':'
        write(0,'(a3,es13.6,a4,es13.6,a5,f11.6)') ' f=',f1,' m2=',mNorm,' rms=',rms

        write(0,*) '  Compute df/dm|_{m0}'
        call gradient(cUserDef%lambda,allData,sigma0,sigma1,sigmaGrad,predData,eAll)
        write(0,'(a20,g15.7)') '| df/dm|_{m0} |: ',dotProd(sigmaGrad,sigmaGrad)

        write(0,*) '  Compute f(m0+dm)'
        call func(cUserDef%lambda,allData,sigma0,dsigma,f2,mNorm,predData,eAll,rms)
        !call printf('f(m0+dm)',lambda,alpha,f2,mNorm,rms)
        write(0,'(a10)',advance='no') 'f(m0+dm)'//':'
        write(0,'(a3,es13.6,a4,es13.6,a5,f11.6)') ' f=',f2,' m2=',mNorm,' rms=',rms

        ! sometimes, it makes more sense to use the gradient at the second point...
        ! which would be equivalent to taking a step from -dm to zero.
        ! Note that in the limit rms->0 such as when the artifically large errors
        ! are used, Taylor series breaks for the model norm - can't ignore the
        ! second derivative. Then analytically, this approximation yields
        ! f(dm) - f(0) = df/dm|_0 x dm = 0, or
        ! f(-dm) - f(0) = df/dm|_{-dm} x {-dm} = 2 \lambda dm^2 = 2 * f(-dm)
        ! In both of these cases, f(0) = 0 and f(dm) = f(-dm) = \lambda * dm^2.
        !write(0,*) '  Compute df/dm|_{m0+dm}'
        !call gradient(cUserDef%lambda,allData,sigma0,dsigma,sigmaGrad,predData,eAll)
        !write(0,'(a20,g15.7)') '| df/dm|_{m0+dm} |: ',dotProd(sigmaGrad,sigmaGrad)

        !sigma1 = multBy_CmSqrt(dsigma)
        write(0,'(a82)') 'Total derivative test based on Taylor series [f(m0+dm) ~ f(m0) + df/dm|_{m0} x dm]'
        write(0,'(a20,g15.7)') 'f(m0+dm) - f(m0): ',f2-f1
        write(0,'(a20,g15.7)') 'df/dm|_{m0} x dm: ',dotProd(dsigma,sigmaGrad)

     case (TEST_SENS)
        ! compute d = J m row by row using the full sensitivity matrix
        write(*,*) 'Calculating the full sensitivity matrix...'
#ifdef MPI
        call Master_job_fwdPred(sigma0,allData,eAll)
        call Master_job_calcJ(allData,sigma0,sens,eAll)
#else
        call calcJ(allData,sigma0,sens)
#endif

        call multBy_sensMatrixMTX(sens,dsigma,predData)
        allData = predData

        call write_dataVectorMTX(allData,cUserDef%wFile_Data)

        ! now, compute d = J m using Jmult
        write(*,*) 'Multiplying by J...'

#ifdef MPI
        call Master_job_Jmult(dsigma,sigma0,predData,eAll)
#else
        call Jmult(dsigma,sigma0,predData)
#endif

        write(0,'(a82)') 'Comparison between d = J m using full Jacobian, row by row (calcJ) and using Jmult'
        write(0,'(a20,g15.7)') '|d| using calcJ: ',dotProd(allData,allData)
        write(0,'(a20,g15.7)') '|d| using Jmult: ',dotProd(predData,predData)

     case (TEST_ADJ)
       ! under MPI the solves are parallel (the forward solves, Jmult and
       ! JmultT through the master jobs; S^{-1} through Master_job_Stest); the
       ! operators L, P and Q and the random generators run on the master
       select case (cUserDef%option)
           case('J')
               call Jtest(sigma0,dsigma,allData)
           case('P')
               call Ptest(sigma0,allData,dsigma,eAll)
           case('L')
               call Ltest(sigma0,eAll,allData)
           case('Q')
               call Qtest(sigma0,dsigma,allData)
           case('S')
               call Stest(sigma0,bAll,eAll)
           case('m')
               dsigma = sigma0
               call random_modelParam(dsigma,cUserDef%delta)
           case('d')
               call random_dataVectorMTX(allData,cUserDef%delta)
           case('e')
               call random_solnVectorMTX(eAll,cUserDef%delta)
           case('b')
               call random_rhsVectorMTX(bAll,cUserDef%delta)
           case default
               write(0,*) 'Adjoint symmetry test for operator ',trim(cUserDef%option),' not yet implemented.'
       end select

       ! file writing...
       if (write_model) then
           write(*,*) 'Writing the model file...'
           call write_modelParam(dsigma,cUserDef%wFile_Model)
       end if

       if (write_data) then
           write(*,*) 'Writing the data file...'
           call write_dataVectorMTX(allData,cUserDef%wFile_Data)
       end if
     case (GEN_NAMELIST)
         write(0,*) "Generating the optional namelist: '", trim(MODEM_NAMELIST), "' and quitting.."
         call generate_optional_nml()

     case default

        write(0,*) 'No job ',trim(cUserDef%job),' defined.'

     end select

     if (write_EMsoln .and. trim(cUserDef%esoln_output) /= 'NONE') then
         ! write out EM solutions
         write(*,*) 'Saving the EM solution...'
         call esoln_tags(eAll%nTx)
         call write_solnVectorMTX(eAll,cUserDef%wFile_EMsoln,cUserDef%esoln_output,etags)
     else if (write_EMsoln) then
         write(*,*) 'Not saving the EM solution (esoln_output = ''NONE'')'
     end if

     if (cUserDef%surface_output .and. eAll%allocated) then
         ! the E and H fields at the Earth's surface, one file per period and mode
         write(*,*) 'Saving the surface fields...'
         call esoln_tags(eAll%nTx)
         call write_surface_fields(eAll, trim(surface_file_stem(cUserDef%wFile_EMsoln, &
                                   cUserDef%wFile_Data)), etags)
     else if (cUserDef%surface_output) then
         write(*,*) 'surface_output: this job computes no EM solution; no surface fields written'
     end if

     if (write_EMrhs) then
         ! write out the RHS
         write(*,*) 'Saving the RHS...'
         call write_rhsVectorMTX(bAll,cUserDef%wFile_EMrhs,'sparse')
     end if

     write(*,*) 'Exiting...'


#ifdef MPI
      ! cleaning up already completed by worker jobs... no "cleanup" needed on master node
      if (taskid==0) then
         call deallGlobalData()
      end if
      call Master_job_STOP_MESSAGE
      close(ioMPI)
#else
      ! cleaning up
      call deallGlobalData()
      call cleanUp()
#endif

#ifdef MPI
      call destructor_MPI
#endif

      write(6,*) ' elapsed time (mins) ',elapsed_time(timer)/60.0

      call ModEM_timers_stop_all()
#ifdef MPI
      if (taskid == 0) then
          call ModEM_timers_report(6)
      end if
#else
      call ModEM_timers_report(6)
#endif 
      call ModEM_timers_destroy_all()


contains

     ! the .esoln header tag of each of n transmitters: where the primary came
     ! from and its normalization, for those computed with the SFF
     subroutine esoln_tags(n)
         integer, intent(in) :: n
         integer             :: j
         if (allocated(etags)) deallocate(etags)
         allocate(etags(max(n,1)))
         etags = ''
         do j = 1, n
             etags(j) = sff_esoln_tag(j)
         end do
     end subroutine esoln_tags

end program
