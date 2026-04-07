MODULE INVERSE_SOLVER_IO_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE

    USE LOGGER_MODULE

    USE MPI_UTILITIES_MODULE
    USE CHECK_MEMORY
    USE LOAD_INPUT_MODULE
    USE Distributed_IO_Module
    USE HDF5_IO
    USE BINARY_IO_MODULE
    USE HDF5_IO_UTILITIES_MODULE

    USE RECEIVERS_UTILS_MODULE
    USE CONTAINERS_MODULE
    USE ARRAYS_UTILITIES
    
    USE RESPONSES_MODULE
    USE STABILIZERS_MODULE
    USE RESPONSES_IO
    USE MODEL_DATA_MODULE
    USE IO_UTILITIES
    USE OPTIMIZATION_MODULE
    USE PROBLEMS_MODULE
    USE NESTED_IE_MODULE
    USE DISTRIBUTED_LBFGS_MODULE
    USE SAVE_LOAD_DATA_ARRAYS_MODULE
    USE SPLINES_M
    USE SMOOTHERS_MODULE
    IMPLICIT NONE

    PRIVATE

    CHARACTER(len=*), PARAMETER :: STATIONS_IND_FILE="Stations_in_use.lst"


    REAL(DP), PUBLIC, PARAMETER :: STAB_MIN_GRAD_SUPPORT_SCALE=100.0_DP
    PUBLIC :: LOAD_INVERSION_DATA
    PUBLIC :: UPDATE_SIGA_BY_NODE_0
    PUBLIC :: UPDATE_DISTORTION_MATRICIES
    PUBLIC :: SAVE_LBFGS_STATE, LOAD_LBFGS_STATE
    PUBLIC :: SAVE_DLBFGS_STATE, LOAD_DLBFGS_STATE
    PUBLIC :: PRINT_STEP_INFO, PRINT_MINMAX_SIGMA
    PUBLIC :: SAVE_RESPONSES

    PUBLIC :: STORE_LBFGS_TO_DISK_INV
    PUBLIC :: STORE_LBFGS_TO_DISK_INV2

    PUBLIC :: LOAD_IE_SOLUTIONS_FROM_DISK
!    PUBLIC :: STORE_IE_SOLUTIONS_TO_DISK
!    PUBLIC :: STORE_FWD_IE_SOLUTIONS
!    PUBLIC :: STORE_ADJ_IE_SOLUTIONS
    PUBLIC :: SET_NON_LOCAL_TRANSFORMS
    PUBLIC :: SAVE_INVERSION_RESULT
    PUBLIC :: PRINT_HESSIAN_APPOXIMATION_METHOD
#define disable_stabilizers .TRUE.

CONTAINS

    SUBROUTINE LOAD_INVERSION_DATA(run_data_in, mpi, inv_problem)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data_in
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Nrf, Nst
        INTEGER, ALLOCATABLE :: all_st_ind(:)
        INTEGER :: L

        inv_problem%fwd_problem%run_data=run_data_in
        inv_problem%fwd_problem%run_data%STORE_TO_DISK=.FALSE.
        inv_problem%fwd_problem%mpi=mpi
        inv_problem%lambda=run_data_in%inv_input%lambda
        inv_problem%lambda_rng=run_data_in%inv_input%lambda2
        inv_problem%N_lambda=run_data_in%inv_input%N_lambda
        IF (ALL(run_data_in%inv_input%lambda2 > R_ZERO)) THEN
            inv_problem%fwd_problem%run_data%inv_input%hess_type=HESSIAN_FACTR
            inv_problem%fwd_problem%run_data%inv_input%m_hess_type=INIT_HESS_M_OL
            CALL PRINTF_LOG("The L-curve based strategy will be used to find optimal lambda from: ", &
               inv_problem%lambda_rng )
           inv_problem%lambda_def=run_data_in%inv_input%lambda
           IF (inv_problem%lambda_def >  R_ZERO ) THEN 
               CALL PRINTF_LOG("If something wrong happens with  optimal lambda search, lambda will be set to: ", &
                   inv_problem%lambda_def )
           ENDIF
        ENDIF
        inv_problem%store_grad=run_data_in%inv_input%store_grad

        inv_problem%w_by_grad=run_data_in%inv_input%w_by_grad
        IF (inv_problem%store_grad) THEN
            CALL LOGGER("Gradients will be stored to disk")
        ENDIF

        CALL RESHAPE_ANOMALY_BY_MPI(inv_problem%fwd_problem%run_data, mpi)


        CALL LOAD_ALL_STATIONS(inv_problem%fwd_problem%run_data, inv_problem%fwd_problem%NIE_runs, &
            inv_problem%mpi, mpi, inv_problem%Stations,   inv_problem%Base_stations, Nrf, all_st_ind)

        CALL SET_STATION_INDECIES(inv_problem, all_st_ind, Nst )

        IF (ASSOCIATED(inv_problem%fwd_problem%NIE_runs)) THEN
            CALL SET_STATIONS_COMMUNICATORS(inv_problem )
        ENDIF

        IF (run_data_in%inv_input%Normalize_by_Nrf) THEN 
            CALL SCALE_WEIGHTS(inv_problem%stations, R_ONE/Nrf)
            inv_problem%Nrf=Nrf
            CALL PRINTF_LOG("Weights in responses' misfit are normalized by the number of responses:", Nrf)
            CALL LOGGER("In typical (ideal) case that means that acceptable final mistfit should be less than 1")
        ENDIF

        IF (run_data_in%inv_input%store_fields) THEN 
            CALL LOGGER("Modelled fields at stations will be stored for EVERY response in h5 files!")
            CALL LOGGER("Stored fields are NOT distorted but ROTATED by corresponding angle at station")
        ENDIF
        CALL SET_BASE_STATIONS_PROC(inv_problem)
        CALL  SET_OP_BY_FREQS(inv_problem%fwd_problem%run_data)       

        IF (ALLOCATED(inv_problem%stations)) THEN
            CALL PREPARE_MODELLED_RESPONSES(inv_problem%fwd_problem%run_data, &
                inv_problem%Base_stations,  inv_problem%stations)
        ENDIF
        
        L=0
        IF (run_data_in%inv_input%use_DM) THEN 
            ALLOCATE(inv_problem%D_E(2,2, Nst))
            ALLOCATE(inv_problem%DD_E(2,2, Nst))
            inv_problem%D_E=R_ZERO
            inv_problem%DD_E=R_ZERO
            CALL COLLECT_DISTORTION_MATRICIES(inv_problem)
            CALL LOGGER("Distortion matrix approach will be used!")
            L=SIZE(inv_problem%D_E)
        ENDIF

        CALL INITIALAIZE_M(inv_problem)
        CALL FINALIZE_INV_DOMAIN_SETUP(inv_problem)
        L=inv_problem%m_data%L+L
        CALL BROADCAST(L, mpi)
        inv_problem%Nm_loc=GET_SUB_ARRAY_INDEXES(L, mpi)
        
        CALL PREPARE_MATRICES_TO_FREQ_INTERP(inv_problem)
    ENDSUBROUTINE

    SUBROUTINE SAVE_INVERSION_RESULT(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), ALLOCATABLE :: siga(:, :, :)
        INTEGER :: NN(3)
        NN=SHAPE(inv_problem%m_data%mask)

        CALL BROADCAST(NN, inv_problem%mpi)
        IF (inv_problem%fwd_problem%mpi%master) THEN
            ALLOCATE(siga(NN(1), NN(2), NN(3)))
        ELSE
            ALLOCATE(siga(0,0,0))
        ENDIF

        CALL GATHER_QUND_ARRAY_AT_MASTER(inv_problem%fwd_problem%run_data%siga, &
            inv_problem%fwd_problem%mpi, siga)

        IF ( inv_problem%mpi%master) THEN
            CALL SAVE_MODEL_DATA(&
                inv_problem%fwd_problem%run_data%inv_input%final_model_file,&
                inv_problem%m_data,&
                siga)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_STATION_INDECIES(inv_problem, all_st_ind, Nst )
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER, ALLOCATABLE,  INTENT(IN) :: all_st_ind(:)
        INTEGER, INTENT(OUT) :: Nst
        INTEGER, ALLOCATABLE :: all_st(:) 
        INTEGER :: N, I, Ist
        N=1
        IF (inv_problem%mpi%master) THEN
            N=SIZE(all_st_ind)
            CALL BROADCAST(N, inv_problem%mpi)
            ALLOCATE(all_st(N))
            all_st=all_st_ind
            CALL BROADCAST(all_st, inv_problem%mpi)
        ELSE
            CALL BROADCAST(N, inv_problem%mpi)
            ALLOCATE(all_st(N))
            CALL BROADCAST(all_st, inv_problem%mpi)
        ENDIF
        Nst=N
        IF (ALLOCATED(inv_problem%stations)) THEN
            DO Ist=1, SIZE(inv_problem%stations)
                ALL_ST_LOOP: DO I=1, N
                    IF (inv_problem%stations(Ist)%N==all_st(I))  THEN
                        inv_problem%stations(Ist)%Nst=I
                        EXIT ALL_ST_LOOP
                    ENDIF
                ENDDO ALL_ST_LOOP

            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SET_STATIONS_COMMUNICATORS(inv_problem )
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist
        TYPE(MPI_STATE_TYPE) ::tmp_mpi
        IF (ALLOCATED(inv_problem%stations)) THEN
            DO Ist=1, SIZE(inv_problem%stations)
                CALL GET_MPI_BY_COLOR(inv_problem%fwd_problem%mpi, inv_problem%Stations(Ist)%Nst, inv_problem%Stations(Ist)%mpi)
            ENDDO
        ELSE
            CALL GET_MPI_BY_COLOR(inv_problem%fwd_problem%mpi, 0,  tmp_mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SCALE_WEIGHTS(Stations, Q)
        TYPE(STATION_TYPE), ALLOCATABLE, INTENT(INOUT) :: Stations(:)
        REAL(DP), INTENT(IN) :: Q
        INTEGER :: Ist, Irp
        IF (.NOT. ALLOCATED(Stations)) RETURN
        DO Ist=1, SIZE(Stations)
            IF (ALLOCATED(Stations(Ist)%obs_data)) THEN
                DO Irp=1, SIZE(Stations(Ist)%obs_data)
                    Stations(Ist)%obs_data(Irp)%W=Q*Stations(Ist)%obs_data(Irp)%W
                ENDDO
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SAVE_RESPONSES(Stations, K, mpi, fname)
        TYPE (STATION_TYPE), ALLOCATABLE, INTENT(IN) :: Stations(:)
        INTEGER, INTENT(IN) :: K
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        CHARACTER(len=*), INTENT(IN) :: fname
        CHARACTER(len=LEN_TRIM(fname)+6) ::fname2
        CHARACTER(len=5) :: num
        INTEGER :: N
        WRITE(num, '(I0.5)') K
        N=LEN_TRIM(fname)
        fname2=fname(1:N-3)//"_"//num//".h5"
        CALL STORE_ALL_STATIONS(Stations, mpi, fname2)
    ENDSUBROUTINE

    SUBROUTINE SAVE_LBFGS_STATE(state, fname)
        TYPE (LBFGS_STATE), INTENT(IN ) :: state
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T) :: file_id
        IF (fname=='') RETURN
        CALL CREATE_EMPTY_FILE(fname)
        CALL OPEN_FILE_RW(fname, file_id)
        CALL WRITE_ARRAY(state%x, 'x', file_id)
        CALL ADD_ATTRIBUTE(file_id, 'task',  state%task)
        CALL ADD_ATTRIBUTE(file_id, 'csave',  state%csave)
        CALL WRITE_ARRAY(state%lsave, 'lsave', file_id)
        CALL WRITE_ARRAY(state%isave, 'isave', file_id)
        CALL WRITE_ARRAY(state%dsave, 'dsave', file_id)
        CALL WRITE_ARRAY(state%iwa, 'iwa', file_id)
        CALL WRITE_ARRAY(state%wa, 'wa', file_id)
        CALL WRITE_ARRAY(state%g,'g', file_id)
        CALL ADD_ATTRIBUTE(file_id, 'f',  state%f)
        CALL ADD_ATTRIBUTE(file_id, 'L',  state%L)
        CALL ADD_ATTRIBUTE(file_id, 'L_mem',  state%L_mem)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE SAVE_DLBFGS_STATE(dlbfgs, mpi, fname)
        TYPE (LBFGS_DATA_TYPE), INTENT(IN ) :: dlbfgs
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T) :: file_id
        REAL(DP), ALLOCATABLE  ::tmp(:,:)
        INTEGER :: comp_level
        IF (fname=='') RETURN
        CALL CREATE_EMPTY_FILE(fname, mpi)
        CALL OPEN_FILE_RW(fname, file_id, mpi)
        comp_level=HDF5_NO_COMPRESSION_LEVEL

        CALL WRITE_ARRAY(dlbfgs%xk, mpi, 'x', file_id, SAVE_AS_DOUBLE,&
            comp_level)
        CALL WRITE_ARRAY(dlbfgs%gk, mpi, 'g', file_id, SAVE_AS_DOUBLE,&
            comp_level)
        CALL WRITE_ARRAY(dlbfgs%q,  mpi, 'q', file_id, SAVE_AS_DOUBLE,&
            comp_level)
        CALL WRITE_ARRAY(dlbfgs%p,  mpi, 'p', file_id, SAVE_AS_DOUBLE,&
            comp_level)

        ALLOCATE(tmp(dlbfgs%L_mem, dlbfgs%N_loc))

        tmp=TRANSPOSE(dlbfgs%y)
        CALL WRITE_ARRAY(tmp, mpi, 'y', file_id, SAVE_AS_DOUBLE,&
            comp_level)

        tmp=TRANSPOSE(dlbfgs%s)
        CALL WRITE_ARRAY(tmp, mpi, 's', file_id, SAVE_AS_DOUBLE,&
            comp_level)

        IF (mpi%master) THEN
            CALL WRITE_ARRAY(dlbfgs%alpha, 'alpha', file_id, SAVE_AS_DOUBLE,&
            comp_level)
            CALL WRITE_ARRAY(dlbfgs%rho, 'rho', file_id, SAVE_AS_DOUBLE,&
            comp_level)
            CALL ADD_ATTRIBUTE(file_id, 'L_mem',  dlbfgs%L_mem)
            CALL ADD_ATTRIBUTE(file_id, 'N_u',  dlbfgs%N_u)
            CALL ADD_ATTRIBUTE(file_id, 'K',  dlbfgs%K)
            CALL ADD_ATTRIBUTE(file_id, 'f',  dlbfgs%f)
            CALL ADD_ATTRIBUTE(file_id, 'g_norm',  dlbfgs%gk_nrm)
            CALL ADD_ATTRIBUTE(file_id, 'p_norm',  dlbfgs%p_nrm)
            CALL ADD_ATTRIBUTE(file_id, 'pg',  dlbfgs%pg)
            CALL ADD_ATTRIBUTE(file_id, 'theta',  dlbfgs%theta)
        ENDIF
        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE

    SUBROUTINE LOAD_LBFGS_STATE(fname, state)
        CHARACTER(len=*), INTENT(IN) :: fname
        TYPE (LBFGS_STATE), INTENT(INOUT) :: state
        INTEGER(HID_T) :: file_id
        INTEGER(L_INT) :: N, L
        CALL OPEN_FILE_RD(fname, file_id)

        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'f',  state%f)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'L',  state%L)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'L_mem',  state%L_mem)

        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'task',  state%task)
        CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'csave',  state%csave)
        
        CALL READ_ARRAY  (file_id, 'lsave', state%lsave)
        CALL READ_ARRAY (file_id, 'isave', state%isave)
        CALL READ_ARRAY (file_id, 'dsave', state%dsave)

        ALLOCATE(state%x(state%L))
        CALL READ_ARRAY  (file_id, 'x', state%x)
        ALLOCATE(state%g(state%L))
        CALL READ_ARRAY  (file_id, 'g', state%g)

        L=state%L
        ALLOCATE ( state%iwa(3*L) )
        CALL READ_ARRAY  (file_id, 'iwa', state%iwa)
        N=2*state%L_mem*L + 5*L + 11*state%L_mem**2 + 8*state%L_mem
        ALLOCATE ( state%wa(N) )
        CALL READ_ARRAY  (file_id, 'wa', state%wa)

        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE LOAD_DLBFGS_STATE(dlbfgs, mpi, fname)
        TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: dlbfgs
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        CHARACTER(len=*), INTENT(IN) :: fname
        INTEGER(HID_T) :: file_id
        INTEGER :: L_mem, N_u, K, N_loc(2), L_loc
        REAL(DP), ALLOCATABLE  ::tmp(:,:)
        IF (fname=='') RETURN
        CALL OPEN_FILE_RD(fname, file_id, mpi)
        IF (mpi%master) THEN
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'L_mem',  L_mem)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'N_u',  N_u)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'K',  K)
            CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'f',  dlbfgs%f)

            CALL READ_ATTRIBUTE_IF_DEFINED (file_id, 'g_norm',  dlbfgs%gk_nrm)
            CALL READ_ATTRIBUTE_IF_DEFINED (file_id, 'p_norm',  dlbfgs%p_nrm)
            CALL READ_ATTRIBUTE_IF_DEFINED (file_id, 'pg',  dlbfgs%pg)
            CALL READ_ATTRIBUTE_IF_DEFINED (file_id, 'theta',  dlbfgs%theta)
        ENDIF
        CALL BROADCAST(L_mem, mpi)
        CALL BROADCAST(N_u, mpi)
        CALL BROADCAST(K, mpi)
        CALL BROADCAST(dlbfgs%f, mpi)
        CALL BROADCAST(dlbfgs%gk_nrm, mpi)
        CALL BROADCAST(dlbfgs%p_nrm, mpi)
        CALL BROADCAST(dlbfgs%pg, mpi)
        CALL BROADCAST(dlbfgs%theta, mpi)



        N_loc=GET_SUB_ARRAY_INDEXES(N_u, mpi)
        L_loc=N_loc(2)-N_loc(1)+1
        CALL ALLOCATE_LBFGS_ARRAYS(L_mem, N_u, L_loc, dlbfgs)
        dlbfgs%K=K

        ALLOCATE(tmp(L_mem, L_loc))

        CALL READ_ARRAY(file_id, 'x', mpi, dlbfgs%xk)
        CALL READ_ARRAY(file_id, 'g', mpi, dlbfgs%gk)
        CALL READ_ARRAY(file_id, 'q', mpi, dlbfgs%q)
        CALL READ_ARRAY(file_id, 'p', mpi, dlbfgs%p)

        CALL READ_ARRAY(file_id, 'y', mpi, tmp)
        dlbfgs%y=TRANSPOSE(tmp)

        CALL READ_ARRAY(file_id, 's', mpi, tmp)
        dlbfgs%s=TRANSPOSE(tmp)

        IF (mpi%master) THEN
            CALL READ_ARRAY(file_id, 'alpha', dlbfgs%alpha)
            CALL READ_ARRAY(file_id, 'rho',  dlbfgs%rho)
        ENDIF
        CALL BROADCAST(dlbfgs%alpha, mpi)
        CALL BROADCAST(dlbfgs%rho, mpi)

        CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
    ENDSUBROUTINE

    SUBROUTINE SET_BASE_STATIONS_PROC(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist, Ib
        IF (.NOT. ALLOCATED(inv_problem%Base_stations)) RETURN
        ALLOCATE(inv_problem%Base_stations_proc(SIZE(inv_problem%Base_stations)))
        ASSOCIATE(Stations=>inv_problem%Stations, &
                Base_Stations=>inv_problem%Base_stations, &
                Base_Stations_proc=>inv_problem%Base_stations_proc,&
                mpi=>inv_problem%fwd_problem%mpi)
            inv_problem%Base_stations_proc=0
            IF (ALLOCATED(inv_problem%Stations)) THEN
                DO Ib=1, SIZE(Base_Stations)
                    DO Ist=1, SIZE(Stations)
                        IF (Stations(Ist)%N==Base_Stations(Ib)) THEN
                            Base_Stations_proc(Ib)=mpi%me
                        ENDIF
                    ENDDO
                ENDDO
            ENDIF
            CALL GET_SUM(Base_Stations_proc, mpi)
        END ASSOCIATE
    ENDSUBROUTINE


    FUNCTION GET_STATION_LOC_INDEX(Stations, I) RESULT (I_loc)
        TYPE(STATION_TYPE), INTENT(IN) :: Stations(:)
        INTEGER, INTENT(IN) :: I
        INTEGER :: I_loc
        DO I_loc=1, SIZE(Stations)
            IF (Stations(I_loc)%N==I) RETURN
        ENDDO
        I_loc=-1
    ENDFUNCTION
     
    SUBROUTINE UPDATE_SIGA_BY_NODE_0(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        
        IF (inv_problem%fwd_problem%mpi%master) THEN
            CALL BROADCAST(inv_problem%m_data%m, inv_problem%mpi0)
        ENDIF
        CALL M_TO_SIGMA(inv_problem%m_data)

        CALL SCATTER_QUND_ARRAY_FROM_MASTER(inv_problem%m_data%siga, &
            inv_problem%fwd_problem%mpi, &
            inv_problem%fwd_problem%run_data%siga)
    ENDSUBROUTINE


    SUBROUTINE UPDATE_DISTORTION_MATRICIES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist
        INTEGER :: ND(3)
        IF(inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
            CALL BROADCAST(inv_problem%D_E, inv_problem%mpi)
            IF (ALLOCATED(inv_problem%stations)) THEN
                DO Ist=1, SIZE(inv_problem%Stations)
                    inv_problem%Stations(Ist)%D_E= &
                        inv_problem%D_E(:,:, inv_problem%Stations(Ist)%Nst)
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE COLLECT_DISTORTION_MATRICIES(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: Ist
        IF(inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
            inv_problem%D_E=R_ZERO
            IF (ALLOCATED(inv_problem%stations)) THEN
                DO Ist=1, SIZE(inv_problem%Stations)
                    inv_problem%D_E(:,:, inv_problem%Stations(Ist)%Nst)=&
                        inv_problem%Stations(Ist)%D_E
                ENDDO
            ENDIF
            CALL GET_SUM_AT_MASTER(inv_problem%D_E, inv_problem%fwd_problem%mpi)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE INITIALAIZE_M(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT):: inv_problem
        INTEGER :: loc_size(3)
        LOGICAL :: init_ref, ref_3D
        ASSOCIATE(siga=>inv_problem%fwd_problem%run_data%siga, &
                m_data=>inv_problem%m_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                run_data=>inv_problem%fwd_problem%run_data, &
                SK=>inv_problem%fwd_problem%run_data%inv_input%Stab_kind)

            loc_size=SHAPE(siga)
            m_data%tf_op%sigma2m=run_data%inv_input%sigma2m
            inv_problem%stab_data%stab_kind=SK

            ref_3D=.TRUE.
            IF (mpi%master) THEN
                inv_problem%m_data%mm(1)=run_data%inv_input%min_sig
                inv_problem%m_data%mm(2)=run_data%inv_input%max_sig
                CALL LOAD_MODEL_DATA(inv_problem%fwd_problem%run_data%inv_input%initial_model_file,&
                    inv_problem%m_data,  inv_problem%D_E)
                loc_size=SHAPE(inv_problem%m_data%mask)
            ENDIF
            CALL BROADCAST(m_data%L, mpi)

            IF ( .NOT. mpi%master) ALLOCATE(inv_problem%m_data%m(m_data%L))
            ALLOCATE(inv_problem%stab_data%lsg(m_data%L))
            ALLOCATE(inv_problem%m_data%tf_op%lsg(m_data%L))
            ALLOCATE(inv_problem%m_data%tf_op%sg(m_data%L))
            ALLOCATE(inv_problem%m_data%tf_op%d1lsg(m_data%L))
            ALLOCATE(inv_problem%m_data%tf_op%d2lsg(m_data%L))

            CALL BROADCAST(m_data%tf_op%sigma2m, mpi)
            IF (m_data%tf_op%sigma2m/=M_AS_LOG_SIGMA) THEN
                IF (.NOT.  mpi%master) THEN
                    ALLOCATE(m_data%tf_op%u_bnd(m_data%L))
                    ALLOCATE(m_data%tf_op%l_bnd(m_data%L))
                ENDIF
                CALL BROADCAST(m_data%tf_op%u_bnd, mpi)
                CALL BROADCAST(m_data%tf_op%l_bnd, mpi)
            ENDIF
            CALL BROADCAST(loc_size, mpi)
            IF ( .NOT. ALLOCATED(inv_problem%m_data%mask)) THEN
                ALLOCATE(inv_problem%m_data%mask(loc_size(1), loc_size(2), loc_size(3)))
            ENDIF
            CALL BROADCAST(inv_problem%m_data%mask, mpi)
            CALL SET_NON_LOCAL_TRANSFORMS(run_data, inv_problem%m_data, inv_problem%fwd_problem%mpi)
            inv_problem%stab_data%sg_smooth=run_data%inv_input%av_opts%use_for_stab
            
            IF (ASSOCIATED(inv_problem%m_data%tf_op%t_data)) THEN
                CALL PRINTF_LOG('Use smoothed sigma in stabilizer: ', &
                    inv_problem%stab_data%sg_smooth)
            ENDIF

            IF (NEED_M0(SK) ) THEN
                init_ref=.FALSE.
                IF (mpi%master) THEN
                    IF (inv_problem%stab_data%stab_kind /=  STAB_M_DIFF_NORM) THEN
                        CALL LOAD_REFERENCE_MODEL(&
                            inv_problem%fwd_problem%run_data%&
                            &inv_input%initial_model_file,&
                            SIG_STAB_REF_NAME, &
                            inv_problem%m_data, inv_problem%stab_data%lsg_ref)
                    ENDIF

                    IF ( .NOT. ALLOCATED(inv_problem%stab_data%lsg_ref)) THEN
                        CALL LOAD_REFERENCE_MODEL(inv_problem%fwd_problem%&
                            run_data%inv_input%initial_model_file,&
                            M_REF_NAME, &
                            inv_problem%m_data, inv_problem%stab_data%lsg_ref)
                        ref_3D=.FALSE.
                    ENDIF
                    init_ref= .NOT. ALLOCATED(inv_problem%stab_data%lsg_ref)
                    IF ( init_ref ) THEN
                        ALLOCATE(inv_problem%stab_data%lsg_ref(m_data%L))
                    ENDIF
                ELSE
                    ALLOCATE(inv_problem%stab_data%lsg_ref(m_data%L))
                ENDIF
                CALL BROADCAST(init_ref, mpi)
                CALL BROADCAST(ref_3D, mpi)

                IF ( init_ref ) THEN
                    CALL BROADCAST(inv_problem%m_data%m, mpi)

                    IF (inv_problem%stab_data%stab_kind /=  STAB_M_DIFF_NORM) THEN
                        CALL M_TO_LOG_SIGMA_OP(inv_problem%m_data%m, inv_problem%m_data%tf_op, &
                            inv_problem%stab_data%sg_smooth,  inv_problem%stab_data%lsg_ref)
                    ELSE
                        inv_problem%stab_data%lsg_ref=inv_problem%m_data%m
                    ENDIF
                ELSE
                    CALL BROADCAST(inv_problem%stab_data%lsg_ref, mpi)
                    IF (inv_problem%stab_data%stab_kind /=  STAB_M_DIFF_NORM) THEN
                        IF ( .NOT. ref_3D) THEN
                            CALL M_TO_LOG_SIGMA_OP(inv_problem%m_data%tf_op, &
                                 inv_problem%stab_data%sg_smooth, &
                                 inv_problem%stab_data%lsg_ref)
                        ENDIF
                    ENDIF
                ENDIF
            ENDIF

            IF (mpi%master) THEN
                CALL SET_M_SCALE(inv_problem)
            ENDIF

            CALL UPDATE_DISTORTION_MATRICIES(inv_problem)
            CALL UPDATE_SIGA_BY_NODE_0(inv_problem)

        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE SET_NON_LOCAL_TRANSFORMS(run_data, m_data, mpi)
        TYPE (RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MODEL_PARAMETRIZATION_TYPE), TARGET,  INTENT(INOUT) :: m_data
        TYPE(MPI_STATE_TYPE), TARGET, OPTIONAL :: mpi
        TYPE (INT_AVERAGE_DATA), POINTER :: pav
        INTEGER :: Iz
        ASSOCIATE(inv_input=>run_data%inv_input)
            IF (inv_input%av_opts%Nxy <= 0 .AND. inv_input%av_opts%Nz <=0) THEN
                IF (PRESENT(mpi)) THEN
                    m_data%tf_op%APPLY_NL_TRANSFORM=>WINDOW_AVERAGING_WRP
                    m_data%tf_op%APPLY_NL_TRANSFORM_T=>WINDOW_AVERAGING_T_WRP
                    m_data%tf_op%t_data=>mpi
                ENDIF
                RETURN
            ENDIF

            ALLOCATE(pav)
            m_data%tf_op%t_data=>pav

            pav%N_xy=inv_input%av_opts%Nxy
            pav%N_z=inv_input%av_opts%Nz
            pav%a_x=inv_input%av_opts%a_x
            pav%a_y=inv_input%av_opts%a_y
            pav%a_z=inv_input%av_opts%a_z

            CALL PRINTF_LOG('N_xy: ', pav%N_xy)
            CALL PRINTF_LOG('N_z: ', pav%N_z)

            CALL PRINTF_LOG('a_x: ', pav%a_x)
            CALL PRINTF_LOG('a_y: ', pav%a_y)
            CALL PRINTF_LOG('a_z: ', pav%a_z)

            pav%mask=>m_data%mask
            IF (PRESENT(mpi)) THEN
                pav%mpi=>mpi
            ENDIF
            m_data%tf_op%APPLY_NL_TRANSFORM=>WINDOW_AVERAGING_WRP
            m_data%tf_op%APPLY_NL_TRANSFORM_T=>WINDOW_AVERAGING_T_WRP

            IF (.NOT.  run_data%solver%SPHERICAL) THEN
                ALLOCATE(pav%v_cell(&
                    run_data%CART_Anomaly%Nz, &
                    run_data%CART_Anomaly%Nx, &
                    run_data%CART_Anomaly%Ny  &
                    ))
                DO Iz=1, run_data%CART_Anomaly%Nz
                    pav%v_cell(Iz,:,:)=&
                        run_data%CART_Anomaly%dx* &
                        run_data%CART_Anomaly%dy*run_data%CART_Anomaly%dz(Iz)
                ENDDO
            ENDIF
            
            
            IF (inv_input%av_opts%use_ref_in_op) THEN
                CALL LOAD_REFERENCE_MODEL(run_data%inv_input%initial_model_file,&
                    SIG_PRM_REF_NAME, &
                    m_data, m_data%tf_op%lsig_ref)
                CALL LOGGER('Refrence model is used in nonlocal transformation')
                IF (ALLOCATED(m_data%tf_op%lsig_ref)) THEN
                    CALL M_TO_LOG_SIGMA_ELEM_WISE(m_data%tf_op, m_data%tf_op%lsig_ref)
                ELSE
                    ALLOCATE(m_data%tf_op%lsig_ref(m_data%L))
                    CALL M_TO_LOG_SIGMA_ELEM_WISE(m_data%m, m_data%tf_op, m_data%tf_op%lsig_ref)
                ENDIF
            ELSE
                CALL LOGGER('No refrence model in nonlocal transformation')
                ALLOCATE(m_data%tf_op%lsig_ref(m_data%L))
                m_data%tf_op%lsig_ref=R_ZERO
            ENDIF

            CALL PREPARATIONS_FOR_WINDOW_AVERAGING(pav)
        END ASSOCIATE
    ENDSUBROUTINE


    FUNCTION NEED_M0(SK) RESULT(RES)
        INTEGER, INTENT(IN) :: SK
        LOGICAL :: RES
        RES=SK == STAB_M_DIFF_NORM &
            .OR. SK == STAB_GRAD_INIT_NORM &
            .OR. SK == STAB_LAP_INIT_NORM 
    ENDFUNCTION

    SUBROUTINE SET_M_SCALE(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT):: inv_problem
        REAL(DP), ALLOCATABLE :: m_sc(:)

        ! CALL LOAD_M_SCALE_FROM_INPUT(m_sc)
        IF ( inv_problem%fwd_problem%run_data%inv_input%w_by_depths>R_ZERO ) THEN

            CALL GET_M_SCALE_BY_DEPTHS(&
                inv_problem%fwd_problem%run_data%CART_Anomaly, &
                R_ONE/inv_problem%fwd_problem%run_data%inv_input%w_by_depths, &
                inv_problem%m_data, m_sc)
            m_sc=m_sc/MAXVAL(m_sc)
            CALL CHANGE_M_SCALE(inv_problem%m_data, m_sc)
        ENDIF
    ENDSUBROUTINE
    



    SUBROUTINE FINALIZE_INV_DOMAIN_SETUP(inv_problem)
        TYPE(INVERSE_PROBLEM), TARGET,  INTENT(INOUT):: inv_problem
        INTEGER ::  Iz, L
        REAL(DP) :: V0, hmin
        
        ASSOCIATE(siga=>inv_problem%fwd_problem%run_data%siga, &
                m_data=>inv_problem%m_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                run_data=>inv_problem%fwd_problem%run_data, &
                SK=>inv_problem%fwd_problem%run_data%inv_input%Stab_kind)

            L=inv_problem%m_data%L
            CALL BROADCAST(L, mpi)
            ALLOCATE(inv_problem%grad(L))
            inv_problem%grad=R_ZERO
            inv_problem%stab_data%mpi=>inv_problem%fwd_problem%mpi 
            IF (inv_problem%mpi%master .OR. ASSOCIATED(inv_problem%stab_data%mpi)) THEN
                ALLOCATE(inv_problem%stab_grad(m_data%L))
                inv_problem%stab_grad=R_ZERO
            ENDIF
            

            IF (.NOT.  run_data%solver%SPHERICAL) THEN
                
                ALLOCATE(inv_problem%stab_data%cell_weights(&
                    run_data%CART_Anomaly%Nz, &
                    run_data%CART_Anomaly%Nx, &
                    run_data%CART_Anomaly%Ny))
                DO Iz=1,run_data%CART_Anomaly%Nz
                    inv_problem%stab_data%cell_weights(Iz,:,:)=&
                        run_data%CART_Anomaly%dx* &
                        run_data%CART_Anomaly%dy*run_data%CART_Anomaly%dz(Iz)
                ENDDO
                hmin=GEOM_AVERAGE([run_data%CART_Anomaly%dx, run_data%CART_Anomaly%dy, &
                    run_data%CART_Anomaly%dz])
                V0=SUM(inv_problem%stab_data%cell_weights)

                ALLOCATE(inv_problem%m_dist%mask(&
                    run_data%CART_Anomaly%Nz, &
                    run_data%CART_Anomaly%Nx, &
                    run_data%CART_Anomaly%Ny_loc(1):run_data%CART_Anomaly%Ny_loc(2)&
                    ))
                ALLOCATE(inv_problem%m_dist%cell_volume(&
                    run_data%CART_Anomaly%Nz, &
                    run_data%CART_Anomaly%Nx, &
                    run_data%CART_Anomaly%Ny_loc(1):run_data%CART_Anomaly%Ny_loc(2)&
                    ))
                DO Iz=1, run_data%CART_Anomaly%Nz
                    inv_problem%m_dist%cell_volume(Iz,:,:)=&
                        run_data%CART_Anomaly%dx* &
                        run_data%CART_Anomaly%dy*run_data%CART_Anomaly%dz(Iz)
                ENDDO
            ENDIF

            IF ( .NOT. ALLOCATED(inv_problem%m_data%mask)) THEN 
                ALLOCATE(inv_problem%m_data%mask(0,0,0))
            ENDIF
            CALL SCATTER_QUND_ARRAY_FROM_MASTER(inv_problem%m_data%mask, &
                mpi, inv_problem%m_dist%mask)
            
            CALL BROADCAST(V0, mpi)
            CALL BROADCAST(hmin, mpi)

            inv_problem%V_domain=V0

            inv_problem%stab_data%stab_params(2,:)=R_ONE

            inv_problem%stab_data%stab_params(2, STAB_GRAD_NORM)=hmin*V0**(R_ONE/R_THREE)/V0
            inv_problem%stab_data%stab_params(2, STAB_LAP_NORM)=hmin**3*V0**(R_ONE/R_THREE)/V0
            inv_problem%stab_data%stab_params(2, STAB_GRAD_INIT_NORM)=hmin*V0**(R_ONE/R_THREE)/V0
            inv_problem%stab_data%stab_params(2, STAB_LAP_INIT_NORM)=hmin**3*V0**(R_ONE/R_THREE)/V0

            
            IF (SK == STAB_GRAD_INIT_NORM .OR. SK == STAB_GRAD_NORM) THEN
                inv_problem%stab_data%alpha= &
                    inv_problem%fwd_problem%run_data%inv_input%stab_params(1:3)&
                    /SUM(inv_problem%fwd_problem%run_data%inv_input%stab_params(1:3))*3.0_DP
                CALL PRINTF_LOG('Weights for gradient components:', &
                  inv_problem%stab_data%alpha)
            ELSE
                CALL ALLOCATE_SAME_SHAPE(inv_problem%fwd_problem%run_data%inv_input%stab_params, &
                    inv_problem%stab_data%opts)
                inv_problem%stab_data%opts=inv_problem%fwd_problem%run_data%inv_input%stab_params
            ENDIF

            IF (run_data%inv_input%hess_type==HESSIAN_FACTR) THEN
                ALLOCATE(inv_problem%mf_grad(m_data%L))
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    FUNCTION GEOM_AVERAGE(A) RESULT(RES)
        REAL(DP), INTENT(IN) :: A(:)
        REAL(DP) :: RES
        RES= SUM(LOG(A))/SIZE(A)
        RES=EXP(RES)
    ENDFUNCTION

    SUBROUTINE PRINT_HESSIAN_APPOXIMATION_METHOD(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem

        IF (inv_problem%HESSIAN_TP== HESSIAN_OL) THEN
            CALL LOGGER ('Initial INVERSE Hessian is approximatedd by Oren–Luenberger scaling') 
            IF (inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
                IF (inv_problem%HESSIAN_DM_INIT==INIT_HESS_DM_OL_AS_M) THEN
                    CALL LOGGER ('The same  Oren–Luenberger scalar is  used for distortion matrix and m-values') 
                ELSE
                    CALL LOGGER ('Different  Oren–Luenberger scalars  are  used for distortion matrix and m-values') 
                ENDIF
            ENDIF
        ELSEIF (inv_problem%HESSIAN_TP==HESSIAN_M_STAB) THEN
            CALL LOGGER ('Initial Hessian is approximated according to TULIP method: B0=tau I+lambda*B_{stab}') 
            SELECT CASE (inv_problem%HESSIAN_M_INIT)

                CASE( INIT_HESS_M_STAB)
                    CALL LOGGER ('If argmin of ||s-(y-lambda*B_{stab}*s)/tau||^2, i.e. tau is positive to use it ') 
                    CALL LOGGER ('Else use the (always positive) argmin of ||s*sqrt(tau)-(y-lambda*B_{stab}*s)/sqrt(tau)||^2 ') 
                CASE( INIT_HESS_M_STAB_ITER)
                    CALL LOGGER ('The constant is argmin of ||s-(tau+B_{stab})^{-1}y||^2') 
                    CALL LOGGER ('Newton method will be used to solve problem above') 
            ENDSELECT
            IF (inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
                IF (inv_problem%HESSIAN_DM_INIT==INIT_HESS_DM_OL_AS_M) THEN
                    CALL LOGGER ('The same scalar is  used for distortion matrix and m-values') 
                ELSE
                    CALL LOGGER ('Oren–Luenberger scalar is used to approximate initial inverse Hessian for  distortion matrix ') 
                ENDIF
            ENDIF
        ELSEIF (inv_problem%HESSIAN_TP==HESSIAN_FACTR) THEN
                CALL LOGGER ('Approximated inverse Hessian is based on factorization approach') 
            SELECT CASE (inv_problem%HESSIAN_M_INIT)

                CASE( INIT_HESS_M_OL)
                    CALL LOGGER ('Initial INVERSE Hessian for misfit square only is approximatedd by Oren–Luenberger scaling') 
                CASE( INIT_HESS_M_PGRAD)
                    CALL LOGGER ('Initial INVERSE Hessian for misfit square only is approximatedd by diagonal matrix') 
            ENDSELECT
            IF (inv_problem%fwd_problem%run_data%inv_input%use_DM) THEN
                IF (inv_problem%HESSIAN_DM_INIT==INIT_HESS_DM_OL_AS_M) THEN
                    CALL LOGGER ('The same scalar is  used for distortion matrix and m-values') 
                ELSE
                    CALL LOGGER ('Oren–Luenberger scalar is used to approximate initial inverse Hessian for  distortion matrix ') 
                ENDIF
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE PRINT_STEP_INFO(K, inv_problem)
        INTEGER, INTENT(IN) :: K
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        REAL(DP) :: m_grad_nrm(2), s_grad_nrm(2)
        REAL(DP) :: a, b, c, gpr
        INTEGER :: I, L
        IF ( .NOT. inv_problem%mpi%master) RETURN
        m_grad_nrm=R_ZERO
        s_grad_nrm=R_ZERO
        c=R_ZERO
        gpr=R_ZERO
        L=inv_problem%m_data%L
        DO I=1, L
            a=inv_problem%stab_grad(I)*inv_problem%lambda
            b=inv_problem%grad(I)-a
            s_grad_nrm(1)=MAX(s_grad_nrm(1), ABS(a))
            s_grad_nrm(2)=s_grad_nrm(2)+a**2
            m_grad_nrm(1)=MAX(m_grad_nrm(1), ABS(b))
            m_grad_nrm(2)=m_grad_nrm(2)+b**2
            gpr=gpr+b*inv_problem%grad(I)
            c=c+inv_problem%grad(I)**2
        ENDDO 

        s_grad_nrm(2)=SQRT(s_grad_nrm(2))
        m_grad_nrm(2)=SQRT(m_grad_nrm(2))
        c=SQRT(c)
        gpr=gpr/m_grad_nrm(2)/c
        gpr=ACOS(gpr)/PI*180.0_DP
     
        CALL PRINT_FORMATTED_INFO_LINE(K, "Responses' misfit", SQRT(inv_problem%resp_misfit2))
        CALL PRINT_FORMATTED_INFO_LINE(K, "Responses' max misfit", inv_problem%max_wdiff)
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Misfit gradient max', m_grad_nrm(1) )
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Misfit gradient L2 norm', m_grad_nrm(2) )

        CALL PRINT_FORMATTED_INFO_LINE(K, 'Stabilizer value',  inv_problem%stab_val)
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Stabilizer gradient max', s_grad_nrm(1))
        CALL PRINT_FORMATTED_INFO_LINE(K, 'Stabilizer gradient L2 norm', s_grad_nrm(2))

        CALL PRINT_FORMATTED_INFO_LINE(K, '||Stab gradient||/Stab value', s_grad_nrm(2)/inv_problem%stab_val)
        CALL PRINT_FORMATTED_INFO_LINE(K, '||Total gradient||/||Misfit gradient||', c/m_grad_nrm(2))
        CALL PRINT_FORMATTED_INFO_LINE(K, "Angle between  total and misfit's gradient", gpr)
    ENDSUBROUTINE

    SUBROUTINE PRINT_MINMAX_SIGMA(K, inv_problem)
        INTEGER, INTENT(IN) :: K
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        REAL(DP) :: sig_min
        REAL(DP) :: sig_max
        IF (inv_problem%mpi%master) THEN
            sig_min=MINVAL(inv_problem%m_data%tf_op%lsg)
            sig_max=MAXVAL(inv_problem%m_data%tf_op%lsg)
            sig_min=EXP(sig_min)
            sig_max=EXP(sig_max)
            CALL PRINT_FORMATTED_INFO_LINE(K, 'Min sigma', sig_min)
            CALL PRINT_FORMATTED_INFO_LINE(K, 'Max sigma', sig_max)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE PRINT_FORMATTED_INFO_LINE(K, label, val)
        INTEGER, INTENT(IN) :: K
        CHARACTER(len=*), INTENT(IN) :: label
        REAL(DP), INTENT(IN) :: val
        CHARACTER(len=256) :: msg
        CHARACTER(len=*), PARAMETER :: INFO_FMT='(A, 1X, I4, 1X, A45, 1X, ES12.5E3)'
        CHARACTER(len=45) :: str
        str=TRIM(label)//':'
        WRITE(msg, INFO_FMT) 'FWD RUN:', K, str, val
        CALL LOGGER(msg)
    ENDSUBROUTINE

    SUBROUTINE SAVE_STATIONS_LST(inv_problem, all_st)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem
        INTEGER, INTENT(IN) :: all_st(:)
        INTEGER :: U
        CHARACTER(len=:), ALLOCATABLE :: fname
        IF (inv_problem%mpi%master) THEN
            ALLOCATE(CHARACTER(len=LEN(STATIONS_IND_FILE)):: fname)
            fname=STATIONS_IND_FILE
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR, fname)
            U=OPEN_FOR_WRITE(fname)
            WRITE(U, '(I8)') all_st
            CLOSE(U)
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE LOAD_INITIAL_MODELS_NIE(mpi, fwd_problem, m_out)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FORWARD_PROBLEM), INTENT(INOUT) :: fwd_problem
        TYPE(MODEL_PARAMETRIZATION_TYPE), INTENT(INOUT) :: m_out
        TYPE(NESTED_MODEL_DATA_TYPE) :: m_tree
        IF (.NOT. ASSOCIATED( fwd_problem%NIE_runs)) RETURN 
        CALL PREPARE_INITIAL_MODELS_NIE_REC(fwd_problem%run_data, mpi, &
            fwd_problem%NIE_runs, m_tree)
        CALL PREPARE_INITIAL_MODELS_NIE(fwd_problem%run_data, &
            fwd_problem%NIE_runs, m_tree, m_out)

    ENDSUBROUTINE

   RECURSIVE SUBROUTINE PREPARE_INITIAL_MODELS_NIE_REC(run_data, mpi, NIE_runs, m_tree)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (NIE_RUN_DATA_TREE), POINTER, INTENT(IN) :: NIE_runs(:)
        TYPE(NESTED_MODEL_DATA_TYPE), INTENT(INOUT) :: m_tree
        INTEGER :: I
        INTEGER(kind=c_int8_t), POINTER :: ptr(:)
        INTEGER(HID_T) :: file_id
        TYPE(MPI_STATE_TYPE) :: mpi_self
        REAL(DP), ALLOCATABLE :: D(:,:,:)
        REAL(DP), ALLOCATABLE :: m0(:)
        CALL OPEN_FILE_BY_IMAGE_RD_MPI(run_data%inv_input%initial_model_file, mpi, file_id, ptr)
        CALL LOAD_MODEL_DATA(file_id, m_tree%m_data, D, m0)
        CALL FINALIZE_WORK_WITH_FILE(file_id)
        DEALLOCATE(ptr)
        CALL SET_NEG_VAL_TO_MASK_FIX(SIZE(m_tree%m_data%Mask), m_tree%m_data%Mask)
        IF (ASSOCIATED(NIE_runs)) THEN
            ALLOCATE(m_tree%nested(SIZE(NIE_runs)))
            DO I=1, SIZE(NIE_runs)
                CALL PREPARE_INITIAL_MODELS_NIE_REC(NIE_runs(I)%run_data, mpi, &
                    NIE_runs(I)%NIE_runs, m_tree%nested(I))
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_LBFGS_TO_DISK_INV( dlbfgs )
        TYPE(LBFGS_DATA_TYPE ), INTENT(IN):: dlbfgs
        SELECTTYPE (p=>dlbfgs%A)
        TYPE IS (INVERSE_PROBLEM)
            CALL SAVE_DLBFGS_STATE(dlbfgs, p%mpi,&
                p%fwd_problem%run_data%inv_input%lbfgs_state_out)
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE STORE_LBFGS_TO_DISK_INV2(p )
        CLASS(*), POINTER, INTENT(IN) :: p
        SELECTTYPE (p)
            TYPE IS (OPT_FUNC_DATA)
            CALL SAVE_DLBFGS_STATE(p%dlbfgs, p%inv_problem%mpi,&
                p%inv_problem%fwd_problem%run_data%inv_input%lbfgs_state_out)
            CALL LOGGER('LBFGS data has been saved')
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE STORE_IE_SOLUTIONS_TO_DISK(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I, Ns
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        INTEGER(HID_T) :: file_id
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                fwd_fields=>inv_problem%fwd_problem%res_fields%fields, &
                adj_fields=>inv_problem%adjoint_fields%fields)
            Ns=SIZE(fwd_fields)
            ALLOCATE(CHARACTER(len=LEN(inv_problem%fwd_problem%run_data%inv_input%ie_sol_out)) :: fname)
            fname=inv_problem%fwd_problem%run_data%inv_input%ie_sol_out
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                fname )
           
            CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)
            DO I=1, Ns
                IF (fwd_fields(I)%SPHERICAL) THEN
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    CALL WRITE_ARRAY(fwd_fields(I)%E_sol_sph, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    CALL WRITE_ARRAY(adj_fields(I)%E_sol_sph, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ELSE
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    CALL WRITE_ARRAY(fwd_fields(I)%E_sol_cart, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    CALL WRITE_ARRAY(adj_fields(I)%E_sol_cart, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ENDIF
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE STORE_FWD_IE_SOLUTIONS(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I, Ns
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        INTEGER(HID_T) :: file_id
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                fwd_fields=>inv_problem%fwd_problem%res_fields%fields)
            Ns=SIZE(fwd_fields)
            ALLOCATE(CHARACTER(len=LEN(inv_problem%fwd_problem%run_data%inv_input%ie_sol_out)) :: fname)
            fname=inv_problem%fwd_problem%run_data%inv_input%ie_sol_out
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                fname )
           
            CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)
            DO I=1, Ns
                IF (fwd_fields(I)%SPHERICAL) THEN
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    CALL WRITE_ARRAY(fwd_fields(I)%E_sol_sph, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ELSE
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    CALL WRITE_ARRAY(fwd_fields(I)%E_sol_cart, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ENDIF
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE STORE_ADJ_IE_SOLUTIONS(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I, Ns
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        INTEGER(HID_T) :: file_id
        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                fwd_fields=>inv_problem%fwd_problem%res_fields%fields, &
                adj_fields=>inv_problem%adjoint_fields%fields)
            Ns=SIZE(fwd_fields)
            ALLOCATE(CHARACTER(len=LEN(inv_problem%fwd_problem%run_data%inv_input%ie_sol_out)) :: fname)
            fname=inv_problem%fwd_problem%run_data%inv_input%ie_sol_out
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%OUTPUT_DIR,&
                fname )
           
            CALL OPEN_OR_CREATE_FILE_RW(fname, file_id, mpi)
            DO I=1, Ns
                IF (fwd_fields(I)%SPHERICAL) THEN
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    CALL WRITE_ARRAY(adj_fields(I)%E_sol_sph, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ELSE
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    CALL WRITE_ARRAY(adj_fields(I)%E_sol_cart, mpi, dname, &
                        file_id, C_LEVEL=HDF5_NO_COMPRESSION_LEVEL)
                ENDIF
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE LOAD_IE_SOLUTIONS_FROM_DISK(f_in, inv_problem)
        CHARACTER(len=*), INTENT(IN) :: f_in
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        INTEGER :: I, Ns
        CHARACTER(len=:), ALLOCATABLE :: fname
        CHARACTER(len=dname_len) :: dname
        CHARACTER(len=dname_len+3) :: chk_dname
        INTEGER(HID_T) :: file_id

        Ns=SIZE(inv_problem%fwd_problem%run_data%Sources)

        IF (.NOT. ALLOCATED(inv_problem%fwd_problem%res_fields%fields)) THEN
            ALLOCATE(inv_problem%fwd_problem%res_fields%fields(Ns))
            inv_problem%fwd_problem%res_fields%fields(:)%SPHERICAL=&
                inv_problem%fwd_problem%run_data%solver%SPHERICAL
        ENDIF

        IF (.NOT. ALLOCATED(inv_problem%adjoint_fields%fields)) THEN
            ALLOCATE(inv_problem%adjoint_fields%fields(Ns))
            inv_problem%adjoint_fields%fields(:)%SPHERICAL=&
                inv_problem%fwd_problem%run_data%solver%SPHERICAL
        ENDIF

        ASSOCIATE(run_data=>inv_problem%fwd_problem%run_data, &
                mpi=>inv_problem%fwd_problem%mpi, &
                fwd_fields=>inv_problem%fwd_problem%res_fields%fields, &
                adj_fields=>inv_problem%adjoint_fields%fields)

            ALLOCATE(CHARACTER(len=LEN(f_in)) :: fname)
            fname=f_in
            CALL ADD_INPUT_DIR(inv_problem%fwd_problem%run_data%solver%INPUT_DIR,&
                fname )
            CALL OPEN_FILE_RD(fname, file_id, mpi)

            DO I=1, Ns
                IF (fwd_fields(I)%SPHERICAL) THEN
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    chk_dname=Re_prefix//TRIM(ADJUSTL(dname))
                    CALL ALLOCATE_FIELD_FOR_DOMAIN(inv_problem%fwd_problem%run_data%SPH_Anomaly, &
                        fwd_fields(I)%E_sol_sph)
                    IF (OBJECT_EXISTS(file_id, chk_dname, mpi)) THEN
                        CALL READ_ARRAY(file_id, dname, mpi, fwd_fields(I)%E_sol_sph)
                    ELSE
                        fwd_fields(I)%E_sol_sph(:,:,:,:)=C_ZERO
                        fwd_fields(I)%E_sol_sph(:,I,:,:)=I
                    ENDIF
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    chk_dname=Re_prefix//TRIM(ADJUSTL(dname))
                    CALL ALLOCATE_FIELD_FOR_DOMAIN(inv_problem%fwd_problem%run_data%SPH_Anomaly, &
                        adj_fields(I)%E_sol_sph)
                    IF (OBJECT_EXISTS(file_id, chk_dname, mpi)) THEN
                        CALL READ_ARRAY(file_id, dname, mpi, adj_fields(I)%E_sol_sph)
                    ELSE
                        adj_fields(I)%E_sol_sph(:,:,:,:)=C_ZERO
                        adj_fields(I)%E_sol_sph(:,I,:,:)=I
                    ENDIF
                ELSE
                    WRITE(dname, "(A, A, I4.4)") dsrc, dfwd, I
                    chk_dname=Re_prefix//TRIM(ADJUSTL(dname))
                    CALL ALLOCATE_FIELD_FOR_DOMAIN(inv_problem%fwd_problem%run_data%CART_Anomaly, &
                        fwd_fields(I)%E_sol_cart)
                    IF (OBJECT_EXISTS(file_id, chk_dname, mpi)) THEN
                        CALL READ_ARRAY(file_id, dname, mpi, fwd_fields(I)%E_sol_cart)
                    ELSE
                        fwd_fields(I)%E_sol_cart(:,:,:,:,:,:,:)=C_ZERO
                        fwd_fields(I)%E_sol_cart(:,:,:,:,:,I,:)=I
                    ENDIF
                    WRITE(dname, "(A, A, I4.4)") dsrc, dadj, I
                    chk_dname=Re_prefix//TRIM(ADJUSTL(dname))
                    CALL ALLOCATE_FIELD_FOR_DOMAIN(inv_problem%fwd_problem%run_data%CART_Anomaly, &
                        adj_fields(I)%E_sol_cart)
                    IF (OBJECT_EXISTS(file_id, chk_dname, mpi)) THEN
                        CALL READ_ARRAY(file_id, dname, mpi, adj_fields(I)%E_sol_cart)
                    ELSE
                        adj_fields(I)%E_sol_cart(:,:,:,:,:,:,:)=C_ZERO
                        adj_fields(I)%E_sol_cart(:,:,:,:,:,I,:)=I
                    ENDIF
                ENDIF
            ENDDO

            CALL FINALIZE_WORK_WITH_FILE(file_id, mpi)
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE PREPARE_MATRICES_TO_FREQ_INTERP( inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), ALLOCATABLE :: C(:, :, :), MI(:, :)
        REAL(DP), ALLOCATABLE  :: log_f(:)
        INTEGER :: Nf, I, Nf2, Ist
        INTEGER :: Np, Jf2,   I0
        REAL(DP) :: lf0, q
        IF (.NOT. ALLOCATED(inv_problem%fwd_problem%run_data%inv_input % freqs))  THEN
            IF (  ALLOCATED(inv_problem%Stations))  THEN
                DO Ist=1, SIZE(inv_problem%Stations)
                    inv_problem%Stations(Ist)%EH_tot=>NULL()
                    inv_problem%Stations(Ist)%EH_mod=>NULL()
                ENDDO
            ENDIF
            RETURN
        ENDIF

        IF (  ALLOCATED(inv_problem%Stations))  THEN
            Nf=SIZE(inv_problem%fwd_problem%run_data%inv_input % freqs)
            ALLOCATE(log_f(Nf))
            log_f=LOG(inv_problem%fwd_problem%run_data%inv_input%freqs)    
            ALLOCATE(C(Nf-1, 0:3, Nf))
            ALLOCATE(MI( Nf, Nf))
            MI=R_ZERO
            DO I=1, Nf
                MI(I, I)=R_ONE
            ENDDO
            CALL GET_SPLINE_COEFFS(log_f, MI, Nf-1, C)
            DO Ist=1, SIZE(inv_problem%Stations)
                IF ( .NOT.  ALLOCATED( inv_problem%Stations(Ist)%modelled_data)) CYCLE
                Nf2=SIZE(inv_problem%Stations(Ist)%modelled_data)
                Np=SIZE(inv_problem%Stations(Ist)%modelled_data(1)%I_src)
                
                ALLOCATE(inv_problem%stations(Ist)%M_interp_freq(Nf, Nf2))
                DO Jf2=1, Nf2
                    lf0=LOG(inv_problem%Stations(Ist)%modelled_data(Jf2)%freq)
                    IF (lf0<log_f(1) .OR. lf0>log_f(Nf)) THEN
                        CALL PRINTF_ERR ('Frequency is  out of the interpoaltaion range:', &
                            inv_problem%Stations(Ist)%modelled_data(Jf2)%freq)
                        CALL FINALIZE_GEMMIE()
                        STOP 4                            
                    ENDIF
                    I0 = BINARY_SEARCH(lf0, log_f, 0)
                    DO I=1, Nf
                        q=POLY_3(lf0, log_f(I0:I0+1), C(I0,:, I))
                        inv_problem%stations(Ist)%M_interp_freq(I, Jf2)= CMPLX(q, KIND=DP)
                    ENDDO
                    inv_problem%stations(Ist)%modelled_data(Jf2)%I_src(1)=2*Jf2-1
                    inv_problem%stations(Ist)%modelled_data(Jf2)%I_src(2)=2*Jf2
                ENDDO
                ALLOCATE(inv_problem%Stations(Ist)%EH_tot(E_X:H_Z, Np*Nf2))
                ALLOCATE(inv_problem%Stations(Ist)%EH_mod(E_X:H_Z, Np*Nf))
            ENDDO
        ENDIF
        CALL RESET_SOURCES(inv_problem%fwd_problem%run_data, &
            inv_problem%fwd_problem%run_data%inv_input%freqs)
        CALL  SET_OP_BY_FREQS(inv_problem%fwd_problem%run_data)      
       
    ENDSUBROUTINE

ENDMODULE
