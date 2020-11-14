
MODULE SOLVERS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE LOAD_INPUT_MODULE
    USE LOGGER_MODULE
    USE A2A_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2A_MODULE

    USE S2O_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2O_MODULE

    USE S2A_OPERATOR_MODULE
    USE APPLY_OPERATOR_S2A_MODULE
    USE MPI_UTILITIES_MODULE
    USE GLOBE_SOURCES
    USE SLAE_SOLVER 
    USE INTEGRAL_OPERATORS_MODULE
    USE LAYERED_MEDIA_MODULE
    USE CHECK_MEMORY
    USE INFORMATION_MODULE
    USE Distributed_IO_Module
    USE MODIFIED_FUNCTIONS_MODULE, ONLY: DEG2RAD, RAD2DEG
    USE CONTAINERS_MODULE

    USE ARRAYS_UTILITIES
    IMPLICIT NONE
    PRIVATE

    INTEGER, PARAMETER :: USE_CACHED_OPERATOR=1
    INTEGER, PARAMETER :: CREATE_CACHED_OPERATOR=2
    INTEGER, PARAMETER :: USE_AND_DEALLOCATE=3


    INTERFACE SOLVE_PROBLEM_FOR_ALL_SOURCES
        MODULE PROCEDURE SOLVE_PROBLEM_FOR_MANY_SOURCES_INTERNAL_CACHE
        MODULE PROCEDURE SOLVE_PROBLEM_FOR_MANY_SOURCES_EXTERNAL_CACHE
        MODULE PROCEDURE SOLVE_PROBLEM_FOR_SINGLE_SOURCE_NO_OP_CACHE
    ENDINTERFACE


    PUBLIC :: FIELDS_CONTAINER, OPERATORS_CONTAINER
    PUBLIC :: SOLVE_PROBLEM_FOR_ALL_SOURCES
    PUBLIC :: SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_TENSORS

CONTAINS

    SUBROUTINE SOLVE_PROBLEM_FOR_MANY_SOURCES_INTERNAL_CACHE(run_data, mpi, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        IF (run_data%solver%ALLOW_STORE_TENSORS_IN_RAM) THEN
    !        CALL SOLVE_PROBLEM_FOR_ALL_SOURCES_STORE_OPS(run_data, mpi, fields)
            CALL SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_TENSORS(run_data, mpi, fields)

        ELSE
            CALL SOLVE_PROBLEM_FOR_ALL_SOURCES_NO_OP_CACHE(run_data, mpi, fields)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE SOLVE_PROBLEM_FOR_SINGLE_SOURCE_NO_OP_CACHE(run_data, mpi, fields, I_source)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER, INTENT(IN) :: I_source
        CALL SOLVE_PROBLEM_FOR_ALL_SOURCES_NO_OP_CACHE(run_data, mpi, fields, I_source)
    ENDSUBROUTINE

    SUBROUTINE SOLVE_PROBLEM_FOR_ALL_SOURCES_NO_OP_CACHE(run_data, mpi, fields, I_source)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER, OPTIONAL, INTENT(IN) :: I_source
        
        TYPE(OPERATORS_CONTAINER), ALLOCATABLE :: OP_cache(:)
        COMPLEX(DP), ALLOCATABLE  ::  E_sol(:, :, :,:)
        COMPLEX(DP), ALLOCATABLE  ::  J_ext(:, :, :,:)
        INTEGER :: I, Ns, N_op

        CALL SHOW_GENERAL_INFO(run_data)

        Ns=SIZE(run_data%Sources)
        N_op=1
        ALLOCATE(OP_cache(N_op))

        SOURCES: DO I=1, Ns
            IF (PRESENT(I_source)) THEN
                IF (I<I_source) CYCLE
                IF (I>I_source) EXIT SOURCES
            ENDIF

            CALL SHOW_SOURCE_INFO(run_data%Sources, I)

            CALL CALCULATE_NORMAL_FIELD(run_data, I, mpi, fields, J_ext, OP_cache, .FALSE.)
            CALL SOLVE_IE_FOR_ONE_SOURCE(run_data, I,  mpi, E_sol, fields, J_ext, OP_cache, .FALSE.)

            CALL CHECK_MEM("BETWEEN A2A and A2O", mpi)
            CALL CALCULATE_ANOMALOUS_EM_FOR_ONE_SOURCE(run_data,  I, E_sol, mpi, fields, OP_cache, .FALSE.)
            IF (ALLOCATED(J_ext)) DEALLOCATE(J_ext)

        ENDDO SOURCES
    ENDSUBROUTINE

    SUBROUTINE SOLVE_PROBLEM_FOR_ALL_SOURCES_STORE_OPS(run_data, mpi, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE(OPERATORS_CONTAINER), ALLOCATABLE  :: OP_cache(:)
        COMPLEX(DP), ALLOCATABLE  ::  E_sol(:, :, :,:)
        COMPLEX(DP), ALLOCATABLE  ::  J_ext(:, :, :,:)
        INTEGER :: I, Ns

        CALL SHOW_GENERAL_INFO(run_data)

        Ns=SIZE(run_data%Sources)
        ALLOCATE(OP_cache(Ns))
        OP_cache(:)%Op_by_Src=run_data%ANOMALY_OP_HASH

        SOURCES: DO I=1, Ns

            CALL SHOW_SOURCE_INFO(run_data%Sources, I)
            IF (I/=OP_cache(I)%Op_by_Src) CALL PRINTF_LOG("REUSE TENSORS FROM SOURCE ", OP_cache(I)%Op_by_Src )
            CALL CALCULATE_NORMAL_FIELD(run_data, I, mpi, fields, J_ext, OP_cache, .TRUE.)
            CALL SOLVE_IE_FOR_ONE_SOURCE(run_data, I,  mpi, E_sol, fields, J_ext, OP_cache, .TRUE.)
            CALL CHECK_MEM("BETWEEN A2A and A2O", mpi)
            CALL CALCULATE_ANOMALOUS_EM_FOR_ONE_SOURCE(run_data,  I, E_sol, mpi, fields, OP_cache, .TRUE.)
            IF (ALLOCATED(J_ext)) DEALLOCATE(J_ext)
        ENDDO SOURCES

    ENDSUBROUTINE

    SUBROUTINE SOLVE_PROBLEM_FOR_MANY_SOURCES_EXTERNAL_CACHE(run_data, mpi, fields, OP_cache)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE(OPERATORS_CONTAINER), ALLOCATABLE, INTENT(INOUT)  :: OP_cache(:)
        COMPLEX(DP), ALLOCATABLE  ::  E_sol(:, :, :,:)
        COMPLEX(DP), ALLOCATABLE  ::  J_ext(:, :, :,:)
        INTEGER :: I, Ns

        CALL SHOW_GENERAL_INFO(run_data)

        Ns=SIZE(run_data%Sources)
        IF (.NOT. ALLOCATED(OP_cache))   ALLOCATE(OP_cache(Ns))
        OP_cache(:)%Op_by_Src=run_data%ANOMALY_OP_HASH

        SOURCES: DO I=1, Ns

            CALL SHOW_SOURCE_INFO(run_data%Sources, I)

            CALL CALCULATE_NORMAL_FIELD(run_data, I, mpi, fields, J_ext, OP_cache, .TRUE.)
            CALL SOLVE_IE_FOR_ONE_SOURCE(run_data, I,  mpi, E_sol, fields, J_ext, OP_cache, .TRUE.)
            CALL CHECK_MEM("BETWEEN A2A and A2O", mpi)
            CALL CALCULATE_ANOMALOUS_EM_FOR_ONE_SOURCE(run_data,  I, E_sol, mpi, fields, OP_cache, .TRUE.)
            IF (ALLOCATED(J_ext)) DEALLOCATE(J_ext)
        ENDDO SOURCES

    ENDSUBROUTINE

    SUBROUTINE SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_TENSORS(run_data, mpi, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        TYPE(CURRENTS_CONTAINER), ALLOCATABLE :: Currents(:)
        INTEGER :: I
        LOGICAL :: success


        CALL SHOW_GENERAL_INFO(run_data)

        CALL CHECK_MEM("START", mpi)
        CALL CALCULATE_ALL_NORMAL_FIELDS(run_data, mpi, fields, Currents)
        CALL CHECK_MEM("AFTER NORMAL FIELDS", mpi)
        IF (run_data%solver%PROBLEM==PROBLEM_GLOBAL_3D) THEN
            
            CALL CALCULATE_E_BKG_FOR_ALL_SOURCES(run_data,  Currents,  mpi, fields)
            CALL CHECK_MEM("AFTER BACKGROUND FIELDS", mpi)
            CALL SOLVE_IE_FOR_ALL_SOURCES(run_data, mpi, Currents, fields)

            CALL CHECK_MEM("AFTER SOLVING", mpi)
            IF (.NOT. run_data%solver%SOLVE_EQUATION) THEN
                DO I=1, SIZE(run_data%Sources)
                    CALL PREPARE_E_SOL(run_data, I,  fields(I)%E_sol, mpi, success)
                    IF (.NOT. success)  THEN
                        CALL LOGGER_ERROR("Can't work without these data")
                        CALL FINALIZE_GEMMIE()
                        STOP 33
                    ENDIF
                ENDDO
            ENDIF

            CALL CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES(&
                run_data,  SOURCE_IS_ANOMALY, Currents, &
                mpi, fields, APPLY_TO_FIELD)
            CALL CHECK_MEM("AFTER CONTINUATION", mpi)
        ENDIF


    ENDSUBROUTINE

    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_ALL_SOURCES_SHS(run_data, mpi, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        
        INTEGER :: I, Ns,  I_obs
        COMPLEX(DP), ALLOCATABLE :: E_n(:,:,:), H_n(:,:,:)

        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        DO I=1, Ns
            IF (run_data%Sources(I)%src_type==SHS_SOURCE) THEN
                CALL ALLOCATE_BUFFERS_FOR_NORMAL_EM_FIELDS(run_data, I, fields, E_n, H_n)
                DO I_obs=1, SIZE(run_data%recvs%r)
                    CALL CALCULATE_NORMAL_FIELD_BY_SHS(run_data, I, I_obs, E_n, H_n)
                    CALL STORE_NORMAL_EM_FIELDS(run_data, I, I_obs, mpi,  E_n, H_n, fields)
                ENDDO 
            ENDIF
        ENDDO

    ENDSUBROUTINE






    SUBROUTINE CALCULATE_NORMAL_FIELD_FOR_ALL_DISTRIBUTED_SOURCES(run_data, mpi, fields,&
            Currents, cache_currents)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: Currents(:)
        LOGICAL, INTENT(IN) :: cache_currents
        INTEGER :: I, Ns, K
        LOGICAL, PARAMETER :: S_A(2)=[SOURCE_IS_ANOMALY, SOURCE_IS_NOT_ANOMALY]
        INTEGER , PARAMETER :: S_T(2)=[INSIDE_ANOMALY_SOURCE, OUTSIDE_ANOMALY_SOURCE]
        LOGICAL :: load_currents

        Ns=SIZE(run_data%Sources)
        load_currents=.FALSE.
        IF (cache_currents) THEN
            IF ( ALLOCATED(Currents)) THEN
                load_currents=.FALSE.
            ELSE
                ALLOCATE(Currents(Ns))
                load_currents=.TRUE.
            ENDIF
        ELSEIF ( ALLOCATED(Currents)) THEN
            DEALLOCATE(Currents)
            load_currents=.FALSE.
        ENDIF

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        DO K=1, 2
            IF (load_currents) THEN
                DO I=1, Ns
                    IF (run_data%Sources(I)%src_type/=S_T(K)) CYCLE
                    CALL LOAD_AND_CHECK_J_ext(run_data, I,&
                        mpi, S_A(K), Currents(I)%J_ext)
                ENDDO
            ENDIF

            CALL CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES(&
                run_data, S_A(K), Currents,  mpi, fields,  APPLY_TO_CURRENT)

            DO I=1, Ns
                IF (run_data%Sources(I)%src_type/=S_T(K)) CYCLE
                CALL STORE_NORMAL_FIELDS_FROM_CONTAINER(run_data,I, mpi, fields(I))
            ENDDO
        ENDDO

    ENDSUBROUTINE


    SUBROUTINE SOLVE_IE_FOR_ONE_SOURCE(run_data, I, mpi, E_sol, fields, J_ext, OP_cache, store_ops)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  J_ext(:, :, :,:)
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache(:)
        LOGICAL, INTENT(IN) :: store_ops

        COMPLEX(DP), ALLOCATABLE ::  E_bkg(:, :, :,:)
        INTEGER :: Process_OP
        INTEGER :: J_op 

        IF (.NOT. run_data%solver%SOLVE_EQUATION) RETURN

        CALL PREPARE_E_BKG(run_data, I, mpi,  fields, J_ext, OP_cache, store_ops, E_bkg)

        J_op=1
        IF (store_ops) J_op=OP_cache(I)%Op_by_Src

        IF (ALLOCATED(OP_cache(J_op)%A2A_OP)) THEN
            Process_OP=USE_CACHED_OPERATOR
        ELSE
            ALLOCATE(OP_cache(J_op)%A2A_OP)
            Process_OP=CREATE_CACHED_OPERATOR
        ENDIF


        ASSOCIATE(src_type=>run_data%Sources(I)%src_type ,&
                Source=>run_data%Sources(I), Nphi_loc=>run_data%Anomaly%Nphi_loc, &
                A2A_OP=>OP_cache(J_op)%A2A_OP)

            IF  (Process_OP==CREATE_CACHED_OPERATOR) THEN
                CALL CREATE_A2A_OPERATOR(run_data, I, mpi, A2A_OP)
            ENDIF

            IF (run_data%solver%ONLY_CALC_TENSORS) RETURN

            IF (src_type==INSIDE_ANOMALY_SOURCE) THEN
                CALL APPLY_OPERATOR_A2A(A2A_OP, J_ext, E_bkg, APPLY_TO_CURRENT)
                CALL STORE_E_BKG(run_data, I, E_bkg, mpi, fields)
            ENDIF

            CALL CALCULATE_FIELD_IN_ANOMALY(run_data, I,  E_bkg, A2A_OP, E_sol)

            CALL STORE_E_SOL(run_data, I, E_sol, mpi, fields)

            CALL COMPUTE_RHS_FOR_NESTED_GRIDS(run_data,  A2A_OP,  fields(I))
            CALL STORE_NESTED_E_RHS_FROM_CONTAINER(run_data, I, mpi, fields(I))
        ENDASSOCIATE

        IF (.NOT. store_ops) THEN
            CALL DEALLOCATE_FFT_BUFFERS(OP_cache(J_op)%A2A_OP)
            DEALLOCATE(OP_cache(J_op)%A2A_OP)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE PREPARE_E_BKG(run_data, I, mpi,  fields, J_ext, OP_cache, store_ops, E_bkg)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  J_ext(:, :, :,:)
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache(:)
        LOGICAL, INTENT(IN) :: store_ops
        COMPLEX(DP), ALLOCATABLE, INTENT(OUT) ::  E_bkg(:, :, :,:)

        TYPE (BACKGROUND_TYPE) :: bkg
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        CALL LOGGER("Calculate  E background")

        bkg=run_data%work_bkg
        CALL SET_FREQUENCY(run_data%Sources(I)%freq,&
            bkg)
        IERROR=0

        ASSOCIATE(src_type=>run_data%Sources(I)%src_type ,&
                Source=>run_data%Sources(I), Nphi_loc=>run_data%Anomaly%Nphi_loc)

            ALLOCATE (E_bkg(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                &E_THETA:E_R, Nphi_loc(1): Nphi_loc(2)))

            SELECT CASE (src_type)
            CASE(SHS_SOURCE) 
                CALL  CALCULATE_RHS_FOR_IE_BY_SH_COEFFS(bkg, run_data%Anomaly,&
                    Source%shs_coeffs,  E_bkg)
                CALL STORE_E_BKG(run_data, I, E_bkg, mpi, fields)

            CASE (RHS_SOURCE)
                CALL LOAD_SRC_INSIDE_ANOMALY( Source, mpi, E_bkg, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During loading RHS")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
                CALL STORE_E_BKG(run_data, I, E_bkg, mpi, fields)

            CASE(INSIDE_ANOMALY_SOURCE)
                IF (.NOT. ALLOCATED(J_ext)) THEN
                    ALLOCATE (J_ext(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                        &E_THETA:E_R, Nphi_loc(1): Nphi_loc(2)))
                    CALL LOAD_SRC_INSIDE_ANOMALY(Source,&
                        mpi, J_ext, IERROR, ERR_MSG)
                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During loading currents")
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDIF
            CASE (OUTSIDE_ANOMALY_SOURCE)
                IF (.NOT. ALLOCATED(J_ext)) THEN
                    CALL LOAD_SRC_OUTSIDE_ANOMALY(Source, mpi, J_ext, IERROR, ERR_MSG)
                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During loading currents")
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDIF
                
                CALL CALCULATE_E_BKG_BY_VOLUMETRIC_J_ext(run_data, I, mpi, J_ext,&
                    OP_cache, store_ops, E_bkg)

                CALL STORE_E_BKG(run_data, I, E_bkg, mpi, fields)
            CASE DEFAULT
                CALL PRINTF_LOG("Unsupported source type for source   ", I)
                CALL FINALIZE_GEMMIE()
                STOP 8
            ENDSELECT
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_BY_VOLUMETRIC_J_ext(run_data, I, mpi, J_ext, OP_cache, store_ops, E_bkg)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) ::  J_ext(:, :, :,:)
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache(:)
        LOGICAL, INTENT(IN) :: store_ops
        COMPLEX(DP),  INTENT(OUT) ::  E_bkg(:, :, :,:)


        IF (run_data%solver%PROBLEM==PROBLEM_GLOBAL_1D) RETURN


        IF (store_ops) THEN
            CALL CALCULATE_E_BKG_FIELDS_BY_J_ext_USE_CACHED_OP(&
                run_data, I, mpi, J_ext, E_bkg, OP_cache)
        ELSE
            CALL CALCULATE_E_BKG_FIELDS_BY_J_ext_NOT_CACHED_OP(&
                run_data, I, mpi, J_ext, E_bkg)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE CREATE_A2A_OPERATOR(run_data, I, mpi, A2A_OP)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP


        CALL LOGGER("Calculate  A2A")

        CALL PREPARE_OPERATOR(run_data, mpi, A2A_OP)

        CALL CALCULATE_A2A(run_data, I, A2A_OP)

        IF (run_data%Sources(I)%dump_tensors .AND. .NOT. run_data%Sources(I)%load_a2a_tensors ) &        
            CALL DUMP_WHOLE_A2A_TENSOR(A2A_OP, "N", run_data%solver%OUTPUT_DIR)

        IF ( run_data%Sources(I)%tensors_before_fft) THEN
            CALL CALC_FFT_OF_TENSOR(A2A_OP)
            CALL CHECK_MEM("FFT FOR A2A HAS BEEN DONE", A2A_OP%IE_OP%MPI)
        ELSE
            A2A_OP%IE_OP%FFT_IS_DONE=.TRUE.
        ENDIF

        CALL  CHECK_MEM("A2A TENSOR HAS BEEN DONE", A2A_OP%IE_OP%MPI)


    ENDSUBROUTINE

    SUBROUTINE STORE_E_BKG(run_data, I, E_bkg, mpi, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) ::  E_bkg(:, :, :,:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (run_data%solver%SAVE_SOLUTION) THEN
            CALL DUMP_ARRAY(E_bkg, mpi,&
                GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_bkg), IERROR, ERR_MSG)
            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("During saving E_bkg field to  "//GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_bkg)//":")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
                CALL FINALIZE_GEMMIE()
                STOP 1
            ENDIF
        ENDIF

        IF (ALLOCATED(fields)) THEN
            IF (ALLOCATED(fields(I)%E_bkg)) DEALLOCATE(fields(I)%E_bkg)
            ALLOCATE (fields(I)%E_bkg(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                &E_THETA:E_R, run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
            fields(I)%E_bkg=E_bkg
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE STORE_E_SOL(run_data, I, E_sol, mpi, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), INTENT(IN) ::  E_sol(:, :, :,:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (run_data%solver%SAVE_SOLUTION) THEN
            CALL DUMP_ARRAY(E_sol, mpi,&
                GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_sol), IERROR, ERR_MSG)
            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("During saving E_sol")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
                CALL FINALIZE_GEMMIE()
                STOP 1
            ENDIF
        ENDIF

        IF (ALLOCATED(fields)) THEN
            IF (ALLOCATED(fields(I)%E_sol)) DEALLOCATE(fields(I)%E_sol)
            ALLOCATE (fields(I)%E_sol(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                &E_THETA:E_R, run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
            fields(I)%E_sol=E_sol
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_ANOMALOUS_EM_FOR_ONE_SOURCE(run_data, I,  E_sol, mpi, fields, OP_cache, store_ops)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE(OPERATORS_CONTAINER),  INTENT(INOUT) :: OP_cache(:)
        LOGICAL, INTENT(IN) :: store_ops

        LOGICAL :: success

        IF (.NOT. run_data%solver%COMPUTE_EM_FIELD) RETURN
        IF (run_data%solver%PROBLEM==PROBLEM_GLOBAL_1D) RETURN

        IF ( .NOT. run_data%solver%ONLY_CALC_TENSORS) THEN
            CALL PREPARE_E_SOL(run_data, I,  E_sol, mpi, success)
            IF (.NOT. success) RETURN
        ENDIF

        IF (store_ops) THEN
            CALL CALCULATE_EM_FIELDS_FOR_J_ext_USE_CACHED_OP(&
                run_data, I, SOURCE_IS_ANOMALY,  E_sol, mpi, fields, OP_cache, APPLY_TO_FIELD)
        ELSE
            CALL CALCULATE_EM_FIELDS_FOR_J_ext_NOT_CACHED_OP(&
                run_data, I, SOURCE_IS_ANOMALY,  E_sol, mpi, fields, APPLY_TO_FIELD)
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_NORMAL_EM_BY_VOLUMETRIC_J_ext(run_data, I, A_or_S, J_ext, mpi, fields,&
            OP_cache, store_ops)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        LOGICAL, INTENT(IN) :: A_or_S
        COMPLEX(DP), INTENT(IN) ::  J_ext(:, :, :,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE(OPERATORS_CONTAINER),  INTENT(INOUT) :: OP_cache(:)
        LOGICAL, INTENT(IN) :: store_ops

        TYPE(FIELDS_CONTAINER), ALLOCATABLE :: fields2(:)

        ALLOCATE(fields2(SIZE(run_data%Sources)))
        CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I,&
            STORE_NORMAL_FIELD, fields2)
        CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I,&
            STORE_ANOMALOUS_FIELD, fields2)


        IF (store_ops) THEN
            CALL CALCULATE_EM_FIELDS_FOR_J_ext_USE_CACHED_OP(&
                run_data, I, A_or_S, J_ext, mpi, fields2, OP_cache, APPLY_TO_CURRENT)
        ELSE
            CALL CALCULATE_EM_FIELDS_FOR_J_ext_NOT_CACHED_OP(&
                run_data, I, A_or_S,  J_ext, mpi, fields2, APPLY_TO_CURRENT)
        ENDIF

        IF (run_data%solver%ONLY_CALC_TENSORS) RETURN

        IF (ALLOCATED(fields)) THEN
            CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I,&
                STORE_NORMAL_FIELD, fields)
            fields(I)%E_n=fields2(I)%E_n
            fields(I)%H_n=fields2(I)%H_n

            CALL STORE_NORMAL_FIELDS_FROM_CONTAINER(run_data,I, mpi, fields(I))
        ELSE

!            fields2(I)%E_n=fields2(I)%E_a
!            fields2(I)%H_n=fields2(I)%H_a
            CALL STORE_NORMAL_FIELDS_FROM_CONTAINER(run_data,I, mpi, fields2(I))
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_FOR_J_ext_NOT_CACHED_OP(&
            run_data, I, A_or_S,  E_or_J, mpi, fields, Apply_to_EJ)

        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        LOGICAL, INTENT(IN) :: A_or_S
        COMPLEX(DP),  INTENT(IN) ::  E_or_J(:, :, :,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        TYPE (OPERATOR_D2O)       :: D2O_OP
        COMPLEX(DP), ALLOCATABLE :: E_a(:,:,:), H_a(:,:,:)
        INTEGER :: I_obs_r,  J_theta(2), N_loc_max
        INTEGER :: N_theta_obs
        COMPLEX(DP), ALLOCATABLE :: E_a_nested(:,:,:,:,:), H_a_nested(:,:,:,:,:)
        CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_FIELDS(run_data, I, fields, E_a, H_a)

        DO I_obs_r=1, SIZE(run_data%recvs%r)

            CALL PRINTF_LOG("Start A2O for observations at  depth:", run_data%recvs%depths(I_obs_r))

            CALL PREPARE_OPERATOR(run_data, I, A_or_S, I_obs_r,  mpi, .FALSE., D2O_OP)
            N_loc_max=D2O_OP%Ntheta_obs_max
            N_theta_obs=SIZE(D2O_OP%theta_obs)

            CALL LOGGER("CALCULATE SCALARS FOR S2O")

            CALL CALCULATE_SCALARS_S2O(run_data, I, D2O_OP)

            J_theta(1)=1
            J_theta(2)=N_loc_max

            IF ( Apply_to_EJ .EQV. APPLY_TO_FIELD) &
                CALL SET_ANOMALOUS_CONDUCTIVITY(run_data%siga, D2O_OP)

            THETAS: DO WHILE(J_theta(1)<=N_theta_obs)

                CALL PRINTF_LOG("CALCULATE A2O FOR THETAS BETWEEN: ", &
                    RAD2DEG(D2O_OP%theta_obs(J_theta)))
                CALL CALCULATE_S2O_PART(run_data, I, D2O_OP, J_theta)

                IF (run_data%Sources(I)%dump_tensors) &        
                    CALL DUMP_WHOLE_S2O_TENSOR(D2O_OP, "", run_data%solver%OUTPUT_DIR)

                CALL CALC_FFT_OF_TENSOR(D2O_OP)

                CALL CHECK_MEM("D2O TENSOR PART HAS BEEN DONE", D2O_OP%IE_OP%MPI)

                IF ( run_data%solver%ONLY_CALC_TENSORS) RETURN

                CALL CALCULATE_EM_FIELDS( D2O_OP, E_or_J, Apply_to_EJ, E_a, H_a)

                IF (ALLOCATED(run_data%Nested_grid)) THEN

                    CALL CALCULATE_EM_NESTED_FIELDS(run_data, I, &
                        D2O_OP, fields, &
                        E_a_nested, H_a_nested, .TRUE.)

                    CALL STORE_NESTED_EM_FIELDS(run_data, I,&
                        I_obs_r, mpi,  E_a_nested(:,:,:,:,1),&
                        H_a_nested(:,:,:,:,1),  fields)
                ENDIF

                J_theta(1)=J_theta(2)+1
                J_theta(2)=MIN(J_theta(2)+N_loc_max, N_theta_obs)
            ENDDO THETAS

            CALL STORE_AN_EM_FIELDS(run_data, I, I_obs_r, mpi, &
                E_a, H_a, Apply_to_EJ, fields)

        ENDDO
        CALL DEALLOCATE_FFT_BUFFERS(D2O_OP)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FIELDS_BY_J_ext_NOT_CACHED_OP(run_data, I, mpi, J_ext, E_bkg)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP),  INTENT(IN) ::  J_ext(:, :, :,:)
        COMPLEX(DP),  INTENT(OUT) ::  E_bkg(:, :, :,:)

        TYPE (OPERATOR_D2D)       :: D2D_OP
        COMPLEX(DP), ALLOCATABLE ::  E_loc(:, :, :,:)

        INTEGER ::   J_theta(2), N_loc_max
        INTEGER :: N_theta_obs, N


        CALL LOGGER("Start S2A calculation")

        CALL PREPARE_OPERATOR(run_data, I, mpi, .FALSE., D2D_OP)
        N_loc_max=D2D_OP%N_theta_recv_max
        N_theta_obs=D2D_OP%Recv%Ntheta

        CALL LOGGER("CALCULATE SCALARS FOR S2A")

        CALL CALCULATE_SCALARS_S2A(run_data, I, D2D_OP)

        J_theta(1)=1
        J_theta(2)=N_loc_max

        ALLOCATE (E_loc(run_data%Anomaly%Nr, N_loc_max, E_THETA:E_R, &
            D2D_OP%Src%Nphi_loc(1): D2D_OP%Src%Nphi_loc(2)))

        DO WHILE(J_theta(1)<N_theta_obs)

            N=J_theta(2)-J_theta(1)+1
            CALL PRINTF_LOG("CALCULATE S2A FOR THETAS BETWEEN: ", &
                RAD2DEG(D2D_OP%IE_OP%GRID_LAT%thetas_obs(J_theta)))

            CALL CALCULATE_S2A_PART(run_data, I, D2D_OP, J_theta)

            IF (run_data%Sources(I)%dump_tensors) &        
                CALL DUMP_WHOLE_S2A_TENSOR(D2D_OP, "", run_data%solver%OUTPUT_DIR)

            CALL CALC_FFT_OF_TENSOR(D2D_OP)

            CALL CHECK_MEM("D2D TENSOR PART HAS BEEN DONE", D2D_OP%IE_OP%MPI)

            IF ( run_data%solver%ONLY_CALC_TENSORS) RETURN

            CALL APPLY_OPERATOR_S2A(D2D_OP, J_ext, E_loc(:,1:N,:,:))

            E_bkg(:, J_theta(1):J_theta(2),:,:)=E_loc(:,1:N,:,:)
            IF (ALL(run_data%Anomaly%Nphi_loc==D2D_OP%Src%Nphi_loc)) THEN
               E_bkg(:, J_theta(1):J_theta(2),:,:)= E_loc(:,1:N,:,:)
            ELSE
                CALL REBALANCE_ARRAY_SUBSECTION(E_loc(:,1:N,:,:), &
                    D2D_OP%Nphi_recv_ind, mpi,&
                    E_bkg(:, J_theta(1):J_theta(2),:,:))
            ENDIF

            J_theta(1)=J_theta(2)+1
            J_theta(2)=MIN(J_theta(2)+N_loc_max, N_theta_obs)
        ENDDO

        CALL DEALLOCATE_FFT_BUFFERS(D2D_OP)

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_BY_E_SOL_OR_J_EXT_FOR_ALL_SOURCES(&
            run_data,  A_or_S, E_or_J,  mpi, fields, Apply_to_EJ)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        LOGICAL, INTENT(IN) :: A_or_S
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: E_or_J(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        TYPE (OPERATOR_D2O)       :: D2O_OP
        COMPLEX(DP), ALLOCATABLE :: E_a(:,:,:, :), H_a(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: E_a_nested(:,:,:, :,:), H_a_nested(:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: J_ext(:,:,:,:)
        INTEGER :: I_obs_r, I_src,  K_op
        INTEGER :: J_theta(2), N_loc_max, Ns
        INTEGER :: N_theta_obs
        INTEGER :: OP_HASH
        INTEGER :: I_nested
        Ns=SIZE(run_data%Sources)

        IF (.NOT. run_data%solver%COMPUTE_EM_FIELD) RETURN

        R_OBS: DO I_obs_r=1, SIZE(run_data%recvs%r)
            ALL_SOURCES: DO I_src=1, Ns

                IF (A_or_S  .EQV. SOURCE_IS_NOT_ANOMALY) THEN 
                    IF (run_data%Sources(I_src)%src_type/=OUTSIDE_ANOMALY_SOURCE) THEN
                        CYCLE ALL_SOURCES
                    ENDIF
                ELSEIF (Apply_to_EJ .EQV. APPLY_TO_CURRENT) THEN
                    IF (run_data%Sources(I_src)%src_type/=INSIDE_ANOMALY_SOURCE) THEN
                        CYCLE ALL_SOURCES
                    ENDIF
                ENDIF

                IF (I_src==1) THEN
                    CALL PRINTF_LOG("Start tensor calculations for observations at  depth:",&
                      run_data%recvs%depths(I_obs_r))
                ENDIF

                OP_HASH=GET_OP_HASH(run_data, I_src, A_or_S)

                IF (OP_HASH/=I_src) CYCLE ALL_SOURCES
                CALL SHOW_SOURCE_INFO(run_data%Sources, OP_HASH)
                
                CALL PREPARE_OPERATOR(run_data, OP_HASH, A_or_S, I_obs_r,  mpi, .FALSE., D2O_OP)
                N_loc_max=D2O_OP%Ntheta_obs_max
                N_theta_obs=SIZE(D2O_OP%theta_obs)

                CALL LOGGER("CALCULATE SCALARS FOR S2O")

                CALL CALCULATE_SCALARS_S2O(run_data, OP_HASH, D2O_OP)

                J_theta(1)=1
                J_theta(2)=N_loc_max

                IF ( Apply_to_EJ .EQV. APPLY_TO_FIELD) &
                    CALL SET_ANOMALOUS_CONDUCTIVITY(run_data%siga, D2O_OP)

                THETAS: DO WHILE(J_theta(1)<=N_theta_obs)

                    CALL PRINTF_LOG("CALCULATE A2O FOR THETAS BETWEEN: ", &
                        RAD2DEG(D2O_OP%theta_obs(J_theta)))
                    CALL CALCULATE_S2O_PART(run_data, OP_HASH, D2O_OP, J_theta)

                    IF (run_data%Sources(OP_HASH)%dump_tensors) &        
                        CALL DUMP_WHOLE_S2O_TENSOR(D2O_OP, "", run_data%solver%OUTPUT_DIR)

                    CALL CALC_FFT_OF_TENSOR(D2O_OP)

                    CALL CHECK_MEM("D2O TENSOR PART HAS BEEN DONE", D2O_OP%IE_OP%MPI)

                    IF ( run_data%solver%ONLY_CALC_TENSORS) RETURN

                    DO K_op=1, Ns
                        IF ( GET_OP_HASH(run_data, K_op, A_or_S)/=OP_HASH ) CYCLE
                        CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_FIELDS2(run_data, K_op,&
                            fields, E_a, H_a, Apply_to_EJ)

                        IF (Apply_to_EJ .EQV. APPLY_TO_FIELD) THEN
                            
                            CALL CALCULATE_EM_FIELDS(D2O_OP, fields(K_op)%E_sol, &
                                APPLY_TO_FIELD, E_a(:,:,:,K_op), H_a(:,:,:,K_op))
                            
                            CALL CALCULATE_EM_NESTED_FIELDS(run_data, K_op,  D2O_OP, fields, &
                                E_a_nested, H_a_nested)

                        ELSEIF (ALLOCATED(E_or_J)) THEN
                            CALL CALCULATE_EM_FIELDS( D2O_OP, E_or_J(K_op)%J_ext, &
                                Apply_to_EJ, E_a(:,:,:,K_op), H_a(:,:,:,K_op))

                        ELSE
                            CALL LOAD_AND_CHECK_J_ext(run_data, K_op, mpi, A_or_S, J_ext)

                            CALL CALCULATE_EM_FIELDS( D2O_OP, J_ext, &
                                Apply_to_EJ, E_a(:,:,:,K_op), H_a(:,:,:,K_op))

                        ENDIF
                    ENDDO

                    J_theta(1)=J_theta(2)+1
                    J_theta(2)=MIN(J_theta(2)+N_loc_max, N_theta_obs)
                ENDDO THETAS

                DO K_op=1, Ns
                    IF (GET_OP_HASH(run_data, K_op, A_or_S)/=OP_HASH) CYCLE
                    
                    CALL STORE_AN_EM_FIELDS(run_data, K_op, I_obs_r, mpi, &
                        E_a(:,:,:,K_op), H_a(:,:,:, K_op), Apply_to_EJ, fields)
                    IF (ALLOCATED(run_data%Nested_grid) .AND. (Apply_to_EJ .EQV. APPLY_TO_FIELD)  ) THEN
                        CALL STORE_NESTED_EM_FIELDS(run_data, K_op,&
                            I_obs_r, mpi,  E_a_nested(:,:,:,:,K_op),&
                            H_a_nested(:,:,:,:,K_op),  fields)
                    ENDIF
                ENDDO
                CALL DEALLOCATE_FFT_BUFFERS(D2O_OP)
            ENDDO ALL_SOURCES
        ENDDO R_OBS

        CALL DEALLOCATE_SCALARS(D2O_OP)
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_EM_NESTED_FIELDS(run_data, K_op,  D2O_OP, fields, E_a, H_a, SINGLE)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: K_op
        TYPE (OPERATOR_D2O), INTENT(INOUT)  :: D2O_OP
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: E_a(:,:,:, :,:), H_a(:,:,:,:,:)
        LOGICAL, OPTIONAL, INTENT(IN):: SINGLE
        INTEGER :: I_nested, KK
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:)
        IF ( .NOT. ALLOCATED(run_data%Nested_grid)) RETURN

        IF (PRESENT(SINGLE)) THEN
            IF (SINGLE) THEN
                KK=1
                CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_NESTED_FIELDS(run_data, K_op, &
                    fields, E_a, H_a, SINGLE)
            ELSE
                CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_NESTED_FIELDS(run_data, K_op, &
                    fields, E_a, H_a)
                KK=K_op
            ENDIF 
        ELSE
            CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_NESTED_FIELDS(run_data, K_op, &
                fields, E_a, H_a)
            KK=K_op
        ENDIF


        IF (.NOT. ALLOCATED(fields(K_op)%nested)) THEN
            ALLOCATE(fields(K_op)%nested(SIZE(run_data%Nested_grid)))
        ENDIF

        ALLOCATE (TMP(run_data%Anomaly%Nr,&
            run_data%Anomaly%Ntheta, E_THETA:E_R, &
            run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))

        DO I_nested=1, SIZE(run_data%Nested_grid)

            CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, I_nested, fields(K_op), TMP)
            CALL CALCULATE_EM_FIELDS(D2O_OP, TMP, &
                APPLY_TO_FIELD, E_a(:,:,:, I_nested, KK), H_a(:,:,:, I_nested, KK))
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, I_nested, fields, E0)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_nested
        TYPE(FIELDS_CONTAINER), INTENT(INOUT) :: fields
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: E0(:,:,:,:)
        INTEGER ::  Nphi1, Nphi2, E0_BNDS(4,2)
        INTEGER :: Iphi, Ic, Itheta, Ir
        IF ( .NOT. ALLOCATED(run_data%Nested_grid)) RETURN

        IF (.NOT. ALLOCATED(fields%nested)) THEN
            ALLOCATE(fields%nested(SIZE(run_data%Nested_grid)))
        ENDIF

        E0_BNDS(:,1)=[1,1,E_THETA, run_data%Anomaly%Nphi_loc(1)]
        E0_BNDS(:,2)=[run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
            E_R, run_data%Anomaly%Nphi_loc(2)]
        CALL REALLOCATE_IF_SHAPE_DIFFERENT(E0, E0_BNDS)


        E0=fields%E_sol
        ASSOCIATE(Nr=>run_data%Nested_grid(I_nested)%Nr, &
                Ntheta=>run_data%Nested_grid(I_nested)%Ntheta)

            Nphi1=MAX(run_data%Anomaly%Nphi_loc(1),&
                run_data%Nested_grid(I_nested)%Nphi(1))
            Nphi2=MIN(run_data%Anomaly%Nphi_loc(2),&
                run_data%Nested_grid(I_nested)%Nphi(2))

            DO Iphi=Nphi1, Nphi2
                DO  Ic=E_THETA, E_R
                    DO Itheta=Ntheta(1), Ntheta(2) 
                        DO Ir=Nr(1), Nr(2)
                            E0(Ir, Itheta, Ic, Iphi)=C_ZERO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO

        ENDASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES(run_data,  Currents,  mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: Currents(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I, Ns
        IF ( .NOT. run_data%solver%SOLVE_EQUATION ) RETURN
        CALL CALCULATE_E_BKG_FOR_ALL_SOURCES_SHS(run_data, fields)
        CALL CALCULATE_E_BKG_FOR_ALL_OUTSIDE_SOURCES(run_data,  Currents,  mpi, fields)

        CALL CHECK_MEM(" BEFORE STORAGE", mpi)
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        DO I=1, Ns
            IF (run_data%Sources(I)%src_type==RHS_SOURCE) THEN
                CALL LOAD_AND_CHECK_INSIDE_J_ext(run_data, I, mpi,fields(I)%E_bkg)
            ELSEIF(run_data%Sources(I)%src_type==INSIDE_ANOMALY_SOURCE) THEN
                IF (.NOT. ALLOCATED(Currents)) ALLOCATE(Currents(Ns))
                CALL LOAD_AND_CHECK_INSIDE_J_ext(run_data, I, mpi, Currents(I)%J_ext)
                ALLOCATE (fields(I)%E_bkg(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                    &E_THETA:E_R, run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
            ENDIF
        ENDDO

        DO I=1, Ns
            CALL STORE_E_BKG_FROM_CONTAINER(run_data, I, mpi, fields(I))
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_SOURCES_SHS(run_data, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        
        INTEGER :: I, Ns
        TYPE (BACKGROUND_TYPE) :: bkg
        Ns=SIZE(run_data%Sources)

        IF (.NOT. ALLOCATED(fields)) ALLOCATE(fields(Ns))

        bkg=run_data%work_bkg
        DO I=1, Ns
            IF (run_data%Sources(I)%src_type/=SHS_SOURCE) CYCLE
            ALLOCATE (fields(I)%E_bkg(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                &E_THETA:E_R, run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
            CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)
            CALL  CALCULATE_RHS_FOR_IE_BY_SH_COEFFS(bkg, run_data%Anomaly,&
                run_data%Sources(I)%shs_coeffs,  fields(I)%E_bkg)
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FOR_ALL_OUTSIDE_SOURCES(run_data,  Currents,  mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        COMPLEX(DP), ALLOCATABLE ::  E_loc(:, :, :,:)
        TYPE (OPERATOR_D2D)       :: D2D_OP
        COMPLEX(DP), ALLOCATABLE :: J_ext(:,:,:,:)

        INTEGER :: I_src, K_op
        INTEGER :: J_theta(2), N_loc_max, Ns
        INTEGER :: N_theta_obs, N
        INTEGER :: OP_HASH
        Ns=SIZE(run_data%Sources)

        ALL_SOURCES: DO I_src=1, Ns
            IF (run_data%Sources(I_src)%src_type/=OUTSIDE_ANOMALY_SOURCE) CYCLE ALL_SOURCES
            OP_HASH=GET_OP_HASH(run_data, I_src)
            IF (OP_HASH/=I_src) CYCLE ALL_SOURCES
            IF (ALLOCATED(J_ext)) DEALLOCATE(J_ext)
            IF (ALLOCATED(E_loc)) DEALLOCATE(E_loc)

            CALL PRINTF_LOG("Start S2A calculation for source:", OP_HASH)

            CALL PREPARE_OPERATOR(run_data, OP_HASH, mpi, .FALSE., D2D_OP)
            N_loc_max=D2D_OP%N_theta_recv_max
            N_theta_obs=D2D_OP%Recv%Ntheta

            CALL LOGGER("CALCULATE SCALARS FOR S2A")

            CALL CALCULATE_SCALARS_S2A(run_data, OP_HASH, D2D_OP)

            J_theta(1)=1
            J_theta(2)=N_loc_max
            
            ALLOCATE (E_loc(run_data%Anomaly%Nr, N_loc_max, E_THETA:E_R, &
                D2D_OP%Src%Nphi_loc(1): D2D_OP%Src%Nphi_loc(2)))


            THETAS: DO WHILE(J_theta(1)<=N_theta_obs)
                N=J_theta(2)-J_theta(1)+1

                CALL PRINTF_LOG("CALCULATE S2A FOR THETAS BETWEEN: ", &
                    RAD2DEG(D2D_OP%IE_OP%GRID_LAT%thetas_obs(J_theta)))

                CALL CALCULATE_S2A_PART(run_data, OP_HASH, D2D_OP, J_theta)

                IF (run_data%Sources(OP_HASH)%dump_tensors) &        
                    CALL DUMP_WHOLE_S2A_TENSOR(D2D_OP, "", run_data%solver%OUTPUT_DIR)

                CALL CALC_FFT_OF_TENSOR(D2D_OP)

                CALL CHECK_MEM("D2D TENSOR PART HAS BEEN DONE", D2D_OP%IE_OP%MPI)

                IF ( run_data%solver%ONLY_CALC_TENSORS) RETURN

                DO K_op=1, Ns
                    IF (GET_OP_HASH(run_data, K_op)/=OP_HASH) CYCLE

                    IF (ALLOCATED( Currents)) THEN
                        CALL APPLY_OPERATOR_S2A(D2D_OP, Currents(K_op)%J_ext, E_loc(:,1:N,:,:))
                    ELSE
                        CALL LOAD_AND_CHECK_J_ext(run_data, K_op, mpi,&
                            SOURCE_IS_NOT_ANOMALY, J_ext)
                        CALL APPLY_OPERATOR_S2A(D2D_OP, J_ext, E_loc(:,1:N,:,:))
                    ENDIF

                    IF (.NOT. ALLOCATED(fields(K_op)%E_bkg)) THEN
                        ALLOCATE (fields(K_op)%E_bkg(run_data%Anomaly%Nr,&
                            run_data%Anomaly%Ntheta, E_THETA:E_R,&
                        run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
                    ENDIF

                    IF (run_data%Anomaly%Nphi==D2D_OP%Src%Nphi) THEN
                        fields(K_op)%E_bkg(:, J_theta(1):J_theta(2),:,:)=E_loc(:,1:N,:,:)
                    ELSE
                        CALL REBALANCE_ARRAY_SUBSECTION(E_loc(:,1:N,:,:), &
                            D2D_OP%Nphi_recv_ind, mpi,&
                            fields(K_op)%E_bkg(:, J_theta(1):J_theta(2),:,:))
                    ENDIF

                ENDDO

                J_theta(1)=J_theta(2)+1
                J_theta(2)=MIN(J_theta(2)+N_loc_max, N_theta_obs)
            ENDDO THETAS
        ENDDO ALL_SOURCES

        CALL DEALLOCATE_FFT_BUFFERS(D2D_OP)
        CALL DEALLOCATE_SCALARS(D2D_OP)
    ENDSUBROUTINE
    
    SUBROUTINE SOLVE_IE_FOR_ALL_SOURCES(run_data, mpi, Currents, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (CURRENTS_CONTAINER), ALLOCATABLE, INTENT(IN) :: Currents(:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        INTEGER :: I_src, OP_HASH, K_op, Ns
        TYPE (OPERATOR_D2D_MATCH) :: A2A_OP

        IF (.NOT. run_data%solver%SOLVE_EQUATION) RETURN

        Ns=SIZE(run_data%Sources)

        ALL_SOURCES: DO I_src=1, Ns
            OP_HASH=run_data%ANOMALY_OP_HASH(I_src)
            IF (OP_HASH/=I_src) CYCLE ALL_SOURCES
            
            CALL CREATE_A2A_OPERATOR(run_data, OP_HASH, mpi, A2A_OP)

            IF (run_data%solver%ONLY_CALC_TENSORS) CYCLE ALL_SOURCES

            DO K_op=1, Ns
                IF (GET_OP_HASH(run_data, K_op)/=OP_HASH) CYCLE
                IF (run_data%Sources(K_op)%src_type==INSIDE_ANOMALY_SOURCE) THEN
                    CALL APPLY_OPERATOR_A2A(A2A_OP, Currents(K_op)%J_ext,&
                        fields(K_op)%E_bkg, APPLY_TO_CURRENT)
                ENDIF

                ALLOCATE (fields(K_op)%E_sol(run_data%Anomaly%Nr,&
                    run_data%Anomaly%Ntheta, E_THETA:E_R, &
                    run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
                
                CALL CALCULATE_FIELD_IN_ANOMALY(run_data, K_op,  fields(K_op)%E_bkg,&
                    A2A_OP, fields(K_op)%E_sol)
                CALL STORE_E_SOL_FROM_CONTAINER(run_data, K_op, mpi, fields(K_op))
                CALL COMPUTE_RHS_FOR_NESTED_GRIDS(run_data,  A2A_OP,  fields(K_op))
                CALL STORE_NESTED_E_RHS_FROM_CONTAINER(run_data, K_op, mpi, fields(K_op))
            ENDDO
            CALL DEALLOCATE_FFT_BUFFERS(A2A_OP)
        ENDDO ALL_SOURCES

    ENDSUBROUTINE

    SUBROUTINE COMPUTE_RHS_FOR_NESTED_GRIDS(run_data,  A2A_OP,  fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE (OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        TYPE(FIELDS_CONTAINER),  INTENT(INOUT) :: fields
        INTEGER :: Iphi, Nphi1, Nphi2, I_nested, Ir, Itheta, Ic
        COMPLEX(DP), ALLOCATABLE :: TMP(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: TMP2(:,:,:,:)

        IF (.NOT. run_data%solver%SOLVE_EQUATION) RETURN

        IF (ALLOCATED(run_data%Nested_grid)) THEN
            IF (.NOT. ALLOCATED(fields%nested)) THEN
                ALLOCATE(fields%nested(SIZE(run_data%Nested_grid)))
            ENDIF

            ALLOCATE (TMP(run_data%Anomaly%Nr,&
                run_data%Anomaly%Ntheta, E_THETA:E_R, &
                run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))

            ALLOCATE (TMP2(run_data%Anomaly%Nr,&
                run_data%Anomaly%Ntheta, E_THETA:E_R, &
                run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))

            DO I_nested=1, SIZE(run_data%Nested_grid)
                
                CALL ZERIFY_FIELD_IN_LOCAL_DOMAIN(run_data, I_nested, fields, TMP)

                ASSOCIATE(Nr=>run_data%Nested_grid(I_nested)%Nr, &
                        Ntheta=>run_data%Nested_grid(I_nested)%Ntheta)

                    Nphi1=MAX(run_data%Anomaly%Nphi_loc(1),&
                        run_data%Nested_grid(I_nested)%Nphi(1))
                    Nphi2=MIN(run_data%Anomaly%Nphi_loc(2),&
                        run_data%Nested_grid(I_nested)%Nphi(2))

                    ALLOCATE(fields%nested(I_nested)%E_sol_loc(&
                        Nr(1):Nr(2), Ntheta(1):Ntheta(2), E_THETA:E_R, Nphi1:Nphi2))

                    DO Iphi=Nphi1, Nphi2
                        DO  Ic=E_THETA, E_R
                            DO Itheta=Ntheta(1), Ntheta(2) 
                                DO Ir=Nr(1), Nr(2)
                                    fields%nested(I_nested)%E_sol_loc(&
                                        Ir, Itheta, Ic, Iphi)=&
                                        fields%E_sol(Ir, Itheta, Ic, Iphi)
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO

                    CALL APPLY_OPERATOR_A2A(A2A_OP, TMP,&
                        TMP2, APPLY_TO_FIELD)

                    ALLOCATE(fields%nested(I_nested)%E_rhs(&
                        Nr(1):Nr(2), Ntheta(1):Ntheta(2), E_THETA:E_R, Nphi1:Nphi2))

                    DO Iphi=Nphi1, Nphi2
                        DO  Ic=E_THETA, E_R
                            DO Itheta=Ntheta(1), Ntheta(2) 
                                DO Ir=Nr(1), Nr(2)
                                    TMP(Ir, Itheta, Ic, Iphi)=C_ZERO
                                    fields%nested(I_nested)%E_rhs(&
                                        Ir, Itheta, Ic, Iphi)=&
                                        TMP2(Ir, Itheta, Ic, Iphi)
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO

                ENDASSOCIATE
            ENDDO
        ENDIF
    ENDSUBROUTINE





    SUBROUTINE LOAD_AND_CHECK_J_ext(run_data, I, mpi, S_A, J_ext)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        LOGICAL, INTENT(IN) :: S_A
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: J_ext(:,:,:,:)
        IF (S_A .EQV. SOURCE_IS_ANOMALY) THEN
            CALL LOAD_AND_CHECK_INSIDE_J_ext(run_data, I, mpi, J_ext)
        ELSE
            CALL LOAD_AND_CHECK_OUTSIDE_J_ext(run_data%Sources(I), mpi, J_ext)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE LOAD_AND_CHECK_OUTSIDE_J_ext(Source, mpi, J_ext)
        TYPE (SOURCE_DATA_TYPE), INTENT(IN) :: Source
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: j_ext(:,:,:,:)
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        CALL LOAD_SRC_OUTSIDE_ANOMALY(Source, mpi, J_ext, IERROR, ERR_MSG)
        IF (IERROR/=0) THEN
            CALL LOGGER_ERROR("During loading currents outside anomaly")
            CALL LOGGER_ERROR(TRIM(ERR_MSG))
            CALL FINALIZE_GEMMIE()
            STOP 1
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE LOAD_AND_CHECK_INSIDE_J_ext(run_data, I, mpi, J_ext)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: j_ext(:,:,:,:)
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        INTEGER :: J_BNDS(4,2)

        J_BNDS(:,1)=[1,1,E_THETA, run_data%Anomaly%Nphi_loc(1)]
        J_BNDS(:,2)=[run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
            E_R, run_data%Anomaly%Nphi_loc(2)]
        CALL REALLOCATE_IF_SHAPE_DIFFERENT(J_ext, J_BNDS)

        CALL LOAD_SRC_INSIDE_ANOMALY(run_data%Sources(I), mpi, J_ext, IERROR, ERR_MSG)
        IF (IERROR/=0) THEN
            CALL LOGGER_ERROR("During loading currents inside anomaly")
            CALL LOGGER_ERROR(TRIM(ERR_MSG))
            CALL FINALIZE_GEMMIE()
            STOP 1
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FIELDS_BY_J_ext_USE_CACHED_OP(run_data, I, mpi, J_ext, E_bkg, OP_cache)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP),  INTENT(IN) ::  J_ext(:, :, :,:)
        COMPLEX(DP),  INTENT(OUT) ::  E_bkg(:, :, :,:)
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache(:)
        COMPLEX(DP), ALLOCATABLE :: E_tmp(:,:,:,:)
        INTEGER ::  I_op

        I_op=OP_cache(I)%Op_by_Src

        IF (.NOT. ALLOCATED(OP_cache(I_op)%S2A_OP)) THEN
            CALL LOGGER("Start S2A calculation")
            ALLOCATE(OP_cache(I_op)%S2A_OP)
            CALL PREPARE_OPERATOR(run_data, I, mpi, .TRUE., OP_cache(I_op)%S2A_OP )
            CALL LOGGER("CALCULATE SCALARS FOR S2A")

            CALL CALCULATE_SCALARS_S2A(run_data, I, OP_cache(I_op)%S2A_OP )
            CALL CALCULATE_S2A_PART(run_data, I, OP_cache(I_op)%S2A_OP)
            IF (run_data%Sources(I)%dump_tensors) &        
                CALL DUMP_WHOLE_S2A_TENSOR(OP_cache(I_op)%S2A_OP, "", run_data%solver%OUTPUT_DIR)
            CALL CALC_FFT_OF_TENSOR(OP_cache(I_op)%S2A_OP)
            CALL CHECK_MEM("D2D TENSOR PART HAS BEEN DONE", mpi)

            IF ( run_data%solver%ONLY_CALC_TENSORS) RETURN
        ENDIF
        IF (run_data%Anomaly%Nphi==OP_cache(I_op)%S2A_OP%Src%Nphi) THEN
            CALL APPLY_OPERATOR_S2A(OP_cache(I_op)%S2A_OP, J_ext, E_bkg)
        ELSE
            ALLOCATE (E_tmp(SIZE(E_bkg,1), SIZE(E_bkg,2), E_THETA:E_R, &
                OP_cache(I_op)%S2A_OP%Src%Nphi_loc(1): OP_cache(I_op)%S2A_OP%Src%Nphi_loc(2)))

            CALL APPLY_OPERATOR_S2A(OP_cache(I_op)%S2A_OP, J_ext, E_tmp)

            CALL REBALANCE_ARRAY_SUBSECTION(E_tmp, &
                OP_cache(I_op)%S2A_OP%Nphi_recv_ind, mpi,E_bkg)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_FOR_J_ext_USE_CACHED_OP(run_data, I, A_or_S,  E_or_J, mpi,&
            fields,  OP_cache,   Apply_to_EJ)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        LOGICAL, INTENT(IN) :: A_or_S
        COMPLEX(DP),  INTENT(IN) ::  E_or_J(:, :, :,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache(:)
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        COMPLEX(DP), ALLOCATABLE :: E_a(:,:,:), H_a(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: E_a_nested(:,:,:,:,:), H_a_nested(:,:,:,:,:)

        INTEGER :: I_obs_r, I_op

        CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_FIELDS(run_data, I, fields, E_a, H_a)
        CALL ALLOCATE_A_NESTED_FIELDS_IN_CONTAINER(run_data, I, fields)
        I_op=OP_cache(I)%Op_by_Src

        ASSOCIATE(N_r_obs=>SIZE(run_data%recvs%r)) 
            IF (A_or_S .EQV. SOURCE_IS_ANOMALY)  THEN
                IF (.NOT. ALLOCATED(OP_cache(I_op)%A2O_OP)) THEN
                    ALLOCATE(OP_cache(I_op)%A2O_OP(N_r_obs))
                    CALL CREATE_D2O_OPERATORS(run_data, I, A_or_S, mpi,&
                        OP_cache(I_op)%A2O_OP)
                    IF ( Apply_to_EJ .EQV. APPLY_TO_FIELD) THEN 

                        DO I_obs_r=1, N_r_obs
                            CALL SET_ANOMALOUS_CONDUCTIVITY(run_data%siga,&
                                OP_cache(I_op)%A2O_OP(I_obs_r))
                        ENDDO
                    ENDIF
                ENDIF
            ELSEIF (.NOT. ALLOCATED(OP_cache(I_op)%S2O_OP)) THEN
                ALLOCATE(OP_cache(I_op)%S2O_OP(N_r_obs))
                CALL CREATE_D2O_OPERATORS(run_data, I, A_or_S, mpi,&
                    OP_cache(I_op)%S2O_OP)
            ENDIF

            IF ( run_data%solver%ONLY_CALC_TENSORS) RETURN

            IF (A_or_S .EQV. SOURCE_IS_ANOMALY)  THEN
                DO I_obs_r=1, N_r_obs
                    CALL CALCULATE_EM_FIELDS( OP_cache(I_op)%A2O_OP(I_obs_r), E_or_J, Apply_to_EJ, E_a, H_a)
                    CALL STORE_AN_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_a, H_a, Apply_to_EJ, fields)

                    IF (ALLOCATED(run_data%Nested_grid)) THEN
                        CALL CALCULATE_EM_NESTED_FIELDS(run_data, I, &
                            OP_cache(I_op)%A2O_OP(I_obs_r), fields, &
                            E_a_nested, H_a_nested, .TRUE.)
                        CALL STORE_NESTED_EM_FIELDS(run_data, I,&
                            I_obs_r, mpi,  E_a_nested(:,:,:,:,1),&
                            H_a_nested(:,:,:,:,1),  fields)
                    ENDIF
                ENDDO
            ELSE
                DO I_obs_r=1, N_r_obs
                    CALL CALCULATE_EM_FIELDS( OP_cache(I_op)%S2O_OP(I_obs_r), E_or_J, Apply_to_EJ, E_a, H_a)
                    CALL STORE_AN_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_a, H_a, Apply_to_EJ, fields)
                ENDDO
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CREATE_D2O_OPERATORS(run_data, I, A_or_S, mpi, D2O_OP)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        LOGICAL, INTENT(IN) :: A_or_S
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(OPERATOR_D2O), INTENT(OUT) :: D2O_OP(:)

        INTEGER :: I_obs_r

        ASSOCIATE( N_r_obs=>SIZE(run_data%recvs%r))


            DO I_obs_r=1, N_r_obs

                CALL PRINTF_LOG("Start D2O for observations at  depth:", run_data%recvs%depths(I_obs_r))
                CALL PREPARE_OPERATOR(run_data, I,  A_or_S, I_obs_r,  mpi, .TRUE., D2O_OP(I_obs_r))

                CALL LOGGER("CALCULATE SCALARS FOR D2O")
                
                CALL CALCULATE_SCALARS_S2O(run_data, I, D2O_OP(I_obs_r))

                CALL LOGGER("CALCULATE D2O FOR ALL THETAS")

                CALL CALCULATE_S2O_PART(run_data, I, D2O_OP(I_obs_r))
                CALL CALC_FFT_OF_TENSOR(D2O_OP(I_obs_r))

                CALL CHECK_MEM("A2O TENSOR PART HAS BEEN DONE", mpi)
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE PREPARE_E_SOL(run_data, I,  E_sol, mpi, success)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        LOGICAL, INTENT(OUT) :: success
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        success=.TRUE.
        IF (.NOT. run_data%solver%SOLVE_EQUATION) THEN
            IF (ALLOCATED(run_data%Sources(I)%guess_path)) THEN
                IF (ALLOCATED(E_sol)) DEALLOCATE(E_sol)
                ALLOCATE( E_sol(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta, 3, &
                    run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2) ))
                CALL LOAD_ARRAY(run_data%Sources(I)%guess_path, mpi, E_sol, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During loading E_sol")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ELSE
                CALL PRINTF_ERR("There are no data about IE solution for the source: ", I )
                success=.FALSE.
                RETURN
            ENDIF

        ENDIF
        success= ALLOCATED(E_sol)
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_FIELDS(run_data, I,  fields, E_a, H_a)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        COMPLEX(DP), ALLOCATABLE, INTENT(OUT) :: E_a(:,:,:), H_a(:,:,:)
        INTEGER :: N_theta_obs, Nphi_loc(2)

        CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc)

        ALLOCATE( E_a(1:N_theta_obs, 1:3,   Nphi_loc(1): Nphi_loc(2) ))
        ALLOCATE( H_a(1:N_theta_obs,  1:3,  Nphi_loc(1): Nphi_loc(2) ))
        CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I,&
            STORE_ANOMALOUS_FIELD, fields)
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_FIELDS2(run_data, I,  fields, E_a, H_a, &
            Apply_to_EJ)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: E_a(:,:,:,:), H_a(:,:,:,:)
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        INTEGER :: N_theta_obs, Nphi_loc(2), Ns

        CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc)

        Ns=SIZE(run_data%Sources)
        IF (.NOT. ALLOCATED (E_a)) THEN
            ALLOCATE( E_a(1:N_theta_obs, 1:3,   Nphi_loc(1): Nphi_loc(2) , Ns))
            ALLOCATE( H_a(1:N_theta_obs,  1:3,  Nphi_loc(1): Nphi_loc(2) , Ns))
        ELSE
            IF (SIZE(E_a,1)/=N_theta_obs) THEN
                CALL LOGGER_ERROR(" Inconsistent tensor size")
                CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                STOP 34
            ENDIF
            IF (LBOUND(E_a,3)/=Nphi_loc(1)) THEN
                CALL LOGGER_ERROR(" Inconsistent tensor size")
                CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                STOP 34
            ENDIF
            IF (UBOUND(E_a,3)/=Nphi_loc(2)) THEN
                CALL LOGGER_ERROR(" Inconsistent tensor size")
                CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                STOP 34
            ENDIF
        ENDIF

        CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I, Apply_to_EJ, fields)

    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_NESTED_FIELDS(run_data, I,  fields, E_a, H_a, SINGLE)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: E_a(:,:,:,:,:), H_a(:,:,:,:,:)
        LOGICAL, OPTIONAL, INTENT(IN) :: SINGLE
        INTEGER :: N_theta_obs, Nphi_loc(2), Ns, N_nested

        IF ( .NOT. ALLOCATED(run_data%Nested_grid)) RETURN
        N_nested=SIZE(run_data%Nested_grid)
        CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc)

        IF (PRESENT(SINGLE)) THEN
            IF (SINGLE) THEN
                Ns=1
            ELSE
                Ns=SIZE(run_data%Sources)
            ENDIF
        ELSE
            Ns=SIZE(run_data%Sources)
        ENDIF
        IF (.NOT. ALLOCATED (E_a)) THEN
            ALLOCATE( E_a(1:N_theta_obs, 1:3,   Nphi_loc(1): Nphi_loc(2), N_nested, Ns))
            ALLOCATE( H_a(1:N_theta_obs,  1:3,  Nphi_loc(1): Nphi_loc(2), N_nested, Ns))
        ELSE
            IF (SIZE(E_a,1)/=N_theta_obs) THEN
                CALL LOGGER_ERROR(" Inconsistent tensor size")
                CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                STOP 34
            ENDIF
            IF (LBOUND(E_a,3)/=Nphi_loc(1)) THEN
                CALL LOGGER_ERROR(" Inconsistent tensor size")
                CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                STOP 34
            ENDIF
            IF (UBOUND(E_a,3)/=Nphi_loc(2)) THEN
                CALL LOGGER_ERROR(" Inconsistent tensor size")
                CALL PRINTF_ERR("In file: "//__FILE__, __LINE__)
                STOP 34
            ENDIF
        ENDIF

        CALL ALLOCATE_A_NESTED_FIELDS_IN_CONTAINER(run_data, I, fields)

    ENDSUBROUTINE




    SUBROUTINE CALCULATE_NORMAL_FIELD(run_data, I, mpi, fields, J_ext, OP_cache, store_ops)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  J_ext(:, :, :,:)
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache(:)
        LOGICAL, INTENT(IN) :: store_ops

        COMPLEX(DP), ALLOCATABLE :: E_n(:,:,:), H_n(:,:,:)

        INTEGER::  I_obs
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (run_data%Sources(I)%src_type==RHS_SOURCE) RETURN

        IF ( .NOT. run_data%solver%COMPUTE_EM_FIELD) RETURN
        CALL ALLOCATE_BUFFERS_FOR_NORMAL_EM_FIELDS(run_data, I, fields, E_n, H_n)

        ASSOCIATE(src_type=>run_data%Sources(I)%src_type , &
                Source=>run_data%Sources(I), Nphi_loc=>run_data%Anomaly%Nphi_loc)
            SELECT CASE (src_type)
            CASE(SHS_SOURCE)
                IF (run_data%recvs%thetas_by_source) THEN
                    CALL LOGGER_ERROR("Can't determine recievers postions by SHS input")
                    CALL FINALIZE_GEMMIE()
                    STOP 24
                    RETURN
                ENDIF
                DO I_obs=1, SIZE(run_data%recvs%r)
                    CALL CALCULATE_NORMAL_FIELD_BY_SHS(run_data, I, I_obs, E_n, H_n)
                    CALL STORE_NORMAL_EM_FIELDS(run_data, I, I_obs, mpi,  E_n, H_n, fields)
                ENDDO 
            CASE (RHS_SOURCE)

            CASE(INSIDE_ANOMALY_SOURCE)

                IF (.NOT. ALLOCATED(J_ext)) THEN
                    ALLOCATE (J_ext(run_data%Anomaly%Nr, run_data%Anomaly%Ntheta,&
                        &E_THETA:E_R, Nphi_loc(1): Nphi_loc(2)))
                    CALL LOAD_SRC_INSIDE_ANOMALY( Source, mpi, J_ext, IERROR, ERR_MSG)
                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During loading currents")
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDIF
                CALL  CALCULATE_NORMAL_EM_BY_VOLUMETRIC_J_ext(run_data, I, SOURCE_IS_ANOMALY,&
                    J_ext, mpi, fields,   OP_cache, store_ops)

            CASE (OUTSIDE_ANOMALY_SOURCE)
                IF (.NOT. ALLOCATED(J_ext)) THEN
                    CALL LOAD_SRC_OUTSIDE_ANOMALY(Source, mpi, J_ext, IERROR, ERR_MSG)
                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During loading currents")
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDIF

                CALL  CALCULATE_NORMAL_EM_BY_VOLUMETRIC_J_ext(run_data, I, SOURCE_IS_NOT_ANOMALY,&
                    J_ext, mpi, fields,   OP_cache, store_ops)

            CASE DEFAULT
                CALL PRINTF_LOG("Unsupported source type for source   ", I)
                CALL FINALIZE_GEMMIE()
                STOP 8
            ENDSELECT

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_ALL_NORMAL_FIELDS(run_data, mpi, fields, Currents)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE(CURRENTS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: Currents(:)
        LOGICAL :: store_currents

        IF ( .NOT. run_data%solver%COMPUTE_EM_FIELD) RETURN
        CALL CALCULATE_NORMAL_FIELD_FOR_ALL_SOURCES_SHS(run_data, mpi, fields)

        store_currents= .TRUE. ! run_data%solver%PROBLEM==PROBLEM_GLOBAL_3D
        CALL CALCULATE_NORMAL_FIELD_FOR_ALL_DISTRIBUTED_SOURCES(run_data, mpi, fields,&
            Currents, store_currents)
 
    ENDSUBROUTINE



    SUBROUTINE ALLOCATE_BUFFERS_FOR_NORMAL_EM_FIELDS(run_data, I, fields, E_n, H_n)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP), ALLOCATABLE, OPTIONAL, INTENT(INOUT) :: E_n(:,:,:), H_n(:,:,:)
        INTEGER :: N_theta_obs, Nphi_loc(2)

        CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc)

        IF (PRESENT(E_n)) THEN
            IF (.NOT. ALLOCATED(E_n)) &
                ALLOCATE (E_n(N_theta_obs, E_THETA: E_R,  Nphi_loc(1): Nphi_loc(2)))
        ENDIF

        IF (PRESENT(H_n)) THEN
            IF (.NOT. ALLOCATED(H_n)) &
                ALLOCATE (H_n(N_theta_obs, H_THETA: H_R,  Nphi_loc(1): Nphi_loc(2)))
        ENDIF
    
        CALL ALLOCATE_AN_FIELDS_IN_CONTAINER(run_data, I, STORE_NORMAL_FIELD, fields)


    ENDSUBROUTINE


    SUBROUTINE CALCULATE_NORMAL_FIELD_BY_SHS(run_data, I, I_obs, E_n, H_n)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I, I_obs

        COMPLEX(DP),  INTENT(OUT) :: E_n(:,:,:), H_n(:,:,:)


        REAL(DP), ALLOCATABLE :: phi_s(:)
        TYPE(BACKGROUND_TYPE) :: bkg
        TYPE(DOMAIN_SHAPE_TYPE) :: domain

        INTEGER:: I_phi, L_obs, Nphi_loc(2)
        REAL(DP) :: r_obs
        
        r_obs=run_data%recvs%r(I_obs)
        IF (run_data%solver%PROBLEM==PROBLEM_GLOBAL_3D) THEN 
            ALLOCATE(phi_s(run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
            DO I_phi=run_data%Anomaly%Nphi_loc(1), run_data%Anomaly%Nphi_loc(2)
                phi_s(I_phi)=(I_phi-0.5_DP)*run_data%Anomaly%dphi+&
                    run_data%Anomaly%phi0
            ENDDO
            CALL ADD_LAYER_TO_DOMAIN(r_obs, run_data%anomaly, run_data%work_bkg, domain, bkg)
        ELSEIF (ALLOCATED(run_data%recvs%phis)) THEN
            Nphi_loc=run_data%recvs%Nphi_loc
            ALLOCATE(phi_s(Nphi_loc(1):Nphi_loc(2)))
            phi_s=run_data%recvs%phis(Nphi_loc(1):Nphi_loc(2))
            bkg=run_data%work_bkg
        ELSE
            CALL LOGGER_ERROR("There are no way to determine phi coordinates of the recievers")
            CALL FINALIZE_GEMMIE()
            STOP 39
        ENDIF


        L_obs=GET_OBS_LAYER_INDEX(r_obs, bkg%r)+1
        CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)

        CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(bkg,  L_obs, run_data%Sources(I)%shs_coeffs,&
            run_data%recvs%thetas, phi_s, E_n, H_n)

    ENDSUBROUTINE


    SUBROUTINE CALCULATE_FIELD_IN_ANOMALY(run_data,I, E_bkg, A2A_OP, E_sol)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) ::  E_bkg(:, :, :,:)
        TYPE(OPERATOR_D2D_MATCH), INTENT(INOUT) :: A2A_OP
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) ::  E_sol(:, :, :,:)

        COMPLEX(DP), ALLOCATABLE :: E0(:,:,:,:)
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        IF (ALLOCATED(E_sol)) DEALLOCATE(E_sol)


        ASSOCIATE(IE_OP=>A2A_OP%IE_OP)
            IF (A2A_OP%IE_OP%IS_COMPUTED) THEN 

                ALLOCATE (E_sol(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
                    A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) ))

                E_sol=C_ZERO

                IF (ALLOCATED(run_data%Sources(I)%guess_path))  THEN
                    ALLOCATE (E0(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
                        A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) ))
                    CALL LOAD_ARRAY(run_data%Sources(I)%guess_path, A2A_OP%IE_OP%mpi, E0, IERROR, ERR_MSG)
                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During loading field from  "//run_data%Sources(I)%guess_path//":")
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF

                ENDIF
                CALL Solve_IE(A2A_OP, run_data%fgmres_data, E_bkg, E_sol, E0)
            ENDIF
        ENDASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS( S2O_OP, E_or_J, Apply_to_EJ, E_a, H_a)
        TYPE(OPERATOR_D2O),INTENT(INOUT) :: S2O_OP
        COMPLEX(DP),  INTENT(IN) ::  E_or_J(:, :, :,:)
        LOGICAL, INTENT(IN) :: Apply_to_EJ
        COMPLEX(DP), INTENT(INOUT) :: E_a(:,:,:)

        COMPLEX(DP), INTENT(INOUT) :: H_a(:,:,:)

        COMPLEX(DP), ALLOCATABLE :: E_a_loc(:,:,:), H_a_loc(:,:,:)

        ALLOCATE( E_a_loc(S2O_OP%Ntheta_obs, 1:3,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) ))

        ALLOCATE( H_a_loc(S2O_OP%Ntheta_obs, 1:3, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) ))

        IF( S2O_OP%IE_OP%IS_COMPUTED) THEN
            CALL APPLY_OPERATOR_S2O(S2O_OP, E_or_J, E_a_loc, H_a_loc, Apply_to_EJ)
            
            IF (S2O_OP%Nphi_recv_ind(1)==1 .AND. S2O_OP%Nphi_recv_ind(2)==S2O_OP%IE_OP%Domain%Nphi) THEN
                E_a(S2O_OP%Ntheta_obs_loc(1):S2O_OP%Ntheta_obs_loc(2),:,:)=E_a_loc
                H_a(S2O_OP%Ntheta_obs_loc(1):S2O_OP%Ntheta_obs_loc(2), :,:)=H_a_loc
            ELSE
                CALL REBALANCE_ARRAY_SUBSECTION(E_a_loc, &
                    S2O_OP%Nphi_recv_ind, S2O_OP%IE_OP%mpi,&
                    E_a(S2O_OP%Ntheta_obs_loc(1):S2O_OP%Ntheta_obs_loc(2),:,:))

                CALL REBALANCE_ARRAY_SUBSECTION(H_a_loc, &
                    S2O_OP%Nphi_recv_ind, S2O_OP%IE_OP%mpi,&
                    H_a(S2O_OP%Ntheta_obs_loc(1):S2O_OP%Ntheta_obs_loc(2),:,:))
            ENDIF

        ENDIF

        DEALLOCATE(E_a_loc, H_a_loc)
    ENDSUBROUTINE

    FUNCTION GET_OP_HASH(run_data, I_src, A_or_S) RESULT(OP_HASH)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        LOGICAL, OPTIONAL, INTENT(IN) :: A_or_S
        INTEGER :: OP_HASH
        OP_HASH=run_data%ANOMALY_OP_HASH(I_src)
        IF (PRESENT(A_or_S)) THEN
            IF (A_or_S  .EQV. SOURCE_IS_NOT_ANOMALY) THEN 
                OP_HASH=run_data%SRC_OP_HASH(I_src)
            ENDIF
        ENDIF
    ENDFUNCTION 
END MODULE  
