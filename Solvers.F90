
MODULE SOLVERS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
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
    IMPLICIT NONE
    PRIVATE

    INTEGER, PARAMETER :: USE_CACHED_OPERATOR=1
    INTEGER, PARAMETER :: CREATE_CACHED_OPERATOR=2
    INTEGER, PARAMETER :: USE_AND_DEALLOCATE=3

    TYPE NESTED_FIELDS_DATA
        COMPLEX(DP), ALLOCATABLE  ::  E_sol_loc( :, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  E_rhs( :, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  E_a_out(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  H_a_out(:, :, :, :)
    ENDTYPE

    TYPE :: FIELDS_CONTAINER
        COMPLEX(DP), ALLOCATABLE  ::  E_sol( :, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  E_bkg( :, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  E_n(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  E_a(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  H_n(:, :, :, :)
        COMPLEX(DP), ALLOCATABLE  ::  H_a(:, :, :, :)
        TYPE(NESTED_FIELDS_DATA), ALLOCATABLE :: nested(:)
    ENDTYPE

    TYPE :: OPERATORS_CONTAINER
        TYPE (OPERATOR_D2D_MATCH), ALLOCATABLE :: A2A_OP
        TYPE (OPERATOR_D2O), ALLOCATABLE :: A2O_OP(:)
        TYPE (OPERATOR_D2O), ALLOCATABLE :: S2O_OP(:)
        TYPE (OPERATOR_D2D), ALLOCATABLE :: S2A_OP
        INTEGER :: Op_by_Src=-1
    ENDTYPE

    INTERFACE SOLVE_PROBLEM_FOR_ALL_SOURCES
        MODULE PROCEDURE SOLVE_PROBLEM_FOR_MANY_SOURCES_INTERNAL_CACHE
        MODULE PROCEDURE SOLVE_PROBLEM_FOR_MANY_SOURCES_EXTERNAL_CACHE
        MODULE PROCEDURE SOLVE_PROBLEM_FOR_SINGLE_SOURCE_NO_OP_CACHE
    ENDINTERFACE


    PUBLIC :: FIELDS_CONTAINER, OPERATORS_CONTAINER
    PUBLIC :: SOLVE_PROBLEM_FOR_ALL_SOURCES

    PUBLIC :: DUMP_NORMAL_FIELDS_FROM_CONTAINER
    PUBLIC :: DUMP_ANOMALOUS_FIELDS_FROM_CONTAINER

CONTAINS

    SUBROUTINE SOLVE_PROBLEM_FOR_MANY_SOURCES_INTERNAL_CACHE(run_data, mpi, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)

        IF (run_data%solver%ALLOW_STORE_TENSORS_IN_RAM) THEN
            CALL SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_OPS(run_data, mpi, fields)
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

    SUBROUTINE SOLVE_PROBLEM_FOR_ALL_SOURCES_REUSE_OPS(run_data, mpi, fields)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        TYPE(OPERATORS_CONTAINER), ALLOCATABLE  :: OP_cache(:)
        COMPLEX(DP), ALLOCATABLE  ::  E_sol(:, :, :,:)
        COMPLEX(DP), ALLOCATABLE  ::  J_ext(:, :, :,:)
        INTEGER :: I, Ns, N_op

        CALL SHOW_GENERAL_INFO(run_data)

        Ns=SIZE(run_data%Sources)
        ALLOCATE(OP_cache(Ns))
        OP_cache(:)%Op_by_Src=run_data%Op_by_Freqs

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
        INTEGER :: I, Ns, N_op

        CALL SHOW_GENERAL_INFO(run_data)

        Ns=SIZE(run_data%Sources)
        IF (.NOT. ALLOCATED(OP_cache))   ALLOCATE(OP_cache(Ns))
        OP_cache(:)%Op_by_Src=run_data%Op_by_Freqs

        SOURCES: DO I=1, Ns

            CALL SHOW_SOURCE_INFO(run_data%Sources, I)

            CALL CALCULATE_NORMAL_FIELD(run_data, I, mpi, fields, J_ext, OP_cache, .TRUE.)
            CALL SOLVE_IE_FOR_ONE_SOURCE(run_data, I,  mpi, E_sol, fields, J_ext, OP_cache, .TRUE.)
            CALL CHECK_MEM("BETWEEN A2A and A2O", mpi)
            CALL CALCULATE_ANOMALOUS_EM_FOR_ONE_SOURCE(run_data,  I, E_sol, mpi, fields, OP_cache, .TRUE.)
            IF (ALLOCATED(J_ext)) DEALLOCATE(J_ext)
        ENDDO SOURCES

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
                CALL LOAD_SRC_INSIDE_ANOMALY(run_data%solver%INPUT_DIR, Source, mpi, E_bkg, IERROR, ERR_MSG)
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
                    CALL LOAD_SRC_INSIDE_ANOMALY(run_data%solver%INPUT_DIR, Source,&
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


        IF (store_ops) THEN
            CALL CALCULATE_EM_FIELDS_FOR_J_ext_USE_CACHED_OP(&
                run_data, I, A_or_S, J_ext, mpi, fields2, OP_cache, APPLY_TO_CURRENT)
        ELSE
            CALL CALCULATE_EM_FIELDS_FOR_J_ext_NOT_CACHED_OP(&
                run_data, I, A_or_S,  J_ext, mpi, fields2, APPLY_TO_CURRENT)
        ENDIF

        IF (run_data%solver%ONLY_CALC_TENSORS) RETURN

        IF (ALLOCATED(fields)) THEN
            fields(I)%E_n=fields2(I)%E_a
            fields(I)%H_n=fields2(I)%H_a

            CALL DUMP_NORMAL_FIELDS_FROM_CONTAINER(run_data,I, mpi, fields(I))
        ELSE

            fields2(I)%E_n=fields2(I)%E_a
            fields2(I)%H_n=fields2(I)%H_a
            CALL DUMP_NORMAL_FIELDS_FROM_CONTAINER(run_data,I, mpi, fields2(I))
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

            DO WHILE(J_theta(1)<N_theta_obs)

                CALL PRINTF_LOG("CALCULATE A2O FOR THETAS BETWEEN: ", &
                    RAD2DEG(D2O_OP%theta_obs(J_theta)))
                CALL CALCULATE_S2O_PART(run_data, I, D2O_OP, J_theta)

                IF (run_data%Sources(I)%dump_tensors) &        
                    CALL DUMP_WHOLE_S2O_TENSOR(D2O_OP, "", run_data%solver%OUTPUT_DIR)

                CALL CALC_FFT_OF_TENSOR(D2O_OP)

                CALL CHECK_MEM("D2O TENSOR PART HAS BEEN DONE", D2O_OP%IE_OP%MPI)

                IF ( run_data%solver%ONLY_CALC_TENSORS) RETURN

                CALL CALCULATE_EM_FIELDS( D2O_OP, E_or_J, Apply_to_EJ, E_a, H_a)

                J_theta(1)=J_theta(2)+1
                J_theta(2)=MIN(J_theta(2)+N_loc_max, N_theta_obs)
            ENDDO
            CALL STORE_ANOMALOUS_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_a, H_a, fields, Apply_to_EJ)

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

        INTEGER :: I_obs_r,  J_theta(2), N_loc_max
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
            run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))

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
            J_theta(1)=J_theta(2)+1
            J_theta(2)=MIN(J_theta(2)+N_loc_max, N_theta_obs)
        ENDDO

        CALL DEALLOCATE_FFT_BUFFERS(D2D_OP)

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_BKG_FIELDS_BY_J_ext_USE_CACHED_OP(run_data, I, mpi, J_ext, E_bkg, OP_cache)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP),  INTENT(IN) ::  J_ext(:, :, :,:)
        COMPLEX(DP),  INTENT(OUT) ::  E_bkg(:, :, :,:)
        TYPE(OPERATORS_CONTAINER), INTENT(INOUT) :: OP_cache(:)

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
        CALL APPLY_OPERATOR_S2A(OP_cache(I_op)%S2A_OP, J_ext, E_bkg)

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

        INTEGER :: I_obs_r, I_op

        CALL ALLOCATE_BUFFERS_FOR_ANOMALOUS_EM_FIELDS(run_data, I, fields, E_a, H_a)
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
                    CALL STORE_ANOMALOUS_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_a, H_a, fields, Apply_to_EJ)
                ENDDO
            ELSE
                DO I_obs_r=1, N_r_obs
                    CALL CALCULATE_EM_FIELDS( OP_cache(I_op)%S2O_OP(I_obs_r), E_or_J, Apply_to_EJ, E_a, H_a)
                    CALL STORE_ANOMALOUS_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_a, H_a, fields, Apply_to_EJ)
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

        INTEGER :: I_obs_r,  J_theta(2)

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

        IF (ALLOCATED(fields)) THEN

            IF (ALLOCATED(fields(I)%E_a)) DEALLOCATE(fields(I)%E_a)
            IF (ALLOCATED(fields(I)%H_a)) DEALLOCATE(fields(I)%H_a)

            ALLOCATE (fields(I)%E_a(E_THETA:E_R, N_theta_obs, &
                SIZE(run_data%recvs%r), Nphi_loc(1): Nphi_loc(2)))

            ALLOCATE (fields(I)%H_a(H_THETA:H_R, N_theta_obs, &
                SIZE(run_data%recvs%r), Nphi_loc(1): Nphi_loc(2)))

        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_ANOMALOUS_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_a, H_a, fields, Apply_to_EJ)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I, I_obs_r
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E_a(:,:,:), H_a(:,:,:)
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        LOGICAL, INTENT(IN) :: Apply_to_EJ

        COMPLEX(DP), ALLOCATABLE :: E_a_tmp(:,:,:), H_a_tmp(:,:,:)

        CHARACTER(len=LEN(prefix_E_a)+5) :: str

        INTEGER :: IERROR
        INTEGER :: E_SHAPE(3)
        CHARACTER(len=2048) :: ERR_MSG

        E_SHAPE=SHAPE(E_a)

        ALLOCATE( E_a_tmp(E_SHAPE(2), E_SHAPE(1), E_SHAPE(3)))
        ALLOCATE( H_a_tmp(E_SHAPE(2), E_SHAPE(1), E_SHAPE(3)))

        E_a_tmp=RESHAPE(E_a, SHAPE(E_a_tmp), ORDER=[2,1,3])
        H_a_tmp=RESHAPE(H_a, SHAPE(H_a_tmp), ORDER=[2,1,3])

        IF (run_data%solver%SAVE_EM_FIELDS .AND. Apply_to_EJ .EQV. APPLY_TO_FIELD) THEN

            str=ADD_NUMBER_TO_PREFIX(prefix_E_a, I_obs_r)
            CALL DUMP_ARRAY(E_a_tmp, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("During saving E_a")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
                CALL FINALIZE_GEMMIE()
                STOP 1
            ENDIF
            str=ADD_NUMBER_TO_PREFIX(prefix_H_a, I_obs_r)
            CALL DUMP_ARRAY(H_a_tmp, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("During saving H_a")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
                CALL FINALIZE_GEMMIE()
                STOP 1
            ENDIF

        ENDIF

        IF (ALLOCATED(fields)) THEN
            fields(I)%E_a(:, :, I_obs_r, :)=E_a_tmp
            fields(I)%H_a(:, :, I_obs_r, :)=H_a_tmp
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE DUMP_NORMAL_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        INTEGER :: N_obs_r, J_obs
        CHARACTER(len=LEN(prefix_E_n)+5) :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (run_data%solver%SAVE_EM_FIELDS) THEN
            N_obs_r=SIZE(fields%E_n,3)
            DO J_obs=1, N_obs_r
                str=ADD_NUMBER_TO_PREFIX(prefix_E_n, J_obs)
                CALL DUMP_ARRAY(fields%E_n(:,:,J_obs,:), mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving E_n")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
                str=ADD_NUMBER_TO_PREFIX(prefix_H_n, J_obs)
                CALL DUMP_ARRAY(fields%H_n(:,:, J_obs,:), mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving H_n")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE DUMP_ANOMALOUS_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        INTEGER :: N_obs_r, J_obs
        CHARACTER(len=LEN(prefix_E_a)+5) :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        IF (run_data%solver%SAVE_EM_FIELDS) THEN
            N_obs_r=SIZE(fields%E_a,3)
            DO J_obs=1, N_obs_r
                str=ADD_NUMBER_TO_PREFIX(prefix_E_a, J_obs)
                CALL DUMP_ARRAY(fields%E_n(:,:,J_obs,:), mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving E_a")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
                str=ADD_NUMBER_TO_PREFIX(prefix_H_a, J_obs)
                CALL DUMP_ARRAY(fields%H_n(:,:, J_obs,:), mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving H_a")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDDO
        ENDIF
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
                    CALL LOAD_SRC_INSIDE_ANOMALY(run_data%solver%INPUT_DIR, Source, mpi, J_ext, IERROR, ERR_MSG)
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

    SUBROUTINE GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta, N_phi)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        INTEGER, INTENT(OUT) :: N_theta, N_phi(2)

        IF (run_data%recvs%thetas_by_source) THEN
            N_theta=run_data%Sources(I)%Currents_Data%Source_Domain%Ntheta
            N_phi=run_data%Sources(I)%Currents_Data%Source_Domain%Nphi_loc
        ELSE
            N_theta=SIZE(run_data%recvs%thetas)
            IF (run_data%solver%PROBLEM/=PROBLEM_GLOBAL_1D) THEN
                N_phi=run_data%Anomaly%Nphi_loc
            ELSEIF (ALLOCATED(run_data%Sources(I)%Currents_Data)) THEN
                N_phi=run_data%Sources(I)%Currents_Data%Source_Domain%Nphi_loc
            ELSEIF (ALLOCATED(run_data%recvs%phis)) THEN
                N_phi=run_data%recvs%Nphi_loc
            ELSE
                CALL LOGGER_ERROR("There are no way to determine phi coordinate of recievers")
                CALL FINALIZE_GEMMIE()
                STOP 39
            ENDIF
        ENDIF

    ENDSUBROUTINE


    SUBROUTINE ALLOCATE_BUFFERS_FOR_NORMAL_EM_FIELDS(run_data, I, fields, E_n, H_n)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(OUT) :: E_n(:,:,:), H_n(:,:,:)
        INTEGER :: N_theta_obs, Nphi_loc(2)

        CALL GET_FIELDS_LOCAL_DIMENSIONS(run_data, I, N_theta_obs, Nphi_loc)

        ALLOCATE (E_n(N_theta_obs, E_THETA: E_R,  Nphi_loc(1): Nphi_loc(2)))
        ALLOCATE (H_n(N_theta_obs, H_THETA: H_R,  Nphi_loc(1): Nphi_loc(2)))


        IF (ALLOCATED(fields)) THEN

            IF (ALLOCATED(fields(I)%E_n)) DEALLOCATE(fields(I)%E_n)
            IF (ALLOCATED(fields(I)%H_n)) DEALLOCATE(fields(I)%H_n)

            ALLOCATE (fields(I)%E_n(E_THETA:E_R, N_theta_obs,&
                SIZE(run_data%recvs%r),&
                Nphi_loc(1): Nphi_loc(2)))

            ALLOCATE (fields(I)%H_n(H_THETA:H_R, N_theta_obs,&
                SIZE(run_data%recvs%r),&
                Nphi_loc(1): Nphi_loc(2)))

        ENDIF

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

        IF (run_data%solver%PROBLEM==PROBLEM_GLOBAL_3D) THEN 
            ALLOCATE(phi_s(run_data%Anomaly%Nphi_loc(1): run_data%Anomaly%Nphi_loc(2)))
            DO I_phi=run_data%Anomaly%Nphi_loc(1), run_data%Anomaly%Nphi_loc(2)
                phi_s(I_phi)=(I_phi-0.5_DP)*run_data%Anomaly%dphi
            ENDDO
        ELSEIF (ALLOCATED(run_data%recvs%phis)) THEN
            Nphi_loc=run_data%recvs%Nphi_loc
            ALLOCATE(phi_s(Nphi_loc(1):Nphi_loc(2)))
            phi_s=run_data%recvs%phis(Nphi_loc(1):Nphi_loc(2))
        ELSE
            CALL LOGGER_ERROR("There are no way to determine phi coordinate of recievers")
            CALL FINALIZE_GEMMIE()
            STOP 39
        ENDIF

        r_obs=run_data%recvs%r(I_obs)
        CALL ADD_LAYER_TO_DOMAIN(r_obs, run_data%anomaly, run_data%work_bkg, domain, bkg)

        L_obs=GET_OBS_LAYER_INDEX(r_obs, bkg%r)+1

        CALL SET_FREQUENCY(run_data%Sources(I)%freq, bkg)

        CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(bkg,  L_obs, run_data%Sources(I)%shs_coeffs,&
            run_data%recvs%thetas, phi_s, E_n, H_n)

    ENDSUBROUTINE

    SUBROUTINE STORE_NORMAL_EM_FIELDS(run_data, I, I_obs_r, mpi,  E_n, H_n, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I, I_obs_r
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE(FIELDS_CONTAINER), ALLOCATABLE, INTENT(INOUT) :: fields(:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E_n(:,:,:), H_n(:,:,:)

        COMPLEX(DP), ALLOCATABLE :: E_n_tmp(:,:,:), H_n_tmp(:,:,:)

        CHARACTER(len=LEN(prefix_E_a)+5) :: str
        INTEGER :: IERROR
        INTEGER :: E_SHAPE(3)
        CHARACTER(len=2048) :: ERR_MSG

        E_SHAPE=SHAPE(E_n)

        ALLOCATE( E_n_tmp(E_SHAPE(2), E_SHAPE(1), E_SHAPE(3))) 
        ALLOCATE( H_n_tmp(E_SHAPE(2), E_SHAPE(1), E_SHAPE(3)))

        E_n_tmp=RESHAPE(E_n, SHAPE(E_n_tmp), ORDER=[2,1,3])
        H_n_tmp=RESHAPE(H_n, SHAPE(H_n_tmp), ORDER=[2,1,3])

        IF (run_data%solver%SAVE_EM_FIELDS) THEN

            str=ADD_NUMBER_TO_PREFIX(prefix_E_n, I_obs_r)
            CALL DUMP_ARRAY(E_n_tmp, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG ) 
            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("During saving E_n field to  "//GET_FULL_OUTPUT_NAME(run_data, I, str)//":")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
                CALL FINALIZE_GEMMIE()
                STOP 1
            ENDIF
            str=ADD_NUMBER_TO_PREFIX(prefix_H_n, I_obs_r)
            CALL DUMP_ARRAY(H_n_tmp, mpi, GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG ) 
            IF (IERROR/=0) THEN
                CALL LOGGER_ERROR("During saving H_n field to  "//GET_FULL_OUTPUT_NAME(run_data, I, str)//":")
                CALL LOGGER_ERROR(TRIM(ERR_MSG))
                CALL FINALIZE_GEMMIE()
                STOP 1
            ENDIF

        ENDIF

        IF (ALLOCATED(fields)) THEN
            fields(I)%E_n(:, :, I_obs_r, :)=E_n_tmp
            fields(I)%H_n(:, :, I_obs_r, :)=H_n_tmp
        ENDIF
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

        COMPLEX(DP) :: E_a_loc(S2O_OP%Ntheta_obs, 1:3,&
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )

        COMPLEX(DP) :: H_a_loc(S2O_OP%Ntheta_obs, 1:3, &
            S2O_OP%IE_OP%Domain%Nphi_loc(1):S2O_OP%IE_OP%Domain%Nphi_loc(2) )


        IF( S2O_OP%IE_OP%IS_COMPUTED) THEN
            CALL APPLY_OPERATOR_S2O(S2O_OP, E_or_J, E_a_loc, H_a_loc, Apply_to_EJ)
            E_a(S2O_OP%Ntheta_obs_loc(1):S2O_OP%Ntheta_obs_loc(2),:,:)=E_a_loc
            H_a(S2O_OP%Ntheta_obs_loc(1):S2O_OP%Ntheta_obs_loc(2), :,:)=H_a_loc
        ENDIF

    ENDSUBROUTINE

    FUNCTION ADD_NUMBER_TO_PREFIX(prefix, I) RESULT(RES)
        CHARACTER(len=*), INTENT(IN) :: prefix
        INTEGER, INTENT(IN) :: I
        CHARACTER(len=LEN(prefix)+5) :: RES
        INTEGER :: J       

        WRITE(RES, "(A, I4, A)") prefix, I, "_"
        DO J=1, LEN(RES) 
            IF (RES(J:J)==" ") RES(J:J)="0"
        ENDDO
    ENDFUNCTION

    FUNCTION GET_FULL_OUTPUT_NAME(run_data, I, fn) RESULT(RES)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        CHARACTER(len=*), INTENT(IN)::fn
        CHARACTER( len=LEN_TRIM(fn)+&
            LEN(run_data%solver%OUTPUT_DIR)+&
            LEN(run_data%Sources(I)%output_suffix)+5) :: RES
        IF (run_data%solver%OUTPUT_DIR=="") THEN
            RES=trim(fn)//run_data%Sources(I)%output_suffix//".bin"
        ELSE
            RES=run_data%solver%OUTPUT_DIR//"/"//trim(fn)//&
                run_data%Sources(I)%output_suffix//".bin"
        ENDIF
    ENDFUNCTION
END MODULE  
