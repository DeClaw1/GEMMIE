MODULE CONTAINERS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE MPI_UTILITIES_MODULE
    USE DISTRIBUTED_IO_MODULE
    USE A2A_OPERATOR_MODULE
    USE S2O_OPERATOR_MODULE
    USE S2A_OPERATOR_MODULE
    USE CTL_TYPES_MODULE
    USE LOAD_INPUT_MODULE
    USE LOGGER_MODULE
    IMPLICIT NONE
    PRIVATE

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

    TYPE :: CURRENTS_CONTAINER
        COMPLEX(DP), ALLOCATABLE  ::  J_ext(:, :, :, :)
    ENDTYPE

    TYPE :: OPERATORS_CONTAINER
        TYPE (OPERATOR_D2D_MATCH), ALLOCATABLE :: A2A_OP
        TYPE (OPERATOR_D2O), ALLOCATABLE :: A2O_OP(:)
        TYPE (OPERATOR_D2O), ALLOCATABLE :: S2O_OP(:)
        TYPE (OPERATOR_D2D), ALLOCATABLE :: S2A_OP
        INTEGER :: Op_by_Src=-1
    ENDTYPE

    PUBLIC :: FIELDS_CONTAINER, OPERATORS_CONTAINER
    PUBLIC :: CURRENTS_CONTAINER
    PUBLIC :: STORE_NORMAL_FIELDS_FROM_CONTAINER
    PUBLIC :: STORE_CONTAINER
    PUBLIC :: STORE_E_BKG_FROM_CONTAINER
    PUBLIC :: STORE_E_SOL_FROM_CONTAINER

    PUBLIC :: ADD_NUMBER_TO_PREFIX
    PUBLIC :: GET_FULL_OUTPUT_NAME
CONTAINS

    SUBROUTINE STORE_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CALL STORE_NORMAL_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        CALL STORE_E_BKG_FROM_CONTAINER(run_data, I, mpi, fields)
        CALL STORE_E_SOL_FROM_CONTAINER(run_data, I, mpi, fields)
        CALL STORE_ANOMALOUS_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
    ENDSUBROUTINE

    SUBROUTINE STORE_NORMAL_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        INTEGER :: N_obs_r, J_obs
        CHARACTER(len=LEN(prefix_E_n)+5) :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (run_data%solver%SAVE_EM_FIELDS) THEN
            IF (ALLOCATED(fields%E_n)) THEN
                N_obs_r=SIZE(fields%E_n,3)
                DO J_obs=1, N_obs_r

                    str=ADD_NUMBER_TO_PREFIX(prefix_E_n, J_obs)
                    CALL DUMP_ARRAY(fields%E_n(:,:,J_obs,:), mpi, &
                        GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During saving E_n")
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDDO
            ENDIF

            IF (ALLOCATED(fields%H_n)) THEN
                N_obs_r=SIZE(fields%H_n,3)
                DO J_obs=1, N_obs_r
                    str=ADD_NUMBER_TO_PREFIX(prefix_H_n, J_obs)
                    CALL DUMP_ARRAY(fields%H_n(:,:, J_obs,:), mpi,&
                        GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 
                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During saving H_n")
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_ANOMALOUS_FIELDS_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        INTEGER :: N_obs_r, J_obs
        CHARACTER(len=LEN(prefix_E_a)+5) :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG

        IF (run_data%solver%SAVE_EM_FIELDS) THEN
            IF (ALLOCATED(fields%E_a)) THEN
                N_obs_r=SIZE(fields%E_a,3)
                DO J_obs=1, N_obs_r
                    str=ADD_NUMBER_TO_PREFIX(prefix_E_a, J_obs)
                    CALL DUMP_ARRAY(fields%E_n(:,:,J_obs,:), mpi,&
                        GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 

                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During saving E_a")
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDDO
            ENDIF

            IF (ALLOCATED(fields%H_a)) THEN
                N_obs_r=SIZE(fields%H_a,3)
                DO J_obs=1, N_obs_r
                    str=ADD_NUMBER_TO_PREFIX(prefix_H_a, J_obs)
                    CALL DUMP_ARRAY(fields%H_n(:,:, J_obs,:), mpi,&
                        GET_FULL_OUTPUT_NAME(run_data, I, str), IERROR, ERR_MSG) 

                    IF (IERROR/=0) THEN
                        CALL LOGGER_ERROR("During saving H_a")
                        CALL PRINTF_ERR("In "//__FILE__//" at ",__LINE__)
                        CALL LOGGER_ERROR(TRIM(ERR_MSG))
                        CALL FINALIZE_GEMMIE()
                        STOP 1
                    ENDIF
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_E_BKG_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CHARACTER(len=:), ALLOCATABLE :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (run_data%solver%SAVE_SOLUTION) THEN
            IF (ALLOCATED(fields%E_bkg)) THEN
                str=GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_bkg)
                CALL DUMP_ARRAY(fields%E_bkg, mpi, str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving E_bkg field to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE STORE_E_SOL_FROM_CONTAINER(run_data, I, mpi, fields)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE(FIELDS_CONTAINER), INTENT(IN) :: fields
        CHARACTER(len=:), ALLOCATABLE :: str
        INTEGER :: IERROR
        CHARACTER(len=2048) :: ERR_MSG
        IF (run_data%solver%SAVE_SOLUTION) THEN
            IF (ALLOCATED(fields%E_sol)) THEN
                str=GET_FULL_OUTPUT_NAME(run_data, I, prefix_E_sol)
                CALL DUMP_ARRAY(fields%E_sol, mpi, str, IERROR, ERR_MSG)
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During saving E_sol field to  "//str//" :")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_GEMMIE()
                    STOP 1
                ENDIF
            ENDIF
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

ENDMODULE
