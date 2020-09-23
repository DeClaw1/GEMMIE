PROGRAM VALIDATE_GEMMIE_INPUT
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE, ONLY: MPI_STATE_TYPE
    USE CTL_TYPES_MODULE
    USE INFORMATION_MODULE
    IMPLICIT NONE


    TYPE (RUN_INPUT) :: run_data

    CHARACTER(len = 4096):: input_file
    CHARACTER(len=10) ::log_flag
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: I, N, J
    COMPLEX(DP), ALLOCATABLE  ::  E_sol(:, :, :,:)
    COMPLEX(DP), ALLOCATABLE  ::  J_ext(:, :, :,:)
    INTEGER :: IERROR
    CHARACTER(len=2048) :: ERR_MSG

    N=COMMAND_ARGUMENT_COUNT()
    IF (N==0) THEN
        PRINT*, "NO INPUT FILES"
        STOP 2
    ELSE
        CALL GET_COMMAND_ARGUMENT(N, log_flag)
        IF (TRIM(log_flag)=="-l" .OR. TRIM(log_flag)=="-L" ) THEN
            IF (N==1) THEN
                PRINT*, "Input file MUST have another name than "//TRIM(log_flag)
                STOP 3
            ELSE
                use_log=.TRUE.
                N=N-1
            ENDIF
        ENDIF
    ENDIF

    mpi%me=0
    mpi%comm_size=1

    CALL GET_COMMAND_ARGUMENT(1, input_file)

    CALL INITTIMER()
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, fname=PROG_NAME//"_"//trim(input_file))

    CALL LOGGER("GEMMIE VERSION:"//GEMMIE_VERSION)


    DO I=1, N   

        CALL GET_COMMAND_ARGUMENT(I, input_file)
        CALL LOGGER( trim(input_file)//" is used as input file")

        IF (ALLOCATED(run_data%input_file)) DEALLOCATE(run_data%input_file)
        ALLOCATE(CHARACTER (len=LEN_TRIM(input_file))::run_data%input_file)
        run_data%input_file=TRIM(input_file)

        CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
        CALL LOAD_RUN_INPUT(run_data, mpi, success)
        IF ( .NOT. success ) THEN
            CALL LOGGER_ERROR("Something wrong with input data in "//run_data%input_file)
            CALL FINALIZE_LOGGER()
            STOP 1
        ENDIF
        CALL SHOW_GENERAL_INFO(run_data)

        CALL LOGGER("=============================================")

        SOURCES: DO J=1, SIZE(run_data%Sources)

            CALL SHOW_SOURCE_INFO(run_data%Sources, J)

            ASSOCIATE(src_type=>run_data%Sources(J)%src_type, &
                    input_dir=>run_data%solver%INPUT_DIR, &
                    Source=>run_data%Sources(J),&
                    Nphi_loc=>run_data%Anomaly%Nphi_loc)


                SELECT CASE (src_type)
                CASE(SHS_SOURCE) 
                CASE (RHS_SOURCE)
                    CALL LOAD_SRC_INSIDE_ANOMALY(input_dir, Source, mpi, J_ext, IERROR, ERR_MSG)
                CASE(INSIDE_ANOMALY_SOURCE)
                    CALL LOAD_SRC_INSIDE_ANOMALY(input_dir, Source, mpi, J_ext, IERROR, ERR_MSG)
                CASE (OUTSIDE_ANOMALY_SOURCE)
                    CALL LOAD_SRC_OUTSIDE_ANOMALY(Source, mpi, J_ext, IERROR, ERR_MSG)
                CASE DEFAULT
                    CALL PRINTF_ERR("Unsupported source type for source   ", J)
                    STOP 8
                ENDSELECT
                IF (IERROR/=0) THEN
                    CALL LOGGER_ERROR("During loading currents")
                    CALL LOGGER_ERROR(TRIM(ERR_MSG))
                    CALL FINALIZE_LOGGER()
                    STOP 1
                ENDIF
                IF (ALLOCATED(J_ext))  DEALLOCATE(J_ext)
            ENDASSOCIATE
            CALL LOGGER("=============================================")
        ENDDO SOURCES
    ENDDO
ENDPROGRAM
