PROGRAM GEMMIE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE PROCESS_JSON
    USE INFORMATION_MODULE
    USE LOAD_INPUT_MODULE
    USE LAYERED_MEDIA_MODULE
    USE DEBUG_UTILITIES
    USE LATERAL_DATA_TYPES_MODULE   
    USE A2A_OPERATOR_MODULE
    USE S2O_OPERATOR_MODULE
    USE GLOBE_Sources
    USE LOGGER_MODULE
    USE IO_UTILITIES
    USE MPI_UTILITIES_MODULE
    USE CTL_TYPES_MODULE
    USE EXPAND_GREEN_SCALARS_MODULE
    USE SOLVERS
    USE  CHECK_MEMORY
    USE LATERAL_INTEGRATION_MODULE
    USE GAUSS_INTEGRATION_MODULE
#ifdef USE_OPENMP
    USE OMP_LIB
#endif
    IMPLICIT NONE


    TYPE (RUN_INPUT) :: run_data

    TYPE (OUTPUT_CONTAINER), ALLOCATABLE :: RUN_RESULTS(:)
    CHARACTER(len = 4096):: input_file
    CHARACTER(len=10) ::log_flag
    LOGICAL :: use_log, success
    INTEGER(MPI_CTL_KIND):: me
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: I, N
    
    N=COMMAND_ARGUMENT_COUNT()
    IF (N==0) THEN
        PRINT*, "NO INPUT FILES"
        STOP 2
    ELSE
        CALL GET_COMMAND_ARGUMENT(N, log_flag)
        IF (TRIM(log_flag)=="-l" .OR. TRIM(log_flag)=="-L" ) THEN
            IF (N==1) THEN
                PRINT*, "Input file MUST have another name than "//TRIM(log_flag)
                CALL FINALIZE_GEMMIE()            
                STOP 3
            ELSE
                use_log=.TRUE.
                N=N-1
            ENDIF
        ENDIF
    ENDIF

    CALL INITIALIZE_MPI(me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

    
    CALL GET_COMMAND_ARGUMENT(1, input_file)

#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, me, PROG_NAME//"_"//trim(input_file))
#else 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, fname=PROG_NAME//"_"//trim(input_file))
#endif

    CALL LOGGER("GEMMIE VERSION:"//GEMMIE_VERSION)

#ifndef __INTEL_COMPILER
    CALL PRINT_BUILD_DATA(PROG_NAME, __TIME__//" "//__DATE__, &
        &COMPILER_VERSION(), &
        COMPILER_OPTIONS(), &
        trim(__FILE__))
#endif

#ifdef USE_MPI
    CALL PRINTF_LOG("NUMBER OF MPI PROCESSES: ", mpi%comm_size)
#endif
#ifndef USE_OPENMP 
    CALL OPENBLAS_SET_NUM_THREADS(1)
#endif
#ifdef USE_OPENMP
    CALL PRINTF_LOG("NUMBER OF OPENMP THREADS: ", OMP_GET_MAX_THREADS())
#endif

#ifdef TRUNCATED_SERIES
    CALL LOGGER_ERROR("SPECIAL CASE: NO TRICS TO DEAL WITH SERIES ASYMPTOTICS ARE USED")
#endif
#ifdef NO_SINGULARITY
    CALL LOGGER_ERROR("SPECIAL CASE: NO SINGULARITY IN KERNEL")
#endif

#ifdef UNIFORM_SPACE
    CALL LOGGER_ERROR("SPECIAL CASE: UNIFORM_SPACE")
#endif
    DO I=1, N   

        CALL GET_COMMAND_ARGUMENT(I, input_file)
        CALL LOGGER( trim(input_file)//" is used as input file")

        IF (ALLOCATED(run_data%input_file)) DEALLOCATE(run_data%input_file)
        ALLOCATE(CHARACTER (len=LEN_TRIM(input_file))::run_data%input_file)
        run_data%input_file=TRIM(input_file)

        CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
        CALL LOAD_RUN_INPUT(run_data, mpi, success)
        IF ( .NOT. success ) THEN
            CALL LOGGER("Something wrong with input data in "//run_data%input_file)
            CALL FINALIZE_GEMMIE()
            STOP 5
        ENDIF
        CALL SOLVE_PROBLEM_FOR_ALL_SOURCES(run_data, mpi, RUN_RESULTS)
    ENDDO
    CALL LOGGER("MAALI")    
    CALL FINALIZE_GEMMIE()
ENDPROGRAM
