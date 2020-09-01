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
    USE CTL_TYPES
    USE EXPAND_GREEN_SCALARS_MODULE
    USE TESTER
    USE  CHECK_MEMORY
    USE LATERAL_INTEGRATION_MODULE
    USE GAUSS_INTEGRATION_MODULE
#ifdef USE_OPENMP
    USE OMP_LIB
#endif
    IMPLICIT NONE


    REAL(DP), ALLOCATABLE:: r(:), sigma(:)
    TYPE(FSON_VALUE), POINTER:: input_data
    TYPE(BACKGROUND_TYPE):: BKG
    TYPE(DOMAIN_SHAPE_TYPE):: Anomaly_Shape
    TYPE (FGMRES_CTL_TYPE)::fgmres_ctl

    TYPE (SOURCE_PARAMS_TYPE), ALLOCATABLE :: SRC_PRMS(:)
    TYPE (OUTPUT_PARAMS_TYPE), ALLOCATABLE :: OUT_PRMS(:)

    TYPE (COMPUTATIONAL_PARAMETERS_TYPE) :: cpt
    TYPE (OPERATOR_D2D_MATCH) :: A2A_OP
    TYPE (OPERATOR_D2O)       :: S2O_OP
    CHARACTER(len = 4096):: input_file
    CHARACTER(len=10) ::log_flag
    LOGICAL :: use_log
    REAL(DP):: Earth_Radius
    INTEGER(MPI_CTL_KIND):: me
    TYPE(MPI_STATE_TYPE):: mpi
    REAL(DP), ALLOCATABLE:: siga(:,:,:)
    REAL(DP), ALLOCATABLE :: recv_r(:), theta_r(:)

    COMPLEX(DP) :: C(3)
    COMPLEX(DP), ALLOCATABLE :: e_coeffs(:,:)
    INTEGER :: I
    
    IF (COMMAND_ARGUMENT_COUNT()==0) THEN
        PRINT*, "NO INPUT FILE"
        STOP 2
    ENDIF
    CALL INITIALIZE_MPI(me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

    CALL GET_COMMAND_ARGUMENT(1, input_file)
    
    use_log=.FALSE.
    IF (COMMAND_ARGUMENT_COUNT()>1) THEN
        CALL GET_COMMAND_ARGUMENT(2, log_flag)
        IF (TRIM(log_flag)=="-l" .OR. TRIM(log_flag)=="-L" ) use_log=.TRUE.
    ENDIF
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
    
    CALL PARSE_JSON(trim(input_file), mpi, input_data)

    CALL LOGGER( trim(input_file)//" will be is used as main input file")

    cpt = READ_COMPUTATIONAL_PARAMS(input_data)
    CALL SHOW_CTL_PARAMS(cpt)

    CALL Load_Background(input_data, sigma, r, Earth_Radius)
    BKG=CREATE_BACKGROUND(r, sigma)
    CALL LOAD_SOURCES_PARAMS(input_data, SRC_PRMS, OUT_PRMS)


    Anomaly_Shape = LOAD_ANOMALY_SHAPE(input_data)
    CALL LOAD_RECIEVERS(input_data, recv_r, theta_r)

    fgmres_ctl=Load_FGMRES_Ctl(input_data) 
    CALL LOAD_ANOMALOUS_CONDUCTIVITY(anomaly_shape, mpi, input_data, siga)

!#define test_S2O
!#define test_A2A

!#define use_S2O
#define use_A2A
!#define only_tensor

    DO I=1, SIZE(SRC_PRMS)
#ifdef use_S2O
        CALL LOGGER("PREPARE A2O")
        CALL PREPARE_OPERATOR(BKG, Anomaly_Shape, cpt, mpi%comm, theta_r , recv_r(1), S2O_OP)
#ifdef test_S2O
        S2O_OP%IE_OP%DUMP_TENSOR=.TRUE.
#endif

        CALL LOGGER("CALCUALTE A2O")
        CALL CALCULATE_S2O(SRC_PRMS(I)%freq, S2O_OP, cpt%use_opt_cond, siga)

        CALL DUMP_WHOLE_S2O_TENSOR(S2O_OP,"", OUT_PRMS(I))

        CALL CALC_FFT_OF_TENSOR(S2O_OP)
        CALL  CHECK_MEM("S2O TENSOR HAS BEEN DONE", S2O_OP%IE_OP%MPI)
#if defined(only_tensor) && !defined(use_A2A)

    CALL LOGGER("MAALI")    
    CALL FINALIZE_GEMMIE()
    STOP
#endif
#endif

#ifdef use_A2A
        CALL LOGGER("CALCULATE  A2A")
        CALL PREPARE_OPERATOR(BKG, Anomaly_Shape, cpt, mpi%comm, A2A_OP)
#ifdef test_A2A
        A2A_OP%IE_OP%DUMP_TENSOR=.TRUE.
#endif

        CALL CALCULATE_A2A(SRC_PRMS(I)%freq, A2A_OP, cpt%use_opt_cond, siga)

        IF ( cpt%load_a2a_tensors) THEN 
            CALL LOAD_WHOLE_A2A_TENSOR(A2A_OP,cpt%tensors_tag,&
                cpt%tensors_path)
        ELSE
            CALL DUMP_WHOLE_A2A_TENSOR(A2A_OP,"N_1", OUT_PRMS(I))
        ENDIF

#define calc_fft
#ifdef calc_fft
            CALL CALC_FFT_OF_TENSOR(A2A_OP)
            CALL  CHECK_MEM("FFT FOR A2A HAS BEEN DONE", A2A_OP%IE_OP%MPI)
#endif

        !CALL DUMP_WHOLE_A2A_TENSOR(A2A_OP,"F_1", OUT_PRMS(I))
        CALL  CHECK_MEM("A2A TENSOR HAS BEEN DONE", A2A_OP%IE_OP%MPI)
#endif

#ifdef only_tensor
!    PRINT*, "TT", TC2%T, TC2%T/TC2%N
    CALL LOGGER("MAALI")    
    CALL FINALIZE_GEMMIE()
    STOP
#endif
        CALL TEST_GEMMIE(A2A_OP,  S2O_OP, fgmres_ctl, SRC_PRMS(I), OUT_PRMS(I))
    ENDDO
    CALL LOGGER("MAALI")    
    CALL FINALIZE_GEMMIE()
ENDPROGRAM
