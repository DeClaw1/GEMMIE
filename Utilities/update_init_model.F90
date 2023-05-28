PROGRAM UPDATE_MODEL
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE IO_UTILITIES
    USE HDF5_IO_UTILITIES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE RESPONSES_IO
    USE MODEL_DATA_MODULE
    USE INVERSE_SOLVER_IO_MODULE
    USE STABILIZERS_MODULE

    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_model="--model"
    CHARACTER(len=*), PARAMETER :: flag_input="--input"
    CHARACTER(len=*), PARAMETER :: flag_input_num="--input-num"
    CHARACTER(len=*), PARAMETER :: flag_output="--output"
    CHARACTER(len=*), PARAMETER :: flag_ref="--add-m-ref"

    CHARACTER(LEN=*),PARAMETER  :: REAL_FMT='(G15.8)'
    CHARACTER(LEN=*),PARAMETER  :: COORDS_FMT='(3G15.8)'

    TYPE INPUT_PARAMS_TYPE
        CHARACTER(len=:), ALLOCATABLE :: model_file, f_out
        CHARACTER(len=:), ALLOCATABLE :: f_in
        INTEGER :: N=-1
        LOGICAL  :: m_ref=.FALSE.
    ENDTYPE

    TYPE (RUN_INPUT) :: run_data

    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi

    TYPE (INPUT_PARAMS_TYPE) :: inpt_prms
    CHARACTER(len=5) :: num
    INTEGER ::N
    REAL(DP) :: inv_info(2)

    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INIT_WORK_WITH_HDF5()
    CALL INITILIZE_LOGGER("Update model ", .FALSE.)

    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL PARSE_ARGS(inpt_prms )

    CALL LOGGER( trim(inpt_prms%model_file)//" is used as input file")

    IF (ALLOCATED(run_data%input_file)) DEALLOCATE(run_data%input_file)
    ALLOCATE(CHARACTER (len=LEN_TRIM(inpt_prms%model_file))::run_data%input_file)
    run_data%input_file=TRIM(inpt_prms%model_file)

    CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
    CALL LOAD_RUN_INPUT(run_data, mpi, success)
    IF ( .NOT. success ) THEN
        CALL LOGGER_ERROR("Something wrong with input data in "//run_data%input_file)
        CALL FINALIZE_GEMMIE()
        STOP 1
    ENDIF
    IF (run_data%solver%SPHERICAL) THEN
        CALL LOGGER_ERROR("SPHERICAL GEOMETRY IS NOT SUPPORTED YET")
        CALL FINALIZE_WORK_WITH_HDF5()
        CALL LOGGER("MAALI")
    ENDIF

    IF (.NOT. ALLOCATED(inpt_prms%f_in) .AND. inpt_prms%N>0) THEN
        IF (ALLOCATED(run_data%inv_input)) THEN
            ALLOCATE(CHARACTER(len=LEN_TRIM(run_data%inv_input%final_model_file)+6) :: inpt_prms%f_in)
            WRITE(num, '(I0.5)') inpt_prms%N
            N=LEN_TRIM(run_data%inv_input%final_model_file)
            inpt_prms%f_in= run_data%inv_input%final_model_file(1:N-3)//"_"//num//".h5"
        ENDIF
    ENDIF

    CALL UPDATE_INIT_MODEL(run_data, mpi, inpt_prms%f_in, inpt_prms%f_out, inpt_prms%m_ref)
    CALL FINALIZE_WORK_WITH_HDF5()

CONTAINS



    SUBROUTINE UPDATE_INIT_MODEL(run_data, mpi, m_file, f_out, add_ref)
        TYPE (RUN_INPUT), INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        CHARACTER(len=*), INTENT(IN) :: m_file, f_out
        LOGICAL, INTENT(IN) :: add_ref
        REAL(DP)  :: mod_info(2)
        REAL(DP), ALLOCATABLE :: m_val(:)
        REAL(DP), ALLOCATABLE :: m_old(:)
        TYPE(MODEL_DOMAIN_TYPE) :: m_data
        REAL(DP),  ALLOCATABLE :: D(:,:,:)
        INTEGER ::  m_type
        mod_info=-R_ONE
        IF (  ALLOCATED(run_data%inv_input)) THEN

            ASSOCIATE( &
                    Nz=>run_data%CART_Anomaly%Nz, &
                    Nx=>run_data%CART_Anomaly%Nx, &
                    Ny=>run_data%CART_Anomaly%Ny &
                    )
                ALLOCATE(m_data%mask(Nz, Nx, Ny))
                ALLOCATE(m_data%siga(Nz, Nx, Ny))
                
                m_data%sigma2m=run_data%inv_input%sigma2m
                m_data%min_m=run_data%inv_input%min_sig
                m_data%max_m=run_data%inv_input%max_sig

                CALL LOAD_MODEL_DATA(run_data%inv_input%initial_model_file,&
                    mpi, m_data, D, m_old)

            ENDASSOCIATE


            IF (.NOT. ALLOCATED(m_old))THEN
                ALLOCATE(m_old(SIZE(m_data%m)))
                m_old=m_data%m
            ENDIF

            CALL LOAD_M_VALUES_BY_FNAME(m_file, m_val, m_type, mod_info(1))
            IF (m_type>=M_AS_LOG_SIGMA) THEN
                CALL M_2_M_DATA(m_val, m_type, m_data)
            ELSE
                CALL LOGGER("Let's hope that $m$ from "//m_file//&
                    " are consitent with initial model from "//run_data%inv_input%initial_model_file)
                m_data%m=m_val
            ENDIF

            IF (mod_info(1)>0)  CALL PRINTF_LOG('Misfit: ', mod_info(1))

            IF (add_ref) THEN 
                CALL SAVE_MODEL_DATA(f_out, m_data, m_data%siga, mpi, m_old)
            ELSE
                CALL SAVE_MODEL_DATA(f_out, m_data, m_data%siga, mpi)
            ENDIF

        ENDIF

    ENDSUBROUTINE


    SUBROUTINE PARSE_ARGS(input )
        TYPE(INPUT_PARAMS_TYPE), INTENT(OUT) :: input
        INTEGER :: I, J, N, Ns
        CHARACTER(len=1024) :: arg
        N=COMMAND_ARGUMENT_COUNT()
        I=1
        DO WHILE( I<=N)
            CALL GET_COMMAND_ARGUMENT(I, arg)
            SELECTCASE (TRIM(arg))
        CASE(flag_model)
            I=I+1
            CALL GET_COMMAND_ARGUMENT(I, arg)
            ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%model_file)
            input%model_file=TRIM(arg)
        CASE(flag_output)
            I=I+1
            CALL GET_COMMAND_ARGUMENT(I, arg)
            ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_out)
            input%f_out=TRIM(arg)
        CASE(flag_input)
            I=I+1
            CALL GET_COMMAND_ARGUMENT(I, arg)
            ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_in)
            input%f_in=TRIM(arg)
        CASE(flag_input_num)
            I=I+1
            CALL GET_COMMAND_ARGUMENT(I, arg)
            READ(arg, *) input%N
        CASE(flag_ref)
            input%m_ref=.TRUE.
        CASE DEFAULT
            PRINT*, "The unknown flag: "//TRIM(arg)//" will be ignored"
        ENDSELECT
        I=I+1
    ENDDO

    IF (.NOT. ALLOCATED(input%f_out)) THEN
        CALL LOGGER_ERROR("There output file is unknown")
        STOP 2
    ENDIF
    IF (.NOT. ALLOCATED(input%model_file)) THEN
        CALL LOGGER_ERROR("There model file is unknown")
        STOP 2
    ENDIF
ENDSUBROUTINE
ENDPROGRAM
