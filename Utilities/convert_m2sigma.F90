PROGRAM CONVERT_M2SIGMA
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE HDF5_IO_UTILITIES_MODULE, ONLY: INIT_WORK_WITH_HDF5, &
        FINALIZE_WORK_WITH_HDF5
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE CTL_TYPES_MODULE
    USE MODEL_DATA_MODULE
    USE CARTESIAN_DATA_TYPES

    IMPLICIT NONE



    CHARACTER(len = 4096):: input_file
    CHARACTER(len = 4096):: f_m, f_out
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: N
    TYPE(FSON_VALUE), POINTER:: cart_input
    TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
    TYPE(MODEL_PARAMETRIZATION_TYPE) :: m_data
    REAL(DP), ALLOCATABLE :: D(:,:,:)
    CHARACTER(len=:), ALLOCATABLE :: init_model
    REAL(DP) :: mf=-R_ONE
    INTEGER :: m_type


    N=COMMAND_ARGUMENT_COUNT()
    IF (N/=3) THEN
        PRINT*, "WRONG NUMBER OF INPUT FILES"
        PRINT*, "Please provide model (json) file, file with m values,  and output file name "
        STOP 2
    ENDIF
    CALL GET_COMMAND_ARGUMENT(1, input_file)
    CALL GET_COMMAND_ARGUMENT(2, f_m)
    CALL GET_COMMAND_ARGUMENT(3, f_out)

    mpi%me=0
    mpi%comm_size=1
    mpi%master=.TRUE.


    CALL INITTIMER

    CALL INITILIZE_LOGGER('Converter from model parameters to conductivity ', .FALSE.,mpi%me)

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL INIT_WORK_WITH_HDF5()


    CALL PARSE_JSON(TRIM(input_file), mpi, cart_input)
    CALL EXTRACT_ANOMALY(cart_input, mpi,  cart_anomaly)

    CALL FSON_GET(cart_input, "Inversion.Initial model", init_model)
    ALLOCATE(m_data%mask(cart_anomaly%Nz, cart_anomaly%Nx, cart_anomaly%Ny))
    ALLOCATE(m_data%siga(cart_anomaly%Nz, cart_anomaly%Nx, cart_anomaly%Ny))

    IF (mpi%master) THEN
        CALL LOAD_MODEL_DATA(init_model, m_data,  D)

        CALL LOAD_M_VALUES_BY_FNAME(TRIM(f_m), m_data%m, m_type, mf)
        IF (m_type>=M_AS_LOG_SIGMA) THEN
            m_data%tf_op%sigma2m=m_type
        ENDIF
        CALL M_TO_SIGMA(m_data)
        CALL SAVE_CONDUCTIVITY_DATA(TRIM(f_out),m_data%siga)
    ENDIF
    CALL FINALIZE_WORK_WITH_HDF5()

CONTAINS



ENDPROGRAM
