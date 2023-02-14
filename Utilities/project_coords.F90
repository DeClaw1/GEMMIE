PROGRAM PROJECT_COORDS
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE IO_UTILITIES
    USE PROJECTIONS_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    USE CARTESIAN_DATA_TYPES
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE CTL_TYPES_MODULE
    IMPLICIT NONE


    TYPE INPUT_DATA
        CHARACTER(len=:), ALLOCATABLE :: geom_in
        CHARACTER(len=:), ALLOCATABLE :: f_in
        CHARACTER(len=:), ALLOCATABLE :: f_out
    ENDTYPE

    TYPE(MPI_STATE_TYPE):: mpi
    TYPE(INPUT_DATA) :: input
    TYPE(FSON_VALUE), POINTER:: model_json
    TYPE(PROJ_DATA_TYPE) :: pr_data
    TYPE(PROJ_SUB) :: PROJ
    INTEGER :: U_in, U_out, stat
    REAL(DP) :: colat, lon, X, Y, angle 

    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Utility to project from/to spherical to Cartesian geometry  ", .FALSE., mpi%me)
    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL PARSE_ARGS(input )

    CALL INITTIMER

    CALL PARSE_JSON(input%geom_in, mpi, model_json)
    CALL LOAD_PROJ_DATA(model_json, pr_data)
    CALL READ_PROJECTION_DATA(pr_data, PROJ)

    U_in=OPEN_FOR_READ(input%f_in)
    U_out=OPEN_FOR_WRITE(input%f_out)
    
    DO
        READ(U_in, FMT=*, IOSTAT=stat) colat, lon
        IF (stat==iostat_end) EXIT
        colat=DEG2RAD(90-colat)
        lon=DEG2RAD(lon)
        CALL PROJ%SPH_TO_CART(colat, lon, X, Y, PROJ%add_data)
        angle=RAD2DEG(PROJ%GET_ANGLE_SPH(colat, lon, PROJ%add_data))
        WRITE(U_out, *) X, Y, angle
    ENDDO
    CLOSE(U_in)
    CLOSE(U_out)


    CALL FINALIZE_GEMMIE()
CONTAINS


    SUBROUTINE PARSE_ARGS(input )
        TYPE(INPUT_DATA), INTENT(OUT) :: input
        REAL(DP), ALLOCATABLE :: coords(:,:)
        INTEGER :: I, J, N, Ns
        CHARACTER(len=1024) :: arg

        CALL GET_COMMAND_ARGUMENT(1, arg)
        ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%geom_in)
        input%geom_in=TRIM(arg)

        CALL GET_COMMAND_ARGUMENT(2, arg)
        ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_in)
        input%f_in=TRIM(arg)

        CALL GET_COMMAND_ARGUMENT(3, arg)
        ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_out)
        input%f_out=TRIM(arg)

    ENDSUBROUTINE

ENDPROGRAM
