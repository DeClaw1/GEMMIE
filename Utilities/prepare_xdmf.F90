PROGRAM PREPARE_XMF
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE IO_UTILITIES
    USE HDF5_IO_UTILITIES_MODULE, ONLY: INIT_WORK_WITH_HDF5, &
        FINALIZE_WORK_WITH_HDF5
    USE CARTESIAN_DATA_TYPES
    USE RESPONSES_IO
    IMPLICIT NONE


    TYPE (RUN_INPUT) :: run_data

    CHARACTER(len = 1024):: input_file, sig_name, fout
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi

    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

    CALL INIT_WORK_WITH_HDF5()
#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, mpi%me, fname="")
#else 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log,fname="")
#endif

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)


    CALL PARSE_INPUT(input_file, fout, sig_name )
    IF (sig_name/='--stations') THEN
        CALL LOGGER( trim(input_file)//" is used as input file")

        IF (ALLOCATED(run_data%input_file)) DEALLOCATE(run_data%input_file)
        ALLOCATE(CHARACTER (len=LEN_TRIM(input_file))::run_data%input_file)
        run_data%input_file=TRIM(input_file)

        CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
        CALL LOAD_RUN_INPUT(run_data, mpi, success)

        IF ( .NOT. success ) THEN
            CALL LOGGER_ERROR("Something wrong with input data in "//run_data%input_file)
            CALL FINALIZE_GEMMIE()
            STOP 1
        ENDIF
        IF (run_data%solver%SPHERICAL) THEN
            CALL LOGGER_ERROR("Generation of xdmf file is not supported for spherical coordinates yet")
        ELSE
            CALL PRINT_CELLS_COORDS_CART(run_data%CART_Anomaly, TRIM(fout), TRIM(sig_name))
        ENDIF
    ELSE
        CALL PRINT_STATIONS_POS(TRIM(input_file), TRIM(fout))
    ENDIF
    CALL FINALIZE_WORK_WITH_HDF5()
    CALL FINALIZE_GEMMIE()

CONTAINS

    SUBROUTINE PARSE_INPUT(fin, fout, str )
        CHARACTER(len=*), INTENT(OUT) :: fin, fout, str
        INTEGER :: Narg
        CHARACTER(len=MAX(LEN(fin), LEN(fout))) ::arg

        Narg=COMMAND_ARGUMENT_COUNT()
        IF (Narg<3) THEN
            CALL LOGGER("Some arguments are missing")
            CALL FINALIZE_GEMMIE()
            STOP
        ENDIF

        CALL GET_COMMAND_ARGUMENT(1, arg)
        IF (arg=='--stations') THEN
            CALL GET_COMMAND_ARGUMENT(2, fin)
            CALL GET_COMMAND_ARGUMENT(3, fout)
            str='--stations'
        ELSEIF (arg=='--model') THEN
            CALL GET_COMMAND_ARGUMENT(2, fin)
            CALL GET_COMMAND_ARGUMENT(3, str)
            CALL GET_COMMAND_ARGUMENT(4, fout)
        ELSE
            CALL GET_COMMAND_ARGUMENT(1, fin)
            CALL GET_COMMAND_ARGUMENT(2, str)
            CALL GET_COMMAND_ARGUMENT(3, fout)
        ENDIF
    ENDSUBROUTINE



    SUBROUTINE PRINT_CELLS_COORDS_CART(CART_Anomaly, fname, sig_name)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: CART_Anomaly
        CHARACTER(len=*), INTENT(IN) :: fname, sig_name
        INTEGER :: U, I
        U=OPEN_FOR_WRITE(fname)
        ASSOCIATE(Nx=>CART_Anomaly%Nx, Ny=>CART_Anomaly%Ny ,Nz=>CART_Anomaly%Nz, &
                z=>CART_Anomaly%z, dx=>CART_Anomaly%dx, dy=>CART_Anomaly%dy, &
                x0=>CART_Anomaly%X_origin, y0=>CART_Anomaly%Y_origin)
            CALL PRINT_HEADER(U, Nx, Ny, Nz)

            WRITE(U, '(A, I6, A)') ' <DataItem Format="XML" Dimensions="',  Nz+1,  '">'
            WRITE(U, *) z
            WRITE(U, '(A)') '</DataItem>'

            WRITE(U, '(A, I6, A)') ' <DataItem Format="XML" Dimensions="',  Nx+1,  '">'
            DO I=0, Nx
                WRITE(U, *)  dx*I-x0
            ENDDO
            WRITE(U, '(A)') '</DataItem>'

            WRITE(U, '(A, I6, A)') ' <DataItem Format="XML" Dimensions="',  Ny+1,  '">'
            DO I=0, Ny
                WRITE(U, *)  dy*I-y0
            ENDDO
            WRITE(U, '(A)') '</DataItem>'

            CALL PRINT_TAIL(U, Nx, Ny, Nz, sig_name)
        ENDASSOCIATE
        CLOSE(U)
    ENDSUBROUTINE
    SUBROUTINE PRINT_HEADER(U, Nx, Ny, Nz)
        INTEGER, INTENT(IN) :: U
        INTEGER, INTENT(IN) :: Nx, Ny, Nz
        WRITE(U, '(A)') '<?xml version="1.0" ?>'
        WRITE(U, '(A)') '<Xdmf Version="2.0">'
        WRITE(U, '(A)') '<Domain>'
        WRITE(U, '(A)') '<Grid GridType="Uniform" Name="Anomaly">'
        WRITE(U, '(A, 3I6, A)')   '<Topology NumberOfElements="', Ny+1, Nx+1, Nz+1, '" TopologyType="3DRectMesh"/>'
       	WRITE(U, '(A)')	'<Geometry GeometryType="VXVYVZ">'
    ENDSUBROUTINE

    SUBROUTINE PRINT_TAIL(U, Nx, Ny, Nz, fname)
        INTEGER, INTENT(IN) :: U
        INTEGER, INTENT(IN) :: Nx, Ny, Nz
        CHARACTER(len=*), INTENT(IN) :: fname
        WRITE(U, '(A)')   '</Geometry>'
        WRITE(U, '(A)')  '<Attribute AttributeType="Scalar" Center="Cell" Name="Sigma">'
        WRITE(U, '(A, 3I6, A)') '	<DataItem Dimensions="', &
            Nz, Nx, Ny,  '" Format="HDF" NumberType="Float"  Precision="8">'//TRIM(fname)//':/Conductivity</DataItem>'
        WRITE(U, '(A)')    '</Attribute>'
        WRITE(U, '(A)')   '</Grid>'
        WRITE(U, '(A)')   '</Domain>'
        WRITE(U, '(A)')   '</Xdmf>'
    ENDSUBROUTINE


    SUBROUTINE PRINT_STATIONS_POS(fst, fname)
        CHARACTER(len=*), INTENT(IN) :: fst, fname
        REAL(DP), ALLOCATABLE :: coords(:,:)
        INTEGER :: U
        INTEGER :: J
        CALL GET_COORDS_FOR_ALL_STATIONS(fst, coords)
        U=OPEN_FOR_WRITE(fname)
        WRITE(U, '(A)') '<?xml version="1.0" ?>'
        WRITE(U, '(A)') '<Xdmf Version="2.0">'
        WRITE(U, '(A)') '<Domain>'
        WRITE(U, '(A)') '<Grid GridType="Uniform" Name="Sites">'
        WRITE(U, '(A, I6, A)')   '<Topology NumberOfElements="', SIZE(coords,2), '" TopologyType="Polyvertex"/>'
        WRITE(U, '(A)') '<Geometry GeometryType="XYZ">'
        WRITE(U, '(A, 2I6, A)') '<DataItem Format="XML" Dimensions="',3, SIZE(coords,2), '">'
        DO J=1, SIZE(coords,2)
            WRITE(U, *) coords(1, J), coords(2, J), coords(3, J)
        ENDDO
        WRITE(U, '(A)') '</DataItem>'
        WRITE(U, '(A)')   '</Geometry>'
        WRITE(U, '(A)')  '<Attribute AttributeType="Vector" Center="Node" Name="Station oritentation">'
        WRITE(U, '(A, 2I6, A)') '<DataItem Format="XML" Dimensions="',3, SIZE(coords,2), '">'
        DO J=1, SIZE(coords,2)
            WRITE(U, *) 0, 0, -1 
        ENDDO
        WRITE(U, '(A)') '</DataItem>'
        WRITE(U, '(A)')    '</Attribute>'
        WRITE(U, '(A)')   '</Grid>'
        WRITE(U, '(A)')   '</Domain>'
        WRITE(U, '(A)')   '</Xdmf>'
        CLOSE(U)
    ENDSUBROUTINE
ENDPROGRAM
