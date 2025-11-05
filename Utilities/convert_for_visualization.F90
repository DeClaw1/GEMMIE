PROGRAM CONVERT_FOR_VIS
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
    USE PROBLEMS_MODULE
    USE INVERSE_SOLVER_IO_MODULE

    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_model="--model"
    CHARACTER(len=*), PARAMETER :: flag_input="--input"
    CHARACTER(len=*), PARAMETER :: flag_input_num="--input-num"
    CHARACTER(len=*), PARAMETER :: flag_output="--output"
    CHARACTER(len=*), PARAMETER :: flag_st="--stations"
    CHARACTER(len=*), PARAMETER :: flag_rsp="--responses"
    CHARACTER(len=*), PARAMETER :: flag_rho="--as-rho"
    CHARACTER(len=*), PARAMETER :: flag_sig="--as-sigma"
    CHARACTER(len=*), PARAMETER :: flag_geo="--geographic"

    CHARACTER(LEN=*),PARAMETER  :: REAL_FMT='(G15.8)'
    CHARACTER(LEN=*),PARAMETER  :: COORDS_FMT='(3G15.8)'

    TYPE INPUT_PARAMS_TYPE
        CHARACTER(len=:), ALLOCATABLE :: model_file, f_out
        CHARACTER(len=:), ALLOCATABLE :: f_in
        INTEGER :: N=-1
        LOGICAL :: st=.FALSE.
        LOGICAL :: sigma=.TRUE.
        LOGICAL :: cp_results=.FALSE.
        LOGICAL :: geogr=.FALSE.
    ENDTYPE

    TYPE (RUN_INPUT) :: run_data

    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi

    TYPE (INPUT_PARAMS_TYPE) :: inpt_prms
    CHARACTER(len=5) :: num
    INTEGER ::N
    REAL(DP) :: inv_info(2)
    CHARACTER(len=:), ALLOCATABLE :: step_resp
    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INIT_WORK_WITH_HDF5()
    CALL INITILIZE_LOGGER("XDMF files generator ", .FALSE.)

    CALL LOGGER("Compatible with GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL PARSE_ARGS(inpt_prms )

    CALL LOGGER( trim(inpt_prms%model_file)//" is used as input file")

    IF (ALLOCATED(run_data%input_file)) DEALLOCATE(run_data%input_file)
    ALLOCATE(CHARACTER (len=LEN_TRIM(inpt_prms%model_file))::run_data%input_file)
    run_data%input_file=TRIM(inpt_prms%model_file)

    CALL PARSE_JSON(run_data%input_file, mpi, run_data%input_data)
    CALL LOAD_RUN_INPUT(run_data, mpi, success)
    inpt_prms%st=inpt_prms%st .AND. ALLOCATED(run_data%inv_input)
    IF ( .NOT. success .AND. ALLOCATED(run_data%Sources) ) THEN
        CALL LOGGER_ERROR("Something wrong with input data in "//run_data%input_file)
        CALL FINALIZE_GEMMIE()
        STOP 1
    ENDIF
    IF (run_data%solver%SPHERICAL) THEN
        CALL LOGGER_ERROR("Generation of files for visualisation is not supported for spherical coordinates yet")
        CALL FINALIZE_WORK_WITH_HDF5()
        CALL LOGGER("MAALI")
    ENDIF
    IF (.NOT. ALLOCATED(inpt_prms%f_in) .AND. inpt_prms%N>=0) THEN
        IF (ALLOCATED(run_data%inv_input)) THEN
            ALLOCATE(CHARACTER(len=LEN_TRIM(run_data%inv_input%final_model_file)+6) :: inpt_prms%f_in)
            N=LEN_TRIM(run_data%inv_input%final_model_file)
            IF (inpt_prms%N>0) THEN
                WRITE(num, '(I0.5)') inpt_prms%N
                inpt_prms%f_in= run_data%inv_input%final_model_file(1:N-3)//"_"//num//".h5"
                IF (inpt_prms%cp_results) THEN
                    ALLOCATE(CHARACTER(len=LEN_TRIM(run_data%inv_input%final_responses)+6) :: step_resp)
                    N=LEN_TRIM(run_data%inv_input%final_responses)
                    step_resp=run_data%inv_input%final_responses(1:N-3)//"_"//num//".h5"
                    CALL SYSTEM('cp '//step_resp//' '//inpt_prms%f_out//'_resp.h5')
                ENDIF
            ELSE
                inpt_prms%f_in=run_data%inv_input%final_model_file(1:N-3)//"_guess.h5"
            ENDIF
            CALL LOGGER("Convert model from "//inpt_prms%f_in)
        ENDIF
    ELSEIF ( .NOT.  ALLOCATED(run_data%inv_input)) THEN
        ALLOCATE(CHARACTER(len=0) :: inpt_prms%f_in)
    ENDIF
    IF (ALLOCATED(inpt_prms%f_in)) THEN
        CALL GET_AND_STORE_SIGMA(run_data,  inpt_prms%f_in, inpt_prms%f_out, &
            inpt_prms%sigma, inpt_prms%geogr, inv_info)
        IF (inpt_prms%geogr) THEN
            CALL PRINT_CELLS_COORDS_CART_GEOGR(run_data%CART_Anomaly, TRIM(inpt_prms%f_out), inpt_prms%sigma, inv_info)
        ELSE
            CALL PRINT_CELLS_COORDS_CART(run_data%CART_Anomaly, TRIM(inpt_prms%f_out), inpt_prms%sigma, inv_info)
        ENDIF
    ENDIF
    IF (inpt_prms%st) THEN
        CALL PRINT_STATIONS_POS(run_data%inv_input%obs_responses, TRIM(inpt_prms%f_out), &
            inpt_prms%geogr)
    ENDIF
    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")
CONTAINS


    SUBROUTINE PRINT_CELLS_COORDS_CART(CART_Anomaly, fname, as_sigma, mf)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: CART_Anomaly
        CHARACTER(len=*), INTENT(IN) :: fname
        LOGICAL, INTENT(IN) :: as_sigma
        REAL(DP), INTENT(IN) :: mf(2)
        INTEGER :: U, I
        U=OPEN_FOR_WRITE(fname//'.xdmf')
        CALL LOGGER('Output file: '//fname//'.xdmf')
        ASSOCIATE(Nx=>CART_Anomaly%Nx, Ny=>CART_Anomaly%Ny ,Nz=>CART_Anomaly%Nz, &
                z=>CART_Anomaly%z, dx=>CART_Anomaly%dx, dy=>CART_Anomaly%dy, &
                x0=>CART_Anomaly%X_origin, y0=>CART_Anomaly%Y_origin)
            CALL PRINT_HEADER(U, Nx, Ny, Nz, mf)


            WRITE(U, '(A, I6, A)') ' <DataItem Format="XML" Dimensions="',  Nx+1,  '">'
            DO I=0, Nx
                WRITE(U, REAL_FMT)  dx*I-x0
            ENDDO
            WRITE(U, '(A)') '</DataItem>'

            WRITE(U, '(A, I6, A)') ' <DataItem Format="XML" Dimensions="',  Ny+1,  '">'
            DO I=0, Ny
                WRITE(U, REAL_FMT)  dy*I-y0
            ENDDO
            WRITE(U, '(A)') '</DataItem>'

            WRITE(U, '(A, I6, A)') ' <DataItem Format="XML" Dimensions="',  Nz+1,  '">'
            DO I=0, Nz
                WRITE(U, REAL_FMT) z(I)
            ENDDO
            WRITE(U, '(A)') '</DataItem>'
            IF (as_sigma) THEN
                CALL PRINT_TAIL(U, Nx, Ny, Nz, fname//'.h5', HDF5_COND_NAME)
            ELSE
                CALL PRINT_TAIL(U, Nx, Ny, Nz, fname//'.h5', HDF5_RHO_NAME)
            ENDIF
        END ASSOCIATE
        CLOSE(U)
    ENDSUBROUTINE
    
    SUBROUTINE PRINT_CELLS_COORDS_CART_GEOGR(CART_Anomaly, fname, as_sigma, mf)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: CART_Anomaly
        CHARACTER(len=*), INTENT(IN) :: fname
        LOGICAL, INTENT(IN) :: as_sigma
        REAL(DP), INTENT(IN) :: mf(2)
        INTEGER :: U, I
        U=OPEN_FOR_WRITE(fname//'.xdmf')
        CALL LOGGER('Output file: '//fname//'.xdmf')
        ASSOCIATE(Nx=>CART_Anomaly%Nx, Ny=>CART_Anomaly%Ny ,Nz=>CART_Anomaly%Nz, &
                z=>CART_Anomaly%z, dx=>CART_Anomaly%dx, dy=>CART_Anomaly%dy, &
                x0=>CART_Anomaly%X_origin, y0=>CART_Anomaly%Y_origin)
            CALL PRINT_HEADER(U, Ny, Nx, Nz, mf)

            WRITE(U, '(A, I6, A)') ' <DataItem Format="XML" Dimensions="',  Ny+1,  '">'
            DO I=0, Ny
                WRITE(U, REAL_FMT)  (dy*I-y0)/1000
            ENDDO
            WRITE(U, '(A)') '</DataItem>'

            WRITE(U, '(A, I6, A)') ' <DataItem Format="XML" Dimensions="',  Nx+1,  '">'
            DO I=0, Nx
                WRITE(U, REAL_FMT)  (dx*I-x0)/1000
            ENDDO
            WRITE(U, '(A)') '</DataItem>'


            WRITE(U, '(A, I6, A)') ' <DataItem Format="XML" Dimensions="',  Nz+1,  '">'
            DO I=0, Nz
                WRITE(U, REAL_FMT) -z(I)/1000
            ENDDO
            WRITE(U, '(A)') '</DataItem>'
            IF (as_sigma) THEN
                CALL PRINT_TAIL(U, Ny, Nx, Nz, fname//'.h5', HDF5_COND_NAME)
            ELSE
                CALL PRINT_TAIL(U, Ny, Nx, Nz, fname//'.h5', HDF5_RHO_NAME)
            ENDIF
        END ASSOCIATE
        CLOSE(U)
    ENDSUBROUTINE

    SUBROUTINE PRINT_HEADER(U, Nx, Ny, Nz, mf)
        INTEGER, INTENT(IN) :: U
        INTEGER, INTENT(IN) :: Nx, Ny, Nz
        REAL(DP), INTENT(IN) :: mf(2)
        WRITE(U, '(A)') '<?xml version="1.0" ?>'
        WRITE(U, '(A)') '<Xdmf Version="2.0">'
        WRITE(U, '(A)') '<Domain>'

        WRITE(U, '(A)') '<Grid GridType="Uniform" Name="Anomaly">'
        IF (mf(1)>R_ZERO) THEN
            WRITE(U, '(A, F5.3 ,A)') '<Information Name="Misfit" Value="', mf(1)  ,'"/>'
        ENDIF
        IF (mf(2)>R_ZERO) THEN
            WRITE(U, '(A, G15.8 ,A)') '<Information Name="Stabilizer" Value="', mf(2)  ,'"/>'
        ENDIF
        WRITE(U, '(A, 3I6, A)')   '<Topology NumberOfElements="', Nz+1, Ny+1, Nx+1, '" TopologyType="3DRectMesh"/>'
       	WRITE(U, '(A)')	'<Geometry GeometryType="VXVYVZ">'
    ENDSUBROUTINE

    SUBROUTINE PRINT_TAIL(U, Nx, Ny, Nz, fname, ds_name)
        INTEGER, INTENT(IN) :: U
        INTEGER, INTENT(IN) :: Nx, Ny, Nz
        CHARACTER(len=*), INTENT(IN) :: fname, ds_name
        WRITE(U, '(A)')   '</Geometry>'
        WRITE(U, '(A)')  '<Attribute AttributeType="Scalar" Center="Cell" Name="'//TRIM(ds_name)//'">'
        WRITE(U, '(A, 3I6, A)') '	<DataItem Dimensions="', &
            Nz, Ny, Nx,  '" Format="HDF" NumberType="Float"  Precision="8">'&
            //TRIM(fname)//':/'//TRIM(ds_name)//'</DataItem>'
        WRITE(U, '(A)')    '</Attribute>'
        WRITE(U, '(A)')   '</Grid>'
        WRITE(U, '(A)')   '</Domain>'
        WRITE(U, '(A)')   '</Xdmf>'
    ENDSUBROUTINE


    SUBROUTINE PRINT_STATIONS_POS(fst, fname, as_geogr)
        CHARACTER(len=*), INTENT(IN) :: fst, fname
        REAL(DP), ALLOCATABLE :: coords(:,:)
        LOGICAL, INTENT(IN) :: as_geogr
        INTEGER :: U
        INTEGER :: J
        CALL GET_COORDS_FOR_ALL_STATIONS(fst, coords)
        U=OPEN_FOR_WRITE(fname//'_obs.xdmf')
        WRITE(U, '(A)') '<?xml version="1.0" ?>'
        WRITE(U, '(A)') '<Xdmf Version="2.0">'
        WRITE(U, '(A)') '<Domain>'
        WRITE(U, '(A)') '<Grid GridType="Uniform" Name="Sites">'
        WRITE(U, '(A, I6, A)')   '<Topology NumberOfElements="', SIZE(coords,2), '" TopologyType="Polyvertex"/>'
        WRITE(U, '(A)') '<Geometry GeometryType="XYZ">'
        WRITE(U, '(A, 2I6, A)') '<DataItem Format="XML" Dimensions="',3, SIZE(coords,2), '">'
        IF ( .NOT. as_geogr) THEN
            DO J=1, SIZE(coords,2)
                WRITE(U, COORDS_FMT) coords(1, J), coords(2, J), coords(3, J)
            ENDDO
        ELSE
            DO J=1, SIZE(coords,2)
                WRITE(U, COORDS_FMT) coords(2, J), coords(1, J), coords(3, J)
            ENDDO
        ENDIF
        WRITE(U, '(A)') '</DataItem>'
        WRITE(U, '(A)')   '</Geometry>'
        WRITE(U, '(A)')  '<Attribute AttributeType="Vector" Center="Node" Name="Station oritentation">'
        WRITE(U, '(A, 2I6, A)') '<DataItem Format="XML" Dimensions="',3, SIZE(coords,2), '">'
        DO J=1, SIZE(coords,2)
            WRITE(U, COORDS_FMT) 0, 0, -1 
        ENDDO
        WRITE(U, '(A)') '</DataItem>'
        WRITE(U, '(A)')    '</Attribute>'
        WRITE(U, '(A)')   '</Grid>'
        WRITE(U, '(A)')   '</Domain>'
        WRITE(U, '(A)')   '</Xdmf>'
        CLOSE(U)
    ENDSUBROUTINE

    SUBROUTINE GET_AND_STORE_SIGMA(run_data, m_file, f_out, as_sigma, as_geogr, mod_info)
        TYPE (RUN_INPUT), INTENT(IN) :: run_data
        CHARACTER(len=*), INTENT(IN) :: m_file, f_out
        LOGICAL, INTENT(IN) :: as_sigma, as_geogr
        REAL(DP), INTENT(OUT) :: mod_info(2)
        REAL(DP), ALLOCATABLE :: siga(:,:,:)
        TYPE (MODEL_PARAMETRIZATION_TYPE) :: m_data
        INTEGER :: NN(3)
        INTEGER, PARAMETER :: RP_ORD(3)=[3, 1, 2]
        INTEGER, PARAMETER :: RP_ORD_G(3)=[3, 2, 1]
        mod_info=-R_ONE
        IF (  ALLOCATED(run_data%inv_input)) THEN
            CALL LOAD_MODEL_DATA(run_data%inv_input%initial_model_file,&
                m_file,  m_data,  mod_info(1))

            CALL PRINTF_LOG('Misfit: ', mod_info(1))
            CALL SET_NON_LOCAL_TRANSFORMS(run_data, m_data)
            CALL M_TO_SIGMA(m_data)
            NN=SHAPE(m_data%siga)
            IF (.NOT. as_geogr) THEN
                ALLOCATE(siga(NN(2), NN(3), NN(1)))
                siga=RESHAPE(m_data%siga, SHAPE(siga), ORDER=RP_ORD)
            ELSE
                ALLOCATE(siga(NN(3), NN(2), NN(1)))
                siga=RESHAPE(m_data%siga, SHAPE(siga), ORDER=RP_ORD_G)
            !    siga=siga(:, NN(2):1:-1, :)
            ENDIF
        ELSE
            NN=SHAPE(run_data%siga)
            IF (.NOT. as_geogr) THEN
                ALLOCATE(siga(NN(2), NN(3), NN(1)))
                siga=RESHAPE(run_data%siga, SHAPE(siga), ORDER=RP_ORD)
            ELSE
                ALLOCATE(siga(NN(3), NN(2), NN(1)))
                siga=RESHAPE(run_data%siga, SHAPE(siga), ORDER=RP_ORD_G)
             !   siga=siga(:, NN(2):1:-1, :)
            ENDIF
        ENDIF
        IF (as_sigma) THEN
            CALL SAVE_CONDUCTIVITY_DATA(f_out//'.h5', siga)
        ELSE
            siga=R_ONE/siga
            CALL SAVE_RESISTIVITY_DATA(f_out//'.h5', siga)
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE SAVE_RESISTIVITY_DATA(fname, sig)
        CHARACTER(len=*), INTENT(IN) :: fname
        REAL(DP), INTENT(IN) :: sig(:,:,:)
        INTEGER(HID_T) :: file_id
        CALL CREATE_EMPTY_FILE(fname)
        CALL OPEN_FILE_RW(fname, file_id)
        CALL WRITE_ARRAY(sig,mpi,  HDF5_RHO_NAME, file_id)
        CALL ADD_ATTRIBUTE(file_id, HDF5_RHO_NAME, 'Unit', 'Om m')
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE PARSE_ARGS(input )
        TYPE(INPUT_PARAMS_TYPE), INTENT(OUT) :: input
        INTEGER :: I, N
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
            CASE(flag_st)
                input%st=.TRUE.
            CASE(flag_rsp)
                input%cp_results=.TRUE.
            CASE(flag_rho)
                input%sigma=.FALSE.
            CASE(flag_sig)
                input%sigma=.TRUE.
            CASE(flag_geo)
                input%geogr=.TRUE.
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
