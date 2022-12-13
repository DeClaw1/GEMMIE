PROGRAM PROJECT_DATA
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE PROJECTIONS_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    USE CARTESIAN_DATA_TYPES
    USE HDF5_IO
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE CTL_TYPES_MODULE
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_fields='--project-fields'
    CHARACTER(len=*), PARAMETER :: flag_fields_site='--project-fields-site'
    CHARACTER(len=*), PARAMETER :: flag_topo='--project-topography'
    CHARACTER(len=*), PARAMETER :: flag_rz='--reverse-Z'
    CHARACTER(len=*), PARAMETER :: flag_conductivity='--project-conductivity'
    CHARACTER(len=*), PARAMETER :: topo_name='topography'

    INTEGER, PARAMETER :: PR_COND=1
    INTEGER, PARAMETER :: PR_TOPO=2
    INTEGER, PARAMETER :: PR_FIELDS=3
    INTEGER, PARAMETER :: PR_FIELDS_SITE_WISE=4

    TYPE INPUT_DATA
        CHARACTER(len=:), ALLOCATABLE :: geom_in, geom_out
        CHARACTER(len=:), ALLOCATABLE :: f_in, f_out
        INTEGER :: DATA_TYPE=PR_COND
        LOGICAL :: REVERSE_Z=.FALSE.
    ENDTYPE

    TYPE(MPI_STATE_TYPE):: mpi
    TYPE(INPUT_DATA) :: input
    TYPE(FSON_VALUE), POINTER:: model_json

    mpi%me=0
    mpi%comm_size=1

    CALL INITTIMER

    CALL INITILIZE_LOGGER("Utility to project from/to spherical to Cartesian geometry  ", .FALSE., mpi%me)
    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    CALL INIT_WORK_WITH_HDF5()
    CALL PARSE_ARGS(input )

    CALL INITTIMER

    CALL PARSE_JSON(input%geom_in, mpi, model_json)
    IF (IS_SPHERICAL(model_json)) THEN
        CALL LOGGER("Projection from SPHERICAL to Cartesian geometry")
        SELECTCASE (input%DATA_TYPE)
            CASE(PR_FIELDS)
!                CALL PROJECT_FIELDS_SPH_TO_CART(input, model_json)
            CASE(PR_COND)
                CALL PROJECT_COND_SPH_TO_CART(input, model_json)
            CASE(PR_TOPO)
                CALL PROJECT_TOPO_SPH_TO_CART(input, model_json)
        ENDSELECT
    ELSE
        CALL LOGGER("Projection from CARTESIAN to spherical geometry")
        SELECTCASE (input%DATA_TYPE)
            CASE(PR_FIELDS)
                CALL PROJECT_FIELDS_CART_TO_SPH(input, model_json)
            CASE(PR_FIELDS_SITE_WISE)
                CALL PROJECT_FIELDS_CART_TO_SPH_SITE_WISE(input, model_json)
            CASE(PR_COND)
                CALL PROJECT_COND_CART_TO_SPH(input, model_json)
            CASE(PR_TOPO)
                CALL PROJECT_TOPO_CART_TO_SPH(input, model_json)
        ENDSELECT
    ENDIF

    CALL FINALIZE_WORK_WITH_HDF5()
    CALL LOGGER("MAALI")
    CALL FINALIZE_GEMMIE()
CONTAINS

    SUBROUTINE PROJECT_COND_SPH_TO_CART(input, sph_input)
        TYPE(INPUT_DATA), INTENT(IN) :: input
        TYPE(FSON_VALUE), POINTER, INTENT(IN):: sph_input
        TYPE(PROJ_SUB):: PROJ
        REAL(DP), ALLOCATABLE ::sph_siga(:,:,:), cart_siga(:,:,:)
        TYPE(FSON_VALUE), POINTER:: cart_input
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_anomaly
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
        TYPE(PROJ_DATA_TYPE) :: pr_data
        CALL PARSE_JSON(input%geom_out, mpi, cart_input)
        IF (IS_SPHERICAL(cart_input)) THEN
            CALL PROJECT_COND_GEODETIC_TO_GEOCENTRIC(input, sph_input, cart_input)
            RETURN
        ENDIF
        CALL EXTRACT_ANOMALY(sph_input, mpi, sph_anomaly, sph_siga )

        CALL EXTRACT_ANOMALY(cart_input, mpi,  cart_anomaly)

        CALL LOAD_PROJ_DATA(cart_input, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        ALLOCATE(cart_siga(cart_anomaly%Nz, cart_anomaly%Nx, cart_anomaly%Ny))

        CALL LOGGER("Preparations complete")

        cart_siga=-HUGE(R_ONE)
        CALL PROJECT_CONDUCTIVITY_SPH_TO_CART(sph_anomaly, cart_anomaly, sph_siga, PROJ, cart_siga)

        CALL STORE_CONDUCTIVITY(TRIM(input%f_out), cart_siga)
    ENDSUBROUTINE

    SUBROUTINE PROJECT_COND_GEODETIC_TO_GEOCENTRIC(input, model_in, model_out)
        TYPE(INPUT_DATA), INTENT(IN) :: input
        TYPE(FSON_VALUE), POINTER, INTENT(IN):: model_in, model_out
        TYPE(PROJ_SUB):: PROJ
        REAL(DP), ALLOCATABLE :: siga_in(:,:,:), siga_out(:,:,:)
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: domain_in, domain_out
        TYPE(PROJ_DATA_TYPE) :: pr_data
        REAL(DP) :: x1, x2, y1, y2

        CALL EXTRACT_ANOMALY(model_in, mpi, domain_in, siga_in )
        CALL EXTRACT_ANOMALY(model_out, mpi,  domain_out)
        CALL PRINTF_LOG('Sanity check of input by SUM: ', SUM(siga_in))
        CALL LOAD_PROJ_DATA(model_out, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        ALLOCATE(siga_out(domain_out%Nr, domain_out%Ntheta, domain_out%Nphi))

        CALL LOGGER("Preparations complete")
        siga_out=-HUGE(R_ONE)
        CALL PROJECT_CONDUCTIVITY_GEODETIC_TO_GEOCENTRIC(domain_in, domain_out, siga_in, PROJ, siga_out)

        CALL PRINTF_LOG('Sanity check of output by SUM: ', SUM(siga_out))
        CALL STORE_CONDUCTIVITY(TRIM(input%f_out), siga_out)
    ENDSUBROUTINE

    SUBROUTINE PROJECT_COND_CART_TO_SPH(input, cart_input)
        TYPE(INPUT_DATA), INTENT(IN) :: input
        TYPE(FSON_VALUE), POINTER, INTENT(IN):: cart_input
        TYPE(PROJ_SUB):: PROJ
        REAL(DP), ALLOCATABLE ::sph_siga(:,:,:), cart_siga(:,:,:)
        TYPE(FSON_VALUE), POINTER:: sph_input
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_anomaly
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
        TYPE(PROJ_DATA_TYPE) :: pr_data

        CALL EXTRACT_ANOMALY(cart_input, mpi, cart_anomaly, cart_siga )
       
        CALL PARSE_JSON(input%geom_out, mpi, sph_input)

        CALL EXTRACT_ANOMALY(sph_input, mpi, sph_anomaly)

        CALL LOAD_PROJ_DATA(cart_input, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        ALLOCATE(sph_siga(sph_anomaly%Nr, sph_anomaly%Ntheta, sph_anomaly%Nphi))


        CALL LOGGER("Preparations complete")
        sph_siga=-HUGE(R_ONE)
        CALL PROJECT_CONDUCTIVITY_CART_TO_SPH(cart_anomaly, sph_anomaly, cart_siga, PROJ, sph_siga)

        CALL STORE_CONDUCTIVITY(TRIM(input%f_out), sph_siga)
    ENDSUBROUTINE

    SUBROUTINE PROJECT_TOPO_CART_TO_SPH(input, cart_input)
        TYPE(INPUT_DATA), INTENT(IN) :: input
        TYPE(FSON_VALUE), POINTER, INTENT(IN):: cart_input
        TYPE(PROJ_SUB):: PROJ
        REAL(DP), ALLOCATABLE ::sph_topo(:,:), cart_topo(:,:)
        TYPE(FSON_VALUE), POINTER:: sph_input
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_domain
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_domain
        TYPE(PROJ_DATA_TYPE) :: pr_data
        INTEGER(HID_T) :: file_id_in, file_id_out

        CALL EXTRACT_ANOMALY(cart_input, mpi, cart_domain )
       
        CALL PARSE_JSON(input%geom_out, mpi, sph_input)

        CALL EXTRACT_ANOMALY(sph_input, mpi, sph_domain)

        CALL LOAD_PROJ_DATA(cart_input, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        ALLOCATE(cart_topo(cart_domain%Nx, cart_domain%Ny))
        CALL LOGGER("Input file: "//TRIM(input%f_in)//" output file: "//TRIM(input%f_out))
        CALL OPEN_FILE_RD(input%f_in, file_id_in, mpi)
        CALL READ_ARRAY(file_id_in,topo_name, cart_topo)
        CALL FINALIZE_WORK_WITH_FILE(file_id_in)
        ALLOCATE(sph_topo(sph_domain%Ntheta, sph_domain%Nphi))


        CALL LOGGER("Preparations complete")
        sph_topo=-HUGE(R_ONE)
        CALL PROJECT_TOPOGRAPHY_CART_TO_SPH(cart_domain, sph_domain, cart_topo, PROJ, sph_topo)
        
        IF (input%REVERSE_Z) THEN
            sph_topo=-sph_topo
        ENDIF
        CALL STORE_TOPOGRAPHY_SPH(TRIM(input%f_out), sph_domain, sph_topo)
    ENDSUBROUTINE

    SUBROUTINE PROJECT_TOPO_SPH_TO_CART(input, sph_input)
        TYPE(INPUT_DATA), INTENT(IN) :: input
        TYPE(FSON_VALUE), POINTER, INTENT(IN):: sph_input
        TYPE(PROJ_SUB):: PROJ
        REAL(DP), ALLOCATABLE ::sph_topo(:,:), cart_topo(:,:)
        TYPE(FSON_VALUE), POINTER:: cart_input
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_domain
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_domain
        TYPE(PROJ_DATA_TYPE) :: pr_data
        INTEGER(HID_T) :: file_id_in, file_id_out

        CALL EXTRACT_ANOMALY(sph_input, mpi, sph_domain )
       
        CALL PARSE_JSON(input%geom_out, mpi, cart_input)

        CALL EXTRACT_ANOMALY(cart_input, mpi, cart_domain)

        CALL LOAD_PROJ_DATA(cart_input, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        ALLOCATE(sph_topo(sph_domain%Ntheta, sph_domain%Nphi))
        CALL LOGGER("Input file: "//TRIM(input%f_in)//" output file: "//TRIM(input%f_out))
        CALL OPEN_FILE_RD(input%f_in, file_id_in, mpi)
        CALL READ_ARRAY(file_id_in, topo_name, sph_topo)
        CALL FINALIZE_WORK_WITH_FILE(file_id_in)

        ALLOCATE(cart_topo(cart_domain%Nx, cart_domain%Ny))

        CALL LOGGER("Preparations complete")
        cart_topo=-HUGE(R_ONE)
        CALL PROJECT_TOPOGRAPHY_SPH_TO_CART(sph_domain, cart_domain, sph_topo, PROJ, cart_topo)
        
        IF (input%REVERSE_Z) THEN
            cart_topo=-cart_topo
        ENDIF
        CALL STORE_TOPOGRAPHY_CART(TRIM(input%f_out), cart_domain, cart_topo)
    ENDSUBROUTINE

    SUBROUTINE PROJECT_FIELDS_SPH_TO_CART(input, sph_input)
        TYPE(INPUT_DATA), INTENT(IN) :: input
        TYPE(FSON_VALUE), POINTER, INTENT(IN):: sph_input
        TYPE(PROJ_SUB):: PROJ
        REAL(DP), ALLOCATABLE ::sph_siga(:,:,:), cart_siga(:,:,:)
        TYPE(FSON_VALUE), POINTER:: cart_input
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_anomaly
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
        TYPE(PROJ_DATA_TYPE) :: pr_data

        CALL EXTRACT_ANOMALY(sph_input, mpi, sph_anomaly, sph_siga )
        CALL PARSE_JSON(input%geom_out, mpi, cart_input)

        CALL EXTRACT_ANOMALY(cart_input, mpi,  cart_anomaly)

        CALL LOAD_PROJ_DATA(cart_input, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        ALLOCATE(cart_siga(cart_anomaly%Nz, cart_anomaly%Nx, cart_anomaly%Ny))

        CALL LOGGER("Preparations complete")
        cart_siga=-HUGE(R_ONE)
        CALL PROJECT_CONDUCTIVITY_SPH_TO_CART(sph_anomaly, cart_anomaly, sph_siga, PROJ, cart_siga)

        CALL STORE_CONDUCTIVITY(TRIM(input%f_out), cart_siga)
    ENDSUBROUTINE

    SUBROUTINE PROJECT_FIELDS_CART_TO_SPH(input, cart_input)
        TYPE(INPUT_DATA), INTENT(IN) :: input
        TYPE(FSON_VALUE), POINTER, INTENT(IN):: cart_input
        TYPE(PROJ_SUB):: PROJ
        REAL(DP), ALLOCATABLE ::sph_siga(:,:,:), cart_siga(:,:,:)
        TYPE(FSON_VALUE), POINTER:: sph_input
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_domain
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_domain
        TYPE(PROJ_DATA_TYPE) :: pr_data
        INTEGER(HID_T) :: file_id_in, file_id_out
        INTEGER, ALLOCATABLE :: Ndim(:)
        REAL(DP),ALLOCATABLE ::  theta(:), phi(:)
        INTEGER :: Nr, I
        COMPLEX(DP), ALLOCATABLE :: EH_cart(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: EH_sph(:,:,:,:)
        CHARACTER (len=2) :: EH(4)=["En", "Hn", "Ea", "Ha"] 

        CALL EXTRACT_ANOMALY(cart_input, mpi, cart_domain, cart_siga )
        CALL PARSE_JSON(input%geom_out, mpi, sph_input)

        CALL EXTRACT_ANOMALY(sph_input, mpi, sph_domain)

        CALL LOAD_PROJ_DATA(cart_input, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        CALL LOGGER("Input file: "//TRIM(input%f_in)//" output file: "//TRIM(input%f_out))
        CALL OPEN_FILE_RD(input%f_in, file_id_in, mpi)
        CALL CREATE_EMPTY_FILE(input%f_out)
        CALL OPEN_FILE_RW(input%f_out, file_id_out)
        CALL GET_DIMENSIONS(file_id_in, 'X', Ndim)
        Nr=Ndim(1)/cart_domain%Nx/cart_domain%Ny
        IF (ALLOCATED(EH_cart)) DEALLOCATE(EH_cart)
        IF (ALLOCATED(EH_sph)) DEALLOCATE(EH_sph)
        ALLOCATE(EH_cart(3, Nr, cart_domain%Nx, cart_domain%Ny))
        ALLOCATE(EH_sph(sph_domain%Nr,  sph_domain%Ntheta, sph_domain%Nphi,3))
        ALLOCATE(theta(sph_domain%Ntheta),phi(sph_domain%Nphi))
        theta=sph_domain%thetas(0: sph_domain%Ntheta-1)
        theta=(theta+sph_domain%thetas(1: sph_domain%Ntheta))/R_TWO

        phi=sph_domain%phis(0: sph_domain%Nphi-1)
        phi=(phi+sph_domain%phis(1: sph_domain%Nphi))/R_TWO

        DO I=1,4

            CALL READ_FIELD_FROM_FILE(file_id_in, EH(I), mpi, EH_cart(1,:,:,:),&
                EH_cart(2,:,:,:), EH_cart(3,:,:,:), "Cartesian")
            CALL  PROJECT_EM_FIELD_CART_TO_SPH(theta, phi, Cart_domain, PROJ, EH_cart, EH_sph)

            CALL STORE_FIELD_CMP(file_id_out, TRIM(EH(I)//"_theta") , EH_sph(:,:,:,1), mpi)
            CALL STORE_FIELD_CMP(file_id_out, TRIM(EH(I)//"_phi")   , EH_sph(:,:,:,2), mpi)
            CALL STORE_FIELD_CMP(file_id_out, TRIM(EH(I)//"_r") , EH_sph(:,:,:,3), mpi)
        ENDDO

        CALL FINALIZE_WORK_WITH_FILE(file_id_in)
        CALL FINALIZE_WORK_WITH_FILE(file_id_out)

    ENDSUBROUTINE

    SUBROUTINE PROJECT_FIELDS_CART_TO_SPH_SITE_WISE(input, proj_info)
        TYPE(INPUT_DATA), INTENT(IN) :: input
        TYPE(FSON_VALUE), POINTER, INTENT(IN):: proj_info
        TYPE(PROJ_SUB):: PROJ
        TYPE(PROJ_DATA_TYPE) :: pr_data
        INTEGER(HID_T) :: file_id_in, file_id_out
        INTEGER, ALLOCATABLE :: Ndim(:)
        REAL(DP),ALLOCATABLE ::  theta(:), phi(:)
        REAL(DP),ALLOCATABLE ::  x(:), y(:), z(:)
        INTEGER :: Nr, I, J
        COMPLEX(DP), ALLOCATABLE :: EH_cart(:,:)
        COMPLEX(DP), ALLOCATABLE :: EH_sph(:,:)
        CHARACTER (len=2) :: EH(6)=["En", "Hn", "Ea", "Ha", "Et", "Ht"] 
        CHARACTER (len=2) :: coords_nm(3)=["_x", "_y", "_z"] 
        CHARACTER (len=6) :: coords_out(3)=["_theta", "_phi  ", "_r    "] 
        CHARACTER(len=10) :: cmp_nm(3)

        CALL LOAD_PROJ_DATA(proj_info, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        CALL LOGGER("Input file: "//TRIM(input%f_in)//" output file: "//TRIM(input%f_out))
        CALL OPEN_FILE_RD(input%f_in, file_id_in, mpi)
        CALL CREATE_EMPTY_FILE(input%f_out)
        CALL OPEN_FILE_RW(input%f_out, file_id_out)

        CALL GET_DIMENSIONS(file_id_in, 'X', Ndim)
        IF (ALLOCATED(EH_cart)) DEALLOCATE(EH_cart)
        IF (ALLOCATED(EH_sph)) DEALLOCATE(EH_sph)
        ALLOCATE(EH_cart(3, Ndim(1)))
        ALLOCATE(EH_sph(3, Ndim(1)))
        ALLOCATE(x(Ndim(1)), y(Ndim(1)), z(Ndim(1)), theta(Ndim(1)), phi(Ndim(1)))


        CALL READ_ARRAY(file_id_in, "X", X ) 
        CALL READ_ARRAY(file_id_in, "Y", Y ) 
        CALL READ_ARRAY(file_id_in, "Z", Z ) 
        FIELD_KINDS: DO I=1,SIZE(EH)
            DO J=1, 3
                cmp_nm(J)=EH(I)//coords_nm(J)
                IF ( .NOT. OBJECT_EXISTS(file_id_in, Re_prefix//TRIM(cmp_nm(J)))) CYCLE FIELD_KINDS
            ENDDO
            DO J=1, 3
                CALL READ_ARRAY(file_id_in, TRIM(cmp_nm(J)),EH_cart(J,:) ) 
            ENDDO

            DO J=1, Ndim(1)
                CALL PROJECT_VECTOR_FIELD_FROM_CART_TO_SPH_SITE_WISE &
                    (x(J), y(J), PROJ, EH_cart(:, J) , theta(J), phi(J), EH_sph(:, J))
                theta(J)=RAD2DEG(theta(J))
                phi(J)=RAD2DEG(phi(J))
            ENDDO
            DO J=1,3
                CALL STORE_FIELD_CMP(file_id_out, TRIM(EH(I)//coords_out(J)), EH_sph(J, :), mpi)
            ENDDO
        ENDDO FIELD_KINDS

        CALL WRITE_ARRAY( theta, "Theta" ,  file_id_out)
        CALL WRITE_ARRAY( phi, "Phi" ,  file_id_out)
        CALL WRITE_ARRAY( z, "Depth" ,  file_id_out)

        CALL ADD_POSITIONS_ATTRIBUTES(file_id_out, .TRUE.)
        CALL COPY_MAIN_ATTRIBUTES(file_id_in, file_id_out)


        CALL FINALIZE_WORK_WITH_FILE(file_id_in)
        CALL FINALIZE_WORK_WITH_FILE(file_id_out)

    ENDSUBROUTINE

    SUBROUTINE STORE_CONDUCTIVITY(fname, siga)
        CHARACTER (LEN = *), INTENT(IN) :: fname
        REAL(DP),  INTENT(IN) :: siga(:,:,:)
        INTEGER(HID_T) :: file_id
        CALL CREATE_EMPTY_FILE(TRIM(fname))
        CALL OPEN_FILE_RW(TRIM(fname), file_id)
        CALL WRITE_ARRAY(siga, HDF5_COND_NAME,  file_id) 
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE STORE_TOPOGRAPHY_SPH(fname, sph_domain, topo)
        CHARACTER (LEN = *), INTENT(IN) :: fname
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: sph_domain
        REAL(DP),  INTENT(IN) :: topo(:,:)
        INTEGER(HID_T) :: file_id
        REAL(DP) :: thetas(SIZE(topo,1))
        REAL(DP) :: phis(SIZE(topo,2))
        CALL CREATE_EMPTY_FILE(TRIM(fname))
        CALL OPEN_FILE_RW(TRIM(fname), file_id)
        CALL WRITE_ARRAY(topo, topo_name,  file_id) 

        thetas=(Sph_domain%thetas(0:SIZE(thetas)-1)+Sph_domain%thetas(1:SIZE(thetas)))/R_TWO
        phis=(Sph_domain%phis(0:SIZE(phis)-1)+Sph_domain%phis(1:SIZE(phis)))/R_TWO
        thetas=RAD2DEG(thetas)
        phis=RAD2DEG(phis)
        CALL WRITE_ARRAY(thetas, 'Theta',  file_id) 
        CALL WRITE_ARRAY(phis, 'Phi',  file_id) 
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE STORE_TOPOGRAPHY_CART(fname, cart_domain, topo)
        CHARACTER (LEN = *), INTENT(IN) :: fname
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: cart_domain
        REAL(DP),  INTENT(IN) :: topo(:,:)
        INTEGER(HID_T) :: file_id
        REAL(DP) :: X(SIZE(topo,1))
        REAL(DP) :: Y(SIZE(topo,2))
        INTEGER :: I

        CALL CREATE_EMPTY_FILE(TRIM(fname))
        CALL OPEN_FILE_RW(TRIM(fname), file_id)
        CALL WRITE_ARRAY(topo, topo_name,  file_id) 

        DO I=1, SIZE(X)
            X(I)=cart_domain%X_origin+(I-1)*cart_domain%dx+cart_domain%dx/R_TWO
        ENDDO

        DO I=1, SIZE(Y)
            Y(I)=cart_domain%Y_origin+(I-1)*cart_domain%dy+cart_domain%dy/R_TWO
        ENDDO
        
        CALL WRITE_ARRAY(X, 'X',  file_id) 
        CALL WRITE_ARRAY(Y, 'Y',  file_id) 
        CALL FINALIZE_WORK_WITH_FILE(file_id)
    ENDSUBROUTINE

    SUBROUTINE PARSE_ARGS(input )
        TYPE(INPUT_DATA), INTENT(OUT) :: input
        REAL(DP), ALLOCATABLE :: coords(:,:)
        INTEGER :: I, J, N, Ns
        CHARACTER(len=1024) :: arg
        N=COMMAND_ARGUMENT_COUNT()
        IF (N <4  .OR. N >6) THEN
            PRINT*, "Please provide following inputs: "
            PRINT*, flag_fields//" or "//flag_fields_site//" or "&
                &//flag_conductivity//" or " //flag_topo//" to define what to project"
            PRINT*, "input and output geometry files - same format as GEMMIE models"
            PRINT*, "input file name and output file name in case of "//flag_fields
            STOP
        ENDIF

        CALL GET_COMMAND_ARGUMENT(1, arg)
        SELECTCASE (TRIM(arg))
            CASE(flag_fields)
                input%DATA_TYPE=PR_FIELDS
            CASE(flag_conductivity)
                input%DATA_TYPE=PR_COND
            CASE(flag_topo)
                input%DATA_TYPE=PR_TOPO
            CASE(flag_fields_site)
                input%DATA_TYPE=PR_FIELDS_SITE_WISE
            CASE DEFAULT
                PRINT*, "First agrument MUST be  one of:"
                PRINT*, flag_fields
                PRINT*, flag_fields_site
                PRINT*, flag_conductivity
                PRINT*, flag_topo
                STOP
        ENDSELECT

        CALL GET_COMMAND_ARGUMENT(2, arg)
        ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%geom_in)
        input%geom_in=TRIM(arg)

        IF (input%DATA_TYPE==PR_FIELDS_SITE_WISE) THEN
            CALL GET_COMMAND_ARGUMENT(3, arg)
            ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_in)
            input%f_in=TRIM(arg)

            CALL GET_COMMAND_ARGUMENT(4, arg)
            ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_out)
            input%f_out=TRIM(arg)
            RETURN
        ENDIF

        CALL GET_COMMAND_ARGUMENT(3, arg)
        ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%geom_out)
        input%geom_out=TRIM(arg)

        IF (input%DATA_TYPE/=PR_COND) THEN
            CALL GET_COMMAND_ARGUMENT(4, arg)
            ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_in)
            input%f_in=TRIM(arg)

            CALL GET_COMMAND_ARGUMENT(5, arg)
            ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_out)
            input%f_out=TRIM(arg)
            IF (input%DATA_TYPE==PR_TOPO .AND. N==6) THEN
                CALL GET_COMMAND_ARGUMENT(6, arg)
                IF (TRIM(arg)==flag_rz) THEN
                    input%REVERSE_Z=.TRUE.
                ENDIF
            ENDIF
        ELSE
            CALL GET_COMMAND_ARGUMENT(4, arg)
            ALLOCATE(CHARACTER(len=LEN_TRIM(arg)):: input%f_out)
            input%f_out=TRIM(arg)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE ADD_POSITIONS_ATTRIBUTES(file_id, SPH)
        INTEGER(HID_T), INTENT(IN) :: file_id
        LOGICAL, INTENT(IN) :: SPH
        IF (SPH) THEN
            CALL ADD_ATTRIBUTE(file_id, "Theta", "units", "degrees")
            CALL ADD_ATTRIBUTE(file_id, "Phi", "units", "degrees")
            CALL ADD_ATTRIBUTE(file_id, "Depth", "units", "m")
            CALL ADD_ATTRIBUTE(file_id, "Phi", "direction", "west-east")
            CALL ADD_ATTRIBUTE(file_id, "Theta", "direction", "north-south")
            CALL ADD_ATTRIBUTE(file_id, "Depth", "direction", "down")
        ELSE
            CALL ADD_ATTRIBUTE(file_id, "X", "units", "m")
            CALL ADD_ATTRIBUTE(file_id, "Y", "units", "m")
            CALL ADD_ATTRIBUTE(file_id, "Z", "units", "m")
            CALL ADD_ATTRIBUTE(file_id, "Z", "direction", "down")
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE COPY_MAIN_ATTRIBUTES(file_in, file_out)
        INTEGER(HID_T) :: file_in, file_out
        REAL(DP) :: freq
        CHARACTER (len=1024) :: src_tp
        freq=-R_ONE
        CALL READ_ATTRIBUTE_IF_DEFINED(file_in, "Frequency", freq)
        IF (freq>0)  CALL ADD_ATTRIBUTE(file_out, "Frequency", freq)
        src_tp=''
        CALL READ_ATTRIBUTE_IF_DEFINED(file_in, "Source type", src_tp)
        IF (src_tp/='')  CALL ADD_ATTRIBUTE(file_out, "Source type", TRIM(src_tp))

    ENDSUBROUTINE
ENDPROGRAM
