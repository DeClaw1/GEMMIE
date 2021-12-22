PROGRAM PROJECT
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
    USE BATHYMETRY_TO_CONDUCTIVITY
    USE PROCESS_JSON
    USE LOAD_INPUT_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE CTL_TYPES_MODULE
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: flag_fields='--fields'
    CHARACTER(len=*), PARAMETER :: flag_simple_earth='--simple-earth'
    CHARACTER(len=*), PARAMETER :: flag_conductivity='--conductivity'
    CHARACTER(len=*), PARAMETER :: flag_input='--input'

    TYPE(MPI_STATE_TYPE):: mpi
    CHARACTER(len=128) :: arg

    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

    IF (COMMAND_ARGUMENT_COUNT()==0) THEN
        PRINT*, "You must set first argument as "
        PRINT*, " --conductivity to project conductivity"
        PRINT*, " --fields to project fields"
        STOP
    ENDIF
    CALL GET_COMMAND_ARGUMENT(1, arg)
    SELECTCASE (TRIM(arg))
        CASE (flag_conductivity)
            CALL TRANSFORM_CONDUCTIVITY()
        CASE (flag_simple_earth)
            CALL CARTESIAN_SIMPLE_EARTH()
        CASE (flag_fields)
            CALL TRANSFORM_FIELDS(mpi)
        CASE (flag_input)
            CALL TRANSFORM_CONDUCTIVITY_LOCAL()
    ENDSELECT
    CALL LOGGER("MAALI")
    CALL FINALIZE_GEMMIE()
CONTAINS

    SUBROUTINE TRANSFORM_CONDUCTIVITY()
        CHARACTER(len = 1024):: fn_sph_cond
        CHARACTER(len=1024) ::fn_cart_cond
        CHARACTER(len=1024) ::tmp
        INTEGER(HID_T) :: file_id
        REAL(DP) ::  dtheta, dphi
        TYPE(PROJ_SUB):: PROJ
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
        REAL(DP), ALLOCATABLE ::sph_siga(:,:,:), cart_siga(:,:,:)
        INTEGER, ALLOCATABLE :: N_sph_siga(:)
        CHARACTER(len=256) :: arg

        INTEGER :: Nd, Id
        LOGICAL :: use_simple, rotate
        TYPE(BATH2COND_DATA) :: tr_data
        REAL(DP), ALLOCATABLE :: depths(:)

        CALL INITILIZE_LOGGER("Conductivity projection ", .FALSE.,fname="")

        CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

        CALL READ_PROJECTION(PROJ)

        READ*, fn_sph_cond
        READ*, dphi, dtheta
        dphi=DEG2RAD(dphi)
        dtheta=DEG2RAD(dtheta)

        READ*, cart_anomaly%Nx, cart_anomaly%Ny
        READ*, cart_anomaly%dx, cart_anomaly%dy
        READ*, cart_anomaly%X_origin, cart_anomaly%Y_origin
        READ*, fn_cart_cond

        PRINT*, cart_anomaly%Nx, cart_anomaly%Ny
        PRINT*, cart_anomaly%dx, cart_anomaly%dy
        PRINT*, cart_anomaly%X_origin, cart_anomaly%Y_origin
        PRINT*, dphi, dtheta
        PRINT*, PROJ%add_data
        CALL INIT_WORK_WITH_HDF5()
        use_simple=.FALSE.
        IF (COMMAND_ARGUMENT_COUNT()>1) THEN
            CALL GET_COMMAND_ARGUMENT(2, arg)
            use_simple=TRIM(arg)=='--simple-earth'
        ENDIF
        IF (use_simple) THEN
            rotate=.FALSE.
            IF (COMMAND_ARGUMENT_COUNT()>2) THEN
                CALL GET_COMMAND_ARGUMENT(3, arg)
                rotate=TRIM(arg)=='--rotate'
            ENDIF
            CALL LOGGER("Create spherical conductivity by bathymetry")
            CALL PREPARE_FOR_TRANSFORMATION(TRIM(fn_sph_cond),&
                tr_data, depths, tmp)
            Nd=SIZE(depths)-1
            ALLOCATE(cart_siga(Nd, cart_anomaly%Nx, cart_anomaly%Ny))

            CALL LOGGER("Preparations complete")
            DO Id=1, Nd
                CALL GET_CONDUCTIVITY (depths(Id-1:Id), tr_data, rotate, sph_siga)
                CALL PROJECT_CONDUCTIVITY(Cart_anomaly, dphi, dtheta, sph_siga,&
                    PROJ, cart_siga(Id:Id,:,:))
                CALL PRINTF_LOG( "Done for depths: ", depths(Id-1:Id))
            ENDDO
        ELSE
            CALL OPEN_FILE_RD(TRIM(fn_sph_cond), file_id)
            CALL GET_DIMENSIONS(file_id, HDF5_COND_NAME, N_sph_siga)
            ALLOCATE(sph_siga(N_sph_siga(1), N_sph_siga(2), N_sph_siga(3)))
            CALL READ_ARRAY(file_id, HDF5_COND_NAME, sph_siga)
            CALL FINALIZE_WORK_WITH_FILE(file_id)
            ALLOCATE(cart_siga(SIZE(sph_siga,1), cart_anomaly%Nx, cart_anomaly%Ny))

            CALL LOGGER("Preparations complete")
            CALL PROJECT_CONDUCTIVITY(Cart_anomaly, dphi, dtheta, sph_siga, PROJ, cart_siga)
        ENDIF

        CALL STORE_CONDUCTIVITY(TRIM(fn_cart_cond), cart_siga)

        CALL FINALIZE_WORK_WITH_HDF5()


    ENDSUBROUTINE

    SUBROUTINE TRANSFORM_CONDUCTIVITY_LOCAL()
        CHARACTER(len=:), ALLOCATABLE ::fn_cart_cond
        TYPE(PROJ_SUB):: PROJ
        REAL(DP), ALLOCATABLE ::sph_siga(:,:,:), cart_siga(:,:,:)
        CHARACTER(len=256) :: arg
        TYPE(FSON_VALUE), POINTER:: sph_input, cart_input
        TYPE (BACKGROUND_TYPE ) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: sph_anomaly
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
        TYPE(PROJ_DATA_TYPE) :: pr_data

        CALL INITILIZE_LOGGER("Conductivity projection ", .FALSE.,fname="")

        CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

        CALL INIT_WORK_WITH_HDF5()
        CALL GET_COMMAND_ARGUMENT(2, arg)
        CALL PARSE_JSON(arg, mpi, sph_input)
        CALL LOAD_SPH_ANOMALY(sph_input, mpi, sph_anomaly, sph_siga )
        CALL GET_COMMAND_ARGUMENT(3, arg)
        CALL PARSE_JSON(arg, mpi, cart_input)

        CALL LOAD_CART_BKG_AND_ANOMALY(cart_input, mpi, bkg,   cart_anomaly)

        CALL FSON_GET(cart_input, "Anomaly.Conductivity", fn_cart_cond)
        CALL LOAD_PROJ_DATA(cart_input, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)

        ALLOCATE(cart_siga(cart_anomaly%Nz, cart_anomaly%Nx, cart_anomaly%Ny))


        CALL LOGGER("Preparations complete")
        cart_siga=-HUGE(R_ONE)
        CALL PROJECT_CONDUCTIVITY(sph_anomaly, cart_anomaly, sph_siga, PROJ, cart_siga)

        CALL STORE_CONDUCTIVITY(TRIM(fn_cart_cond), cart_siga)

        CALL FINALIZE_WORK_WITH_HDF5()


    ENDSUBROUTINE

    SUBROUTINE CARTESIAN_SIMPLE_EARTH()
        CHARACTER(len = 1024):: fn_sph_cond
        CHARACTER(len=1024) ::fn_cart_cond
        CHARACTER(len=1024) ::tmp
        INTEGER(HID_T) :: file_id
        REAL(DP) ::  dtheta, dphi
        TYPE(PROJ_SUB):: PROJ
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
        REAL(DP), ALLOCATABLE ::sph_siga(:,:,:), cart_siga(:,:,:)
        INTEGER, ALLOCATABLE :: N_sph_siga(:)
        CHARACTER(len=256) :: arg
        CHARACTER(len=256) :: fname_json
        INTEGER :: Nd, Id
        LOGICAL :: use_simple, rotate
        TYPE(BATH2COND_DATA) :: tr_data
        REAL(DP), ALLOCATABLE ::  sigb(:)
        TYPE(FSON_VALUE), POINTER:: cart_input
        TYPE (BACKGROUND_TYPE ) :: bkg
        CALL INITILIZE_LOGGER("Conductivity projection ", .FALSE.,fname="")

        CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

        CALL READ_PROJECTION(PROJ)

        READ*, fn_sph_cond
        READ*, dphi, dtheta
        dphi=DEG2RAD(dphi)
        dtheta=DEG2RAD(dtheta)
        READ*, fname_json
        CALL PARSE_JSON(fname_json, mpi, cart_input)
        CALL LOAD_CART_BKG_AND_ANOMALY(cart_input, mpi, bkg,   cart_anomaly)
        READ*, fn_cart_cond

        CALL INIT_WORK_WITH_HDF5()
        rotate=.FALSE.
        IF (COMMAND_ARGUMENT_COUNT()>1) THEN
            CALL GET_COMMAND_ARGUMENT(2, arg)
            rotate=TRIM(arg)=='--rotate'
        ENDIF

        CALL LOGGER("Create spherical conductivity by bathymetry")
        ALLOCATE(sigb(cart_anomaly%Nz))
        CALL GET_SIG_BKG(cart_anomaly, bkg, sigb)
        CALL PREPARE_FOR_TRANSFORMATION(TRIM(fn_sph_cond),&
            tr_data, cart_anomaly%z, tmp)
        ALLOCATE(cart_siga(cart_anomaly%Nz, cart_anomaly%Nx, cart_anomaly%Ny))

        CALL LOGGER("Preparations complete")
        DO Id=1, cart_anomaly%Nz
            tr_data%sigma%sigma_land=sigb(Id)
            tr_data%sigma%sigma_deep_land=sigb(Id)
            CALL GET_CONDUCTIVITY (cart_anomaly%z(Id-1:Id), tr_data, rotate, sph_siga)
            CALL PROJECT_CONDUCTIVITY(cart_anomaly, dphi, dtheta, sph_siga,&
                PROJ, cart_siga(Id:Id,:,:))
            PRINT*, MINVAL(cart_siga(Id:Id,:,:)), MAXVAL(cart_siga(Id:Id,:,:))
            CALL PRINTF_LOG( "Done for depths: ", cart_anomaly%z(Id-1:Id))
        ENDDO

        CALL STORE_CONDUCTIVITY(TRIM(fn_cart_cond), cart_siga)

        CALL FINALIZE_WORK_WITH_HDF5()


    ENDSUBROUTINE

    SUBROUTINE GET_SIG_BKG(cart_anomaly, bkg, sigb)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: cart_anomaly
        TYPE (BACKGROUND_TYPE ), INTENT(IN) :: bkg
        REAL(DP), INTENT(OUT) :: sigb(1:)
        INTEGER :: Iz, Ibkg, Jbkg
        REAL(DP) :: z0

        Ibkg=1
        Jbkg=1
        DO Iz=1, cart_anomaly%Nz
            z0=SUM(cart_anomaly%z(Iz-1:Iz))/R_TWO
            IF (z0<bkg%r(Ibkg)) THEN
                sigb(Iz)=bkg%sigma(Ibkg-1)
            ELSEIF(z0>bkg%r(bkg%Nl-1)) THEN
                sigb(Iz)=bkg%sigma(bkg%Nl-1)
            ELSE
                DO WHILE (z0>bkg%r(Ibkg))
                    Ibkg=Ibkg+1
                ENDDO
                sigb(Iz)=bkg%sigma(Ibkg-1)
            ENDIF
        ENDDO
        
    ENDSUBROUTINE


    SUBROUTINE TRANSFORM_FIELDS(mpi)
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        CHARACTER(len = 1024):: fn_sph
        CHARACTER(len=1024) ::fn_cart
        INTEGER(HID_T) :: file_id_in, file_id_out
        REAL(DP),ALLOCATABLE ::  theta(:), phi(:), Depth(:), TMP(:)
        REAL(DP) :: dtheta, dphi, phi0, theta0
        INTEGER :: Ntheta, Nphi
        TYPE(PROJ_SUB):: PROJ
        TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_domain
        INTEGER, ALLOCATABLE :: Ndim(:)
        INTEGER :: Nr, I, stat
        COMPLEX(DP), ALLOCATABLE :: EH_cart(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: EH_sph(:,:,:,:)
        CHARACTER (len=2) :: EH(4)=["En", "Hn", "Ea", "Ha"] 

        CALL INITILIZE_LOGGER("Fields projection ", .FALSE.,fname="")

        CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

        CALL READ_PROJECTION(PROJ)

        READ*, cart_domain%Nx, cart_domain%Ny
        READ*, cart_domain%dx, cart_domain%dy
        READ*, cart_domain%X_origin, cart_domain%Y_origin

        READ*, dphi, dtheta
        dphi=DEG2RAD(dphi)
        dtheta=DEG2RAD(dtheta)
        READ*, theta0, phi0
        phi0=DEG2RAD(phi0)
        theta0=DEG2RAD(theta0)
        READ*, Ntheta, Nphi
        ALLOCATE(theta(Ntheta), phi(Nphi))
        CALL LOAD_UNIFORM_GRID(theta0, dtheta, theta)
        CALL LOAD_UNIFORM_GRID(phi0, dphi, phi)

        CALL INIT_WORK_WITH_HDF5()
        DO 
            READ(*,FMT=*, IOSTAT=stat) fn_cart, fn_sph
            IF (stat==IOSTAT_END) EXIT
            CALL LOGGER("Input file: "//TRIM(fn_cart)//" output file: "//TRIM(fn_sph))
            CALL OPEN_FILE_RD(TRIM(fn_cart), file_id_in, mpi)
            CALL CREATE_EMPTY_FILE(TRIM(fn_sph))
            CALL OPEN_FILE_RW(TRIM(fn_sph), file_id_out)
            CALL GET_DIMENSIONS(file_id_in, 'X', Ndim)
            Nr=Ndim(1)/cart_domain%Nx/cart_domain%Ny
            IF (ALLOCATED(EH_cart)) DEALLOCATE(EH_cart)
            IF (ALLOCATED(EH_sph)) DEALLOCATE(EH_sph)
            ALLOCATE(EH_cart(3, Nr, cart_domain%Nx, cart_domain%Ny))
            ALLOCATE(EH_sph(Nr,  Ntheta, Nphi,3))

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
            IF (stat==IOSTAT_END) EXIT
        ENDDO
        CALL FINALIZE_WORK_WITH_HDF5()


    ENDSUBROUTINE

    SUBROUTINE LOAD_UNIFORM_GRID(theta0, dtheta, theta)
        REAL(DP), INTENT(IN) :: theta0, dtheta
        REAL(DP), INTENT(OUT) :: theta(:)
        INTEGER :: I
        DO I=1, SIZE(theta)
            theta(I)=theta0+dtheta*R_HALF+dtheta*(I-1)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE READ_PROJECTION(PROJ)
        TYPE(PROJ_SUB), INTENT(OUT) :: PROJ
        CHARACTER(len=5) :: pr_type
        REAL(DP) :: R, theta1, theta2, theta0, phi0, k0
        READ*, pr_type
        IF (TRIM(pr_type)=="lcc" ) THEN 
            CALL READ_LCC_PARAMS(R, theta1, theta2, theta0, phi0)
            CALL PREPARE_SUB_PROJ_LCC(R, theta1, theta2, theta0, phi0, PROJ)
        ELSEIF (TRIM(pr_type)=="tm") THEN
            CALL READ_TM_PARAMS(R, theta0, phi0, k0)
            CALL PREPARE_SUB_PROJ_TM(R, theta0, phi0, k0, PROJ)
        ELSE
            CALL LOGGER(" Only Lambert Conform Conic and Transverse Mercator projections are supported right now")
            CALL FINALIZE_GEMMIE()
            STOP
        ENDIF
    ENDSUBROUTINE



    SUBROUTINE READ_LCC_PARAMS(R, theta1, theta2, theta0, phi0)
        REAL(DP), INTENT(OUT) :: R, theta1, theta2, theta0, phi0
        READ*, R
        READ*, theta1, theta2
        READ*, theta0, phi0
        theta0=DEG2RAD(theta0)
        theta1=DEG2RAD(theta1)
        theta2=DEG2RAD(theta2)
        phi0=DEG2RAD(phi0)
    ENDSUBROUTINE

    SUBROUTINE READ_TM_PARAMS(R, theta0, phi0, k0)
        REAL(DP), INTENT(OUT) :: R, theta0, phi0, k0
        READ*, R
        READ*, theta0, phi0
        READ*, k0
        theta0=DEG2RAD(theta0)
        phi0=DEG2RAD(phi0)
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
ENDPROGRAM
