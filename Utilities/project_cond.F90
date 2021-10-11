PROGRAM PROJECT_COND
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE HDF5_IO_UTILITIES_MODULE
    USE Distributed_IO_Module
    USE IO_UTILITIES
    USE MODEL_DATA_MODULE
    USE RESPONSES_MODULE
    USE RESPONSES_IO
    USE CTL_TYPES_MODULE
    USE PROJECTIONS_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    USE HDF5_IO
    USE CARTESIAN_DATA_TYPES
    IMPLICIT NONE

    CHARACTER(len=*), PARAMETER :: COND_NAME="Conductivity"


    CHARACTER(len = 1024):: fn_sph_cond
    CHARACTER(len=1024) ::fn_cart_cond
    LOGICAL :: use_log
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER(HID_T) :: file_id
    REAL(DP) ::  dtheta, dphi
    REAL(DP) :: R, theta1, theta2, theta0, phi0
    TYPE(PROJ_SUB):: PROJ
    TYPE(CART_DOMAIN_SHAPE_TYPE) :: cart_anomaly
    CHARACTER(len=128) :: pr_type
    REAL(DP), ALLOCATABLE ::sph_siga(:,:,:), cart_siga(:,:,:)
    INTEGER, ALLOCATABLE :: N_sph_siga(:)
    REAL(DP) :: x, y, phi, theta
    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)
    IF (.NOT. mpi%master) CALL FINALIZE_GEMMIE()
    CALL INITILIZE_LOGGER("Conductivity projection ", .FALSE.,fname="")

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    READ*, fn_sph_cond
    READ*, dphi, dtheta
    READ*, pr_type
    IF (TRIM(pr_type)/="lcc") THEN
        CALL LOGGER(" Projections other than Lambert Conform Conic are unsupported right now")
        CALL FINALIZE_GEMMIE()
        STOP
    ENDIF
    READ*, R
    READ*, theta1, theta2, theta0
    READ*, phi0

    READ*, cart_anomaly%Nx, cart_anomaly%Ny
    READ*, cart_anomaly%dx, cart_anomaly%dy
    READ*, cart_anomaly%X_origin, cart_anomaly%Y_origin
    READ*, fn_cart_cond

    dphi=DEG2RAD(dphi)
    phi0=DEG2RAD(phi0)
    dtheta=DEG2RAD(dtheta)
    theta1=DEG2RAD(theta1)
    theta2=DEG2RAD(theta2)
    theta0=DEG2RAD(theta0)

    CALL PREPARE_ADD_DATA_FOR_LCC(R, theta1, theta2, theta0, phi0, PROJ%add_data)
    PROJ%CART_TO_SPH=>CONFORMAL_CON_LAMBERT_PROJ_CART_TO_SPH
    PROJ%SPH_TO_CART=>CONFORMAL_CON_LAMBERT_PROJ_SPH_TO_CART

    CALL INIT_WORK_WITH_HDF5()

    CALL OPEN_FILE_RD(TRIM(fn_sph_cond), file_id)
    CALL GET_DIMENSIONS(file_id, COND_NAME, N_sph_siga)
    ALLOCATE(sph_siga(N_sph_siga(1), N_sph_siga(2), N_sph_siga(3)))
    CALL READ_ARRAY(file_id, COND_NAME, sph_siga)
    CALL FINALIZE_WORK_WITH_FILE(file_id)
    ALLOCATE(cart_siga(SIZE(sph_siga,1), cart_anomaly%Nx, cart_anomaly%Ny))


    CALL LOGGER("Preparations complete")
    CALL PROJECT_CONDUCTIVITY(Cart_anomaly, dphi, dtheta, sph_siga, PROJ, cart_siga)
    CALL STORE_CONDUCTIVITY(TRIM(fn_cart_cond), cart_siga, mpi)

    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")
    CALL FINALIZE_GEMMIE()


ENDPROGRAM
