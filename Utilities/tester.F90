PROGRAM TEST_SMTH
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE IO_UTILITIES
    USE Distributed_IO_Module
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE SPHERICAL_HARMONICS

    IMPLICIT NONE



    CHARACTER(len = 4096):: br_file, theta_file, phi_file
    CHARACTER(len=10) ::log_flag
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: N, Ntheta, Nphi, Ntime, I

    COMPLEX(DP), ALLOCATABLE :: Br(:,:,:)
    REAL(DP), ALLOCATABLE :: theta_s(:), phi_s(:)
    COMPLEX(DP), ALLOCATABLE :: coeffs(:,:,:)
    INTEGER :: IERROR
    CHARACTER(len=128) ::ERR_MSG

    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

!    br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br0.5.bin"
!    theta_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/theta0.5.bin"
!    phi_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/phi0.5.bin"

    br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br.bin"
    theta_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/theta.bin"
    phi_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/phi.bin"

    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, mpi%me, fname="TESTER_for_"//PROG_NAME)
#else 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log,fname="TESTER_for_"//PROG_NAME)
#endif

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    READ*, N, Ntheta, Nphi, Ntime

    ALLOCATE(Br(Ntheta, Nphi, Ntime))
    CALL LOAD_ARRAY(trim(br_file), mpi, Br, IERROR, ERR_MSG)
    ALLOCATE(theta_s(Ntheta), phi_s(Nphi))
    CALL LOAD_ARRAY(trim(theta_file), mpi, theta_s, IERROR, ERR_MSG)
    CALL LOAD_ARRAY(trim(phi_file), mpi, phi_s, IERROR, ERR_MSG)
    ALLOCATE(coeffs(-N:N,1:N, Ntime))
    CALL EXPAND_BR(N, Br, theta_s, phi_s, coeffs)

    DO I=1, N
        PRINT*, MAXVAL(ABS(coeffs(-I:I,I,1))), MAXVAL(ABS(coeffs(-I:I,I,1)))*I*(I+R_ONE)
    ENDDO
    !PRINT*, coeffs(0:1,1,2)

ENDPROGRAM
