PROGRAM TEST_SMTH
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE IO_UTILITIES
    USE Distributed_IO_Module
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE SPHERICAL_HARMONICS
    USE GAUSS_INTEGRATION_MODULE
    USE LEGENDRE_POLYNOMIALS
    IMPLICIT NONE



    CHARACTER(len = 4096):: br_file, theta_file, phi_file
    CHARACTER(len=10) ::log_flag
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: N, Ntheta, Nphi, Ntime, I, M, M1, J, K2

    COMPLEX(DP), ALLOCATABLE :: Br(:,:,:), Br1(:,:,:)
    REAL(DP), ALLOCATABLE :: theta_s(:), phi_s(:)
    COMPLEX(DP), ALLOCATABLE :: coeffs(:,:,:)
    COMPLEX(DP), ALLOCATABLE :: coeffs2(:,:,:)
    REAL(DP), ALLOCATABLE :: PP(:,:)
    INTEGER :: IERROR
    CHARACTER(len=128) ::ERR_MSG
    REAL(DP), ALLOCATABLE :: X(:), W(:), F(:)
    REAL(DP) ::  RES, q, s, res0, sg


    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    !br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br0.5.bin"
    !theta_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/theta0.5.bin"
    !phi_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/phi0.5.bin"

    br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br.bin"
    !br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br0.25_ground.bin"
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
    ALLOCATE(coeffs2(-N:N,1:N, Ntime))
    ALLOCATE(Br1(Ntheta, Nphi, Ntime))
!    CALL EXPAND_BR(N, Br(:,:,1:1), theta_s, phi_s, coeffs, 0)
    CALL LOGGER("EXPAND BR")
    CALL EXPAND_BR_FFT(N, Br, theta_s, phi_s, coeffs2)
    CALL LOGGER ("DONE")
 !   coeffs2=C_ZERO
 !   coeffs2(1,1,:)=C_ONE
    q=R_ONE-60.0_DP/6371.0_DP
!    CALL REBUILD_BR(N, coeffs2, theta_s, phi_s, q, Br1)
    !CALL REBUILD_BR_FFT(N, coeffs2, theta_s, phi_s, q, Br1)

    CALL LOGGER ("DONE 2")
    CALL REBUILD_BR_FFT2(N, coeffs2, theta_s, phi_s, q, Br1)

    CALL LOGGER ("DONE 3")
    !PRINT*, Br(Ntheta/2, Nphi/4,:), Br1(Ntheta/2, Nphi/4,:)
!    PRINT*, MAXVAL(ABS(Br(Ntheta/2,:,:)/Br1(Ntheta/2, :, :)-R_ONE))
!    CALL DUMP_ARRAY(Br(:,:,1:1), mpi,  "Br0_025g.bin", IERROR, ERR_MSG)
    CALL DUMP_ARRAY(Br1, mpi,  "Br1_025_q4.bin", IERROR, ERR_MSG)
    DO I=1, N
!        PRINT*, MAXVAL(ABS(coeffs(-I:I,I,1))), MAXVAL(ABS(coeffs(-I:I,I,1)))*I*(I+R_ONE)
    ENDDO
    !PRINT*, coeffs(0:1,1,2)
    CALL LOGGER("MAALI")
ENDPROGRAM
