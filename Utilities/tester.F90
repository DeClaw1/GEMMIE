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
    CHARACTER(len=1024) ::fout_name
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: N, Ntheta, Nphi, Ntime, I, M,  K2, N1, N2

    COMPLEX(DP), ALLOCATABLE :: Br(:,:,:), Br1(:,:,:), Jphi(:,:,:), Jtheta(:,:,:)
    REAL(DP), ALLOCATABLE :: A(:,:,:)
    REAL(DP), ALLOCATABLE :: theta_s025(:), phi_s025(:)
    COMPLEX(DP), ALLOCATABLE :: coeffs(:,:,:)
    COMPLEX(DP), ALLOCATABLE :: coeffs2(:,:,:)
    REAL(DP), ALLOCATABLE :: MAX_COEFFS(:,:,:)
    REAL(DP) ::q
    INTEGER :: IERROR
    CHARACTER(len=128) ::ERR_MSG
    CHARACTER(len=*), PARAMETER :: theta_file025="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/theta_s0.25.bin"
    CHARACTER(len=*), PARAMETER :: phi_file025="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/phi_s0.25.bin"


    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br0.5_60km.bin"
    !br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br0.5_0km.bin"
    !theta_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/theta_s0.5.bin"
    !phi_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/phi_s0.5.bin"

    !br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br.bin"
    !br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br0.25_60km.bin"
    !br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br0.25_0km.bin"
    !br_file="/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/Br0.25_ground.bin"
    theta_file=theta_file025!"/home/kruglyakovms/Job/Modelling/SpaceWeather/Kaiju/geo/2/theta.bin"
    phi_file=phi_file025

    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, mpi%me, fname="TESTER_for_"//PROG_NAME)
#else 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log,fname="TESTER_for_"//PROG_NAME)
#endif

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    READ*, N, M,  N1, N2, Ntime, fout_name
    ALLOCATE(Br(N1, N2, Ntime))
    CALL LOAD_ARRAY(trim(br_file), mpi, Br, IERROR, ERR_MSG)
    CALL LOGGER("Br has been Loaded")
    Ntheta=720
    Nphi=1440
    ALLOCATE(theta_s025(Ntheta), phi_s025(Nphi))

    DO I=0, Ntheta-1
        theta_s025(I+1)=PI/R_TWO/Ntheta+I*PI/Ntheta
    ENDDO
    DO I=0, Nphi-1
        phi_s025(I+1)=PI/Nphi+I*PI/Nphi*R_TWO
    ENDDO


    ALLOCATE(coeffs(-N:N,1:N, Ntime))
    ALLOCATE(coeffs2(-N:N,1:N, Ntime))
    ALLOCATE(MAX_COEFFS(1:N, Ntime, 2))
    ALLOCATE(Br1(Ntheta, Nphi, Ntime))
!    ALLOCATE(Jphi(720, 1440, Ntime))
    ALLOCATE(A(720, 1440, Ntime))
!    ALLOCATE(Jtheta(720, 1440, Ntime))
 !   CALL EXPAND_BR(N, Br(:,:,1:1), theta_s, phi_s, coeffs, 0)
 !   PRINT*, REAL(coeffs(0, N, 1), DP)
    CALL GET_EPS_N_M_BY_BR(N, Br, FEJER_QUADRATURE, coeffs)

    CALL LOGGER("Br has been expanded")
    q=  0.990683154259519_DP
    !q= R_ONE

    !    CALL REBUILD_BR(N, coeffs2, theta_s, phi_s, q, Br1)
    !CALL REBUILD_BR_FFT(N, coeffs2, theta_s, phi_s, q, Br1)

    CALL LOGGER ("DONE 2")
    CALL REBUILD_BR_FFT2(N, coeffs, theta_s025, phi_s025, q, Br1)
    !CALL CALC_J_phi_theta(N, coeffs2, theta_s025, phi_s025, q, Jphi, Jtheta)
    !CALL CALC_D2_PSI(N, M, coeffs2, theta_s025, phi_s025, q, Jphi)

    CALL LOGGER ("DONE 3")
    !PRINT*, Br(Ntheta/2, Nphi/4,:), Br1(Ntheta/2, Nphi/4,:)
!    PRINT*, MAXVAL(ABS(Br(Ntheta/2,:,:)/Br1(Ntheta/2, :, :)-R_ONE))
!    CALL DUMP_ARRAY(Br(:,:,1:1), mpi,  "Br0_025g.bin", IERROR, ERR_MSG)
   ! CALL DUMP_ARRAY(Br1, mpi,  "Br1_025_q4.bin", IERROR, ERR_MSG)
   A=REAL(Br1, DP)
    CALL DUMP_ARRAY(A, mpi,  "Br"//TRIM(fout_name), IERROR, ERR_MSG)
!   A=REAL(Jphi, DP)
!    CALL DUMP_ARRAY(A, mpi,  "Phi"//TRIM(fout_name), IERROR, ERR_MSG)
!   A=REAL(Jtheta, DP)
!    CALL DUMP_ARRAY(A, mpi,  "Theta"//TRIM(fout_name), IERROR, ERR_MSG)

!    CALL DUMP_ARRAY(Jtheta, mpi,  "J_theta_025g.bin", IERROR, ERR_MSG)
    DO I=1, N
!        PRINT*, MAXVAL(ABS(coeffs(-I:I,I,1))), MAXVAL(ABS(coeffs(-I:I,I,1)))*I*(I+R_ONE)
    ENDDO
    !PRINT*, coeffs(0:1,1,2)
    CALL LOGGER("MAALI")
ENDPROGRAM
