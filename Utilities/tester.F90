PROGRAM TEST_SMTH
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE LOAD_INPUT_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE SPHERICAL_HARMONICS

    IMPLICIT NONE



    CHARACTER(len = 4096):: br_phi, theta_file, phi_file
    CHARACTER(len=10) ::log_flag
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: N, Ntheta, Nphi, Ntime

    COMPLEX(DP), ALLOCATABLE :: Br(:,:,:)
    REAL(DP), ALLOCATABLE :: theta_s(:), phi_s(:)
    COMPLEX(DP), ALLOCATABLE :: coeffs(:,:,:)

    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1


    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)

#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(VAL_NAME//GEMMIE_STARTED_MSG, use_log, mpi%me, fname="TESTER_for_"//PROG_NAME)
#else 
    CALL INITILIZE_LOGGER(VAL_NAME//GEMMIE_STARTED_MSG, use_log,fname="TESTER_for_"//PROG_NAME)
#endif

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    READ*, N, Ntheta, Nphi, Ntime

    ALLOCATE(Br(Ntheta, Nphi, Ntime))
    ALLOCATE(theta_s(Ntheta), phi_s(Ntheta))
    ALLOCATE(coeffs(0:N,1:N, Ntime))
    CALL EXPAND_BR(N, Br, theta_s, phi_s, coeffs)

    PRINT*, coeffs(0:1,1,2)

ENDPROGRAM
