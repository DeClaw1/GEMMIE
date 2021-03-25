PROGRAM CONVERT_BR_FROM_GAMERA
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
    USE HDF5_IO_UTILITIES_MODULE
    IMPLICIT NONE



    CHARACTER(len = 4096):: br_file
    CHARACTER(len=1024) ::fout_name
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: N, Ntheta, Nphi, Ntime, I
    COMPLEX(DP), ALLOCATABLE :: Br(:,:,:), Br1(:,:,:), Jphi(:,:,:), Jtheta(:,:,:)
    REAL(DP), ALLOCATABLE :: A(:,:,:)
    REAL(DP), ALLOCATABLE :: theta_s025(:), phi_s025(:)
    COMPLEX(DP), ALLOCATABLE :: coeffs(:,:,:)
    REAL(DP) ::q, dt
    INTEGER :: IERROR
    CHARACTER(len=128) ::ERR_MSG

    CALL INITTIMER

    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log,fname="Convert Br")

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)
    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1


    READ*, br_file
    READ*, N, Ntheta, Nphi
    READ*, fout_name
    
    CALL LOAD_B_CMP_FROM_GAMERA_OUTPUT(TRIM(br_file), 2, "dBr",   A, dt)
    CALL LOGGER("Br has been Loaded")
    ALLOCATE(Br(SIZE(A,1), SIZE(A,2), SIZE(A,3)))
    Br=A
    DEALLOCATE(A)

    Ntime=SIZE(Br,3)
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

    CALL GET_EPS_N_M_BY_BR(N, Br, FEJER_QUADRATURE, coeffs)

    CALL LOGGER("Br has been expanded")
    q=  0.990683154259519_DP

    CALL LOGGER ("DONE 2")
    ALLOCATE(Br1(Ntheta, Nphi, Ntime))
    ALLOCATE(A(Ntheta, Nphi, Ntime))
    CALL CALCULATE_BR(N, coeffs, theta_s025, phi_s025, q, Br1)

    CALL LOGGER ("DONE 3")
    A=REAL(Br1, DP)
    CALL DUMP_ARRAY(A, mpi,  "Br"//TRIM(fout_name), IERROR, ERR_MSG)

    CALL LOGGER("MAALI")
ENDPROGRAM
