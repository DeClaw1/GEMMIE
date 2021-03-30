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
    COMPLEX(DP), ALLOCATABLE :: Bp(:,:,:), Bt(:,:,:)
    COMPLEX(DP), ALLOCATABLE :: Bp1(:,:,:), Bt1(:,:,:), Jr(:,:,:)
    REAL(DP), ALLOCATABLE :: A(:,:,:)
    REAL(DP), ALLOCATABLE :: theta_s025(:), phi_s025(:)
    COMPLEX(DP), ALLOCATABLE :: coeffs(:,:,:), coeffs2(:,:,:)
    REAL(DP) ::q, dt
    COMPLEX(DP) :: Vp1, Vp2, Vt1, Vt2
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
    !DEALLOCATE(A)

    Ntime=SIZE(A,3)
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
    
    CALL GET_EPS_N_M_BY_BR(N, Br, FEJER_QUADRATURE, coeffs)
    CALL LOGGER("Coefficients by Br    has been obtained")
    CALL DUMP_ARRAY(coeffs, mpi,  "Coeffs_Br_"//TRIM(fout_name)//".bin", IERROR, ERR_MSG)


    q=R_ONE!0.990683154259519_DP
    Br=C_ZERO
    CALL CALCULATE_BR(N, coeffs, theta_s025, phi_s025, q, Br)
    CALL LOGGER ("Br at ground  DONE")

    A=REAL(Br, DP)
    CALL DUMP_ARRAY(A, mpi,  "Br_"//TRIM(fout_name)//".bin", IERROR, ERR_MSG)
    DEALLOCATE(A, Br)
    ALLOCATE(Bp(Ntheta, Nphi, Ntime))
    ALLOCATE(Bt(Ntheta, Nphi, Ntime))
    
    CALL CALCULATE_ANGULAR_DERIVATIVES(N, coeffs, theta_s025,&
        phi_s025, q, Bp, Bt )

    CALL LOGGER ("Potential part of Bt, Bp at ground  DONE")

    ALLOCATE(A(Ntheta, Nphi, Ntime))
    A=REAL(Bt, DP)
    CALL DUMP_ARRAY(A, mpi,  "Vt_"//TRIM(fout_name)//".bin", IERROR, ERR_MSG)

    A=REAL(Bp, DP)
    CALL DUMP_ARRAY(A, mpi,  "Vp_"//TRIM(fout_name)//".bin", IERROR, ERR_MSG)

    CALL LOAD_B_CMP_FROM_GAMERA_OUTPUT(TRIM(br_file), 2, "dBp",   A, dt)

    Bp=A-Bp

    CALL LOAD_B_CMP_FROM_GAMERA_OUTPUT(TRIM(br_file), 2, "dBt",   A, dt)

    Bt=Bt-A

    DEALLOCATE(A)

    CALL GET_EPS_N_M_BY_Bt_Bp(N, Bp, Bt,  FEJER_QUADRATURE, coeffs2)

    CALL DUMP_ARRAY(coeffs2, mpi,  "Coeffs_W_"//TRIM(fout_name)//".bin", IERROR, ERR_MSG)
    CALL LOGGER("Coefficients for W    has been obtained")

    Bt=C_ZERO
    Bp=C_ZERO
    CALL CALCULATE_ANGULAR_DERIVATIVES(N, coeffs2, theta_s025,&
        phi_s025, R_ONE, Bt, Bp )

    ALLOCATE(A(Ntheta, Nphi, Ntime))
    A=REAL(Bp, DP)
    CALL DUMP_ARRAY(A, mpi,  "Wp_"//TRIM(fout_name)//".bin", IERROR, ERR_MSG)

    A=-REAL(Bt, DP)
    CALL DUMP_ARRAY(A, mpi,  "Wt_"//TRIM(fout_name)//".bin", IERROR, ERR_MSG)

    CALL LOGGER("MAALI")
ENDPROGRAM
