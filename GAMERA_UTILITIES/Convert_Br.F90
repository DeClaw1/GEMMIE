PROGRAM CONVERT_BR_FROM_GAMERA
    USE ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE IO_UTILITIES
    USE Distributed_IO_Module
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE SPHERICAL_HARMONICS
    USE HDF5_IO_UTILITIES_MODULE
    IMPLICIT NONE



    REAL(DP), PARAMETER :: CNV=1e-9_DP/MU0
    CHARACTER(len = 4096):: br_file
    CHARACTER(len=1024) ::fout_name, src_name, out_name
    LOGICAL :: use_log
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER :: N, Ntheta, Nphi, Nfreq, I, Narg 
    COMPLEX(DP), ALLOCATABLE :: Br(:,:,:),  Jphi(:,:,:), Jtheta(:,:,:), J_eqv(:,:,:,:)
    COMPLEX(DP), ALLOCATABLE ::  J_eqv_t(:,:,:), J_eqv_p(:,:,:), J_eqv_r(:,:,:)
    INTEGER :: B_s(3)
    COMPLEX(DP), ALLOCATABLE :: Bt(:,:,:),  Bp(:,:,:)

    REAL(DP), ALLOCATABLE :: theta_s(:), phi_s(:), freqs(:)
    COMPLEX(DP), ALLOCATABLE :: coeffs(:,:,:), coeffs2(:,:,:)
    REAL(DP) ::q, dt, dphi, dtheta
    INTEGER :: IERROR
    CHARACTER(len=128) :: FT
    CHARACTER(len=128) ::ERR_MSG
    CHARACTER(len=128) :: dir_name, src_domain 
    CALL INITTIMER

    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log,fname="Convert Br")

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)
    CALL INIT_WORK_WITH_HDF5()

    Narg=COMMAND_ARGUMENT_COUNT()

    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    READ*, br_file 
    READ*,  N
    READ*, dir_name
    READ*, fout_name
    READ*, src_domain

    IF (Narg>0) THEN
        CALL GET_COMMAND_ARGUMENT(1, FT)
        Ntheta=720
        Nphi=1440
        ALLOCATE(Bt(Ntheta,Nphi,1), Bp(Ntheta, Nphi,1), Br(Ntheta, Nphi,1))
        
        IF (FT=="T") THEN
            CALL READ_FIELD_FROM_FILE(TRIM(br_file), "H", mpi, Bt, Bp, Br);
        ELSE
            CALL READ_FIELD_FROM_FILE(TRIM(br_file), "Hn", mpi, Bt, Bp, Br);
        ENDIF



        ALLOCATE(coeffs(-N:N,1:N, 1))
        ALLOCATE(coeffs2(-N:N,1:N, 1))
        CALL GET_EPS_N_M_BY_BR(N, Br, FEJER_QUADRATURE, coeffs)
        CALL GET_EPS_N_M_BY_Bt_Bp(N, Bt, Bp, FEJER_QUADRATURE, coeffs2)


        CALL DUMP_ARRAY(coeffs, TRIM(dir_name)//"/"//TRIM(fout_name)//"_r.bin" , IERROR, ERR_MSG)
        CALL DUMP_ARRAY(coeffs2, TRIM(dir_name)//"/"//TRIM(fout_name)//"_t.bin" , IERROR, ERR_MSG)
        CALL FINALIZE_WORK_WITH_HDF5()
        STOP
    ENDIF



    CALL PREPARE_B_CMP(TRIM(br_file), "dBr", 2,  Br, dt)

    Ntheta=SIZE(Br,1)
    Nphi=SIZE(Br,2)
    Nfreq=SIZE(Br,3)

    dphi=R_TWO*PI/Nphi
    dtheta=PI/Ntheta




    ALLOCATE(coeffs(-N:N,1:N, Nfreq))
    CALL GET_EPS_N_M_BY_BR(N, Br, FEJER_QUADRATURE, coeffs)
    CALL LOGGER("Coefficients by Br    has been obtained")
    ALLOCATE(theta_s(Ntheta), phi_s(Nphi), freqs(Nfreq))

    DO I=1, Ntheta
        theta_s(I)=dtheta/R_TWO+(I-1)*dtheta
    ENDDO

    DO I=1, Nphi
        phi_s(I)=dphi/R_TWO+(I-1)*dphi
    ENDDO

    DO I=1, Nfreq
        freqs(I)=I/dt/Nfreq/R_TWO
    ENDDO

    q=R_ONE


    ALLOCATE(Jphi(Ntheta, Nphi, Nfreq))
    ALLOCATE(Jtheta(Ntheta, Nphi, Nfreq))

    DO I=1, N
        coeffs(:,I,:)=coeffs(:,I,:)*(R_TWO*I+R_ONE)/(I+R_ONE)
    ENDDO
    CALL CALCULATE_ANGULAR_DERIVATIVES(N, coeffs, theta_s,&
        phi_s, q, Jtheta, Jphi )

#ifdef binary_output
    ALLOCATE (J_eqv(1:3, 1, Ntheta,  Nphi))
#endif

    ALLOCATE (J_eqv_t(1, Ntheta,  Nphi), J_eqv_p(1, Ntheta, Nphi), J_eqv_r(1, Ntheta, Nphi))

    CALL LOGGER ("Currents   DONE")

    PRINT*,'"Sources":['
    J_eqv_r=C_ZERO
    DO I=1, Nfreq
        
        J_eqv_t(1, :, :)=CSHIFT(Jtheta(:,:,I), Nphi/2, 2)*CNV
        J_eqv_p(1, :, :)=-CSHIFT(Jphi(:,:,I), Nphi/2, 2)*CNV
#ifdef binary_output
        J_eqv(1,:,:,:)=J_eqv_t
        J_eqv(2,:,:,:)=J_eqv_p
        J_eqv(3,:,:,:)=J_eqv_r
#endif


        src_name=TRIM(fout_name)//"_"//INT_2_STR(I)//".h5"
        out_name="RES"//"_"//INT_2_STR(I)
#ifdef binary_output
        CALL DUMP_ARRAY(J_eqv, TRIM(dir_name)//"/"//TRIM(src_name)//".bin" , IERROR, ERR_MSG)
#endif

        CALL WRITE_CURRENTS_TO_FILE(J_eqv_t, J_eqv_p, J_eqv_r, mpi, TRIM(dir_name)//"/"//TRIM(src_name))

        PRINT*, "{"
        PRINT*, '"Frequency": ', freqs(I), ',',  '	"Source Type": "Distributed currents",'
        PRINT*, '"Source Data": ', '"'//trim(src_name)//'",'
        PRINT*, '"Output suffix": ', '"'//trim(out_name)//'",'
        PRINT*, '"Source Domain": ', '"'//trim(src_domain)//'"'
        IF (I/=Nfreq) THEN
            PRINT*, "},"
        ELSE
            PRINT*, "}"
        ENDIF
    ENDDO

    PRINT*, "]"

#ifdef validate
    CALL PREPARE_B_CMP(TRIM(br_file), "dBr", 1,  Br, dt)

    CALL GET_EPS_N_M_BY_BR(N, Br, FEJER_QUADRATURE, coeffs)
    B_s=SHAPE(Br)
    DEALLOCATE(Br)
    ALLOCATE(Bp(Ntheta, Nphi, Nfreq), Bt(Ntheta, Nphi, Nfreq))
    CALL CALCULATE_ANGULAR_DERIVATIVES(N, coeffs, theta_s,&
        phi_s, q, Bp, Bt )
    !CALL DUMP_ARRAY(Br, TRIM(dir_name)//"/Br_ground.bin" , IERROR, ERR_MSG)

    !CALL PREPARE_B_CMP(TRIM(br_file), "dBp", 1,  Br, dt)
    !CALL DUMP_ARRAY(Br, TRIM(dir_name)//"/Bp_ground.bin" , IERROR, ERR_MSG)

    !CALL PREPARE_B_CMP(TRIM(br_file), "dBt", 1,  Br, dt)
    !CALL DUMP_ARRAY(Br, TRIM(dir_name)//"/Bt_ground.bin" , IERROR, ERR_MSG)

    CALL DUMP_ARRAY(Bp, TRIM(dir_name)//"/Bp_ground_grad.bin" , IERROR, ERR_MSG)
    CALL DUMP_ARRAY(Bt, TRIM(dir_name)//"/Bt_ground_grad.bin" , IERROR, ERR_MSG)
#endif
    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")

CONTAINS

    SUBROUTINE PREPARE_B_CMP(fname, cmp, Ir, Bout, dt)
        CHARACTER(len=*), INTENT(IN) :: fname
        CHARACTER(len=*), INTENT(IN) :: cmp
        INTEGER, INTENT(IN) :: Ir
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: Bout(:,:,:)
        REAL(DP), INTENT(OUT) :: dt
        REAL(DP), ALLOCATABLE :: A(:,:,:)
        CALL LOAD_B_CMP_FROM_GAMERA_OUTPUT(TRIM(fname), Ir, cmp,   A, dt)
        CALL LOGGER(cmp//" has been Loaded")
        CALL DETREND(A)
        IF (ALLOCATED(Bout)) DEALLOCATE(Bout)
        ALLOCATE(Bout(SIZE(A,1), SIZE(A,2), SIZE(A,3)/2))
        CALL CONVERT_FROM_TIME_TO_FREQ(A, Bout)
        CALL LOGGER(cmp//" has been Processed")
    ENDSUBROUTINE


    SUBROUTINE CONVERT_FROM_TIME_TO_FREQ(Bin, Bout)
        USE FFT_Module
        REAL(DP), INTENT(IN) :: Bin(:,:,:)
        COMPLEX(DP), INTENT(OUT) :: Bout(:,:,:)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        INTEGER :: S(3)
        COMPLEX(DP) :: Btmp(SIZE(Bin,1)*SIZE(Bin,2), SIZE(Bin,3))
        S=SHAPE(Bin)
        Btmp=RESHAPE(Bin,[S(1)*S(2), S(3)])
        FFT_calc=CREATE_FFT_CALCULATOR(Btmp)
        CALL CALC_FFT(Btmp, FFT_calc, FFT_BWD)
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
        Bout=RESHAPE(Btmp(:,2:S(3)/2+1),[S(1), S(2), S(3)/2]);
    ENDSUBROUTINE

    SUBROUTINE DETREND(B)
        REAL(DP), INTENT(INOUT) :: B(:,:,:)
        INTEGER :: L,  I1, I2
        REAL(DP) :: X1, X2, alpha, beta
        REAL(DP) :: TMP(SIZE(B,3))
        TMP=[(I1, I1=1, SIZE(B,3))]
        L=SIZE(B, 3)
        DO I2=1, SIZE(B,2)
            DO I1=1, SIZE(B,1)
                X1=SUM(B(I1, I2, :)*TMP)
                X2=SUM(B(I1, I2, :))
                alpha = -(6.0_DP*(L*X2+X2-2.0_DP*X1))/((L-R_ONE)*L*(L+R_ONE))
                beta = (2.0_DP*(2.0_DP*L*X2+X2-3.0_DP*X1))/((L-R_ONE)*L)
                B(I1,I2, :)=B(I1, I2, :)-alpha*TMP-beta
            ENDDO
        ENDDO
    ENDSUBROUTINE

    FUNCTION INT_2_STR(I) RESULT(RES)
        INTEGER, INTENT(IN) :: I
        CHARACTER(len=4) :: RES
        WRITE(RES,'(I4.4)') I
    ENDFUNCTION

ENDPROGRAM
