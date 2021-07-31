PROGRAM CALC_RESPONSES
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
    IMPLICIT NONE



    CHARACTER(len = 4096):: fields_nm(2)
    CHARACTER(len=1024) ::fout_name
    CHARACTER(len=256) ::resp_name
    LOGICAL :: use_log, success
    TYPE(MPI_STATE_TYPE):: mpi
    INTEGER(HID_T) :: file_id
    REAL(DP), ALLOCATABLE :: X(:), Y(:), Z(:)
    COMPLEX(DP), ALLOCATABLE :: Et_1(:,:), Ht_1(:,:)
    COMPLEX(DP), ALLOCATABLE :: Et_2(:,:), Ht_2(:,:)
    COMPLEX(DP) :: EE(3,2), HH(3,2), Q(2,2)
    REAL(DP) :: freq(2), w, noise_level, mf2
    TYPE (STATION_TYPE), ALLOCATABLE :: Stations(:)
    TYPE (STATION_TYPE), ALLOCATABLE :: Stations2(:)
    INTEGER::N ,  L, K_resp, LR
    INTEGER, ALLOCATABLE :: L_dims(:)
    CHARACTER(len=128) ::arg
    INTEGER :: I
    REAL(DP), PARAMETER :: default_noise=0.05_DP
    use_log=.FALSE.
    mpi%me=0
    mpi%comm_size=1

    CALL INITIALIZE_MPI(mpi%me)
    CALL INITTIMER
    CALL INIT_MPI_STATE(mpi)
    IF (.NOT. mpi%master) CALL FINALIZE_GEMMIE()
#ifdef USE_MPI 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log, mpi%me, fname="TESTER_for_"//PROG_NAME)
#else 
    CALL INITILIZE_LOGGER(GEMMIE_STARTED_MSG, use_log,fname="TESTER_for_"//PROG_NAME)
#endif

    CALL LOGGER("GEMMIE VERSION: "//GEMMIE_VERSION)

    N=COMMAND_ARGUMENT_COUNT()
    IF (N<4) THEN
        CALL LOGGER("Some arguments are missing")
        CALL LOGGER("You should at least input: files with fields, responses' type and output file")
        CALL FINALIZE_GEMMIE()
        STOP
    ENDIF

    CALL GET_COMMAND_ARGUMENT(1, fields_nm(1))
    CALL GET_COMMAND_ARGUMENT(2, fields_nm(2))
        
    CALL GET_COMMAND_ARGUMENT(3, arg)
    READ(arg, *) K_resp
    CALL GET_RESPONSE_NAME(K_resp, resp_name)

    CALL GET_COMMAND_ARGUMENT(4, fout_name)

    IF (N>4) THEN
        CALL GET_COMMAND_ARGUMENT(5, arg)
        READ(arg, *) noise_level
    ELSE 
        noise_level=-R_ONE
    ENDIF

    CALL LOGGER(TRIM(resp_name)//" will be added to "//TRIM(fout_name))
    CALL INIT_WORK_WITH_HDF5()
    CALL OPEN_FILE_RD(TRIM(fields_nm(1)), file_id)
    CALL GET_DIMENSIONS(file_id, 'X', L_dims)
    CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'Frequency', freq(1))
    L=L_dims(1)
    ALLOCATE(X(L), Y(L), Z(L))

    CALL READ_ARRAY(file_id, 'X', X)
    CALL READ_ARRAY(file_id, 'Y', Y)
    CALL READ_ARRAY(file_id, 'Z', Z)

    ALLOCATE(Et_1(3, L), Ht_1(3,L))
    CALL LOAD_TOTAL_FIELD(file_id, 'E', Et_1)
    CALL LOAD_TOTAL_FIELD(file_id, 'H', Ht_1)
    CALL FINALIZE_WORK_WITH_FILE(file_id)


    CALL OPEN_FILE_RD(TRIM(fields_nm(2)), file_id)
    CALL READ_ATTRIBUTE_IF_DEFINED(file_id, 'Frequency', freq(2))
    ALLOCATE(Et_2(3, L), Ht_2(3,L))
    CALL LOAD_TOTAL_FIELD(file_id, 'E', Et_2)
    CALL LOAD_TOTAL_FIELD(file_id, 'H', Ht_2)
    CALL FINALIZE_WORK_WITH_FILE(file_id)
    IF (.NOT. EQ_FREQS(freq(1), freq(2))) THEN
        CALL PRINTF_ERR("Different frequencies in in the data files: ", freq)
        CALL FINALIZE_WORK_WITH_HDF5()
        CALL LOGGER("MAALI")
        CALL FINALIZE_GEMMIE()
        STOP
    ELSE
        CALL PRINTF_LOG("Frequency: ", freq(1))
    ENDIF
    w=R_TWO*PI*freq(1)

    ALLOCATE(Stations(L))
    CALL OPEN_OR_CREATE_FILE_RW(TRIM(fout_name), file_id)
    mf2=R_ZERO
    DO I=1, L
        Stations(I)%N=I
        Stations(I)%coords=[X(I), Y(I), Z(I)]
        ALLOCATE(Stations(I)%obs_data(1))
        Stations(I)%obs_data(1)%freq=freq(1) 
        Stations(I)%obs_data(1)%resp_kind=K_resp
        Stations(I)%obs_data(1)%I_base=INSITE_RESP
        CALL ALLOCATE_OBSERVED_RESPONSE(Stations(I)%obs_data(1))
        
        EE(:,1)=Et_1(:,I)
        EE(:,2)=Et_2(:,I)
        HH(:,1)=Ht_1(:,I)
        HH(:,2)=Ht_2(:,I)
        CALL CALCULATE_RESPONSE_AND_DERIVATIVES(EE, HH, Stations(I)%obs_data(1), w)
        IF (noise_level>R_ZERO) THEN
            IF (K_resp==Impedance_Tensor) THEN
                CALL GET_UNCRT_FOR_IMPEDANCE(Stations(I)%obs_data(1)%val, noise_level, &
                    Stations(I)%obs_data(1)%W)
            ELSE
                Stations(I)%obs_data(1)%W=ABS(Stations(I)%obs_data(1)%val)*noise_level
            ENDIF
            CALL ADD_GAUSSIAN_NOISE_COMPLEX_ARRAY(Stations(I)%obs_data(1)%val, noise_level)
        ELSE
            IF (K_resp==Impedance_Tensor) THEN
                CALL GET_UNCRT_FOR_IMPEDANCE(Stations(I)%obs_data(1)%val, default_noise, &
                    Stations(I)%obs_data(1)%W)
            ELSE
                Stations(I)%obs_data(1)%W=ABS(Stations(I)%obs_data(1)%val)*default_noise
            ENDIF
        ENDIF

        CALL ADD_STATION_DATA(Stations(I), file_id, .TRUE.)
    ENDDO
    
    CALL FINALIZE_WORK_WITH_FILE(file_id)


    CALL FINALIZE_WORK_WITH_HDF5()

    CALL LOGGER("MAALI")
    CALL FINALIZE_GEMMIE()

    CONTAINS 

        SUBROUTINE LOAD_TOTAL_FIELD(file_id, cmp, F)
            INTEGER(HID_T), INTENT(IN) :: file_id
            CHARACTER(len=*), INTENT(IN) :: cmp
            COMPLEX(DP), INTENT(INOUT) :: F(:,:)
            COMPLEX(DP)  :: Fa(SIZE(F,2)), Fn(SIZE(F,2))
            CHARACTER(len=4) :: cmp_a(3), cmp_n(3)
            INTEGER :: I
            cmp_a(1)=cmp(1:1)//'a_x'
            cmp_a(2)=cmp(1:1)//'a_y'
            cmp_a(3)=cmp(1:1)//'a_z'
            cmp_n(1)=cmp(1:1)//'n_x'
            cmp_n(2)=cmp(1:1)//'n_y'
            cmp_n(3)=cmp(1:1)//'n_z'
            DO I=1, 3
                CALL READ_ARRAY(file_id, cmp_a(I), Fa)
                CALL READ_ARRAY(file_id, cmp_n(I), Fn)
                F(I,:)=Fa+Fn
            ENDDO
        ENDSUBROUTINE 

        FUNCTION GET_FILE_TYPE (fname) RESULT(RES)
            CHARACTER(len=*), INTENT(IN) :: fname
            INTEGER :: RES
            INTEGER :: L
            RES=-1
            L=LEN_TRIM(fname)
            
            IF (fname(L-2:L)==".h5") THEN
                RES=1
            ELSEIF (fname(L-3:L)==".bin") THEN
                RES=2
            ELSEIF (fname(L-3:L)==".dat") THEN
                RES=3
            ELSE
                CALL LOGGER_ERROR("Unsupported suffix of file: "//TRIM(fname))
                CALL LOGGER_ERROR("Supported suffixes are: .h5, .bin, .dat")
            ENDIF
        ENDFUNCTION

        SUBROUTINE GET_UNCRT_FOR_IMPEDANCE(Z, level, U)
            COMPLEX(DP), INTENT(IN) :: Z(2,2)
            REAL(DP), INTENT(IN) :: level
            REAL(DP), INTENT(OUT) :: U(2,2)
            U=ABS(Z)*level
            U(1,1)=MAX(U(1,1), U(1,2))
            U(2,2)=MAX(U(2,2), U(2,1))
        ENDSUBROUTINE

        SUBROUTINE ADD_GAUSSIAN_NOISE_COMPLEX_ARRAY(Z, level)
            COMPLEX(DP), INTENT(INOUT) :: Z(:,:)
            REAL(DP), INTENT(IN) :: level
            COMPLEX(DP) :: Q
            INTEGER :: I, J
            DO I=1, SIZE(Z,2)
                DO J=1, SIZE(Z,1)
                    CALL GET_GAUSSIAN_NOISE_COMPLEX(Z(J,I), &
                        level, Q)
                    Z(J,I)=Z(J,I)+Q
                ENDDO
            ENDDO
        ENDSUBROUTINE


        SUBROUTINE GET_GAUSSIAN_NOISE_COMPLEX(Z, level, Q)
            COMPLEX(DP), INTENT(IN) :: Z
            REAL(DP), INTENT(IN) :: level
            COMPLEX(DP), INTENT(OUT) :: Q
            REAL(DP) :: sigma, U1, U2, ZL
            Q=SQRT(HUGE(U1))
            ZL=ABS(Z)*level
            sigma=ZL/SQRT(R_TWO)!/R_THREE
            U1=sigma*R_THREE
            U2=sigma*R_THREE
            DO WHILE( ABS(Q)> ZL ) 
                CALL GET_BOX_MULLER_GAUSSIAN_NOISE(R_ZERO, sigma, U1, U2)
                Q=CMPLX(U1, U2, DP)
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE GET_GAUSSIAN_NOISE_REAL(X, level, Q)
            REAL(DP), INTENT(IN) :: X
            REAL(DP), INTENT(IN) :: level
            REAL(DP), INTENT(OUT) :: Q
            REAL(DP) :: sigma, U1, U2, ZL
            Q=SQRT(HUGE(U1))
            ZL=ABS(X)*level
            sigma=ZL/R_THREE
            DO WHILE( ABS(Q)> ZL ) 
                CALL GET_BOX_MULLER_GAUSSIAN_NOISE(R_ZERO, sigma, U1, U2)
                Q=U1
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE GET_BOX_MULLER_GAUSSIAN_NOISE(mu, sigma, V1, V2)
            REAL(DP), INTENT(IN) :: mu, sigma
            REAL(DP), INTENT(OUT) :: V1, V2
            REAL(DP) :: U1, U2, mag
            REAL(DP), PARAMETER :: PI2=R_TWO*PI
            CALL RANDOM_NUMBER(U1)
            CALL RANDOM_NUMBER(U2)
            DO WHILE (U1< TINY(U1))
                CALL RANDOM_NUMBER(U1)
                CALL RANDOM_NUMBER(U2)
            ENDDO

            mag=sigma*SQRT(-2.0_DP*LOG(U1))
            V1=mag*COS(PI2*U2)+mu
            V2=mag*SIN(PI2*U2)+mu
        ENDSUBROUTINE
ENDPROGRAM
