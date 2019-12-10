MODULE  FFT_Module
    USE PRECISION_CONTROL_MODULE
    USE MPI_UTILITIES_MODULE
    IMPLICIT NONE
    PRIVATE
#ifdef FFTW3_MPI
    INCLUDE 'fftw3-mpi.f03'
#else
    INCLUDE 'fftw3-mpi.f03'
#endif
    INTEGER, PARAMETER, PUBLIC :: FFT_FWD=1!FFTW_FORWARD
    INTEGER, PARAMETER, PUBLIC :: FFT_BWD=2!FFTW_BACKWARD

    INTEGER(KIND=KIND(FFTW_PATIENT)), PARAMETER  :: FFT_PAT=IOR(FFTW_PATIENT,FFTW_DESTROY_INPUT )
    INTEGER(KIND=KIND(FFTW_PATIENT)), PARAMETER  :: FFT_MEA=IOR(FFTW_MEASURE,FFTW_DESTROY_INPUT )
    INTEGER(KIND=KIND(FFTW_PATIENT)), PARAMETER  :: FFT_CTL=FFT_MEA

    INTEGER, PARAMETER, PUBLIC :: SET_ZEROS=0
    INTEGER, PARAMETER, PUBLIC :: SET_SYMM=1
    INTEGER, PARAMETER, PUBLIC :: SET_ASYM=-1
    INTEGER, PARAMETER, PUBLIC :: AS_IS = 2

    TYPE FFT_CALCULATOR_TYPE
        TYPE(C_PTR) :: plan(FFT_FWD:FFT_BWD)
        TYPE(C_PTR) :: c_data, c_work
        INTEGER :: L = - 1 !number of sequencies 
        INTEGER :: Nf = - 1 !length of FFT transform
        COMPLEX(DP), POINTER :: F(:,:)=>NULL() !F(L, Nf)
        COMPLEX(DP), POINTER :: work(:,:)=>NULL()!F(L,Nf)
    ENDTYPE

    TYPE DISTRIBUTED_FFT_CALCULATOR_TYPE
        INTEGER :: Nt = -1,  Mt = -1 !Global size of array A(Nt, K, Ml; Mp)
        INTEGER :: Ml = -1, Nl = -1  
        INTEGER :: K=0       !loc_calc%Nf=K*Mt  
        TYPE (MPI_STATE_TYPE) :: mpi
        TYPE (FFT_CALCULATOR_TYPE) :: loc_calc
        COMPLEX(DP), POINTER :: buff(:, :, :)=>NULL() 
        COMPLEX(DP), POINTER :: buff2(:, :, :)=>NULL() 
    ENDTYPE 

    INTERFACE CALC_FFT
        MODULE PROCEDURE CALC_FFT_PRELOADED
        MODULE PROCEDURE CALC_FFT_GENERAL_IN_PLACE_2
        MODULE PROCEDURE CALC_FFT_GENERAL_OUT_PLACE_2

        MODULE PROCEDURE CALC_FFT_PROP
        MODULE PROCEDURE CALC_FFT_PROP_IN_PLACE
        MODULE PROCEDURE CALC_FFT_PROP_OUT_PLACE
    ENDINTERFACE   

    INTERFACE CREATE_FFT_CALCULATOR 

        MODULE PROCEDURE CREATE_FFT_CALCULATOR_N
        MODULE PROCEDURE CREATE_FFT_CALCULATOR_2

    ENDINTERFACE   

    INTERFACE CALC_FFT_DISTRIBUTED_INPUT
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_PROP
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_GENERAL
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_GENERAL2
    ENDINTERFACE



    PUBLIC :: FFT_CALCULATOR_TYPE
    PUBLIC :: DISTRIBUTED_FFT_CALCULATOR_TYPE
    PUBLIC :: CALC_FFT_DISTRIBUTED_INPUT
    PUBLIC :: CREATE_DISTRIBUTED_FFT_CALCULATOR
    PUBLIC :: CREATE_FFT_CALCULATOR
    PUBLIC :: CALC_FFT
    PUBLIC :: INIT_FFTW
    PUBLIC :: DELETE_FFT_CALCULATOR
    PUBLIC :: TEST_FFT
    PUBLIC :: CALC_FFT_FOR_LARGE_ARRAY
CONTAINS

    SUBROUTINE INIT_FFTW()
#ifdef FFTW3_MPI 
        CALL fftw_mpi_init(); 
#endif
    ENDSUBROUTINE

    SUBROUTINE TEST_FFT()
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE) :: calc
        INTEGER, PARAMETER:: Nf=5, Na=13, K=2
        TYPE(MPI_STATE_TYPE) :: mpi
        COMPLEX(DP), ALLOCATABLE :: F_in(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: F_out(:,:,:)
        INTEGER:: I
        CALL INIT_MPI_STATE(mpi, MPI_COMM_WORLD)
        calc=CREATE_DISTRIBUTED_FFT_CALCULATOR(Na, K,  Nf, mpi)
        ALLOCATE(F_in(Na, 1 , calc%Ml))
        ALLOCATE(F_out(Na, 1 , calc%Ml))
        F_in=-17+mpi%me**2
        F_in(1,1,:)=[(I, I=1, calc%Ml)]
        F_in(2,1,:)=-[(I, I=1, calc%Ml)]
        PRINT*, mpi%me, F_in(1,:,:)
        CALL CALC_FFT_DISTRIBUTED_INPUT(1, 1, F_in, calc, FFT_FWD, SET_SYMM, F_out)
        PRINT*, mpi%me, "#", (F_out(1,1,:))
!        PRINT*, mpi%me, "#", (F_out(2,1,:))
        !PRINT*, mpi%me, "||", (F_out(1,2,:))
        CALL BARRIER(mpi)
        PRINT*, "================ "
        CALL BARRIER(mpi)
        CALL CALC_FFT_DISTRIBUTED_INPUT(1, 1, F_out, calc, FFT_BWD, SET_SYMM, F_in)

        PRINT*, mpi%me, F_in(1,:,:)
   !     PRINT*, mpi%me, F_in(2,:,:)
        CALL DELETE_FFT_CALCULATOR(calc%loc_calc)
        calc%buff=>NULL()
        calc%buff2=>NULL()
    ENDSUBROUTINE

    FUNCTION CREATE_FFT_CALCULATOR_2(F) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: F(:,:)
        TYPE(FFT_CALCULATOR_TYPE) :: RES
        RES=CREATE_FFT_CALCULATOR(SIZE(F,1), SIZE(F,2))
    ENDFUNCTION


    FUNCTION CREATE_FFT_CALCULATOR_N(L, Nf, M1) RESULT(RES)
        INTEGER, INTENT(IN) :: L, Nf
        TYPE(FFT_CALCULATOR_TYPE) :: RES
        INTEGER (C_SIZE_T), INTENT(IN), OPTIONAL :: M1
        INTEGER(C_INT), PARAMETER :: ONE = 1
        INTEGER (C_SIZE_T) :: M
        RES%L=L
        RES%Nf=Nf
        M=INT(L, C_SIZE_T) * INT(Nf, C_SIZE_T)
        IF (PRESENT(M1)) M=MAX(M1, M)
        IF (M>0) THEN 
            RES%c_data=fftw_alloc_complex(M)
            RES%c_work=fftw_alloc_complex(M)

            CALL C_F_POINTER(RES%c_data, RES%F, [L, Nf])
            CALL C_F_POINTER(RES%c_work, RES%work, [L, Nf])

        ENDIF
        IF (L>0) THEN
            RES%plan(FFT_FWD)=CREATE_FFTW_PLAN_MANY_INTERLEAVED(&
                &RES%F, RES%work, FFTW_FORWARD, FFT_CTL)
            RES%plan(FFT_BWD)=CREATE_FFTW_PLAN_MANY_INTERLEAVED(&
                &RES%F, RES%work, FFTW_BACKWARD, FFT_CTL)
        ENDIF
    ENDFUNCTION

    FUNCTION CREATE_FFTW_PLAN_MANY_INTERLEAVED(p_in, p_out, dir, ctl) RESULT(RES)
        COMPLEX(DP), POINTER, INTENT(IN) :: p_in(:,:), p_out(:,:)
        INTEGER (KIND=KIND(FFTW_PATIENT)):: dir, ctl
        TYPE(C_PTR) :: RES
        INTEGER:: L, Nf(1)
        INTEGER(C_INT), PARAMETER :: ONE = 1
        L=SIZE(p_in,1)
        Nf(1)=SIZE(p_in,2)
        RES = fftw_plan_many_dft(ONE, Nf, L, p_in, Nf,&
            L, ONE, p_out, Nf, L, ONE,  dir, ctl)
    ENDFUNCTION

    FUNCTION CREATE_FFTW_PLAN_MANY_CONTIGUOUS(p_in, p_out, dir, ctl) RESULT(RES)
        COMPLEX(DP), POINTER, INTENT(IN) :: p_in(:,:), p_out(:,:)
        INTEGER (KIND=KIND(FFTW_PATIENT)):: dir, ctl
        TYPE(C_PTR) :: RES
        INTEGER:: L, Nf(1)
        INTEGER(C_INT), PARAMETER :: ONE = 1
        L=SIZE(p_in,2)
        Nf(1)=SIZE(p_in,1)
        RES = fftw_plan_many_dft(ONE, Nf, L, p_in, Nf,&
            ONE, L, p_out, Nf, ONE, L,  dir, ctl)
    ENDFUNCTION


    FUNCTION CREATE_DISTRIBUTED_FFT_CALCULATOR(Na, K,  Ma, mpi) RESULT(RES)
        INTEGER, INTENT(IN) :: Na, Ma, K
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE) :: RES
        INTEGER :: II(2), loc_M, loc_N
        INTEGER (C_SIZE_T) :: loc_len
        RES%mpi=mpi
        RES%Nt=Na
        RES%Mt=Ma
        RES%K=K
        II=GET_SUB_ARRAY_INDEXES(Ma, mpi%me, mpi%comm_size)    
        loc_M=II(2)-II(1)+1
        RES%Ml=loc_M
        loc_len=loc_M*Na*K
        II=GET_SUB_ARRAY_INDEXES(Na, mpi%me, mpi%comm_size)    
        loc_N=II(2)-II(1)+1
        RES%Nl=loc_N
        RES%loc_calc=CREATE_FFT_CALCULATOR_N(loc_N, Ma*K, loc_len)
        CALL C_F_POINTER(RES%loc_calc%c_data, RES%buff, [loc_N, Ma, K])
        CALL C_F_POINTER(RES%loc_calc%c_work, RES%buff2, [loc_N, K, Ma])
    ENDFUNCTION

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_GENERAL(F, calc, dir)
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(IN) :: calc
        COMPLEX(DP), INTENT(INOUT) :: F(calc%Nt, calc%K, calc%Ml)
        INTEGER, INTENT(IN) :: dir
        CALL CALC_FFT_DISTRIBUTED_INPUT_PROP(calc%K, calc%K, &
            F, calc, dir, AS_IS)
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_GENERAL2(F, calc, dir)
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(IN) :: calc
        COMPLEX(DP), INTENT(INOUT) :: F(:, :)
        INTEGER, INTENT(IN) :: dir
        IF (calc%K==1 .AND. calc%Nt == SIZE(F,1) &
            & .AND. calc%Ml == SIZE(F,2)) THEN
            CALL CALC_FFT_DISTRIBUTED_INPUT_PROP(calc%K, calc%K, &
                F, calc, dir, AS_IS)
        ELSE
            CALL FINALIZE_GEMMIE()
            STOP "INCONSISTENSY IN INPUT FOR DISTRIBUTED FFT "
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_PROP(Kin, Kout, F, calc, dir, prop, F_out)
        INTEGER, INTENT(IN) :: Kin, Kout
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(IN) :: calc
        COMPLEX(DP), INTENT(INOUT) :: F(calc%Nt, MAX(Kin, Kout), calc%Ml)
        !!! NOTE !!! F at in is F(calc%Nt, Kin, calc%Ml) at out F(calc%Nt, Kout, calc%Ml)!!!
        INTEGER, INTENT(IN) :: dir, prop
        COMPLEX(DP), OPTIONAL, INTENT(INOUT) ::  F_out(calc%Nt, Kout, calc%Ml)
        INTEGER :: I

        IF ( Kin == 1 .AND. Kout == 1 .AND. prop /= AS_IS ) THEN  !for IE KERNEL

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(calc%Nt, calc%Ml, F, calc%mpi,&
                calc%buff2, calc%Nl,&
                calc%Mt, calc%buff)

            CALL CALC_FFT_PROP(calc%loc_calc,  prop, dir)

            IF ( .NOT. PRESENT(F_out)) THEN 
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(calc%Nl, calc%Mt, &
                    calc%buff, calc%mpi,  calc%buff2,&
                    calc%Nt, calc%Ml,  F )
            ELSE
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(calc%Nl, calc%Mt, &
                    calc%buff, calc%mpi,  calc%buff2,&
                    calc%Nt, calc%Ml,  F_out )
            ENDIF

        ELSEIF ( Kin == 1 .AND. Kout == 2 ) THEN ! FWD for E field

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(calc%Nt, calc%Ml, F, calc%mpi,&
                calc%buff2, calc%Nl,&
                calc%Mt, calc%buff)


            CALL CALC_FFT_PROP(calc%loc_calc,  prop, dir)

#ifndef pack_mult                                 
            DO I=1, calc%Mt
                calc%buff2(:, 1, I) = calc%buff(:, I, 1)
                calc%buff2(:, 2, I) = calc%buff(:, I, 2)
            ENDDO

#else                                 

            DO I=1, calc%Mt
                calc%buff2(:,  1, I) = calc%buff(:,  I, 1)
            ENDDO
            calc%buff2(:, 2 , 1)=C_ZERO
            DO I=2, calc%Mt
                calc%buff2(:,  2, I) = calc%buff(:,  calc%Mt-I+2, 2)
            ENDDO
#endif
            IF ( .NOT. PRESENT(F_out)) THEN 
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(calc%Nl*Kout, calc%Mt, &
                    calc%buff2, calc%mpi, calc%buff,&
                    calc%Nt, Kout*calc%Ml, F )
            ELSE
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(calc%Nl*Kout, calc%Mt, &
                    calc%buff2, calc%mpi, calc%buff,&
                    calc%Nt, Kout*calc%Ml, F_out )
            ENDIF
        ELSEIF ( Kin == 2 .AND. Kout == 1 ) THEN ! BWD for E field


            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(calc%Nt, Kin*calc%Ml, F, calc%mpi,&
                calc%buff, calc%Nl*calc%K, calc%Mt, &
                calc%buff2)
#ifndef pack_mult                                 
            DO I=1, calc%Mt
                calc%buff(:,  I, 1) = calc%buff2(:, 1,  I)
                calc%buff(:,  I, 2) = calc%buff2(:, 2,  I)
            ENDDO
#else
            DO I=1, calc%Mt
                calc%buff(:,  I, 1) = calc%buff2(:,  1, I)
            ENDDO
            calc%buff(:, 1 , 2)=C_ZERO
            DO I=2, calc%Mt
                calc%buff(:,  calc%Mt-I+2, 2) = calc%buff2(:, 2, I)
            ENDDO
#endif
            CALL CALC_FFT_PROP(calc%loc_calc,  prop, dir)

            IF ( .NOT. PRESENT(F_out)) THEN 
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(calc%Nl, calc%Mt, &
                    calc%buff, calc%mpi,  calc%buff2,&
                    calc%Nt, calc%Ml,  F )
            ELSE
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(calc%Nl, calc%Mt, &
                    calc%buff, calc%mpi,  calc%buff2,&
                    calc%Nt, calc%Ml,  F_out )
            ENDIF

        ELSEIF (Kin == Kout .AND. prop == AS_IS .AND. Kin == calc%K  ) THEN  ! More or less general case

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(calc%Nt, Kin*calc%Ml, F, calc%mpi,&
                calc%buff2, calc%Nl,&
                calc%loc_calc%Nf,  calc%buff)


            CALL CALC_FFT_PROP(calc%loc_calc,  prop, dir)

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(calc%Nl, calc%loc_calc%Nf, &
                calc%buff, calc%mpi, calc%buff2, &
                calc%Nt, Kout*calc%Ml, F )

        ENDIF

    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_PROP(calc,  prop, dir)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(IN) :: calc
        INTEGER, INTENT(IN) :: prop, dir

        INTEGER :: I
        COMPLEX(DP) :: tmp(calc%L), t
        IF (calc%L<=0) RETURN 
        SELECT CASE(prop)
        CASE( SET_ZEROS)
            DO I=calc%Nf/2+1, calc%Nf
                calc%F(:, I)=C_ZERO
            ENDDO
            CALL CALC_FFT(calc, dir)
            RETURN
        CASE( SET_SYMM)
            calc%F(:, calc%Nf/2+1)=C_ZERO
            DO I=calc%Nf/2+2, calc%Nf
                calc%F(:, I)=calc%F(:, calc%Nf-I+2)
            ENDDO
        CASE( SET_ASYM)
            calc%F(:, calc%Nf/2+1)=C_ZERO
            DO I=calc%Nf/2+2, calc%Nf
                calc%F(:, I)=-calc%F(:, calc%Nf-I+2)
            ENDDO
        CASE (AS_IS)
            CALL CALC_FFT(calc, dir)
            RETURN
        CASE DEFAULT
            CALL FINALIZE_GEMMIE()
            STOP 10
        ENDSELECT
        CALL fftw_execute_dft(calc%plan(dir), calc%F, calc%work)
        tmp=calc%work(:, calc%Nf/2+1)

        t=2*MODULO(calc%Nf/2+1, 2)-C_ONE

        IF (dir==FFT_FWD) THEN
            DO I=1, calc%Nf/2
                calc%F(:,I)=calc%work(:,I)-t*tmp
                t=-t
            ENDDO
        ELSE
            DO I=1, calc%Nf/2
                calc%F(:,I)=(calc%work(:,I)-t*tmp)/calc%Nf
                t=-t
            ENDDO
        ENDIF


    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_PROP_IN_PLACE(F, calc,  prop, dir)
        COMPLEX(DP), INTENT(INOUT) :: F(1:, 1:)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: prop, dir

        INTEGER :: I
        COMPLEX(DP) :: tmp(calc%L), t

        IF (calc%L<=0) RETURN 
        DO I=1, calc%Nf/2
            calc%F(:, I)=F(:, I)
        ENDDO

        SELECT CASE(prop)
        CASE( SET_ZEROS)

            DO I=calc%Nf/2+2, calc%Nf
                calc%F(:, I)=C_ZERO
            ENDDO


        CASE( SET_SYMM)

            calc%F(:, calc%Nf/2+1)=C_ZERO
            DO I=calc%Nf/2+2, calc%Nf
                calc%F(:, I)=calc%F(:, calc%Nf-I+2)
            ENDDO

        CASE( SET_ASYM)

            calc%F(:, calc%Nf/2+1)=C_ZERO
            DO I=calc%Nf/2+2, calc%Nf
                calc%F(:, I)=-calc%F(:, calc%Nf-I+2)
            ENDDO

        CASE (AS_IS)

            DO I=calc%Nf/2+1, calc%NF
                calc%F(:, I)=F(:, I)
            ENDDO

        CASE DEFAULT
            CALL FINALIZE_GEMMIE()
            STOP 10
        ENDSELECT

        CALL fftw_execute_dft(calc%plan(dir), calc%F, calc%work)
        IF (prop==AS_IS .OR. prop == SET_ZEROS) THEN
            IF (dir==FFT_FWD) THEN
                DO I=1, calc%Nf 
                    F(:,I)=calc%work(:,I)
                ENDDO
            ELSE
                DO I=1, calc%Nf 
                    F(:,I)=calc%work(:,I)/calc%Nf
                ENDDO
            ENDIF
        ELSE            
            tmp=calc%work(:, calc%Nf/2+1)
            t=C_ONE
            IF (dir==FFT_FWD) THEN
                DO I=1, calc%Nf/2
                    F(:,I)=calc%work(:,I)-t*tmp
                    t=-t
                ENDDO
            ELSE
                DO I=1, calc%Nf/2
                    F(:,I)=(calc%work(:,I)-t*tmp)/calc%Nf
                    t=-t
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE
    SUBROUTINE CALC_FFT_PROP_OUT_PLACE(F, calc,  prop, dir, res)
        COMPLEX(DP), INTENT(IN) :: F(1:, 1:)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: prop, dir
        COMPLEX(DP), INTENT(OUT) :: res(1:, 1:)

        INTEGER :: I
        COMPLEX(DP) :: tmp(calc%L), t

        IF (calc%L<=0) RETURN 
        DO I=1, calc%Nf/2
            calc%F(:, I)=F(:, I)
        ENDDO

        SELECT CASE(prop)
        CASE( SET_ZEROS)

            DO I=calc%Nf/2+2, calc%Nf
                calc%F(:, I)=C_ZERO
            ENDDO


        CASE( SET_SYMM)

            calc%F(:, calc%Nf/2+1)=C_ZERO
            DO I=calc%Nf/2+2, calc%Nf
                calc%F(:, I)=calc%F(:, calc%Nf-I+2)
            ENDDO

        CASE( SET_ASYM)

            calc%F(:, calc%Nf/2+1)=C_ZERO
            DO I=calc%Nf/2+2, calc%Nf
                calc%F(:, I)=-calc%F(:, calc%Nf-I+2)
            ENDDO

        CASE (AS_IS)

            DO I=calc%Nf/2+1, calc%NF
                calc%F(:, I)=F(:, I)
            ENDDO

        CASE DEFAULT
            CALL FINALIZE_GEMMIE()
            STOP 10
        ENDSELECT

        CALL fftw_execute_dft(calc%plan(dir), calc%F, calc%work)
        IF (prop==AS_IS .OR. prop == SET_ZEROS) THEN
            IF (dir==FFT_FWD) THEN
                DO I=1, calc%Nf 
                    res(:,I)=calc%work(:,I)
                ENDDO
            ELSE
                DO I=1, calc%Nf 
                    res(:,I)=calc%work(:,I)/calc%Nf
                ENDDO
            ENDIF
        ELSE            
            tmp=calc%work(:, calc%Nf/2+1)
            t=C_ONE
            IF (dir==FFT_FWD) THEN
                DO I=1, calc%Nf/2
                    res(:,I)=calc%work(:,I)-t*tmp
                    t=-t
                ENDDO
            ELSE
                DO I=1, calc%Nf/2
                    res(:,I)=(calc%work(:,I)-t*tmp)/calc%Nf
                    t=-t
                ENDDO
            ENDIF
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_GENERAL_IN_PLACE_2(F, calc, dir)
        COMPLEX(DP), INTENT(INOUT) :: F(:,:)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        calc%F=F
        CALL CALC_FFT_PRELOADED(calc, dir)
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_GENERAL_OUT_PLACE_2(F, calc, dir, res)
        COMPLEX(DP), INTENT(IN) :: F(:,:)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        COMPLEX(DP), INTENT(OUT) :: res(:,:)
        INTEGER:: I
        calc%F=F
        CALL fftw_execute_dft(calc%plan(dir), calc%F, calc%work)
        IF (dir==FFT_FWD) THEN
            DO I=1, calc%Nf 
                res(:,I)=calc%work(:,I)
            ENDDO
        ELSE
            DO I=1, calc%Nf 
                res(:,I)=calc%work(:,I)/calc%Nf
            ENDDO
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_PRELOADED(calc, dir)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(IN) :: calc
        INTEGER, INTENT(IN) :: dir
        INTEGER :: I
        CALL fftw_execute_dft(calc%plan(dir), calc%F, calc%work)
        IF (dir==FFT_FWD) THEN
            DO I=1, calc%Nf 
                calc%F(:,I)=calc%work(:,I)
            ENDDO
        ELSE
            DO I=1, calc%Nf 
                calc%F(:,I)=calc%work(:,I)/calc%Nf
            ENDDO
        ENDIF
    ENDSUBROUTINE



    SUBROUTINE CALC_FFT_GENERAL_IN_PLACE_N(F, calc, dir)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        COMPLEX(DP), INTENT(INOUT) :: F(calc%L, calc%Nf)
        INTEGER, INTENT(IN) :: dir
        CALL CALC_FFT(F, calc, dir)
    ENDSUBROUTINE    

    SUBROUTINE CALC_FFT_GENERAL_OUT_PLACE_N(F, calc, dir, res)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        COMPLEX(DP), INTENT(IN) :: F(calc%L, calc%Nf)
        INTEGER, INTENT(IN) :: dir
        COMPLEX(DP), INTENT(OUT) :: res(calc%L, calc%Nf)
        CALL CALC_FFT(F, calc, dir, res)
    ENDSUBROUTINE   

    SUBROUTINE CALC_FFT_FOR_LARGE_ARRAY(Na, calc, dir, prop, A) 
        INTEGER, INTENT(IN) ::Na
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(IN) :: calc
        INTEGER, INTENT(IN) :: dir, prop!ONLY AS_IS, SET_SYMM, SET_ASYM
        COMPLEX(DP), INTENT(INOUT) :: A(Na, calc%Ml)
        COMPLEX(DP) :: TMP(calc%Nt, calc%Ml)
        INTEGER:: I, J, L
        TMP=C_ZERO
        L=MIN(Na, calc%Nt)
        I=1
        DO WHILE (L>0)
            DO J=1, calc%Ml
                TMP(1:L, J)=A(I:I+L-1, J)
            ENDDO

            CALL CALC_FFT_DISTRIBUTED_INPUT_PROP(1, 1, TMP, calc, dir, prop)

            DO J=1, calc%Ml
                A(I:I+L-1, J)=TMP(1:L, J)
            ENDDO

            I=I+L
            L=MIN(Na-I-1, calc%Nt)

        ENDDO
    ENDSUBROUTINE


    SUBROUTINE DELETE_FFT_CALCULATOR(calc) 
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        IF (calc%L>0) THEN
            CALL fftw_destroy_plan(calc%plan(FFT_FWD))
            CALL fftw_destroy_plan(calc%plan(FFT_BWD))
        ENDIF
        IF (ASSOCIATED(calc%F)) THEN
            CALL fftw_free(calc%c_data)
            CALL fftw_free(calc%c_work)
            calc%F=>NULL()
            calc%work=>NULL()
        ENDIF
        calc%L=-1
        calc%Nf=-1
    ENDSUBROUTINE        
END MODULE  FFT_Module
