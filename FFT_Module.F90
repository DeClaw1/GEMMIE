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
        INTEGER :: Nt, Mt !Global size of array
        INTEGER :: Ml     !A(Nt, Ml; Np)
        TYPE (MPI_STATE_TYPE) :: mpi
        TYPE (FFT_CALCULATOR_TYPE) :: loc_calc
    ENDTYPE

    TYPE DISTRIBUTED_FFT_CALCULATOR_TYPE2
        INTEGER :: Nt=-1,  Mt=-1 !Global size of array A(Nt, K, Ml; Mp)
        INTEGER :: Ml=-1  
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
        MODULE PROCEDURE CALC_FFT_GENERAL_IN_PLACE_3
        MODULE PROCEDURE CALC_FFT_GENERAL_OUT_PLACE_3
        MODULE PROCEDURE CALC_FFT_GENERAL_IN_PLACE_4
        MODULE PROCEDURE CALC_FFT_GENERAL_OUT_PLACE_4

        MODULE PROCEDURE CALC_FFT_PROP
        MODULE PROCEDURE CALC_FFT_PROP_IN_PLACE
        MODULE PROCEDURE CALC_FFT_PROP_OUT_PLACE
    ENDINTERFACE   
        
    INTERFACE CREATE_FFT_CALCULATOR 

        MODULE PROCEDURE CREATE_FFT_CALCULATOR_N
        MODULE PROCEDURE CREATE_FFT_CALCULATOR_2
        MODULE PROCEDURE CREATE_FFT_CALCULATOR_3
        MODULE PROCEDURE CREATE_FFT_CALCULATOR_4

    ENDINTERFACE   

    INTERFACE CALC_FFT_DISTRIBUTED_INPUT
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_PROP
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_GENERAL
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_GENERAL2
    ENDINTERFACE



    PUBLIC :: FFT_CALCULATOR_TYPE
    PUBLIC :: DISTRIBUTED_FFT_CALCULATOR_TYPE2
    PUBLIC :: CALC_FFT_DISTRIBUTED_INPUT
    PUBLIC :: CREATE_DISTRIBUTED_FFT_CALCULATOR2
    PUBLIC :: CREATE_FFT_CALCULATOR
    PUBLIC :: CALC_FFT
    PUBLIC :: INIT_FFTW
    PUBLIC :: DELETE_FFT_CALCULATOR
CONTAINS
    
    SUBROUTINE INIT_FFTW()
#ifdef FFTW3_MPI 
        CALL fftw_mpi_init(); 
#endif
    ENDSUBROUTINE

    FUNCTION CREATE_FFT_CALCULATOR_2(F) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: F(:,:)
        TYPE(FFT_CALCULATOR_TYPE) :: RES
        RES=CREATE_FFT_CALCULATOR(SIZE(F,1), SIZE(F,2))
    ENDFUNCTION
        
    FUNCTION CREATE_FFT_CALCULATOR_3(F) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: F(:, :, :)
        TYPE(FFT_CALCULATOR_TYPE) :: RES
        RES=CREATE_FFT_CALCULATOR(PRODUCT(SHAPE(F))/SIZE(F,3),&
                         SIZE(F,3))
    ENDFUNCTION
        
    FUNCTION CREATE_FFT_CALCULATOR_4(F) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: F(:, :, :, :)
        TYPE(FFT_CALCULATOR_TYPE) :: RES
        RES=CREATE_FFT_CALCULATOR(PRODUCT(SHAPE(F))/SIZE(F,4),&
                         SIZE(F,4))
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
        RES%c_data=fftw_alloc_complex(M)
        RES%c_work=fftw_alloc_complex(M)

        CALL C_F_POINTER(RES%c_data, RES%F, [L, Nf])
        CALL C_F_POINTER(RES%c_work, RES%work, [L, Nf])

        RES%plan(FFT_FWD)=fftw_plan_many_dft(ONE, [Nf], L, RES%F, [Nf],&
                ONE, Nf, RES%work, [Nf], ONE, Nf,  FFTW_FORWARD, FFT_CTL)

        RES%plan(FFT_BWD)=fftw_plan_many_dft(ONE, [Nf], L, RES%F, [Nf],&
                ONE, Nf, RES%work, [Nf], ONE, Nf,  FFTW_BACKWARD, FFT_CTL)
    ENDFUNCTION

    FUNCTION CREATE_DISTRIBUTED_FFT_CALCULATOR(Na, Ma, mpi) RESULT(RES)
        INTEGER, INTENT(IN) :: Na, Ma
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE) :: RES
        INTEGER :: II(2), loc_M, loc_N
        INTEGER (C_SIZE_T) :: loc_len
        RES%mpi=mpi
        RES%Nt=Na
        RES%Mt=Ma
        II=GET_SUB_ARRAY_INDEXES(Ma, mpi%me, mpi%comm_size)    
        loc_M=II(2)-II(1)+1
        RES%Ml=loc_M
        loc_len=loc_M*Na
        II=GET_SUB_ARRAY_INDEXES(Na, mpi%me, mpi%comm_size)    
        loc_N=II(2)-II(1)+1
        RES%loc_calc=CREATE_FFT_CALCULATOR_N(loc_N, Ma, loc_len)
    ENDFUNCTION

    FUNCTION CREATE_DISTRIBUTED_FFT_CALCULATOR2(Na, K,  Ma, mpi) RESULT(RES)
        INTEGER, INTENT(IN) :: Na, Ma, K
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE2) :: RES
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
        RES%loc_calc=CREATE_FFT_CALCULATOR_N(loc_N, Ma*K, loc_len)
        CALL C_F_POINTER(RES%loc_calc%c_data, RES%buff, [loc_N, Ma, K])
        CALL C_F_POINTER(RES%loc_calc%c_data, RES%buff2, [loc_N, K, Ma])
    ENDFUNCTION

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_GENERAL(F, calc, dir)
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE2), INTENT(IN) :: calc
        COMPLEX(DP), INTENT(INOUT) :: F(calc%Nt, calc%K, calc%Ml)
        INTEGER, INTENT(IN) :: dir
        CALL CALC_FFT_DISTRIBUTED_INPUT_PROP(calc%K, calc%K, &
            F, calc, dir, AS_IS)
    ENDSUBROUTINE
    
    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_GENERAL2(F, calc, dir)
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE2), INTENT(IN) :: calc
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

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_PROP(Kin, Kout, F, calc, dir, prop)
        INTEGER, INTENT(IN) :: Kin, Kout
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE2), INTENT(IN) :: calc
        COMPLEX(DP), INTENT(INOUT) :: F(calc%Nt, MAX(Kin, Kout), calc%Ml)
        !!! NOTE !!! F at in is F(calc%Nt, Kin, calc%Ml) at out F(calc%Nt, Kout, calc%Ml)!!!
        INTEGER, INTENT(IN) :: dir, prop
        COMPLEX(DP) :: TMP(calc%Ml*MAX(Kin, Kout), calc%Nt)
        INTEGER :: I
        IF ( Kin == 1 .AND. Kout == 1 .AND. prop /= AS_IS ) THEN  !for IE KERNEL
            
            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(calc%Nt, calc%Ml, F, calc%mpi,&
                                     TMP, calc%buff2, SIZE(calc%buff,1),&
                                     SIZE(calc%buff,2), calc%buff)
                                 
            CALL CALC_FFT_PROP(calc%loc_calc,  prop, dir)

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(SIZE(calc%buff,1), SIZE(calc%buff,2), &
                                    calc%buff, calc%mpi,  calc%buff2,&
                                    TMP, calc%Nt, calc%Ml,  F )

        ELSEIF ( Kin == 1 .AND. Kout == 2 ) THEN ! FWD for E field

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(calc%Nt, calc%Ml, F, calc%mpi,&
                                     TMP, calc%buff2, SIZE(calc%buff,1),&
                                     SIZE(calc%buff,2), calc%buff)

                                 
            CALL CALC_FFT_PROP(calc%loc_calc,  prop, dir)

            DO I=1, calc%Mt
                calc%buff2(:,  1, I) = calc%buff(:,  I, 1)
                calc%buff2(:,  2, I) = calc%buff(:,  I, 2)
            ENDDO

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(SIZE(calc%buff2,1), calc%loc_calc%Nf, &
                                calc%buff2, calc%mpi, calc%buff, TMP,&
                                calc%Nt, Kout*calc%Ml, F )

        ELSEIF ( Kin == 2 .AND. Kout == 1 ) THEN ! BWD for E field

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(calc%Nt, Kin*calc%Ml, F, calc%mpi,&
                                     TMP, calc%buff2, SIZE(calc%buff,1),&
                                     calc%loc_calc%Nf,  calc%buff)

            CALL CALC_FFT_PROP(calc%loc_calc,  prop, dir)

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(SIZE(calc%buff,1), SIZE(calc%buff,2), &
                                    calc%buff, calc%mpi,  calc%buff2,&
                                    TMP, calc%Nt, calc%Ml,  F )

       ELSEIF (Kin == Kout .AND. prop == AS_IS .AND. Kin == calc%K  ) THEN  ! More or less general case

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_WN(calc%Nt, Kin*calc%Ml, F, calc%mpi,&
                                     TMP, calc%buff2, SIZE(calc%buff,1),&
                                     calc%loc_calc%Nf,  calc%buff)

            CALL CALC_FFT_PROP(calc%loc_calc,  prop, dir)
            
            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_WN(SIZE(calc%buff,1), calc%loc_calc%Nf, &
                                calc%buff, calc%mpi, calc%buff2, TMP,&
                                calc%Nt, Kout*calc%Ml, F )

        ENDIF

    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_PROP(calc,  prop, dir)
            TYPE(FFT_CALCULATOR_TYPE), INTENT(IN) :: calc
            INTEGER, INTENT(IN) :: prop, dir

            INTEGER :: I
            COMPLEX(DP) :: tmp(calc%L), t 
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
          t=C_ONE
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

    SUBROUTINE CALC_FFT_GENERAL_IN_PLACE_3(F, calc, dir)
        COMPLEX(DP), INTENT(INOUT) :: F(:, :, :)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        CALL CALC_FFT_GENERAL_IN_PLACE_N(F, calc, dir)
    ENDSUBROUTINE    
    SUBROUTINE CALC_FFT_GENERAL_OUT_PLACE_3(F, calc, dir, res)
        COMPLEX(DP), INTENT(IN) :: F(:, :, :)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        COMPLEX(DP), INTENT(OUT) :: res(:, :, :)
        CALL CALC_FFT_GENERAL_OUT_PLACE_N(F, calc, dir, res)
    ENDSUBROUTINE    

    SUBROUTINE CALC_FFT_GENERAL_IN_PLACE_4(F, calc, dir)
        COMPLEX(DP), INTENT(INOUT) :: F(:, :, :, :)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        CALL CALC_FFT_GENERAL_IN_PLACE_N(F, calc, dir)
    ENDSUBROUTINE    

    SUBROUTINE CALC_FFT_GENERAL_OUT_PLACE_4(F, calc, dir, res)
        COMPLEX(DP), INTENT(IN) :: F(:, :, :, :)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        COMPLEX(DP), INTENT(OUT) :: res(:, :, :, :)
        CALL CALC_FFT_GENERAL_OUT_PLACE_N(F, calc, dir, res)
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

    SUBROUTINE DELETE_FFT_CALCULATOR(calc) 
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        CALL fftw_free(calc%c_data)
        CALL fftw_free(calc%c_work)
        calc%F=>NULL()
        calc%work=>NULL()
        CALL fftw_destroy_plan(calc%plan(FFT_FWD))
        CALL fftw_destroy_plan(calc%plan(FFT_BWD))
        calc%L=-1
        calc%Nf=-1
    ENDSUBROUTINE        
END MODULE  FFT_Module
