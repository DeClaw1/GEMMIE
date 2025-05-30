MODULE  FFT_MODULE
    USE PRECISION_CONTROL_MODULE
    USE MPI_UTILITIES_MODULE
    USE ALIGNED_MEMORY_MANAGER
    USE FFT_CTL_MODULE
    IMPLICIT NONE
    PRIVATE

    INCLUDE 'fftw3.f03'


    INTEGER(KIND(FFTW_PATIENT)), PARAMETER  :: FFT_PAT=IOR(FFTW_PATIENT,FFTW_DESTROY_INPUT )
    INTEGER(KIND(FFTW_PATIENT)), PARAMETER  :: FFT_MEA=IOR(FFTW_MEASURE,FFTW_DESTROY_INPUT )
    INTEGER(KIND(FFTW_PATIENT)), PARAMETER  :: FFT_EST=IOR(FFTW_ESTIMATE,FFTW_DESTROY_INPUT )
    INTEGER(KIND(FFTW_PATIENT)), PARAMETER  :: FFT_CTL=FFT_MEA!FFTW_ESTIMATE!FFT_PAT! FFT_MEA


    TYPE FFT_CALCULATOR_TYPE ! 1D FFT 
        TYPE(C_PTR) :: plan(FFT_FWD:FFT_BWD)
        TYPE(C_PTR) :: c_data, c_work
        INTEGER :: L = - 1 !number of sequencies for FFT 
        INTEGER :: Nf = - 1 !length of FFT transform
        COMPLEX(DP), POINTER :: F(:,:)=>NULL() !F(L, Nf)
        COMPLEX(DP), POINTER :: work(:,:)=>NULL()!F(L,Nf)
    ENDTYPE
    
    TYPE FFT_CALCULATOR_3D_TYPE ! 1D FFT 
        TYPE(C_PTR) :: plan(FFT_FWD:FFT_BWD)
        TYPE(C_PTR) :: c_data, c_work
        INTEGER :: Nx, Ny, Nz, L=0 
        COMPLEX(DP), POINTER :: F(:, :, :)=>NULL() !F(Nx, Ny, Nz)
        COMPLEX(DP), POINTER :: work(:, :, :)=>NULL()!work(Nx, Ny, Nz)
    ENDTYPE


    TYPE DISTRIBUTED_FFT_CALCULATOR_TYPE
        INTEGER :: Nt=-1 ! For distributed array at input A(Nt,:;mpi%comm_size)
        TYPE (MPI_STATE_TYPE) :: mpi
        TYPE (FFT_CALCULATOR_TYPE) :: loc_calc
    ENDTYPE 

    INTERFACE CALC_FFT
        MODULE PROCEDURE CALC_FFT_PRELOADED
        MODULE PROCEDURE CALC_FFT_GENERAL_IN_PLACE_1
        MODULE PROCEDURE CALC_FFT_GENERAL_IN_PLACE_2
        MODULE PROCEDURE CALC_FFT_GENERAL_OUT_PLACE_2

        MODULE PROCEDURE CALC_FFT_3D_PRELOADED
    ENDINTERFACE   

    INTERFACE CREATE_FFT_CALCULATOR 

        MODULE PROCEDURE CREATE_FFT_CALCULATOR_N
        MODULE PROCEDURE CREATE_FFT_CALCULATOR_2
        MODULE PROCEDURE CREATE_FFT_CALCULATOR_1
        
        MODULE PROCEDURE CREATE_FFT_CALCULATOR_3D

    ENDINTERFACE   

    INTERFACE DELETE_FFT_CALCULATOR
        MODULE PROCEDURE DELETE_FFT_CALCULATOR_LOCAL
        MODULE PROCEDURE DELETE_FFT_CALCULATOR_MPI
        MODULE PROCEDURE DELETE_FFT_CALCULATOR_3D
    ENDINTERFACE

    INTERFACE DEALLOCATE_FFT_BUFFERS
        MODULE PROCEDURE DEALLOCATE_FFT_BUFFERS_LOCAL 
        MODULE PROCEDURE DEALLOCATE_FFT_BUFFERS_MPI
    ENDINTERFACE

    INTERFACE CALC_FFT_REPACK
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_OUT_PLACE_REPACK_1_2
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_OUT_PLACE_REPACK_2_1
    ENDINTERFACE

    INTERFACE CALC_FFT_IN_PLACE
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_IN_PLACE_AS_IS
        MODULE PROCEDURE CALC_FFT_DISTRIBUTED_INPUT_IN_PLACE_PROLONGATED
    ENDINTERFACE


    INTERFACE CALC_FFT_FOR_LARGE_ARRAY
        MODULE PROCEDURE CALC_FFT_FOR_LARGE_ARRAY_2
        MODULE PROCEDURE CALC_FFT_FOR_LARGE_ARRAY_3
        MODULE PROCEDURE CALC_FFT_FOR_LARGE_ARRAY_4
        MODULE PROCEDURE CALC_FFT_FOR_LARGE_ARRAY_5
        MODULE PROCEDURE CALC_FFT_FOR_LARGE_ARRAY_AS_IS_2
        MODULE PROCEDURE CALC_FFT_FOR_LARGE_ARRAY_AS_IS_3
        MODULE PROCEDURE CALC_FFT_FOR_LARGE_ARRAY_EXPLICIT
        MODULE PROCEDURE CALC_FFT_FOR_LARGE_ARRAY_NO_LOCAL_DATA
    ENDINTERFACE

    PUBLIC :: FFT_CALCULATOR_TYPE
    PUBLIC :: FFT_CALCULATOR_3D_TYPE
    PUBLIC :: DISTRIBUTED_FFT_CALCULATOR_TYPE

    PUBLIC :: CREATE_DISTRIBUTED_FFT_CALCULATOR

    PUBLIC :: CREATE_FFT_CALCULATOR
    PUBLIC :: CALC_FFT
    PUBLIC :: INIT_FFTW
    PUBLIC :: DELETE_FFT_CALCULATOR, DEALLOCATE_FFT_BUFFERS
    PUBLIC :: CALC_FFT_FOR_LARGE_ARRAY
    PUBLIC :: CALC_FFT_REPACK
    PUBLIC :: CALC_FFT_IN_PLACE



CONTAINS

    SUBROUTINE INIT_FFTW()
#ifdef USE_OPENMP
        USE OMP_LIB
        INTEGER :: N_FFTW, NT
#ifdef USE_FFTW_OPENMP
        N_FFTW=FFTW_INIT_THREADS()
        NT=OMP_GET_MAX_THREADS()
        CALL FFTW_PLAN_WITH_NTHREADS(NT);
#endif
#endif
    ENDSUBROUTINE

    SUBROUTINE CREATE_FFT_CALCULATOR_1(F, calc)
        COMPLEX(DP), INTENT(IN) :: F(:)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        CALL CREATE_FFT_CALCULATOR(1, SIZE(F), calc)
    ENDSUBROUTINE


    SUBROUTINE CREATE_FFT_CALCULATOR_2(F,  calc)
        COMPLEX(DP), INTENT(IN) :: F(:,:)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        CALL CREATE_FFT_CALCULATOR(SIZE(F,1), SIZE(F,2), calc)
    ENDSUBROUTINE


    SUBROUTINE CREATE_FFT_CALCULATOR_N(L, Nf, calc, M1)
        INTEGER, INTENT(IN) :: L, Nf
        TYPE(FFT_CALCULATOR_TYPE), INTENT(OUT) :: calc
        INTEGER (C_SIZE_T), INTENT(IN), OPTIONAL :: M1
        INTEGER (C_SIZE_T) :: M
        calc%L=L
        calc%Nf=Nf
        M=INT(L, C_SIZE_T) * INT(Nf, C_SIZE_T)
        IF (PRESENT(M1)) M=MAX(M1, M)
        IF (M>0) THEN
            CALL GET_ALIGNED_MEMORY(M, HUGE(1)/2, calc%c_data) 
            CALL GET_ALIGNED_MEMORY(M, HUGE(1)/2, calc%c_work) 

            CALL C_F_POINTER(calc%c_data, calc%F, [L, Nf])
            CALL C_F_POINTER(calc%c_work, calc%work, [L, Nf])
        ELSE
            ALLOCATE(calc%F(0,Nf), calc%work(0,Nf))
        ENDIF
        IF (L>0) THEN
            calc%F=C_ONE
            calc%work=C_ZERO
            CALL CREATE_FFTW_PLAN_MANY_INTERLEAVED(&
                &calc%F, calc%work, FFTW_FORWARD, FFT_CTL, calc%plan(FFT_FWD))
            CALL CREATE_FFTW_PLAN_MANY_INTERLEAVED(&
                &calc%F, calc%work, FFTW_BACKWARD, FFT_CTL, calc%plan(FFT_BWD))
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE CREATE_FFT_CALCULATOR_3D(S3, calc)
        INTEGER, INTENT(IN) :: S3(3)
        TYPE(FFT_CALCULATOR_3D_TYPE), INTENT(OUT) :: calc
        INTEGER (C_SIZE_T) :: M
        calc%Nx=S3(1)
        calc%Ny=S3(2)
        calc%Nz=S3(3)
        calc%L=PRODUCT(S3)
        M=INT(S3(1), C_SIZE_T) * INT(S3(2), C_SIZE_T)* INT(S3(3), C_SIZE_T)

        CALL GET_ALIGNED_MEMORY(M, HUGE(1)/2, calc%c_data) 
        CALL GET_ALIGNED_MEMORY(M, HUGE(1)/2, calc%c_work) 

        CALL C_F_POINTER(calc%c_data, calc%F, S3)
        CALL C_F_POINTER(calc%c_work, calc%work, S3)

        calc%F=C_ONE
        calc%work=C_ZERO


        calc%plan(FFT_FWD) = fftw_plan_dft_3d(&
            calc%Nz, calc%Ny, calc%Nx, &
            calc%F, calc%work, &
            FFTW_FORWARD, FFT_CTL)

        calc%plan(FFT_BWD) = fftw_plan_dft_3d(&
            calc%Nz, calc%Ny, calc%Nx, &
            calc%F, calc%work, &
            FFTW_BACKWARD, FFT_CTL)


    ENDSUBROUTINE

    SUBROUTINE CREATE_FFTW_PLAN_MANY_INTERLEAVED(p_in, p_out, dir, ctl, plan)
        COMPLEX(DP), POINTER, INTENT(IN) :: p_in(:,:), p_out(:,:)
        INTEGER (KIND=KIND(FFTW_PATIENT)):: dir, ctl
        TYPE(C_PTR) :: plan
        INTEGER:: L, Nf(1)
        INTEGER(C_INT), PARAMETER :: ONE = 1
        L=SIZE(p_in,1)
        Nf(1)=SIZE(p_in,2)

        plan = fftw_plan_many_dft(ONE, Nf, L, p_in, Nf,&
            L, ONE, p_out, Nf, L, ONE,  dir, ctl)
    ENDSUBROUTINE

    SUBROUTINE CREATE_FFTW_PLAN_MANY_CONTIGUOUS(p_in, p_out, dir, ctl, plan)
        COMPLEX(DP), POINTER, INTENT(IN) :: p_in(:,:), p_out(:,:)
        INTEGER (KIND=KIND(FFTW_PATIENT)):: dir, ctl
        TYPE(C_PTR) :: plan
        INTEGER:: L, Nf(1)
        INTEGER(C_INT), PARAMETER :: ONE = 1
        L=SIZE(p_in,2)
        Nf(1)=SIZE(p_in,1)
        plan = fftw_plan_many_dft(ONE, Nf, L, p_in, Nf,&
            ONE, L, p_out, Nf, ONE, L,  dir, ctl)
    ENDSUBROUTINE


    SUBROUTINE CREATE_DISTRIBUTED_FFT_CALCULATOR(Na,  Nf, mpi, calc)
        INTEGER, INTENT(IN) :: Na, Nf
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(OUT) :: calc
        INTEGER :: II(2),  loc_N
        calc%mpi=mpi
        calc%Nt=Na

        II=GET_SUB_ARRAY_INDEXES(Na, mpi)    
        loc_N=II(2)-II(1)+1
        CALL CREATE_FFT_CALCULATOR_N(loc_N, Nf,  calc%loc_calc)
    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_IN_PLACE_AS_IS(calc, dir, F)
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        COMPLEX(DP), INTENT(INOUT) :: F(:,:)
        INTEGER, INTENT(IN) :: dir

        IF (calc%loc_calc%L > 0) THEN
            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(F, calc%mpi, calc%loc_calc%F)

            CALL CALC_FFT_PRELOADED(calc%loc_calc, dir)

            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2(calc%loc_calc%F, calc%mpi, F )
        ELSE
            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_OUTPUT(SIZE(F,1), SIZE(F,2), F, calc%mpi)
            CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_INPUT(SIZE(F,1), SIZE(F,2), calc%mpi, F )
        ENDIF


    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_IN_PLACE_PROLONGATED(Nf_pack, calc,  dir, prolong_type ,   F)
        INTEGER, INTENT(IN) ::Nf_pack
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: prolong_type
        COMPLEX(DP), INTENT(INOUT) :: F(:,:)
        INTEGER, INTENT(IN) :: dir
        INTEGER :: I, J_shift
        COMPLEX(DP) :: tmp(calc%loc_calc%L), t
        ASSOCIATE (Nf=>calc%loc_calc%Nf)

            IF (calc%loc_calc%L > 0) THEN

                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(F, calc%mpi, calc%loc_calc%F(:,1:Nf_pack))
                J_shift=1
                IF (Nf_pack==Nf/2) THEN
                    calc%loc_calc%F(:, Nf/2+1)=C_ZERO
                    J_shift=2 
                ENDIF

                DO I=Nf_pack+J_shift, Nf
                    calc%loc_calc%F(:,I)=calc%loc_calc%F(:, Nf-I+2)*prolong_type
                ENDDO
                CALL CALC_FFT_PRELOADED(calc%loc_calc, dir)
                IF (Nf_pack==Nf/2) THEN !In case of linear convolution
                    tmp=calc%loc_calc%F(:, Nf/2+1)

                    t=2*MODULO(Nf/2+1, 2)-C_ONE

                    DO I=1, Nf/2
                        calc%loc_calc%F(:,I)=calc%loc_calc%F(:,I)-t*tmp
                        t=-t
                    ENDDO
                ENDIF

                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2(calc%loc_calc%F(:,1:Nf_pack), calc%mpi, F )
            ELSE
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_OUTPUT(SIZE(F,1), SIZE(F,2), F, calc%mpi)
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_INPUT(SIZE(F,1), SIZE(F,2), calc%mpi, F )
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_OUT_PLACE_REPACK_1_2(Nf_pack, F_in, calc,  dir, F_out, add_zeros)
        INTEGER, INTENT(IN) ::Nf_pack
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        COMPLEX(DP), INTENT(IN) :: F_in(:,:)
        INTEGER, INTENT(IN) :: dir
        LOGICAL, OPTIONAL, INTENT(IN) :: add_zeros
        COMPLEX(DP), INTENT(INOUT) :: F_out(:,:,:)

        COMPLEX(DP) :: tmp1(2, calc%loc_calc%L, Nf_pack)
        COMPLEX(DP) :: tmp2(2, SIZE(F_out,1), SIZE(F_out,3))
        INTEGER :: I, J, K
        INTEGER :: N_out, M_out
        N_out=SIZE(F_out,1)* SIZE(F_out,2)
        M_out=SIZE(F_out,3)
        ASSOCIATE (Nf=>calc%loc_calc%Nf)

            IF (calc%loc_calc%L > 0) THEN
                IF (PRESENT(add_zeros)) THEN
                    IF (add_zeros) THEN 
                        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(F_in, calc%mpi, calc%loc_calc%F(:, 1:Nf_pack))
                        DO I=Nf_pack+1, Nf
                            calc%loc_calc%F(:, I)=C_ZERO
                        ENDDO
                    ELSE
                        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(F_in, calc%mpi, calc%loc_calc%F)
                    ENDIF
                ELSE
                    CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(F_in, calc%mpi, calc%loc_calc%F)
                ENDIF


                IF (PRESENT(add_zeros))  CALL CALC_FFT_PRELOADED(calc%loc_calc, dir)


                tmp1(1, : , 1)=calc%loc_calc%F(:, 1)
                tmp1(2, :, 1)=C_ZERO 
                DO I=2, Nf_pack
                    tmp1(1, :,  I) = calc%loc_calc%F(:, I)
                    tmp1(2, :,  I) = calc%loc_calc%F(:, Nf-I+2)
                ENDDO

                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2(tmp1, calc%mpi, tmp2 )
                DO K=1, SIZE(F_out,3)
                    DO J=1,2
                        DO I=1,SIZE(F_out,1)
                            F_out(I,J,K)=tmp2(J,I,K)
                        ENDDO
                    ENDDO
                ENDDO

            ELSE
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_OUTPUT(SIZE(F_in,1), SIZE(F_in,2), F_in, calc%mpi)
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_INPUT(N_out, M_out, calc%mpi, F_out )
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_OUT_PLACE_REPACK_2_1(Nf_pack, F_in, calc,  dir, F_out, get_half)
        INTEGER, INTENT(IN) ::Nf_pack
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        COMPLEX(DP), INTENT(IN) :: F_in(:,:,:)
        INTEGER, INTENT(IN) :: dir
        LOGICAL, OPTIONAL, INTENT(IN) :: get_half
        COMPLEX(DP), INTENT(INOUT) :: F_out(:,:)

        COMPLEX(DP) :: tmp1(2, SIZE(F_in,1), SIZE(F_in,3))
        COMPLEX(DP) :: tmp2(2,calc%loc_calc%L, Nf_pack)
        INTEGER :: I, J, K
        INTEGER :: N_in, M_in 
        N_in=SIZE(F_in,1)*SIZE(F_in,2)
        M_in=SIZE(F_in,3)

        DO K=1, SIZE(F_in,3)
            DO I=1, SIZE(F_in,1)
                DO J=1,2
                    tmp1(J,I, K)=F_in(I,J, K)
                ENDDO
            ENDDO
        ENDDO

        ASSOCIATE (Nf=>calc%loc_calc%Nf)
            IF (calc%loc_calc%L > 0) THEN

                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(tmp1, calc%mpi, tmp2)


                DO I=2, Nf_pack
                    calc%loc_calc%F(:, I)     = tmp2(1, :, I) 
                    calc%loc_calc%F(:, Nf-I+2)= tmp2(2, :, I) 
                ENDDO

                calc%loc_calc%F(:, 1)=tmp2(1,:, 1)
                IF (PRESENT(get_half)) THEN
                    IF (get_half) calc%loc_calc%F(:,Nf/2+1)=C_ZERO 
                    CALL CALC_FFT_PRELOADED(calc%loc_calc, dir)
                    IF (get_half) THEN
                        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2(calc%loc_calc%F(:, 1:Nf_pack), calc%mpi, F_out )
                    ELSE
                        CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2(calc%loc_calc%F, calc%mpi,F_out )
                    ENDIF
                ENDIF
            ELSE
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1( tmp1, calc%mpi)
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_INPUT(SIZE(F_out,1),SIZE(F_out,2), calc%mpi, F_out )
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_OUT_PLACE_ADD_ZEROS(F_in, calc,  dir,  F_out)
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        COMPLEX(DP), INTENT(IN) :: F_in(:,:)
        INTEGER, INTENT(IN) :: dir
        COMPLEX(DP), INTENT(INOUT) :: F_out(:,:)
        INTEGER :: I
        INTEGER :: N_out, M_out
        N_out=SIZE(F_out,1)
        M_out=SIZE(F_out,2)

        ASSOCIATE (Nf=>calc%loc_calc%Nf)

            IF (calc%loc_calc%L > 0) THEN
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(F_in, calc%mpi, calc%loc_calc%F(:,1:Nf/2))
                DO I=Nf/2, Nf
                    calc%loc_calc%F(:, I)=C_ZERO
                ENDDO
                CALL CALC_FFT_PRELOADED(calc%loc_calc, dir)

                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2(calc%loc_calc%F, calc%mpi, F_out )
            ELSE
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_OUTPUT(SIZE(F_in,1), SIZE(F_in,2), F_in, calc%mpi)
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_INPUT(SIZE(F_out,1),SIZE(F_out,2), calc%mpi, F_out )
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_DISTRIBUTED_INPUT_OUT_PLACE_GET_HALF(F_in, calc,  dir, F_out)
        COMPLEX(DP), INTENT(IN) :: F_in(:,:)
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        COMPLEX(DP), INTENT(INOUT) :: F_out(:,:)

        ASSOCIATE (Nf=>calc%loc_calc%Nf)
            IF (calc%loc_calc%L > 0) THEN

                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1(F_in, calc%mpi, calc%loc_calc%F)

                CALL CALC_FFT_PRELOADED(calc%loc_calc, dir)
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2(calc%loc_calc%F(:, 1:Nf/2), calc%mpi, F_out )
            ELSE
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_2_1_NO_LOCAL_OUTPUT(SIZE(F_in,1), SIZE(F_in,2), F_in, calc%mpi)
                CALL DISTRIBUTED_TRANSPOSE_COMPLEX_1_2_NO_LOCAL_INPUT(SIZE(F_out,1),SIZE(F_out,2), calc%mpi, F_out )
            ENDIF

        END ASSOCIATE

    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_GENERAL_IN_PLACE_1(F, calc, dir)
        COMPLEX(DP), INTENT(INOUT) :: F(:)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        calc%F(1,:)=F
        CALL CALC_FFT_PRELOADED(calc, dir)
        F=calc%F(1,:)
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_GENERAL_IN_PLACE_2(F, calc, dir)
        COMPLEX(DP), INTENT(INOUT) :: F(:,:)
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        calc%F=F
        CALL CALC_FFT_PRELOADED(calc, dir)
        F=calc%F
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
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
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

    SUBROUTINE CALC_FFT_3D_PRELOADED(calc, dir)
        TYPE(FFT_CALCULATOR_3D_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        INTEGER :: I
        CALL fftw_execute_dft(calc%plan(dir), calc%F, calc%work)
        IF (dir==FFT_FWD) THEN
            calc%F=calc%work
        ELSE
            calc%F=calc%work/calc%L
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

    SUBROUTINE CALC_FFT_FOR_LARGE_ARRAY_2(calc, dir, prolong_type, A) 
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir, prolong_type
        COMPLEX(DP), INTENT(INOUT) :: A(:, :)
        INTEGER  :: Na, Nf_loc
        Na=SIZE(A,1)
        Nf_loc=SIZE(A,2)
        CALL CALC_FFT_FOR_LARGE_ARRAY_EXPLICIT(Na, Nf_loc, calc, dir, prolong_type, A) 
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_FOR_LARGE_ARRAY_3(calc, dir, prolong_type, A) 
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir, prolong_type
        COMPLEX(DP), INTENT(INOUT) :: A(:, :, :)
        INTEGER  :: Na, Nf_loc
        Na=SIZE(A,1)*SIZE(A,2)
        Nf_loc=SIZE(A,3)
        CALL CALC_FFT_FOR_LARGE_ARRAY_EXPLICIT(Na, Nf_loc, calc, dir, prolong_type, A) 
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_FOR_LARGE_ARRAY_4(calc, dir, prolong_type, A) 
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir, prolong_type
        COMPLEX(DP), INTENT(INOUT) :: A(:, :, :, :)
        INTEGER  :: Na, Nf_loc
        Nf_loc=SIZE(A,4)
        Na=PRODUCT(SHAPE(A))/Nf_loc
        CALL CALC_FFT_FOR_LARGE_ARRAY_EXPLICIT(Na, Nf_loc, calc, dir, prolong_type, A) 
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_FOR_LARGE_ARRAY_5(calc, dir, prolong_type, A) 
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir, prolong_type
        COMPLEX(DP), INTENT(INOUT) :: A(:, :, :, :, :)
        INTEGER  :: Na, Nf_loc
        Nf_loc=SIZE(A, 5)
        Na=PRODUCT(SHAPE(A))/Nf_loc
        CALL CALC_FFT_FOR_LARGE_ARRAY_EXPLICIT(Na, Nf_loc, calc, dir, prolong_type, A) 
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_FOR_LARGE_ARRAY_AS_IS_2(calc, dir, A) 
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        COMPLEX(DP), INTENT(INOUT) :: A(:, :)
        INTEGER  :: Na, Nf_loc
        Na=SIZE(A,1)
        Nf_loc=SIZE(A,2)
        CALL CALC_FFT_FOR_LARGE_ARRAY_EXPLICIT(Na, Nf_loc, calc, dir, AS_IS, A) 
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_FOR_LARGE_ARRAY_AS_IS_3(calc, dir, A) 
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir
        COMPLEX(DP), INTENT(INOUT) :: A(:, :, :)
        INTEGER  :: Na, Nf_loc
        Na=SIZE(A,1)*SIZE(A,2)
        Nf_loc=SIZE(A,3)
        CALL CALC_FFT_FOR_LARGE_ARRAY_EXPLICIT(Na, Nf_loc, calc, dir, AS_IS, A) 
    ENDSUBROUTINE


    SUBROUTINE CALC_FFT_FOR_LARGE_ARRAY_EXPLICIT(Na, Nf_loc, calc, dir, prolong_type, A) 
        INTEGER, INTENT(IN) :: Na, Nf_loc
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir, prolong_type
        COMPLEX(DP), INTENT(INOUT) :: A(Na, Nf_loc)
        COMPLEX(DP) :: TMP(calc%Nt, SIZE(A,2))
        INTEGER:: I, J, L, Nf_pack(1)
        TMP=C_ZERO
        Nf_pack(1)=Nf_loc
        CALL GET_ARRAY_SUM(Nf_pack, calc%mpi%comm)
        L=MIN(Na, calc%Nt)
        I=1
        DO WHILE (L>0)
            DO J=1, Nf_loc
                TMP(1:L, J)=A(I:I+L-1, J)
            ENDDO

            CALL CALC_FFT_IN_PLACE(Nf_pack(1), calc, dir, prolong_type, TMP)

            DO J=1, Nf_loc
                A(I:I+L-1, J)=TMP(1:L, J)
            ENDDO

            I=I+L
            L=MIN(Na-I+1, calc%Nt)

        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALC_FFT_FOR_LARGE_ARRAY_NO_LOCAL_DATA(Na, calc, dir, prolong_type) 
        INTEGER, INTENT(IN) :: Na
        TYPE (DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER, INTENT(IN) :: dir, prolong_type
        INTEGER:: I,  L, Nf_pack(1)
        COMPLEX(DP) :: TMP(0,0)
        Nf_pack(1)=0
        CALL GET_ARRAY_SUM(Nf_pack, calc%mpi%comm)
        L=MIN(Na, calc%Nt)
        I=1
        DO WHILE (L>0)
            CALL CALC_FFT_IN_PLACE(Nf_pack(1), calc, dir, prolong_type, TMP)
            I=I+L
            L=MIN(Na-I-1, calc%Nt)
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE DELETE_FFT_CALCULATOR_LOCAL(calc) 
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        IF (calc%L>0) THEN
            CALL fftw_destroy_plan(calc%plan(FFT_FWD))
            CALL fftw_destroy_plan(calc%plan(FFT_BWD))
        ENDIF
        CALL DEALLOCATE_FFT_BUFFERS(calc)
    ENDSUBROUTINE       
    
    SUBROUTINE DELETE_FFT_CALCULATOR_3D(calc) 
        TYPE(FFT_CALCULATOR_3D_TYPE), INTENT(INOUT) :: calc
        INTEGER :: IERROR
        IF (calc%L>0) THEN
            CALL fftw_destroy_plan(calc%plan(FFT_FWD))
            CALL fftw_destroy_plan(calc%plan(FFT_BWD))
        ENDIF
        IF (ASSOCIATED(calc%F)) THEN
            IF (SIZE(calc%F)>0) THEN
                CALL FREE_ALIGNED_MEMORY(calc%c_data, IERROR)
                CALL FREE_ALIGNED_MEMORY(calc%c_work, IERROR)
            ENDIF
            calc%F=>NULL()
            calc%work=>NULL()
        ENDIF
        calc%L=-1
    ENDSUBROUTINE       

    SUBROUTINE DEALLOCATE_FFT_BUFFERS_LOCAL(calc) 
        TYPE(FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        INTEGER :: IERROR
        IF (ASSOCIATED(calc%F)) THEN
            IF (SIZE(calc%F)>0) THEN
                CALL FREE_ALIGNED_MEMORY(calc%c_data, IERROR)
                CALL FREE_ALIGNED_MEMORY(calc%c_work, IERROR)
            ELSE
                DEALLOCATE(calc%F, calc%work)
            ENDIF
            calc%F=>NULL()
            calc%work=>NULL()
        ENDIF
        calc%L=-1
        calc%Nf=-1
    ENDSUBROUTINE       

    SUBROUTINE DELETE_FFT_CALCULATOR_MPI(calc) 
        TYPE(DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        CALL DELETE_FFT_CALCULATOR(calc%loc_calc)
        calc%Nt=-1
    ENDSUBROUTINE       

    SUBROUTINE DEALLOCATE_FFT_BUFFERS_MPI(calc) 
        TYPE(DISTRIBUTED_FFT_CALCULATOR_TYPE), INTENT(INOUT) :: calc
        CALL DEALLOCATE_FFT_BUFFERS(calc%loc_calc)
        calc%Nt=-1
    ENDSUBROUTINE        
END MODULE  
