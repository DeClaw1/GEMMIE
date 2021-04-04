MODULE  SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
#ifdef USE_OPEN_ACC
#undef USE_OPEN_ACC
#endif
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE RADIAL_INTEGRATION_CTLS
    USE SPHERICAL_BESSEL_MODULE
    USE HORNER_SCHEME_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE RADIAL_DOUBLE_INT_INCLUDES

    USE G_SINGLE_LARGE_N_1_MODULE
    USE G_SINGLE_LARGE_N_2_MODULE
    USE G_SINGLE_LARGE_N_3_MODULE
    USE G_SINGLE_LARGE_N_4_MODULE

    USE G_SINGLE_HERMIT_1_MODULE
    USE G_SINGLE_HERMIT_2_MODULE
    USE G_SINGLE_HERMIT_3_MODULE
    USE G_SINGLE_HERMIT_4_MODULE

    USE SERIES_ASYMPTOTICS
    USE LAYERED_MEDIA_MODULE
    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE
    IMPLICIT NONE

    PRIVATE




    TYPE :: TENSOR_COMPONENT_SERIES
        INTEGER :: Nterms=-1, Nrr=-1
        INTEGER :: N_loc(2)=-1
        COMPLEX(DP), ALLOCATABLE :: S(:,:) !S(Nterms, Nrr)
        TYPE (ASYMP_CORRECTORS_TYPE), ALLOCATABLE :: A_CORR(:) !A_CORR(Nrr)
    ENDTYPE

    PUBLIC :: AT_LAYER_TOP, AT_LAYER_BOTTOM
    PUBLIC :: RECIEVER_ABOVE_SOURCE, SOURCE_ABOVE_RECIEVER, NO_TOUCH


    PUBlIC :: TENSOR_COMPONENT_SERIES, ALLOCATE_SERIES, ALLOCATE_SERIES2
    PUBLIC :: GET_INTEGRATION_COEFFS_MAIN, GET_INTEGRATION_COEFFS_IE_RR_MATCH 
    PUBLIC :: INTEGRATE_RADIAL_D2O, INTEGRATE_RADIAL_D2D
    PUBLIC :: GET_SRC_PROXIES_BND_N
    PUBLIC :: GET_INT_RECV_PROXIES_BND_N
    PUBLIC :: INTEGRATE_RADIAL_D2O_SINGLE_TERM
    PUBLIC :: SITE_TO_SITE_RADIAL_D2O_SINGLE_TERM

CONTAINS

    SUBROUTINE ALLOCATE_SERIES(Nterms, Nrr, S)
        INTEGER, INTENT(IN) :: Nterms, Nrr
        TYPE( TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: S
        ALLOCATE(S%S(Nterms, Nrr))
        ALLOCATE(S%A_CORR( Nrr))
        S%S=C_ZERO
        S%Nterms=Nterms
        S%N_loc=[1, Nterms]
        S%Nrr=Nrr
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_SERIES2(Nterms, Nrr, N2, S)
        INTEGER, INTENT(IN) :: Nterms, N2(2), Nrr
        TYPE( TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: S
        ALLOCATE(S%S(N2(1):N2(2), Nrr))
        ALLOCATE(S%A_CORR( Nrr))
        S%S=C_ZERO
        S%Nterms=Nterms
        S%N_loc=N2
        S%Nrr=Nrr
    ENDSUBROUTINE



#ifdef USE_OPENMP
    FUNCTION GET_INTEGRATION_COEFFS_MAIN(z,s, N) RESULT(RES)
#else
    PURE FUNCTION GET_INTEGRATION_COEFFS_MAIN(z,s, N) RESULT(RES)
#endif
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN):: N(2)
        COMPLEX(DP)::RES(4, 3, N(1):N(2))
        INTEGER::K, I, K1, K2, N1, N2
        K=MAX_HERMIT_N_SMOOTH(s)
        RES=C_ZERO
        K1=MIN(K, N(2))
        K2=MAX(K+1, N(1))
#ifdef TRUNCATED_SERIES
        K1=N(2)
        K2=N(2)+1
#endif
        N1=N(1)
        N2=N(2)



#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
        !$OMP DO SCHEDULE(GUIDED)
#endif
#ifdef USE_OPEN_ACC
        !$ACC ENTER DATA CREATE(RES) COPYIN(z,s)
        !$ACC KERNELS PRESENT(RES, z, s) 
        !$ACC LOOP INDEPENDENT PRIVATE(TMP) 
#endif
        DO I=N1, K1
           RES(:,:,I)=GET_Q_COEFFS_SMALL_SN_MAIN(z,s,I)
        ENDDO
#ifdef USE_OPEN_ACC
        !$ACC END LOOP
        !$ACC LOOP INDEPENDENT PRIVATE(TMP) 
#endif

#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
        !$OMP ENDDO
        !$OMP DO SCHEDULE(GUIDED)
#endif
        DO I=K2, N2
            RES(:,:,I)=GET_Q_COEFFS_LARGE_N_MAIN(z,s,I)
        ENDDO
#ifdef USE_OPEN_ACC
        !$ACC END LOOP
        !$ACC END KERNELS
        !$ACC UPDATE HOST(RES)
#endif

#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
        !$OMP ENDDO
        !$OMP ENDPARALLEL
#endif
    ENDFUNCTION


    PURE FUNCTION GET_Q_COEFFS_LARGE_N_MAIN(z,s,n) RESULT(RES)
        !$ACC ROUTINE SEQ
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::zz(2)
        COMPLEX(DP)::RES(4,3)
        zz=[(C_ONE-s)*z,z]

        RES(1:2,1)=GET_Q_F_COEFFS_LARGE_N_TP_1(zz,n)
        RES(3:4,1)=GET_Q_DER_COEFFS_LARGE_N_TP_1(zz,n)

        RES(1:2,2)=GET_Q_F_COEFFS_LARGE_N_TP_2(zz,n)
        RES(3:4,2)=GET_Q_DER_COEFFS_LARGE_N_TP_2(zz,n)

        RES(1:2,3)=GET_Q_F_COEFFS_LARGE_N_TP_3(zz,n)
        RES(3:4,3)=GET_Q_DER_COEFFS_LARGE_N_TP_3(zz,n)


    CONTAINS

        INCLUDE  'include/Radial/Single/SINGLE_LARGE_N_1_INC.F90'
        INCLUDE  'include/Radial/Single/SINGLE_LARGE_N_2_INC.F90'
        INCLUDE  'include/Radial/Single/SINGLE_LARGE_N_3_INC.F90'

    ENDFUNCTION

    PURE FUNCTION GET_Q_COEFFS_SMALL_SN_MAIN(z,s,n) RESULT(RES)
        !$ACC ROUTINE SEQ
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(4,3)
        COMPLEX(DP)::s1,s2,z1,z2,U2(2),V2(2)
        z1=(C_ONE-s)*z
        s1=-s/(C_ONE-s)
        s2=s
        z2=z
        V2=n*(n+C_ONE)*[s1,s2]**2
        U2=[s1*z1,s2*z2]**2
        INCLUDE 'include/Radial/Single/SINGLE_SMALL_SN_1_INC.F90'
        INCLUDE 'include/Radial/Single/SINGLE_SMALL_SN_2_INC.F90'
        INCLUDE 'include/Radial/Single/SINGLE_SMALL_SN_3_INC.F90'
    ENDFUNCTION

#ifndef USE_OPENMP
    PURE FUNCTION GET_INTEGRATION_COEFFS_IE_RR_MATCH(z,s, N) RESULT(RES)
#else
    FUNCTION GET_INTEGRATION_COEFFS_IE_RR_MATCH(z,s, N) RESULT(RES)
#endif
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN):: N(2)
        COMPLEX(DP)::RES(4, N(1):N(2))
        INTEGER::K, I, K1, K2, N1, N2
        K=MAX_HERMIT_N_SINGULARITY(s)
        RES=C_ZERO
        K1=MIN(K, N(2))
        K2=MAX(K+1, N(1))
#ifdef TRUNCATED_SERIES
        K1=N(2)
        K2=N(2)+1
#endif
        N1=N(1)
        N2=N(2)
#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
        !$OMP DO SCHEDULE(GUIDED)
#endif
#ifdef USE_OPEN_ACC
        !$ACC ENTER DATA CREATE(RES) COPYIN(z,s)
        !$ACC KERNELS PRESENT(RES, z, s) 
        !$ACC LOOP INDEPENDENT
#endif 
        DO I=N1, K1
            RES(:,I)=GET_Q_COEFFS_SMALL_SN_IE_RR_MATCH(z,s,I)
        ENDDO
#ifdef USE_OPEN_ACC
        !$ACC END LOOP
        !$ACC LOOP INDEPENDENT
#endif
#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
        !$OMP ENDDO
        !$OMP DO SCHEDULE(GUIDED)
#endif
        DO I= K2, N2
            RES(:,I)=GET_Q_COEFFS_LARGE_N_IE_RR_MATCH(z,s,I)
        ENDDO
#ifdef USE_OPEN_ACC
        !$ACC END LOOP
        !$ACC END KERNELS
        !$ACC UPDATE HOST(RES)
#endif

#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
        !$OMP ENDDO
        !$OMP ENDPARALLEL
#endif
    ENDFUNCTION


    PURE FUNCTION GET_Q_COEFFS_LARGE_N_IE_RR_MATCH(z,s,n) RESULT(RES)
        !$ACC ROUTINE SEQ
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::zz(2)
        COMPLEX(DP)::RES(4)
        zz=[(C_ONE-s)*z,z]


        RES(1:2)=GET_Q_F_COEFFS_LARGE_N_TP_4(zz,n)
        RES(3:4)=GET_Q_DER_COEFFS_LARGE_N_TP_4(zz,n)

    CONTAINS

        INCLUDE  'include/Radial/Single/SINGLE_LARGE_N_4_INC.F90'

    ENDFUNCTION

    PURE FUNCTION GET_Q_COEFFS_SMALL_SN_IE_RR_MATCH(z,s,n) RESULT(C)
        !$ACC ROUTINE
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::C(4)
        COMPLEX(DP)::RES(4, 4:4)
        COMPLEX(DP)::s1,s2,z1,z2,U2(2),V2(2)
        z1=(C_ONE-s)*z
        s1=-s/(C_ONE-s)
        s2=s
        z2=z
        V2=n*(n+C_ONE)*[s1,s2]**2
        U2=[s1*z1,s2*z2]**2
        !    TO USE THE SAME TEMPLATE FOR ALL SINGLE_SMALL_SN includes
        INCLUDE 'include/Radial/Single/SINGLE_SMALL_SN_4_INC.F90'
        C=RES(:,4)
    ENDFUNCTION

    SUBROUTINE INTEGRATE_RADIAL_D2D(rad_op, I_src, I_recv, J_rs,  mpi, SERIES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_recv, I_src, J_rs
        TYPE(MPI_STATE_TYPE) , INTENT(IN) :: mpi
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(RC_E_LP:RC_E_RR)
        COMPLEX(DP), ALLOCATABLE :: A_src(:,:,:)
        COMPLEX(DP), ALLOCATABLE :: A_recv(:, :,:)
        INTEGER ::  N(2)

        IF (I_src==I_recv) THEN
            CALL LOGGER_ERROR("UNSUPPORTED LAYERS COMBINATION FOR D2D")
            CALL PRINTF_ERR("I_src: ", I_src)
            CALL PRINTF_ERR("I_recv: ", I_recv)
            CALL FINALIZE_GEMMIE()
            STOP 56
        ENDIF
        N=SERIES(RC_E_LP)%N_loc
        ALLOCATE( A_src(4, 3, N(1):N(2)))
        ALLOCATE( A_recv(4, 3, N(1) : N(2)))

        A_src=C_ZERO
        A_recv=C_ZERO


        CALL PREPARE_A_COEFFS(rad_op, I_src, N , A_src)
        CALL PREPARE_A_COEFFS(rad_op, I_recv, N, A_recv)
        
        CALL INTEGRATE_RADIAL_D2D_CHUNK(rad_op, I_src, I_recv, J_rs, A_src, A_recv, N, SERIES)

        DEALLOCATE(A_src, A_recv)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_A_COEFFS(rad_op, I, N, A)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I, N(2)
        COMPLEX(DP), INTENT(OUT) :: A(:, :, :)
        ASSOCIATE(&
                z=>rad_op%Layers(I)%Spherical_Layer%z2,&
                s=>rad_op%Layers(I)%Spherical_Layer%s&
                )
            A =  GET_INTEGRATION_COEFFS_MAIN(z, s, N)

        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_RADIAL_D2D_CHUNK(rad_op, I_src, I_recv, J_sr, A_src, A_recv, N, SERIES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_src, I_recv, J_sr,  N(2)
        COMPLEX(DP), INTENT(IN) :: A_src(:,:,N(1):), A_recv(:,:,N(1):)

        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(RC_E_LP:RC_E_RR)
        COMPLEX(DP) :: TMP(N(1):N(2), RC_E_LP:RC_E_RR)
        INTEGER :: I
        REAL(DP) :: d
        d= GET_LAYER_VR(rad_op%Layers(I_recv)%Spherical_Layer)
        
        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
        !$OMP DO SCHEDULE(GUIDED)
        DO I=N(1), N(2)
            TMP(I,:)=INTEGRATE_RADIAL_D2D_SINGLE_TERM(rad_op, I_src, I_recv, I, A_src(:, :, I), A_recv(:, :, I))
        ENDDO
        !$OMP ENDDO
        !$OMP END PARALLEL
        DO I=RC_E_LP, RC_E_RR
            SERIES(I)%S(N(1):N(2), J_sr)=TMP(:, I)/d
        ENDDO
    ENDSUBROUTINE


    FUNCTION INTEGRATE_RADIAL_D2D_SINGLE_TERM(rad_op, I_src, I_recv, n, A_src, A_recv ) RESULT(RES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_src, I_recv, n
        COMPLEX(DP), INTENT(IN) :: A_src(4, 3), A_recv(4, 3)
        COMPLEX(DP) :: RES(RC_E_LP: RC_E_RR)

        COMPLEX(DP) :: src_part(FUNC_1:DER_1)
        COMPLEX(DP) :: recv_part(FUNC_1:DER_1)
        COMPLEX(DP) :: cont(2)
        INTEGER ::I 

        ASSOCIATE(&
                Src_Layer=>rad_op%Layers(I_src),&
                Recv_Layer=>rad_op%Layers(I_recv)&
                )

            IF (I_recv>I_src) THEN
                src_part=GET_SRC_PROXIES_BND_N(Src_Layer, n, AT_LAYER_TOP, A_src)
                DO I=I_src+1, I_recv-1
                    cont=CONTINUE_FIELD_UP(rad_op%Layers(I),n)
                    CALL PROLONG_SRC_PART(src_part, cont)
                ENDDO
                recv_part=GET_INT_RECV_PROXIES_BND_N(Recv_Layer, n, A_recv, AT_LAYER_BOTTOM)
            ELSE
                src_part=GET_SRC_PROXIES_BND_N(Src_Layer, n, AT_LAYER_BOTTOM, A_src)
                DO I=I_src-1, I_recv+1, -1
                    cont=CONTINUE_FIELD_DOWN(rad_op%Layers(I),n)
                    CALL PROLONG_SRC_PART(src_part, cont)
                ENDDO
                recv_part=GET_INT_RECV_PROXIES_BND_N(Recv_Layer, n, A_recv, AT_LAYER_TOP)
            ENDIF

            RES(RC_E_LP)=src_part(IE_LP_SRC)*recv_part(IE_LP_RECV)/n/(n+R_ONE)
            RES(RC_E_LT)=src_part(IE_LT_SRC)*recv_part(IE_LT_RECV)/n/(n+R_ONE)
            RES(RC_E_LR)=src_part(IE_LR_SRC)*recv_part(IE_LR_RECV)
            RES(RC_E_RL)=src_part(IE_RL_SRC)*recv_part(IE_RL_RECV)
            RES(RC_E_RR)=src_part(IE_RR_SRC)*recv_part(IE_RR_RECV)*n*(n+R_ONE)

            RES=RES*(C_TWO*n+C_ONE)/PI4
        ENDASSOCIATE                         
    ENDFUNCTION


    SUBROUTINE INTEGRATE_RADIAL_D2O(bkg, rad_op, I_rad_op, J_src, L_obs,  mpi, TOUCH_DIR , SERIES)
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_rad_op, J_src, L_obs 
        TYPE(MPI_STATE_TYPE) , INTENT(IN) :: mpi
        INTEGER, INTENT(IN) :: TOUCH_DIR
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(RC_E_LP:RC_H_RL)
        INTEGER :: N(2)

        N=SERIES(RC_E_LP)%N_loc
        CALL INTEGRATE_RADIAL_D2O_CHUNK2(bkg, rad_op, I_rad_op, J_src, L_obs,  N, TOUCH_DIR, SERIES)



    ENDSUBROUTINE


    SUBROUTINE INTEGRATE_RADIAL_D2O_CHUNK(bkg, rad_op, I_rad_op, J_src, L_obs,  N, SERIES)
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_rad_op, J_src, L_obs, N(2)
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: A(4, 3, N(1) : N(2))
        COMPLEX(DP) :: TMP(N(1):N(2), RC_E_LP:RC_H_RL)
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(RC_E_LP:RC_H_RL)
        INTEGER :: I, I_r

        ASSOCIATE(&
                z=>rad_op%Layers(I_rad_op)%Spherical_Layer%z2,&
                s=>rad_op%Layers(I_rad_op)%Spherical_Layer%s&
                )

            A =  GET_INTEGRATION_COEFFS_MAIN(z, s, N)
            I_r=L_obs
            IF (I_rad_op <= L_obs) THEN
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=N(1), N(2)
                    TMP(I,:)=INTEGRATE_RADIAL_D2O_SINGLE_TERM(rad_op, I_rad_op,&
                        L_obs, I, A(:,:,I), RECIEVER_ABOVE_SOURCE)
                ENDDO
                !$OMP ENDDO
                !$OMP END PARALLEL
#ifndef TRUNCATED_SERIES
                IF (I_rad_op == L_obs ) THEN
                    A_CORR=ASYMPTOTTICS_FIELDS_AT_BOUNDARIES(bkg, rad_op%Layers(I_rad_op), AT_LAYER_TOP)
                ELSE
!                    A_CORR=ASYMPTOTICS_NOT_TOUCH_D2O(bkg, rad_op%Layers, I_rad_op, I_r)
                ENDIF
#endif
            ELSE
              !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=N(1), N(2)
                    TMP(I,:)=INTEGRATE_RADIAL_D2O_SINGLE_TERM(rad_op, I_rad_op,&
                        L_obs, I, A(:,:,I), SOURCE_ABOVE_RECIEVER)
                ENDDO
                !$OMP ENDDO
                !$OMP END PARALLEL
#ifndef TRUNCATED_SERIES
!                A_CORR=ASYMPTOTICS_NOT_TOUCH_D2O(bkg, rad_op%Layers, I_rad_op, I_r)
#endif
            ENDIF

#ifndef TRUNCATED_SERIES
            DO I=RC_E_LP, RC_H_RL
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(I),  N , TMP(:,I))
            ENDDO
#endif
            DO I=RC_E_LP, RC_H_RL
                SERIES(I)%S(N(1):N(2), J_src)=TMP(:, I)
                SERIES(I)%A_CORR(J_src)=A_CORR(I)
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_RADIAL_D2O_CHUNK2(bkg, rad_op, I_rad_op, J_src, L_obs,  N, TOUCH_DIR, SERIES)
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_rad_op, J_src, L_obs, N(2)
        INTEGER, INTENT(IN) :: TOUCH_DIR
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: A(4, 3, N(1) : N(2))
        COMPLEX(DP) :: TMP(N(1):N(2), RC_E_LP:RC_H_RL)
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(RC_E_LP:RC_H_RL)
        INTEGER :: I

        ASSOCIATE(&
                z=>rad_op%Layers(I_rad_op)%Spherical_Layer%z2,&
                s=>rad_op%Layers(I_rad_op)%Spherical_Layer%s&
                )

            A =  GET_INTEGRATION_COEFFS_MAIN(z, s, N)


            IF (TOUCH_DIR==RECIEVER_ABOVE_SOURCE)  THEN
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=N(1), N(2)
                    TMP(I,:)=INTEGRATE_RADIAL_D2O_SINGLE_TERM_RECV_ABOVE_SRC_TOUCH(rad_op, I_rad_op,&
                        I, A(:,:,I))
                ENDDO
                !$OMP ENDDO
                !$OMP END PARALLEL
#ifndef TRUNCATED_SERIES
                A_CORR=ASYMPTOTTICS_FIELDS_AT_BOUNDARIES(bkg, rad_op%Layers(I_rad_op), AT_LAYER_TOP)
#endif
            ELSEIF (TOUCH_DIR==SOURCE_ABOVE_RECIEVER) THEN
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=N(1), N(2)
                    TMP(I,:)=INTEGRATE_RADIAL_D2O_SINGLE_TERM_SRC_ABOVE_RECV_TOUCH(rad_op, I_rad_op,&
                        I, A(:,:,I))
                ENDDO
                !$OMP ENDDO
                !$OMP END PARALLEL
#ifndef TRUNCATED_SERIES
                A_CORR=ASYMPTOTTICS_FIELDS_AT_BOUNDARIES(bkg, rad_op%Layers(I_rad_op), AT_LAYER_BOTTOM)
#endif
            ELSEIF (I_rad_op < L_obs) THEN
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=N(1), N(2)
                    TMP(I,:)=INTEGRATE_RADIAL_D2O_SINGLE_TERM_RECV_ABOVE_SRC_NO_TOUCH(rad_op, I_rad_op,&
                        L_obs, I, A(:,:,I))
                ENDDO
                !$OMP ENDDO
                !$OMP END PARALLEL
            ELSE
                !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I)
                !$OMP DO SCHEDULE(GUIDED)
                DO I=N(1), N(2)
                    TMP(I,:)=INTEGRATE_RADIAL_D2O_SINGLE_TERM_SRC_ABOVE_RECV_NO_TOUCH(rad_op, I_rad_op,&
                        L_obs, I, A(:,:,I))
                ENDDO
                !$OMP ENDDO
                !$OMP END PARALLEL

            ENDIF
             


#ifndef TRUNCATED_SERIES
            DO I=RC_E_LP, RC_H_RL
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(I),  N , TMP(:,I))
            ENDDO
#endif
            DO I=RC_E_LP, RC_H_RL
                SERIES(I)%S(N(1):N(2), J_src)=TMP(:, I)
                SERIES(I)%A_CORR(J_src)=A_CORR(I)
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE


    FUNCTION INTEGRATE_RADIAL_D2O_SINGLE_TERM_SRC_ABOVE_RECV_TOUCH(rad_op, I_s, n, A ) RESULT(RES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_s, n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        COMPLEX(DP) :: RES(RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: EM_recv_part(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: src_part_touch(RC_E_LP:RC_H_RL)

        ASSOCIATE(&
                Recv_Layer=>rad_op%Layers(I_s)&
                )
            src_part_touch=GET_SRC_PROXIES_FOR_OBS_AT_SAME_LAYER_BND_N(Recv_Layer, n, A,  AT_LAYER_BOTTOM)
            EM_recv_part=GET_EM_FIELD_MATCH_DEPTH_LAYER_BND(Recv_Layer, n, AT_LAYER_BOTTOM)
            RES=src_part_touch*EM_recv_part
        ENDASSOCIATE
        ENDFUNCTION

    FUNCTION INTEGRATE_RADIAL_D2O_SINGLE_TERM_RECV_ABOVE_SRC_TOUCH(rad_op, I_s, n, A ) RESULT(RES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_s, n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        COMPLEX(DP) :: RES(RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: EM_recv_part(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: src_part_touch(RC_E_LP:RC_H_RL)

        ASSOCIATE(&
                Recv_Layer=>rad_op%Layers(I_s)&
                )
            src_part_touch=GET_SRC_PROXIES_FOR_OBS_AT_SAME_LAYER_BND_N(Recv_Layer, n, A,  AT_LAYER_TOP)
            EM_recv_part=GET_EM_FIELD_MATCH_DEPTH_LAYER_BND(Recv_Layer, n, AT_LAYER_TOP)
            RES=src_part_touch*EM_recv_part
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION INTEGRATE_RADIAL_D2O_SINGLE_TERM_RECV_ABOVE_SRC_NO_TOUCH(rad_op, I_s, L_obs, n, A ) RESULT(RES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_s, L_obs, n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        COMPLEX(DP) :: RES(RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: src_part(FUNC_1:DER_1)
        COMPLEX(DP) :: EM_recv_part(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: cont(2)
        INTEGER ::I, J_src 

        ASSOCIATE(&
                Src_Layer=>rad_op%Layers(I_s),&
                Recv_Layer=>rad_op%Layers(L_obs)&
                )
            src_part=GET_SRC_PROXIES_BND_N(Src_Layer, n, AT_LAYER_TOP, A)
            DO I=I_s+1, L_obs-1
                cont=CONTINUE_FIELD_UP(rad_op%Layers(I),n)
                CALL PROLONG_SRC_PART(src_part, cont)
            ENDDO
            EM_recv_part=GET_RECV_PROXIES_FOR_OBS_AT_LAYER_BND_N(Recv_Layer, n,   AT_LAYER_TOP)
        ENDASSOCIATE                       

        RES=MULT_SRC_PART_RECV_PART(src_part, EM_recv_part)
    ENDFUNCTION

    FUNCTION INTEGRATE_RADIAL_D2O_SINGLE_TERM_SRC_ABOVE_RECV_NO_TOUCH(rad_op, I_s, L_obs, n, A ) RESULT(RES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_s, L_obs, n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        COMPLEX(DP) :: RES(RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: src_part(FUNC_1:DER_1)
        COMPLEX(DP) :: EM_recv_part(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: cont(2)
        INTEGER  :: I 

        ASSOCIATE(&
                Src_Layer=>rad_op%Layers(I_s),&
                Recv_Layer=>rad_op%Layers(L_obs)&
                )
            src_part=GET_SRC_PROXIES_BND_N(Src_Layer, n, AT_LAYER_BOTTOM, A)
            DO I=I_s-1, L_obs+1, -1
                cont=CONTINUE_FIELD_DOWN(rad_op%Layers(I),n)
                CALL PROLONG_SRC_PART(src_part, cont)
            ENDDO
            EM_recv_part=GET_RECV_PROXIES_FOR_OBS_AT_LAYER_BND_N(Recv_Layer, n,   AT_LAYER_BOTTOM)
        ENDASSOCIATE                       

        RES=MULT_SRC_PART_RECV_PART(src_part, EM_recv_part)
    ENDFUNCTION

    FUNCTION INTEGRATE_RADIAL_D2O_SINGLE_TERM(rad_op, I_s, L_obs, n, A, SR_RS ) RESULT(RES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_s, L_obs, n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        INTEGER, INTENT(IN) :: SR_RS
        COMPLEX(DP) :: RES(RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: src_part(FUNC_1:DER_1)
        COMPLEX(DP) :: EM_recv_part(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: src_part_touch(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: cont(2)
        INTEGER ::I , J_src, J_recv

        J_src=rad_op%Layers(I_s)%I_bkg
        ASSOCIATE(&
                Src_Layer=>rad_op%Layers(I_s),&
                Recv_Layer=>rad_op%Layers(L_obs)&
                )

            IF (L_obs==I_s) THEN
                IF (SR_RS==SOURCE_ABOVE_RECIEVER) THEN
                    src_part_touch=GET_SRC_PROXIES_FOR_OBS_AT_SAME_LAYER_BND_N(Recv_Layer, n, A,  AT_LAYER_BOTTOM)
                    EM_recv_part=GET_EM_FIELD_MATCH_DEPTH_LAYER_BND(Recv_Layer, n, AT_LAYER_BOTTOM)
                ELSE
                    src_part_touch=GET_SRC_PROXIES_FOR_OBS_AT_SAME_LAYER_BND_N(Recv_Layer, n, A,  AT_LAYER_TOP)
                    EM_recv_part=GET_EM_FIELD_MATCH_DEPTH_LAYER_BND(Recv_Layer, n, AT_LAYER_TOP)
                ENDIF
                RES=src_part_touch*EM_recv_part
                RETURN

            ELSEIF (L_obs>I_s) THEN
                src_part=GET_SRC_PROXIES_BND_N(Src_Layer, n, AT_LAYER_TOP, A)
                DO I=I_s+1, L_obs-1
                    cont=CONTINUE_FIELD_UP(rad_op%Layers(I),n)
                    CALL PROLONG_SRC_PART(src_part, cont)
                ENDDO
                EM_recv_part=GET_RECV_PROXIES_FOR_OBS_AT_LAYER_BND_N(Recv_Layer, n,   AT_LAYER_TOP)
            ELSE
                src_part=GET_SRC_PROXIES_BND_N(Src_Layer, n, AT_LAYER_BOTTOM, A)
                DO I=I_s-1, L_obs+2, -1
                    cont=CONTINUE_FIELD_DOWN(rad_op%Layers(I),n)
                    CALL PROLONG_SRC_PART(src_part, cont)
                ENDDO
                EM_recv_part=GET_RECV_PROXIES_FOR_OBS_AT_LAYER_BND_N(Recv_Layer, n,   AT_LAYER_BOTTOM)

            ENDIF
            RES=MULT_SRC_PART_RECV_PART(src_part, EM_recv_part)
        ENDASSOCIATE                         
    ENDFUNCTION


   PURE FUNCTION SITE_TO_SITE_RADIAL_D2O_SINGLE_TERM(rad_op, I_s, L_obs, n, SR_RS ) RESULT(RES)
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_s, L_obs, n
        INTEGER, INTENT(IN) :: SR_RS
        COMPLEX(DP) :: RES(RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: src_part(FUNC_1:DER_1)
        COMPLEX(DP) :: EM_recv_part(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: cont(2)
        INTEGER ::I , J_s

        J_s=rad_op%Layers(I_s)%I_bkg
        ASSOCIATE(&
                Src_Layer=>rad_op%Layers(I_s),&
                Recv_Layer=>rad_op%Layers(L_obs)&
                )

            IF (L_obs==I_s) THEN
                IF (SR_RS==SOURCE_ABOVE_RECIEVER) THEN
                    RES=GET_EM_FIELD_MATCH_DEPTH_LAYER_BND(Recv_Layer, n, AT_LAYER_BOTTOM)
                ELSE
                    RES=GET_EM_FIELD_MATCH_DEPTH_LAYER_BND(Recv_Layer, n, AT_LAYER_TOP)
                ENDIF
                RETURN
            ELSEIF (L_obs>I_s) THEN
                src_part=GET_SRC_PROXIES_BND_N(Src_Layer, n, AT_LAYER_TOP)

                DO I=I_s+1, L_obs-1
                    cont=CONTINUE_FIELD_UP(rad_op%Layers(I),n)
                    CALL PROLONG_SRC_PART(src_part, cont)
                ENDDO
                EM_recv_part=GET_RECV_PROXIES_FOR_OBS_AT_LAYER_BND_N(Recv_Layer, n,   AT_LAYER_TOP)
            ELSE
                src_part=GET_SRC_PROXIES_BND_N(Src_Layer, n, AT_LAYER_BOTTOM)

                DO I=I_s-1, L_obs+1, -1
                    cont=CONTINUE_FIELD_DOWN(rad_op%Layers(I),n)
                    CALL PROLONG_SRC_PART(src_part, cont)
                ENDDO

                EM_recv_part=GET_RECV_PROXIES_FOR_OBS_AT_LAYER_BND_N(Recv_Layer, n,   AT_LAYER_BOTTOM)

            ENDIF
            RES=MULT_SRC_PART_RECV_PART(src_part, EM_recv_part)

        ENDASSOCIATE                         
    ENDFUNCTION

    PURE SUBROUTINE PROLONG_SRC_PART(src_part, cont)
        COMPLEX(DP), INTENT(INOUT) :: src_part(FUNC_1:DER_1)
        COMPLEX(DP), INTENT(IN) :: cont(T_mod:P_mod)
        src_part(FUNC_1)=MULT_OR_ZERO(src_part(FUNC_1), cont(T_mod))
        src_part(FUNC_2:)=MULT_OR_ZERO(src_part(FUNC_2:), cont(P_mod))
    ENDSUBROUTINE

    PURE FUNCTION MULT_SRC_PART_RECV_PART(src_part, EM_recv_part) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: src_part(FUNC_1:DER_1)
        COMPLEX(DP), INTENT(IN) :: EM_recv_part(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: RES(RC_E_LP: RC_H_RL)
        RES(RC_E_LP)=MULT_OR_ZERO(EM_recv_part(RC_E_LP), src_part(RC_E_LP_SRC))
        RES(RC_E_LT)=MULT_OR_ZERO(EM_recv_part(RC_E_LT), src_part(RC_E_LT_SRC))

        RES(RC_E_LR)=MULT_OR_ZERO(EM_recv_part(RC_E_LR), src_part(RC_E_LR_SRC))
        RES(RC_E_RL)=MULT_OR_ZERO(EM_recv_part(RC_E_RL), src_part(RC_E_RL_SRC))

        RES(RC_E_RR)=MULT_OR_ZERO(EM_recv_part(RC_E_RR), src_part(RC_E_RR_SRC))

        RES(RC_H_LP)=MULT_OR_ZERO(EM_recv_part(RC_H_LP), src_part(RC_H_LP_SRC))
        RES(RC_H_LT)=MULT_OR_ZERO(EM_recv_part(RC_H_LT), src_part(RC_H_LT_SRC))
        RES(RC_H_LR)=MULT_OR_ZERO(EM_recv_part(RC_H_LR), src_part(RC_H_LR_SRC))
        RES(RC_H_RL)=MULT_OR_ZERO(EM_recv_part(RC_H_RL), src_part(RC_H_RL_SRC))
    ENDFUNCTION


    PURE SUBROUTINE GET_DERIVATIVES(Layer, n,  Dj1, Dj2, Dh1, Dh2) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(OUT):: Dj1, Dj2, Dh1, Dh2

        ASSOCIATE(z2=>Layer%Spherical_Layer%z2,&
                z1=>Layer%Spherical_Layer%z1,&
                &Rj1=>Layer%Spherical_Layer%Rj1(n),&
                &Rj2=>Layer%Spherical_Layer%Rj2(n),&
                &Rh1=>Layer%Spherical_Layer%Rh1(n),&
                &Rh2=>Layer%Spherical_Layer%Rh2(n)&
                &)

            Dj1=LOG_DERIVATIVE_J_M(Rj1, z1, n)
            Dj2=LOG_DERIVATIVE_J_M(Rj2, z2, n)

            Dh1=LOG_DERIVATIVE_H_M(Rh1, z1, n)
            Dh2=LOG_DERIVATIVE_H_M(Rh2, z2, n)

        ENDASSOCIATE
    ENDSUBROUTINE

    PURE SUBROUTINE GET_MULT_HJ(Layer, n, HJ1, HJ2) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(OUT):: HJ1, HJ2

        ASSOCIATE(z2=>Layer%Spherical_Layer%z2,&
                z1=>Layer%Spherical_Layer%z1,&
                &Rj1=>Layer%Spherical_Layer%Rj1(n),&
                &Rj2=>Layer%Spherical_Layer%Rj2(n),&
                &Rh1=>Layer%Spherical_Layer%Rh1(n),&
                &Rh2=>Layer%Spherical_Layer%Rh2(n)&
                &)

            HJ1=MULT_HJ_M(Rj1, Rh1, z1)
            HJ2=MULT_HJ_M(Rj2, Rh2, z2)

        ENDASSOCIATE
    ENDSUBROUTINE

    PURE FUNCTION GET_SRC_PROXIES_BND_N(Layer, n, DIR, A) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), OPTIONAL, INTENT(IN) :: A(4, 3)
        LOGICAL, INTENT(IN) :: DIR
        COMPLEX(DP)::RES(FUNC_1:DER_1) 

        COMPLEX(DP)::W, W0, K_bkg(T_mod:P_mod)


        ASSOCIATE(z2=>Layer%Spherical_Layer%z2,&
                r=>Layer%Spherical_Layer%r2,&
                &s=>Layer%Spherical_Layer%s,&
                &Rj1=>Layer%Spherical_Layer%Rj1(n),&
                &Rj2=>Layer%Spherical_Layer%Rj2(n),&
                &Rh1=>Layer%Spherical_Layer%Rh1(n),&
                &Rh2=>Layer%Spherical_Layer%Rh2(n),&
                &z1=>Layer%Spherical_Layer%z1,&
                &kappa_j=>Layer%kappa_j(n),&
                &kappa_h=>Layer%kappa_h(n),&
                &k2=>Layer%Spherical_Layer%k2,&
                &iwm=>Layer%Spherical_Layer%iwm,&
                &sigma=>Layer%Spherical_Layer%c_sigma,&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)


            CALL PREPARE_MULTIPLIERS(Layer, n, K_bkg, W, W0)



            IF (PRESENT(A)) THEN
                IF (DIR .EQV. AT_LAYER_TOP) THEN 
                    RES=GET_SRC_PROXIES_FOR_ABOVE_RECVS(Layer, n, W, A)
                ELSE
                    RES=GET_SRC_PROXIES_FOR_BELOW_RECVS(Layer, n, W, A)
                ENDIF
                RES(FUNC_1)=RES(FUNC_1)*r**3  
                RES(FUNC_2:)=RES(FUNC_2:)*r**2
            ELSE
                IF (DIR .EQV. AT_LAYER_TOP) THEN 
                    RES=GET_SRC_PROXIES_FOR_ABOVE_RECVS(Layer, n, W)
                ELSE
                    RES=GET_SRC_PROXIES_FOR_BELOW_RECVS(Layer, n, W)
                ENDIF
            ENDIF

            RES(FUNC_1)=RES(FUNC_1)*K_bkg(T_mod)  
            RES(FUNC_2:)=RES(FUNC_2:)*K_bkg(P_mod)
        ENDASSOCIATE
    ENDFUNCTION


    PURE FUNCTION GET_INT_RECV_PROXIES_BND_N(Layer, n, A, DIR) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        LOGICAL, INTENT(IN) :: DIR
        COMPLEX(DP)::RES(FUNC_1:DER_1) 


        ASSOCIATE(sigma=>Layer%Spherical_Layer%c_sigma, &
                    iwm=>Layer%Spherical_Layer%iwm  )

            IF (DIR .EQV. AT_LAYER_TOP) THEN 
                RES=GET_INT_RECV_PROXIES_FOR_ABOVE_SRCS(Layer, n, A)
            ELSE
                RES=GET_INT_RECV_PROXIES_FOR_BELOW_SRCS(Layer, n, A)
            ENDIF
            RES(FUNC_1)=RES(FUNC_1)*iwm
            RES(FUNC_2:)=RES(FUNC_2:)/sigma
        ENDASSOCIATE
    ENDFUNCTION

    PURE SUBROUTINE PREPARE_MULTIPLIERS(Layer, n, K_bkg, W, W0) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(OUT)::W, K_bkg(2), W0

        ASSOCIATE(kappa_j=>Layer%kappa_j(n),&
                kappa_h=>Layer%kappa_h(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)

            W=MULT_OR_ZERO(kappa_j, kappa_h)
            W0=W
            CALL ZEROISE_WRT_ONE(MAXVAL(abs(a_bkg*b_bkg)),W0)
            K_bkg=C_ONE-a_bkg*b_bkg*W0
            K_bkg(T_mod)=C_IONE/K_bkg(T_mod)  !multiply to iwm if necessary later
            K_bkg(P_mod)=C_IONE/K_bkg(P_mod) !divide to sigma if necessary later  
        ENDASSOCIATE
    ENDSUBROUTINE 

    PURE FUNCTION GET_EM_FIELD_MATCH_DEPTH_LAYER_BND(Layer, n, DIR) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        LOGICAL, INTENT(IN) :: DIR
        COMPLEX(DP) :: RES(RC_E_LP:RC_H_RL) 
        COMPLEX(DP) :: NRM
        COMPLEX(DP)::W, K_bkg(2), W0
        COMPLEX(DP):: HJ2, HJ1, Dj1, Dj2, Dh1,  Dh2

        ASSOCIATE(z2=>Layer%Spherical_Layer%z2,&
                r=>Layer%Spherical_Layer%r2,&
                r1=>Layer%Spherical_Layer%r1,&  !to compute normal field at model surface
                &s=>Layer%Spherical_Layer%s,&
                &Rj1=>Layer%Spherical_Layer%Rj1(n),&
                &Rj2=>Layer%Spherical_Layer%Rj2(n),&
                &Rh1=>Layer%Spherical_Layer%Rh1(n),&
                &Rh2=>Layer%Spherical_Layer%Rh2(n),&
                &z1=>Layer%Spherical_Layer%z1,&
                &kappa_j=>Layer%kappa_j(n),&
                &kappa_h=>Layer%kappa_h(n),&
                &k2=>Layer%Spherical_Layer%k2,&
                &iwm=>Layer%Spherical_Layer%iwm,&
                &sigma=>Layer%Spherical_Layer%c_sigma,&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)

            CALL PREPARE_MULTIPLIERS(Layer, n, K_bkg, W, W0)
            !K_bkg(P_mod)=K_bkg(P_mod)/sigma 

            NRM=(C_TWO*n+C_ONE)/PI4

            IF (DIR .EQV. AT_LAYER_TOP) THEN 

                Dj2=LOG_DERIVATIVE_J_M(Rj2, z2, n)
                Dh2=LOG_DERIVATIVE_H_M(Rh2, z2, n)
                HJ2=MULT_HJ_M(Rj2, Rh2, z2)

                INCLUDE "include/Radial/Single/DIPOLE_MATCH_R2_INC.F90"

            ELSE
                Dj1=LOG_DERIVATIVE_J_M(Rj1, z1, n)
                Dh1=LOG_DERIVATIVE_H_M(Rh1, z1, n)
                HJ1=MULT_HJ_M(Rj1, Rh1, z1)

                INCLUDE "include/Radial/Single/DIPOLE_MATCH_R1_INC.F90"
            ENDIF
            RES(RC_E_LT)=RES(RC_E_LT)*iwm 
            RES([RC_E_LP, RC_E_LR, RC_E_RL, RC_E_RR])=&
                RES([RC_E_LP, RC_E_LR, RC_E_RL, RC_E_RR])/sigma
        ENDASSOCIATE
    ENDFUNCTION

    PURE FUNCTION GET_SRC_PROXIES_FOR_OBS_AT_SAME_LAYER_BND_N(Layer, n, A, DIR) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        LOGICAL, INTENT(IN) :: DIR
        COMPLEX(DP) :: RES(RC_E_LP:RC_H_RL) 

        IF (DIR .EQV. AT_LAYER_TOP) THEN 
            RES= GET_PROXIES_FOR_OBS_AT_LAYER_TOP(Layer, n, A)  
        ELSE
            RES= GET_PROXIES_FOR_OBS_AT_LAYER_BOTTOM(Layer, n, A)  
        ENDIF
    ENDFUNCTION

   PURE FUNCTION GET_RECV_PROXIES_FOR_OBS_AT_LAYER_BND_N(Layer, n,  DIR) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        LOGICAL, INTENT(IN) :: DIR
        COMPLEX(DP) :: RES(RC_E_LP:RC_H_RL) 
        COMPLEX(DP):: NRM

        ASSOCIATE(iwm=>Layer%Spherical_Layer%iwm,&
                &sigma=>Layer%Spherical_Layer%c_sigma&
                &)

            IF (DIR .EQV. AT_LAYER_TOP) THEN 

                RES= GET_RECV_PROXIES_FOR_OBS_AT_LAYER_TOP(Layer, n)  
            ELSE

                RES= GET_RECV_PROXIES_FOR_OBS_AT_LAYER_BOTTOM(Layer, n) 

            ENDIF
            RES([RC_E_LP, RC_E_LR, RC_E_RL, RC_E_RR])=&
                RES([RC_E_LP, RC_E_LR, RC_E_RL, RC_E_RR])/sigma
            RES(RC_E_LT)=RES(RC_E_LT)*iwm

            NRM=(C_TWO*n+C_ONE)/PI4
            RES=RES*NRM
        ENDASSOCIATE
    ENDFUNCTION


    PURE FUNCTION GET_SRC_PROXIES_FOR_ABOVE_RECVS(Layer, n, W, A) RESULT(RES) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: W
        COMPLEX(DP), OPTIONAL, INTENT(IN) :: A(4, 3)
        COMPLEX(DP)::RES(FUNC_1:DER_1)

        COMPLEX(DP) :: Dj1, Dj2, Dh1, Dh2, HJ1, HJ2
        COMPLEX(DP) ::  DJH1, DJH2, DD2, DD1
        COMPLEX(DP), DIMENSION(T_mod:P_mod) ::  Wb1, Wb, b1, bjh1, a1, Wa, Wa1
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        ASSOCIATE(r=>Layer%Spherical_Layer%r2,&
                &s=>Layer%Spherical_Layer%s,&
                &kappa_j=>Layer%kappa_j(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)

            CALL GET_DERIVATIVES(Layer, n, Dj1, Dj2, Dh1, Dh2) 

            CALL GET_MULT_HJ(Layer, n, HJ1, HJ2) 

            s1=R_ONE-s

            CALL GET_DERIVATIVES_RATIOS(Dj1, Dj2, Dh1, Dh2, &
                DJH1, DJH2, DD1, DD2)

            CALL ACCURATE_ADD_ONE_TO_MULTS(W, a_bkg, b_bkg, &
                Wa, Wb, Wa1, Wb1, a1, b1)

            bjh1=b_bkg
            CALL ZEROISE_WRT_ONE(REAL(DJH1, DP),bjh1)
            bjh1=bjh1+DJH1

            IF (PRESENT(A)) THEN
                ! RC_E_LT SRC_INT_PROXY_X2

                RES(FUNC_1) = C_ZERO
                RES(FUNC_1) = RES(FUNC_1)-MULT_OR_ZERO(A(FUNC_X1,SRC_TYPE_0_1), kappa_j)*&
                    HJ2*a1(T_mod)*b1(T_mod)*s1**3
                RES(FUNC_1) = A(FUNC_X2,SRC_TYPE_0_1)*HJ2*Wb1(T_mod)*a1(T_mod)+RES(FUNC_1)
                RES(FUNC_1) = RES(FUNC_1)-MULT_OR_ZERO(A(DER_X1,SRC_TYPE_0_1), kappa_j)*Dh1*HJ2*&
                    a1(T_mod)*bjh1(T_mod)*s1**3
                RES(FUNC_1) = A(DER_X2,SRC_TYPE_0_1)*Dh2*HJ2*(Wb(T_mod)+DJH2)*a1(T_mod)+RES(FUNC_1)

                ! RC_E_LR SRC_INT_PROXY_X2 
                RES(FUNC_2) = C_ZERO
                RES(FUNC_2) = RES(FUNC_2)-MULT_OR_ZERO(A(FUNC_X1,SRC_TYPE_0_0),kappa_j)*&
                    HJ2*a1(P_mod)*b1(P_mod)*s1**2
                RES(FUNC_2) = A(FUNC_X2,SRC_TYPE_0_0)*HJ2*Wb1(P_mod)*a1(P_mod)+RES(FUNC_2)
                RES(FUNC_2) = RES(FUNC_2)-MULT_OR_ZERO(A(DER_X1,SRC_TYPE_0_0), kappa_j)*&
                    Dh1*HJ2*a1(P_mod)*bjh1(P_mod)*s1**2
                RES(FUNC_2) = A(DER_X2,SRC_TYPE_0_0)*Dh2*HJ2*(Wb(P_mod)+DJH2)*a1(P_mod)+RES(FUNC_2)

                ! RC_E_LP SRC_INT_PROXY_X2 
                RES(DER_1) = C_ZERO
                RES(DER_1) = RES(DER_1)-MULT_OR_ZERO(A(FUNC_X1,SRC_TYPE_1_1),kappa_j)*&
                    HJ2*a1(P_mod)*b1(P_mod)*s1**2
                RES(DER_1) = A(FUNC_X2,SRC_TYPE_1_1)*HJ2*Wb1(P_mod)*a1(P_mod)+RES(DER_1)
                RES(DER_1) = RES(DER_1)-MULT_OR_ZERO(A(DER_X1,SRC_TYPE_1_1), kappa_j)*&
                    Dh1*HJ2*a1(P_mod)*bjh1(P_mod)*s1**2
                RES(DER_1) = A(DER_X2,SRC_TYPE_1_1)*Dh2*HJ2*(Wb(P_mod)+DJH2)*a1(P_mod)+RES(DER_1)
            ELSE
                ! RC_E_LT SRC_SITE_PROXY_X2 
                RES(FUNC_1) = HJ2*Wb1(T_mod)*a1(T_mod)

                ! RC_E_RR SRC_SITE_PROXY_X2 
                RES(FUNC_2) = (HJ2*a1(P_mod)*(b_bkg(P_mod)*W+C_ONE))/r

                ! RC_E_LP SRC_SITE_PROXY_X2 
                RES(DER_1) = (HJ2*a1(P_mod)*(Dh2*b_bkg(P_mod)*W&
                    &+b_bkg(P_mod)*W+DJH2*Dh2+C_ONE))/r
            ENDIF
        ENDASSOCIATE
    ENDFUNCTION

    PURE FUNCTION GET_SRC_PROXIES_FOR_BELOW_RECVS(Layer, n, W, A) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: W
        COMPLEX(DP), OPTIONAL, INTENT(IN) :: A(4, 3)
        COMPLEX(DP)::RES(FUNC_1:DER_1)

        COMPLEX(DP)::  Dj1, Dj2, Dh1, Dh2,  HJ1, HJ2
        COMPLEX(DP) ::  DJH1, DJH2, DD2, DD1 
        COMPLEX(DP), DIMENSION(T_mod:P_mod) ::  Wa1, Wa, b1, a1, Wb, Wb1
        REAL(DP)::s1

        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        ASSOCIATE(r=>Layer%Spherical_Layer%r2,&
                r1=>Layer%Spherical_Layer%r1,&
                &s=>Layer%Spherical_Layer%s,&
                &kappa_h=>Layer%kappa_h(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)

            s1=R_ONE-s

            CALL GET_DERIVATIVES(Layer, n, Dj1, Dj2, Dh1, Dh2)
            CALL GET_MULT_HJ(Layer, n, HJ1, HJ2)

            CALL GET_DERIVATIVES_RATIOS(Dj1, Dj2, Dh1, Dh2, &
                DJH1, DJH2, DD1, DD2)

            CALL ACCURATE_ADD_ONE_TO_MULTS(W, a_bkg, b_bkg, &
                Wa, Wb, Wa1, Wb1, a1, b1)

            IF (PRESENT(A)) THEN
                ! RC_E_LT SRC_INT_PROXY_X1 
                RES(FUNC_1) = C_ZERO
                RES(FUNC_1) = RES(FUNC_1)-A(FUNC_X1,SRC_TYPE_0_1)*HJ1*Wa1(T_mod)*b1(T_mod)*s1**3
                RES(FUNC_1) = MULT_OR_ZERO(A(FUNC_X2,SRC_TYPE_0_1), kappa_h)*&
                    HJ1*a1(T_mod)*b1(T_mod)+RES(FUNC_1)
                RES(FUNC_1) = RES(FUNC_1)-A(DER_X1,SRC_TYPE_0_1)*Dh1*&
                    HJ1*(DJH1*Wa(T_mod)+C_ONE)*b1(T_mod)*s1**3
                RES(FUNC_1) = MULT_OR_ZERO(A(DER_X2,SRC_TYPE_0_1), kappa_h)*&
                    Dh2*HJ1*(DJH2*a_bkg(T_mod)+C_ONE)*b1(T_mod)+RES(FUNC_1)

                ! RC_E_LR SRC_INT_PROXY_X1 
                RES(FUNC_2) = C_ZERO
                RES(FUNC_2) = RES(FUNC_2)-A(FUNC_X1,SRC_TYPE_0_0)*HJ1*Wa1(P_mod)*b1(P_mod)*s1**2
                RES(FUNC_2) = MULT_OR_ZERO(A(FUNC_X2,SRC_TYPE_0_0), kappa_h)*&
                    HJ1*a1(P_mod)*b1(P_mod)+RES(FUNC_2)
                RES(FUNC_2) = RES(FUNC_2)-A(DER_X1,SRC_TYPE_0_0)*Dh1*&
                    HJ1*(DJH1*Wa(P_mod)+C_ONE)*b1(P_mod)*s1**2
                RES(FUNC_2) = MULT_OR_ZERO(A(DER_X2,SRC_TYPE_0_0),kappa_h)*&
                    Dh2*HJ1*(DJH2*a_bkg(P_mod)+C_ONE)*b1(P_mod)+RES(FUNC_2)

                ! RC_E_LP SRC_INT_PROXY_X1 
                RES(DER_1) = C_ZERO
                RES(DER_1) = RES(DER_1)-A(FUNC_X1,SRC_TYPE_1_1)*HJ1*Wa1(P_mod)*b1(P_mod)*s1**2
                RES(DER_1) = MULT_OR_ZERO(A(FUNC_X2,SRC_TYPE_1_1),kappa_h)*HJ1*a1(P_mod)*b1(P_mod)+RES(DER_1)
                RES(DER_1) = RES(DER_1)-A(DER_X1,SRC_TYPE_1_1)*Dh1*HJ1*&
                    (DJH1*Wa(P_mod)+C_ONE)*b1(P_mod)*s1**2
                RES(DER_1) = MULT_OR_ZERO(A(DER_X2,SRC_TYPE_1_1),kappa_h)*&
                    Dh2*HJ1*(DJH2*a_bkg(P_mod)+C_ONE)*b1(P_mod)+RES(DER_1)
            ELSE

                ! RC_E_LT SRC_SITE_PROXY_X1 
                RES(FUNC_1) = HJ1*Wa1(T_mod)*b1(T_mod)

                ! RC_E_RR SRC_SITE_PROXY_X1 
                RES(FUNC_2) = (HJ1*b1(P_mod)*(a_bkg(P_mod)*W+C_ONE))/r1

                ! RC_E_LP SRC_SITE_PROXY_X1 
                RES(DER_1) = (HJ1*b1(P_mod)*(DJH1*Dh1&
                    &*a_bkg(P_mod)*W+a_bkg(P_mod)*W+Dh1+C_ONE))/r1

            ENDIF

        ENDASSOCIATE
    END FUNCTION

    PURE FUNCTION GET_INT_RECV_PROXIES_FOR_ABOVE_SRCS(Layer, n, A) RESULT(RES) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        COMPLEX(DP)::RES(FUNC_1:DER_1)

        COMPLEX(DP) :: Dj1, Dj2, Dh1, Dh2,  W
        COMPLEX(DP) ::  DJH1, DJH2, DD2, DD1
        COMPLEX(DP), DIMENSION(T_mod:P_mod) ::  Wb1, Wb, b1, bjh1, a1, Wa, Wa1
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4

        ASSOCIATE(r=>Layer%Spherical_Layer%r2,&
                &s=>Layer%Spherical_Layer%s,&
                &kappa_j=>Layer%kappa_j(n),&
                &kappa_h=>Layer%kappa_h(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)

            CALL GET_DERIVATIVES(Layer, n, Dj1, Dj2, Dh1, Dh2) 

            s1=R_ONE-s


            CALL GET_DERIVATIVES_RATIOS(Dj1, Dj2, Dh1, Dh2, &
                DJH1, DJH2, DD1, DD2)

            W=kappa_j*kappa_h
            CALL ACCURATE_ADD_ONE_TO_MULTS(W, a_bkg, b_bkg, &
                Wa, Wb, Wa1, Wb1, a1, b1)

            bjh1=b_bkg
            CALL ZEROISE_WRT_ONE(ABS(DJH1),bjh1)
            bjh1=bjh1+DJH1

            ! RC_E_LT INT_RECV_PROXY_X1 
            RES(FUNC_1) = C_ZERO
            RES(FUNC_1) = RES(FUNC_1)-MULT_OR_ZERO(A(FUNC_X1,SRC_TYPE_0_1), kappa_j)*&
                &b1(T_mod)*s1**3/Wb1(T_mod)
            RES(FUNC_1) = A(FUNC_X2,SRC_TYPE_0_1)+RES(FUNC_1)
            RES(FUNC_1) = RES(FUNC_1)-MULT_OR_ZERO(A(DER_X1,SRC_TYPE_0_1),kappa_j)*&
                (Dh1*bjh1(T_mod)*s1**3/Wb1(T_mod))
            RES(FUNC_1) = (A(DER_X2,SRC_TYPE_0_1)*Dh2*(Wb(T_mod)+DJH2))/Wb1(T_mod)+RES(FUNC_1)

            RES(FUNC_1)=RES(FUNC_1)*r**2

            ! RC_E_RR INT_RECV_PROXY_X1 
            RES(FUNC_2) = C_ZERO
            RES(FUNC_2) = RES(FUNC_2)-MULT_OR_ZERO(A(FUNC_X1,SRC_TYPE_0_0), kappa_j)*&
                b1(P_mod)*s1**2/Wb1(P_mod)
            RES(FUNC_2) = A(FUNC_X2,SRC_TYPE_0_0)*r+RES(FUNC_2)
            RES(FUNC_2) = RES(FUNC_2)-MULT_OR_ZERO(A(DER_X1,SRC_TYPE_0_0), kappa_j)*&
                Dh1*bjh1(P_mod)*s1**2/Wb1(P_mod)
            RES(FUNC_2) = (A(DER_X2,SRC_TYPE_0_0)*Dh2*&
                (Wb(P_mod)+DJH2))/Wb1(P_mod)+RES(FUNC_2)

            RES(FUNC_2)=RES(FUNC_2)*r
            ! RC_E_LP INT_RECV_PROXY_X1 
            RES(DER_1) = C_ZERO
            RES(DER_1) = RES(DER_1)-MULT_OR_ZERO(A(FUNC_X1,SRC_TYPE_1_1), kappa_j)*&
                b1(P_mod)*s1**2/Wb1(P_mod)
            RES(DER_1) = A(FUNC_X2,SRC_TYPE_1_1)+RES(DER_1)
            RES(DER_1) = RES(DER_1)-MULT_OR_ZERO(A(DER_X1,SRC_TYPE_1_1), kappa_j)*&
                (Dh1*bjh1(P_mod)*s1**2/Wb1(P_mod))
            RES(DER_1) = (A(DER_X2,SRC_TYPE_1_1)*Dh2*&
                (Wb(P_mod)+DJH2))/Wb1(P_mod)+RES(DER_1)

            RES(DER_1)=RES(DER_1)*r
        ENDASSOCIATE
    END FUNCTION

    PURE FUNCTION GET_INT_RECV_PROXIES_FOR_BELOW_SRCS(Layer, n, A) RESULT(RES) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN)::A(4, 3)
        COMPLEX(DP)::RES(FUNC_1:DER_1)

        COMPLEX(DP)::  Dj1, Dj2, Dh1, Dh2,  W 
        COMPLEX(DP) ::  DJH1, DJH2, DD2, DD1 
        COMPLEX(DP), DIMENSION(T_mod:P_mod) ::  Wa1, Wa, b1, a1, Wb, Wb1
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        ASSOCIATE(r=>Layer%Spherical_Layer%r2,&
                &s=>Layer%Spherical_Layer%s,&
                &kappa_j=>Layer%kappa_j(n),&
                &kappa_h=>Layer%kappa_h(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)

            CALL GET_DERIVATIVES(Layer, n, Dj1, Dj2, Dh1, Dh2) 
            s1=R_ONE-s

            CALL GET_DERIVATIVES_RATIOS(Dj1, Dj2, Dh1, Dh2, &
                DJH1, DJH2, DD1, DD2)

            W=kappa_j*kappa_h
            CALL ACCURATE_ADD_ONE_TO_MULTS(W, a_bkg, b_bkg, &
                Wa, Wb, Wa1, Wb1, a1, b1)


            ! RC_E_LT INT_RECV_PROXY_X2 
            RES(FUNC_1) = C_ZERO
            RES(FUNC_1) = RES(FUNC_1)-A(FUNC_X1,SRC_TYPE_0_1)*s1**2
            RES(FUNC_1) = (MULT_OR_ZERO(A(FUNC_X2,SRC_TYPE_0_1), kappa_h)*&
                a1(T_mod))/(Wa1(T_mod)*s1)+RES(FUNC_1)
            RES(FUNC_1) = RES(FUNC_1)-(A(DER_X1,SRC_TYPE_0_1)*&
                Dh1*(DJH1*Wa(T_mod)+C_ONE)*s1**2)/Wa1(T_mod)
            RES(FUNC_1) = (MULT_OR_ZERO(A(DER_X2,SRC_TYPE_0_1), kappa_h)*&
                Dh2*(DJH2*a_bkg(T_mod)+C_ONE))/(Wa1(T_mod)*s1)+RES(FUNC_1)

            RES(FUNC_1)=RES(FUNC_1)*r**2

            ! RC_E_R INT_RECV_PROXY_X2 
            RES(FUNC_2) = C_ZERO
            RES(FUNC_2) = RES(FUNC_2)-A(FUNC_X1,SRC_TYPE_0_0)*s1
            RES(FUNC_2) = MULT_OR_ZERO(A(FUNC_X2,SRC_TYPE_0_0),kappa_h)*&
                a1(P_mod)/(Wa1(P_mod)*s1)+RES(FUNC_2)
            RES(FUNC_2) = RES(FUNC_2)-(A(DER_X1,SRC_TYPE_0_0)*&
                Dh1*(DJH1*Wa(P_mod)+C_ONE)*s1)/Wa1(P_mod)
            RES(FUNC_2) = MULT_OR_ZERO(A(DER_X2,SRC_TYPE_0_0), kappa_h)*&
                Dh2*(DJH2*a_bkg(P_mod)+C_ONE)/(Wa1(P_mod)*s1)+RES(FUNC_2)

            RES(FUNC_2)=RES(FUNC_2)*r

            ! RC_E_LP INT_RECV_PROXY_X2 
            RES(DER_1) = C_ZERO
            RES(DER_1) = RES(DER_1)-A(FUNC_X1,SRC_TYPE_1_1)*s1
            RES(DER_1) = MULT_OR_ZERO(A(FUNC_X2,SRC_TYPE_1_1), kappa_h)*&
                a1(P_mod)/(Wa1(P_mod)*s1)+RES(DER_1)
            RES(DER_1) = RES(DER_1)-(A(DER_X1,SRC_TYPE_1_1)*&
                Dh1*(DJH1*Wa(P_mod)+C_ONE)*s1)/Wa1(P_mod)
            RES(DER_1) = MULT_OR_ZERO(A(DER_X2,SRC_TYPE_1_1),kappa_h)*&
                Dh2*(DJH2*a_bkg(P_mod)+C_ONE)/(Wa1(P_mod)*s1)+RES(DER_1)

            RES(DER_1)=RES(DER_1)*r
        ENDASSOCIATE
    ENDFUNCTION

    PURE    FUNCTION GET_PROXIES_FOR_OBS_AT_LAYER_TOP(Layer, n, A) RESULT(RES) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN)::A(4, 3)
        COMPLEX(DP)::RES(RC_E_LP:RC_H_RL)

        COMPLEX(DP) :: Dj1, Dj2, Dh1, Dh2,  W
        COMPLEX(DP) ::  DJH1, DJH2, DD2, DD1
        COMPLEX(DP), DIMENSION(T_mod:P_mod) ::  Wb1, Wb, b1, bjh1, a1, Wa, Wa1
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        ASSOCIATE(r=>Layer%Spherical_Layer%r2,&
                &s=>Layer%Spherical_Layer%s,&
                &kappa_j=>Layer%kappa_j(n),&
                &kappa_h=>Layer%kappa_h(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)

            CALL GET_DERIVATIVES(Layer, n, Dj1, Dj2, Dh1, Dh2) 

            s1=R_ONE-s

            CALL GET_DERIVATIVES_RATIOS(Dj1, Dj2, Dh1, Dh2, &
                DJH1, DJH2, DD1, DD2)

            W=MULT_OR_ZERO(kappa_j, kappa_h)
            CALL ACCURATE_ADD_ONE_TO_MULTS(W, a_bkg, b_bkg, &
                Wa, Wb, Wa1, Wb1, a1, b1)


            bjh1=b_bkg
            CALL ZEROISE_WRT_ONE(ABS(DJH1),bjh1)
            bjh1=bjh1+DJH1

            ! RC_E_LP INT_S2 P_mod 
            RES(RC_E_LP) = C_ZERO
            RES(RC_E_LP) = RES(RC_E_LP)-(MULT_OR_ZERO(A(FUNC_X1,DER_1),kappa_j)*&
                b1(P_mod)*s1**2)/(Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)
            RES(RC_E_LP) = RES(RC_E_LP)+(A(FUNC_X2,DER_1)*Wb1(P_mod))/(Dh2*Wb(P_mod)+&
                Wb1(P_mod)+DJH2*Dh2)
            RES(RC_E_LP) = RES(RC_E_LP)-(MULT_OR_ZERO(A(DER_X1,DER_1),kappa_j)*&
                Dh1*bjh1(P_mod)*s1**2)/(Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)
            RES(RC_E_LP) = RES(RC_E_LP)+(A(DER_X2,DER_1)*Dh2*(Wb(P_mod)+DJH2))/&
                (Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)

            ! RC_E_LT INT_S2 T_mod 
            RES(RC_E_LT) = C_ZERO
            RES(RC_E_LT) = RES(RC_E_LT)-(MULT_OR_ZERO(A(FUNC_X1,FUNC_1),kappa_j)*&
                b1(T_mod)*s1**3)/Wb1(T_mod)
            RES(RC_E_LT) = RES(RC_E_LT)+C_ONE*A(FUNC_X2,FUNC_1)
            RES(RC_E_LT) = RES(RC_E_LT)-(MULT_OR_ZERO(A(DER_X1,FUNC_1),kappa_j)*&
                Dh1*bjh1(T_mod)*s1**3)/Wb1(T_mod)
            RES(RC_E_LT) = (A(DER_X2,FUNC_1)*Dh2*(Wb(T_mod)+DJH2))/Wb1(T_mod)+RES(RC_E_LT)

            ! RC_E_LR INT_S2 P_mod 
            RES(RC_E_LR) = C_ZERO
            RES(RC_E_LR) = RES(RC_E_LR)-(MULT_OR_ZERO(A(FUNC_X1,FUNC_2),kappa_j)*&
                b1(P_mod)*s1**2)/Wb1(P_mod)
            RES(RC_E_LR) = RES(RC_E_LR)+C_ONE*A(FUNC_X2,FUNC_2)
            RES(RC_E_LR) = RES(RC_E_LR)-(MULT_OR_ZERO(A(DER_X1,FUNC_2),kappa_j)*&
                Dh1*bjh1(P_mod)*s1**2)/Wb1(P_mod)
            RES(RC_E_LR) = RES(RC_E_LR)+(A(DER_X2,FUNC_2)*Dh2*(Wb(P_mod)+DJH2))/Wb1(P_mod)

            ! RC_E_RL INT_S2 P_mod 
            RES(RC_E_RL) = C_ZERO
            RES(RC_E_RL) = RES(RC_E_RL)-(MULT_OR_ZERO(A(FUNC_X1,DER_1),kappa_j)*&
                b1(P_mod)*s1**2)/(Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)
            RES(RC_E_RL) = RES(RC_E_RL)+(A(FUNC_X2,DER_1)*Wb1(P_mod))/&
                (Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)
            RES(RC_E_RL) = RES(RC_E_RL)-(MULT_OR_ZERO(A(DER_X1,DER_1),kappa_j)*&
                Dh1*bjh1(P_mod)*s1**2)/(Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)
            RES(RC_E_RL) = RES(RC_E_RL)+(A(DER_X2,DER_1)*Dh2*(Wb(P_mod)+DJH2))/&
                (Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)

            ! RC_E_RR INT_S2 P_mod 
            RES(RC_E_RR) = C_ZERO
            RES(RC_E_RR) = RES(RC_E_RR)-(MULT_OR_ZERO(A(FUNC_X1,FUNC_2),kappa_j)*&
                b1(P_mod)*s1**2)/Wb1(P_mod)
            RES(RC_E_RR) = RES(RC_E_RR)+C_ONE*A(FUNC_X2,FUNC_2)
            RES(RC_E_RR) = RES(RC_E_RR)-(MULT_OR_ZERO(A(DER_X1,FUNC_2),kappa_j)*&
                Dh1*bjh1(P_mod)*s1**2)/Wb1(P_mod)
            RES(RC_E_RR) = RES(RC_E_RR)+(A(DER_X2,FUNC_2)*Dh2*(Wb(P_mod)+DJH2))/Wb1(P_mod)

            ! RC_H_LP INT_S2 P_mod 
            RES(RC_H_LP) = C_ZERO
            RES(RC_H_LP) = RES(RC_H_LP)-(MULT_OR_ZERO(A(FUNC_X1,DER_1),kappa_j)*&
                b1(P_mod)*s1**2)/(Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)
            RES(RC_H_LP) = RES(RC_H_LP)+(A(FUNC_X2,DER_1)*Wb1(P_mod))/&
                (Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)
            RES(RC_H_LP) = RES(RC_H_LP)-(MULT_OR_ZERO(A(DER_X1,DER_1),kappa_j)*&
                Dh1*bjh1(P_mod)*s1**2)/(Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)
            RES(RC_H_LP) = RES(RC_H_LP)+(A(DER_X2,DER_1)*Dh2*(Wb(P_mod)+DJH2))/&
                (Dh2*Wb(P_mod)+Wb1(P_mod)+DJH2*Dh2)

            ! RC_H_LT INT_S2 T_mod 
            RES(RC_H_LT) = C_ZERO
            RES(RC_H_LT) = RES(RC_H_LT)-(MULT_OR_ZERO(A(FUNC_X1,FUNC_1),kappa_j)*&
                b1(T_mod)*s1**3)/Wb1(T_mod)
            RES(RC_H_LT) = RES(RC_H_LT)+C_ONE*A(FUNC_X2,FUNC_1)
            RES(RC_H_LT) = RES(RC_H_LT)-(MULT_OR_ZERO(A(DER_X1,FUNC_1),kappa_j)*&
                Dh1*bjh1(T_mod)*s1**3)/Wb1(T_mod)
            RES(RC_H_LT) = (A(DER_X2,FUNC_1)*Dh2*(Wb(T_mod)+DJH2))/Wb1(T_mod)+RES(RC_H_LT)

            ! RC_H_LR INT_S2 P_mod 
            RES(RC_H_LR) = C_ZERO
            RES(RC_H_LR) = RES(RC_H_LR)-(MULT_OR_ZERO(A(FUNC_X1,FUNC_2),kappa_j)*&
                b1(P_mod)*s1**2)/Wb1(P_mod)
            RES(RC_H_LR) = RES(RC_H_LR)+C_ONE*A(FUNC_X2,FUNC_2)
            RES(RC_H_LR) = RES(RC_H_LR)-(MULT_OR_ZERO(A(DER_X1,FUNC_2),kappa_j)*&
                Dh1*bjh1(P_mod)*s1**2)/Wb1(P_mod)
            RES(RC_H_LR) = RES(RC_H_LR)+(A(DER_X2,FUNC_2)*Dh2*(Wb(P_mod)+DJH2))/Wb1(P_mod)

            ! RC_H_RL INT_S2 T_mod 
            RES(RC_H_RL) = C_ZERO
            RES(RC_H_RL) = RES(RC_H_RL)-(MULT_OR_ZERO(A(FUNC_X1,FUNC_1),kappa_j)*&
                b1(T_mod)*s1**3)/Wb1(T_mod)
            RES(RC_H_RL) = RES(RC_H_RL)+C_ONE*A(FUNC_X2,FUNC_1)
            RES(RC_H_RL) = RES(RC_H_RL)-(MULT_OR_ZERO(A(DER_X1,FUNC_1),kappa_j)*&
                Dh1*bjh1(T_mod)*s1**3)/Wb1(T_mod)
            RES(RC_H_RL) = (A(DER_X2,FUNC_1)*Dh2*(Wb(T_mod)+DJH2))/Wb1(T_mod)+RES(RC_H_RL)

            RES=RES*r**3
        ENDASSOCIATE
    END FUNCTION

    PURE FUNCTION GET_PROXIES_FOR_OBS_AT_LAYER_BOTTOM(Layer, n, A) RESULT(RES) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN)::A(4, 3)
        COMPLEX(DP)::RES(RC_E_LP:RC_H_RL)

        COMPLEX(DP) ::  Dj1, Dj2, Dh1, Dh2,  W 
        COMPLEX(DP) ::  DJH1, DJH2, DD2, DD1 
        COMPLEX(DP), DIMENSION(T_mod:P_mod) ::  Wa1, Wa, b1, a1, Wb, Wb1
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        ASSOCIATE(r=>Layer%Spherical_Layer%r2,&
                &s=>Layer%Spherical_Layer%s,&
                &kappa_j=>Layer%kappa_j(n),&
                &kappa_h=>Layer%kappa_h(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)

            CALL GET_DERIVATIVES(Layer, n, Dj1, Dj2, Dh1, Dh2) 
            s1=R_ONE-s

            CALL GET_DERIVATIVES_RATIOS(Dj1, Dj2, Dh1, Dh2, &
                DJH1, DJH2, DD1, DD2)

            W=kappa_j*kappa_h
            CALL ACCURATE_ADD_ONE_TO_MULTS(W, a_bkg, b_bkg, &
                Wa, Wb, Wa1, Wb1, a1, b1)

            ! RC_E_LP INT_S1 P_mod 
            RES(RC_E_LP) = C_ZERO
            RES(RC_E_LP) = RES(RC_E_LP)-(A(FUNC_X1,DER_1)*Wa1(P_mod)*s1**3)/&
                (DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)
            RES(RC_E_LP) = (MULT_OR_ZERO(A(FUNC_X2,DER_1),kappa_h)*&
                a1(P_mod)*s1)/(DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)+RES(RC_E_LP)
            RES(RC_E_LP) = RES(RC_E_LP)-(A(DER_X1,DER_1)*Dh1*(DJH1*Wa(P_mod)+C_ONE)*&
                s1**3)/(DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)
            RES(RC_E_LP) = (MULT_OR_ZERO(A(DER_X2,DER_1),kappa_h)*&
                Dh2*(DJH2*a_bkg(P_mod)+C_ONE)*s1)/(DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)&
                +RES(RC_E_LP)

            ! RC_E_LT INT_S1 T_mod 
            RES(RC_E_LT) = C_ZERO
            RES(RC_E_LT) = RES(RC_E_LT)-A(FUNC_X1,FUNC_1)*s1**3
            RES(RC_E_LT) = (MULT_OR_ZERO(A(FUNC_X2,FUNC_1),kappa_h)*a1(T_mod))/Wa1(T_mod)+RES(RC_E_LT)
            RES(RC_E_LT) = RES(RC_E_LT)-(A(DER_X1,FUNC_1)*Dh1*(DJH1*Wa(T_mod)+C_ONE)*s1**3)/Wa1(T_mod)
            RES(RC_E_LT) = (MULT_OR_ZERO(A(DER_X2,FUNC_1),kappa_h)*Dh2*&
                (DJH2*a_bkg(T_mod)+C_ONE))/Wa1(T_mod)+RES(RC_E_LT)

            ! RC_E_LR INT_S1 P_mod 
            RES(RC_E_LR) = C_ZERO
            RES(RC_E_LR) = RES(RC_E_LR)-A(FUNC_X1,FUNC_2)*s1**3
            RES(RC_E_LR) = (MULT_OR_ZERO(A(FUNC_X2,FUNC_2),kappa_h)*a1(P_mod)*s1)/Wa1(P_mod)&
                &+RES(RC_E_LR)
            RES(RC_E_LR) = RES(RC_E_LR)-(A(DER_X1,FUNC_2)*Dh1*(DJH1*Wa(P_mod)+C_ONE)*s1**3)/Wa1(P_mod)
            RES(RC_E_LR) = (MULT_OR_ZERO(A(DER_X2,FUNC_2),kappa_h)*Dh2*(DJH2&
                &*a_bkg(P_mod)+C_ONE)*s1)/Wa1(P_mod)+RES(RC_E_LR)

            ! RC_E_RL INT_S1 P_mod 
            RES(RC_E_RL) = C_ZERO
            RES(RC_E_RL) = RES(RC_E_RL)-(A(FUNC_X1,DER_1)*Wa1(P_mod)*s1**3)/&
                (DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)
            RES(RC_E_RL) = (MULT_OR_ZERO(A(FUNC_X2,DER_1),kappa_h)*a1(P_mod)*s1)/&
                (DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)+RES(RC_E_RL)
            RES(RC_E_RL) = RES(RC_E_RL)-(A(DER_X1,DER_1)*Dh1*&
                (DJH1*Wa(P_mod)+C_ONE)*s1**3)/(DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)
            RES(RC_E_RL) = (MULT_OR_ZERO(A(DER_X2,DER_1),kappa_h)*Dh2*&
                (DJH2*a_bkg(P_mod)+C_ONE)*s1)/(DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)+RES(RC_E_RL)

            ! RC_E_RR INT_S1 P_mod 
            RES(RC_E_RR) = C_ZERO
            RES(RC_E_RR) = RES(RC_E_RR)-A(FUNC_X1,FUNC_2)*s1**3
            RES(RC_E_RR) = (MULT_OR_ZERO(A(FUNC_X2,FUNC_2),kappa_h)*a1(P_mod)*s1)/Wa1(P_mod)&
                &+RES(RC_E_RR)
            RES(RC_E_RR) = RES(RC_E_RR)-(A(DER_X1,FUNC_2)*Dh1*(DJH1*Wa(P_mod)+C_ONE)*s1**3)/Wa1(P_mod)
            RES(RC_E_RR) = (MULT_OR_ZERO(A(DER_X2,FUNC_2),kappa_h)*Dh2*(DJH2&
                &*a_bkg(P_mod)+C_ONE)*s1)/Wa1(P_mod)+RES(RC_E_RR)

            ! RC_H_LP INT_S1 P_mod 
            RES(RC_H_LP) = C_ZERO
            RES(RC_H_LP) = RES(RC_H_LP)-(A(FUNC_X1,DER_1)*Wa1(P_mod)*s1**3)/&
                (DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)
            RES(RC_H_LP) = (MULT_OR_ZERO(A(FUNC_X2,DER_1),kappa_h)*a1(P_mod)*s1)/&
                (DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)+RES(RC_H_LP)
            RES(RC_H_LP) = RES(RC_H_LP)-(A(DER_X1,DER_1)*Dh1*&
                (DJH1*Wa(P_mod)+C_ONE)*s1**3)/(DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)
            RES(RC_H_LP) = (MULT_OR_ZERO(A(DER_X2,DER_1),kappa_h)*Dh2*&
                (DJH2*a_bkg(P_mod)+C_ONE)*s1)/(DJH1*Dh1*Wa(P_mod)+Wa1(P_mod)+Dh1)+RES(RC_H_LP)

            ! RC_H_LT INT_S1 T_mod 
            RES(RC_H_LT) = C_ZERO
            RES(RC_H_LT) = RES(RC_H_LT)-A(FUNC_X1,FUNC_1)*s1**3
            RES(RC_H_LT) = (MULT_OR_ZERO(A(FUNC_X2,FUNC_1),kappa_h)*a1(T_mod))/Wa1(T_mod)+RES(RC_H_LT)
            RES(RC_H_LT) = RES(RC_H_LT)-(A(DER_X1,FUNC_1)*Dh1*(DJH1*Wa(T_mod)+C_ONE)*s1**3)/Wa1(T_mod)
            RES(RC_H_LT) = (MULT_OR_ZERO(A(DER_X2,FUNC_1),kappa_h)*Dh2*(DJH2*a_bkg(T_mod)+C_ONE))/&
                Wa1(T_mod)+RES(RC_H_LT)

            ! RC_H_LR INT_S1 P_mod 
            RES(RC_H_LR) = C_ZERO
            RES(RC_H_LR) = RES(RC_H_LR)-A(FUNC_X1,FUNC_2)*s1**3
            RES(RC_H_LR) = (MULT_OR_ZERO(A(FUNC_X2,FUNC_2),kappa_h)*&
                a1(P_mod)*s1)/Wa1(P_mod)+RES(RC_H_LR)
            RES(RC_H_LR) = RES(RC_H_LR)-(A(DER_X1,FUNC_2)*Dh1*(DJH1*Wa(P_mod)+C_ONE)*s1**3)/Wa1(P_mod)
            RES(RC_H_LR) = (MULT_OR_ZERO(A(DER_X2,FUNC_2),kappa_h)*&
                Dh2*(DJH2*a_bkg(P_mod)+C_ONE)*s1)/Wa1(P_mod)+RES(RC_H_LR)

            ! RC_H_RL INT_S1 T_mod 
            RES(RC_H_RL) = C_ZERO
            RES(RC_H_RL) = RES(RC_H_RL)-A(FUNC_X1,FUNC_1)*s1**3
            RES(RC_H_RL) = (MULT_OR_ZERO(A(FUNC_X2,FUNC_1),kappa_h)*&
                a1(T_mod))/Wa1(T_mod)+RES(RC_H_RL)
            RES(RC_H_RL) = RES(RC_H_RL)-(A(DER_X1,FUNC_1)*Dh1*&
                (DJH1*Wa(T_mod)+C_ONE)*s1**3)/Wa1(T_mod)
            RES(RC_H_RL) = (MULT_OR_ZERO(A(DER_X2,FUNC_1),kappa_h)*Dh2*&
                &(DJH2*a_bkg(T_mod)+C_ONE))/Wa1(T_mod)+RES(RC_H_RL)


            RES=RES*r**3
        ENDASSOCIATE
    ENDFUNCTION

    PURE FUNCTION GET_RECV_PROXIES_FOR_OBS_AT_LAYER_BOTTOM(Layer, n) RESULT(RES) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP)::RES(RC_E_LP:RC_H_RL)

        COMPLEX(DP) :: Dj1, Dj2, Dh1, Dh2,   W
        COMPLEX(DP) ::  DJH1, DJH2, DD2, DD1
        COMPLEX(DP), DIMENSION(T_mod:P_mod) ::  Wb1, Wb, b1, bjh1, a1, Wa1, Wa
        REAL(DP)::s1
        ASSOCIATE(r=>Layer%Spherical_Layer%r2,&
                &s=>Layer%Spherical_Layer%s,&
                &kappa_j=>Layer%kappa_j(n),&
                &kappa_h=>Layer%kappa_h(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)

            CALL GET_DERIVATIVES(Layer, n, Dj1, Dj2, Dh1, Dh2) 

            s1=R_ONE-s

            CALL GET_DERIVATIVES_RATIOS(Dj1, Dj2, Dh1, Dh2, &
                DJH1, DJH2, DD1, DD2)

            W=kappa_j*kappa_h
            CALL ACCURATE_ADD_ONE_TO_MULTS(W, a_bkg, b_bkg, &
                Wa, Wb, Wa1, Wb1, a1, b1)

            bjh1=b_bkg
            CALL ZEROISE_WRT_ONE(ABS(DJH1),bjh1)
            bjh1=bjh1+DJH1

            ! RC_E_LP SAME_LAYER_R1 P_mod 
            RES(RC_E_LP) = MULT_OR_ZERO((Dh1*b_bkg(P_mod)+b_bkg(P_mod)+DJH1*Dh1&
                &+C_ONE)/(Wb1(P_mod)*n*(n+C_ONE)*r**2*s1),kappa_j)

            ! RC_E_LT SAME_LAYER_R1 T_mod 
            RES(RC_E_LT) = MULT_OR_ZERO(b1(T_mod)/(Wb1(T_mod)*n*(n+C_ONE)*r),kappa_j)

            ! RC_E_LR SAME_LAYER_R1 P_mod 
            RES(RC_E_LR) = MULT_OR_ZERO((Dh1*b_bkg(P_mod)+b_bkg(P_mod)+DJH1*Dh1+C_ONE)/(Wb1(P_mod)&
                &*r**2*s1),kappa_j)

            ! RC_E_RL SAME_LAYER_R1 P_mod 
            RES(RC_E_RL) = MULT_OR_ZERO(b1(P_mod)/(Wb1(P_mod)*r**2*s1),kappa_j)

            ! RC_E_RR SAME_LAYER_R1 P_mod 
            RES(RC_E_RR) = MULT_OR_ZERO((b1(P_mod)*n*(n+C_ONE))/(Wb1(P_mod)*r**2*s1),kappa_j)

            ! RC_H_LP SAME_LAYER_R1 P_mod 
            RES(RC_H_LP) = MULT_OR_ZERO(b1(P_mod)/(Wb1(P_mod)*n*(n+C_ONE)*r),kappa_j)

            ! RC_H_LT SAME_LAYER_R1 T_mod 
            RES(RC_H_LT) = MULT_OR_ZERO((Dh1*b_bkg(T_mod)+b_bkg(T_mod)+DJH1*Dh1&
                &+C_ONE)/(Wb1(T_mod)*n*(n+C_ONE)*r**2*s1),kappa_j)

            ! RC_H_LR SAME_LAYER_R1 P_mod 
            RES(RC_H_LR) = MULT_OR_ZERO(b1(P_mod)/(Wb1(P_mod)*r),kappa_j)

            ! RC_H_RL SAME_LAYER_R1 T_mod 
            RES(RC_H_RL) = MULT_OR_ZERO(b1(T_mod)/(Wb1(T_mod)*r**2*s1),kappa_j)
        ENDASSOCIATE
    END FUNCTION

    PURE FUNCTION GET_RECV_PROXIES_FOR_OBS_AT_LAYER_TOP(Layer, n) RESULT(RES) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP)::RES(RC_E_LP:RC_H_RL)

        COMPLEX(DP) ::  Dj1, Dj2, Dh1, Dh2,  W 
        COMPLEX(DP) ::  DJH1, DJH2, DD2, DD1 
        COMPLEX(DP), DIMENSION(T_mod:P_mod) ::  Wa1, Wa, b1, a1, Wb, Wb1
        REAL(DP)::s1
        ASSOCIATE(r=>Layer%Spherical_Layer%r2,&
                &s=>Layer%Spherical_Layer%s,&
                &kappa_j=>Layer%kappa_j(n),&
                &kappa_h=>Layer%kappa_h(n),&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                &)
            CALL GET_DERIVATIVES(Layer, n, Dj1, Dj2, Dh1, Dh2) 
            s1=R_ONE-s

            CALL GET_DERIVATIVES_RATIOS(Dj1, Dj2, Dh1, Dh2, &
                DJH1, DJH2, DD1, DD2)

            W=kappa_j*kappa_h
            CALL ACCURATE_ADD_ONE_TO_MULTS(W, a_bkg, b_bkg, &
                Wa, Wb, Wa1, Wb1, a1, b1)

            ! RC_E_LP SAME_LAYER_R2 P_mod 
            RES(RC_E_LP) = MULT_OR_ZERO((DJH2*Dh2*a_bkg(P_mod)+a_bkg(P_mod)+Dh2&
                &+C_ONE)/(Wa1(P_mod)*n*(n+C_ONE)*r**2*s1),kappa_h)

            ! RC_E_LT SAME_LAYER_R2 T_mod 
            RES(RC_E_LT) = MULT_OR_ZERO(a1(T_mod)/(Wa1(T_mod)*n*(n+C_ONE)*r*s1),kappa_h)

            ! RC_E_LR SAME_LAYER_R2 P_mod 
            RES(RC_E_LR) = MULT_OR_ZERO((DJH2*Dh2*a_bkg(P_mod)+a_bkg(P_mod)+Dh2+C_ONE)/(Wa1(P_mod)&
                &*r**2*s1),kappa_h)

            ! RC_E_RL SAME_LAYER_R2 P_mod 
            RES(RC_E_RL) = MULT_OR_ZERO(a1(P_mod)/(Wa1(P_mod)*r**2*s1),kappa_h)

            ! RC_E_RR SAME_LAYER_R2 P_mod 
            RES(RC_E_RR) = MULT_OR_ZERO((a1(P_mod)*n*(n+C_ONE))/(Wa1(P_mod)*r**2*s1),kappa_h)

            ! RC_H_LP SAME_LAYER_R2 P_mod 
            RES(RC_H_LP) = MULT_OR_ZERO(a1(P_mod)/(Wa1(P_mod)*n*(n+C_ONE)*r*s1),kappa_h)

            ! RC_H_LT SAME_LAYER_R2 T_mod 
            RES(RC_H_LT) = MULT_OR_ZERO((DJH2*Dh2*a_bkg(T_mod)+a_bkg(T_mod)+Dh2&
                &+C_ONE)/(Wa1(T_mod)*n*(n+C_ONE)*r**2*s1),kappa_h)

            ! RC_H_LR SAME_LAYER_R2 P_mod 
            RES(RC_H_LR) = MULT_OR_ZERO(a1(P_mod)/(Wa1(P_mod)*r*s1),kappa_h)

            ! RC_H_RL SAME_LAYER_R2 T_mod 
            RES(RC_H_RL) = MULT_OR_ZERO(a1(T_mod)/(Wa1(T_mod)*r**2*s1),kappa_h)
        ENDASSOCIATE
    ENDFUNCTION

    PURE SUBROUTINE GET_DERIVATIVES_RATIOS(Dj1, Dj2, Dh1, Dh2, &
            DJH1, DJH2, DD1, DD2)
        COMPLEX(DP), INTENT(IN) :: Dj1, Dj2, Dh1, Dh2
        COMPLEX(DP), INTENT(OUT) :: DJH1, DJH2, DD1, DD2

        DJH1=Dj1/Dh1
        DJH2=Dj2/Dh2

        DD1=(Dj1+C_ONE)/(Dh1+C_ONE)
        DD2=(Dj2+C_ONE)/(Dh2+C_ONE)
    ENDSUBROUTINE

    PURE SUBROUTINE ACCURATE_ADD_ONE_TO_MULTS(W, a, b, &
            Wa, Wb, Wa1, Wb1, a1, b1)
        COMPLEX(DP), INTENT(IN):: W, a(2), b(2)
        COMPLEX(DP), INTENT(OUT) :: Wa(2), Wb(2), Wa1(2), Wb1(2), a1(2), b1(2)

        Wa=MULT_OR_ZERO(W,a)
        Wa1=Wa
        CALL ZEROISE_WRT_ONE(R_ONE,Wa1)
        Wa1 = Wa1+C_ONE

        Wb=MULT_OR_ZERO(W,b)
        Wb1=Wb
        CALL ZEROISE_WRT_ONE(R_ONE,Wb1)
        Wb1 = Wb1+C_ONE

        b1=b
        CALL ZEROISE_WRT_ONE(R_ONE,b1)
        b1=b1+C_ONE

        a1=a
        CALL ZEROISE_WRT_ONE(R_ONE,a1)
        a1=a1+C_ONE
    ENDSUBROUTINE

END MODULE  SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
