MODULE  SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE RADIAL_INTEGRATION_CTLS
    USE SERIES_ASYMPTOTICS

    USE RADIAL_DATA_TYPES_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE RADIAL_DOUBLE_INT_INCLUDES
    USE MODIFIED_FUNCTIONS_MODULE

    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE LAYERED_MEDIA_MODULE
    USE TIMER_MODULE
    IMPLICIT NONE


    PRIVATE

    PUBLIC :: DOUBLE_INTEGRATE_RADIAL
CONTAINS

!#define no_asymp

#ifdef USE_OPEN_ACC
#undef USE_OPEN_ACC
#endif
   SUBROUTINE DOUBLE_INTEGRATE_RADIAL(bkg, rad_op, mpi, SERIES) 
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(IE_LP:IE_RR2)
        COMPLEX(DP), DIMENSION (3, SIZE(rad_op%Layers)) :: Src_proxy_top, Src_proxy_bot
        COMPLEX(DP) :: cont_up(FUNC_1:DER_1), cont_down(FUNC_1:DER_1), cont(2)
        COMPLEX(DP)::  C_MAIN(4, 3, 1 : SERIES(IE_LP)%Nterms, SIZE(rad_op%Layers))
        COMPLEX(DP)::  C_RR(4, 1: SERIES(IE_LP)%Nterms, SIZE(rad_op%Layers))
        COMPLEX(DP) ::  TMP(IE_LP:IE_RR)
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(IE_LP:IE_RR)
        INTEGER :: N(2) 
        INTEGER:: I, Ir, Is, Ir1, Ir2, Nterms 

        Nterms=SERIES(IE_LP)%Nterms
        N=GET_SUB_ARRAY_INDEXES(Nterms, mpi)

        DO I=IE_LP, IE_RR2
            SERIES(I)%S=C_ZERO
        ENDDO

        CALL PREPARE_QUADRATURE_COEFFS(rad_op, mpi, Nterms, C_MAIN, C_RR)
        CALL DOUBLE_INTEGRATE_MATCH(bkg, rad_op, mpi, C_MAIN, C_RR, SERIES) 
        CALL LOGGER("DOUBLE MATCH WERE DONE ")

        IF (rad_op%Nr>1) THEN
#if defined (USE_OPENMP) && !defined(USE_OPEN_ACC)
            !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(I, Is, Ir, Ir1, Ir2, Src_proxy_top, Src_proxy_bot, &
            !$OMP& cont_down, cont_up, TMP, cont)
            !$OMP DO SCHEDULE(GUIDED)
#endif 
            DO I=N(1), N(2)
                DO Is=1, rad_op%Nr
                    Src_proxy_top(:,Is)=GET_SRC_PROXIES_BND_N(rad_op%Layers(Is),&
                        I, AT_LAYER_TOP, C_MAIN(:,:,I,Is))
                    Src_proxy_bot(:,Is)=GET_SRC_PROXIES_BND_N(rad_op%Layers(Is),&
                        I, AT_LAYER_BOTTOM, C_MAIN(:,:,I,Is))
                ENDDO
                DO Is=1, rad_op%Nr

                    cont_up(IE_LP_SRC)=Src_proxy_top(IE_LP_SRC, Is)
                    cont_up(IE_LT_SRC)=Src_proxy_top(IE_LT_SRC, Is)
                    cont_up(IE_LR_SRC)=Src_proxy_top(IE_LR_SRC, Is)

                    cont_down(IE_LP_SRC)=Src_proxy_bot(IE_LP_SRC, Is)
                    cont_down(IE_LT_SRC)=Src_proxy_bot(IE_LT_SRC, Is)
                    cont_down(IE_LR_SRC)=Src_proxy_bot(IE_LR_SRC, Is)

                    DO Ir=Is+1, rad_op%Nr

                        TMP=INTEGRATE_NOT_MATCH_N(cont_up, rad_op%Layers(Ir),&
                            C_MAIN(:,:,I,Ir), I, AT_LAYER_BOTTOM)

                        Ir1=Is+(Ir*(Ir-1))/2
                        Ir2=Is+rad_op%Nr*(Ir-1)

                        SERIES(IE_LP)%S(I,Ir1)=TMP(IE_LP)
                        SERIES(IE_LT)%S(I,Ir1)=TMP(IE_LT)
                        SERIES(IE_LR)%S(I,Ir2)=TMP(IE_LR)
                        SERIES(IE_RR)%S(I,Ir1)=TMP(IE_RR)

                        cont=CONTINUE_FIELD_UP(rad_op%Layers(Ir), I)
                        cont_up(IE_LP_SRC)=cont_up(IE_LP_SRC)*cont(P_mod)
                        cont_up(IE_LT_SRC)=cont_up(IE_LT_SRC)*cont(T_mod)
                        cont_up(IE_LR_SRC)=cont_up(IE_LR_SRC)*cont(P_mod)
                    ENDDO

                    DO Ir=Is-1,1,-1

                        TMP=INTEGRATE_NOT_MATCH_N(cont_down, rad_op%Layers(Ir),&
                            C_MAIN(:,:,I, Ir), I, AT_LAYER_TOP)

                        Ir2=Is+rad_op%Nr*(Ir-1)

                        SERIES(IE_LR)%S(I,Ir2)=TMP(IE_LR)

                        cont=CONTINUE_FIELD_DOWN(rad_op%Layers(Ir), I)

                        cont_down(IE_LR_SRC)=cont_down(IE_LR_SRC)*cont(P_mod)
                    ENDDO

                ENDDO
            ENDDO
#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
            !$OMP ENDDO
            !$OMP ENDPARALLEL
#endif

            DO Is=2, rad_op%Nr
                Ir=Is-1
                Ir2=Is+rad_op%Nr*(Ir-1)
                A_CORR=ASYMPTOTICS_FOR_VERTICAL_TOUCH(bkg, rad_op%Layers, Is, AT_LAYER_BOTTOM)
            
#ifndef no_asymp
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(IE_LR), N, SERIES(IE_LR)%S(N(1):N(2),Ir2)) 
                SERIES(IE_LR)%A_CORR(Ir2)=A_CORR(IE_LR)
#endif
               ! PRINT*, "LLL 0", A_CORR(IE_RR)%TERMS(0,:)
               ! PRINT*, "LLL 1", A_CORR(IE_RR)%TERMS(1,:)
                !PRINT*, "AAA LL", A_CORR(IE_RR)%alpha 
 !               PRINT*, "LLL", Ir2
            ENDDO

            DO Is=1, rad_op%Nr-1
                Ir=Is+1
                Ir1=Is+(Ir*(Ir-1))/2
                Ir2=Is+rad_op%Nr*(Ir-1)

                A_CORR=ASYMPTOTICS_FOR_VERTICAL_TOUCH(bkg, rad_op%Layers, Is, AT_LAYER_TOP)

!                PRINT*, "RRR 0", A_CORR(IE_RR)%TERMS(0,:)
!                PRINT*, "RRR 1", A_CORR(IE_RR)%TERMS(1,:)
                !PRINT*, "AAA RR", A_CORR(IE_RR)%alpha
!                A_CORR(IE_LR)%TERMS(0,:)=-17 
!                PRINT*, "RRR", Ir2
#ifndef no_asymp
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(IE_LP), N, SERIES(IE_LP)%S(N(1):N(2),Ir1)) 
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(IE_LT), N, SERIES(IE_LT)%S(N(1):N(2),Ir1)) 
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(IE_RR), N, SERIES(IE_RR)%S(N(1):N(2),Ir1)) 
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(IE_LR), N, SERIES(IE_LR)%S(N(1):N(2),Ir2)) 
                A_CORR(IE_LP)%A=A_CORR(IE_LP)%TERMS(0, ASYMP_TYPE_1)

                SERIES(IE_LP)%A_CORR(Ir1)=A_CORR(IE_LP)
                SERIES(IE_LT)%A_CORR(Ir1)=A_CORR(IE_LT)
                SERIES(IE_RR)%A_CORR(Ir1)=A_CORR(IE_RR)
                SERIES(IE_LR)%A_CORR(Ir2)=A_CORR(IE_LR)
#endif
            ENDDO
        ENDIF
        CALL LOGGER("BEFORE TRANSFER")
        DO I=IE_LP, IE_RR
            CALL GET_ARRAY_SUM(SERIES(I)%S, mpi)
        ENDDO
        CALL LOGGER("AFTER TRANSFER")
        CALL ALL_SERIES_FOR_IE_RR2(SERIES, N)
        CALL LOGGER("IE RR2")
        CALL GET_ARRAY_SUM(SERIES(IE_RR2)%S, mpi)
    ENDSUBROUTINE


    SUBROUTINE ALL_SERIES_FOR_IE_RR2(SERIES, N)
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(IE_LP:IE_RR2)
        INTEGER, INTENT(IN) :: N(2)
        INTEGER :: J
        DO J=1, SERIES(IE_RR)%Nrr
            IF (ALLOCATED(SERIES(IE_RR)%A_CORR(J)%alpha)) THEN
                CALL CREATE_SERIES_FOR_IE_RR2(SERIES, J, N)
            ELSE
                CALL CREATE_SERIES_FOR_IE_RR2_NO_ASYMP(SERIES, J, N)
            ENDIF
        ENDDO 
    ENDSUBROUTINE

    SUBROUTINE PREPARE_QUADRATURE_COEFFS(rad_op, mpi, Nterms, C_MAIN, C_RR) 
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(IN) :: Nterms
        COMPLEX(DP), INTENT(OUT)::  C_MAIN(:, :, :, :)
        COMPLEX(DP), INTENT(OUT)::  C_RR(:, :, :)
        INTEGER ::  N_1(2,SIZE(rad_op%Layers)), N_2(2,SIZE(rad_op%Layers)) 
        INTEGER::  Is 


        CALL CALC_N_RANGES_FOR_ALL_LAYERS(rad_op, mpi, Nterms, N_1, N_2 ) 

        DO Is=1, rad_op%Nr
            C_MAIN(:, :, :, Is)=C_ZERO
            C_RR(:, :, Is)=C_ZERO
            ASSOCIATE(z=>rad_op%Layers(Is)%Spherical_Layer%z2,&
                    &s=>rad_op%Layers(Is)%Spherical_Layer%s,&
                    &r=>rad_op%Layers(Is)%Spherical_Layer%r2)


                C_MAIN(:, :, N_1(1,Is): N_1(2,Is), Is) =  GET_INTEGRATION_COEFFS_MAIN(z, s, N_1(:, Is))
                C_RR(:, N_1(1,Is): N_1(2,Is), Is) = GET_INTEGRATION_COEFFS_IE_RR_MATCH(z, s, N_1(:, Is))
                IF (N_2(1, Is)>0) THEN
                    C_MAIN(:, :, N_2(1,Is): N_2(2,Is), Is) =  GET_INTEGRATION_COEFFS_MAIN(z, s, N_2(:, Is))
                    C_RR(:, N_2(1,Is): N_2(2,Is), Is) = GET_INTEGRATION_COEFFS_IE_RR_MATCH(z, s, N_2(:, Is))
                ENDIF
            ENDASSOCIATE
        ENDDO

        CALL GET_ARRAY_SUM(C_MAIN, mpi)
        CALL GET_ARRAY_SUM(C_RR, mpi)

    ENDSUBROUTINE



    SUBROUTINE DOUBLE_INTEGRATE_MATCH(bkg, rad_op, mpi, C_MAIN, C_RR, SERIES) 
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(IE_LP:IE_RR2)
        COMPLEX(DP), INTENT(IN) ::  C_MAIN(:, :,  : , :)
        COMPLEX(DP), INTENT(IN)::  C_RR(:,:,:)
        INTEGER ::  N_1(2,SIZE(rad_op%Layers)), N_2(2,SIZE(rad_op%Layers)) 
        INTEGER::  Is, Ir1, Ir2, Nterms

        Nterms=SERIES(IE_LP)%Nterms

        CALL CALC_N_RANGES_FOR_ALL_LAYERS(rad_op, mpi, Nterms, N_1, N_2 ) 

        DO Is=1, rad_op%Nr
            Ir1=Is+(Is*(Is-1))/2
            Ir2=Is+rad_op%Nr*(Is-1)

            CALL DOUBLE_INTEGRATE_RADIAL_MATCH(bkg, rad_op%Layers(Is),&
                N_1(:, Is), Ir1, Ir2, C_MAIN(:,:,N_1(1,Is):N_1(2,Is),Is),&
                C_RR(:,N_1(1,Is):N_1(2,Is),Is), SERIES)

            IF (N_2(1, Is)>0) THEN
                CALL DOUBLE_INTEGRATE_RADIAL_MATCH(bkg, rad_op%Layers(Is),&
                    N_2(:, Is), Ir1, Ir2, C_MAIN(:,:,N_2(1,Is):N_2(2,Is),Is),&
                    C_RR(:,N_2(1,Is):N_2(2,Is),Is), SERIES)
            ENDIF
            CALL PRINTF_LOG("MATCH: ", Is)
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE CALC_N_RANGES_FOR_ALL_LAYERS(rad_op, mpi, Nterms, N_1, N_2 ) 
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: Nterms
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER, INTENT(OUT) ::  N_1(2,SIZE(rad_op%Layers)), N_2(2,SIZE(rad_op%Layers)) 
        INTEGER::  Is, K 

        DO Is=1, rad_op%Nr
            ASSOCIATE(s=>rad_op%Layers(Is)%Spherical_Layer%s)

                K=MAX_HERMIT_N_SINGULARITY(s)
                K=MIN(K, Nterms)
                N_1(:, Is)=GET_SUB_ARRAY_INDEXES(K, mpi)
                IF (K<Nterms) THEN
                    N_2(:, Is)=GET_SUB_ARRAY_INDEXES(Nterms-K, mpi)+K
                ELSE
                    N_2(:,Is)=-1
                ENDIF
            ENDASSOCIATE
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE TUNE_ASYMPS_MATCH(SC_SERIES, Ir, N_loc)
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SC_SERIES
        INTEGER, INTENT(IN) ::Ir,  N_loc(2)
        TYPE(ASYMP_CORRECTORS_TYPE)  :: A_CORR
        A_CORR=SC_SERIES%A_CORR(Ir)
        A_CORR%TERMS(0,:)=C_ZERO
        A_CORR%TERMS=-A_CORR%TERMS
        CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR,  N_loc ,&
            SC_SERIES%S(N_loc(1):N_loc(2),Ir))
        SC_SERIES%A_CORR(Ir)%TERMS(1:,:)=C_ZERO
    ENDSUBROUTINE

    PURE SUBROUTINE CREATE_SERIES_FOR_IE_RR2(SERIES, J,  N_loc)
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(IE_LP:IE_RR2)
        INTEGER, INTENT(IN) :: J, N_loc(2)
        INTEGER :: I,  K
        REAL(DP), DIMENSION(SIZE(SERIES(IE_RR)%A_CORR(J)%alpha)) ::  alpha_1, alpha_n1
        COMPLEX(DP) :: a(ASYMP_TYPE_0:ASYMP_TYPE_3)
        ASSOCIATE(GRR=>SERIES(IE_RR), GRR2=>SERIES(IE_RR2))
            alpha_1=R_ONE-GRR%A_CORR(J)%alpha
            alpha_n1=EXP_Z(LOG_SHIFTED(-GRR%A_CORR(J)%alpha)*N_loc(1))

            DO I=N_loc(1), N_loc(2)

                DO K=ASYMP_TYPE_0, ASYMP_TYPE_3
                    a(K)=SUM(MULT_OR_ZERO(alpha_n1, GRR%A_CORR(J)%TERMS(:, K)))
                ENDDO

                GRR2%S(I,J)= (GRR%S(I,J)+ADDITIONAL_TERM_FOR_GRR2(a, I))/(I+R_ONE)/I

                alpha_n1=MULT_OR_ZERO(alpha_1, alpha_n1)
            ENDDO
            GRR2%A_CORR(J)=GRR%A_CORR(J)

            GRR2%A_CORR(J)%ASYMP_TYPE=MIN(GRR%A_CORR(J)%ASYMP_TYPE+2, ASYMP_NO_ASYMP)
            GRR2%A_CORR(J)%TERMS=C_ZERO
            GRR2%A_CORR(J)%A=C_ZERO


            GRR2%A_CORR(J)%TERMS(:, ASYMP_TYPE_2)=GRR%A_CORR(J)%TERMS(:,ASYMP_TYPE_0) 
            GRR2%A_CORR(J)%TERMS(:, ASYMP_TYPE_3)=GRR%A_CORR(J)%TERMS(:,ASYMP_TYPE_1)+&
                R_TWO* GRR%A_CORR(J)%TERMS(:,ASYMP_TYPE_0) 

            GRR2%A_CORR(J)%TERMS(:, ASYMP_TYPE_4)=GRR%A_CORR(J)%TERMS(:,ASYMP_TYPE_2)+&
                4.0_DP* GRR%A_CORR(J)%TERMS(:,ASYMP_TYPE_1)+&
                6.0_DP* GRR%A_CORR(J)%TERMS(:,ASYMP_TYPE_0)

            IF (GRR2%A_CORR(J)%alpha(0)<ACCURACY) &
                GRR2%A_CORR(J)%A(1)=GRR2%A_CORR(J)%TERMS(0, ASYMP_TYPE_2)

            GRR2%A_CORR(J)%A(2)=GRR%A_CORR(J)%A0
        ENDASSOCIATE
    ENDSUBROUTINE

    PURE SUBROUTINE CREATE_SERIES_FOR_IE_RR2_NO_ASYMP(SERIES, J,  N_loc)
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(IE_LP:IE_RR2)
        INTEGER, INTENT(IN) :: J, N_loc(2)
        INTEGER :: I
        ASSOCIATE(GRR=>SERIES(IE_RR), GRR2=>SERIES(IE_RR2))

            DO I=N_loc(1), N_loc(2)

                GRR2%S(I,J)= GRR%S(I,J)/(I+R_ONE)/I

            ENDDO
            GRR2%A_CORR(J)=GRR%A_CORR(J)
        ENDASSOCIATE
    ENDSUBROUTINE

    PURE FUNCTION ADDITIONAL_TERM_FOR_GRR2(a,I) RESULT(RES)
        INTEGER, INTENT(IN) :: I
        COMPLEX(DP), INTENT(IN) ::a(0:3)
        COMPLEX(DP) :: RES

        RES= ((a(3)+6.0_DP*a(2)+18.0_DP*a(1)+24.0_DP*a(0))*I+4.0_DP*a(3)&
            +12.0_DP*a(2)+24.0_DP*a(1)+24.0_DP*a(0))/&
            &(I*(I*(I*(I*(I+10.0_DP)+35.0_DP)+50.0_DP)+24.0_DP))*(2.0_DP*I+1.0_DP)
    ENDFUNCTION


   SUBROUTINE DOUBLE_INTEGRATE_RADIAL_MATCH(bkg, Layer, N, Ir1, Ir2, C_MAIN, C_RR, SERIES)
#ifdef USE_OPEN_ACC
      USE OPENACC
#endif 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN):: N(2), Ir1, Ir2
        COMPLEX(DP), INTENT(IN) :: C_MAIN(:,:,:), C_RR(:,:)
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(IE_LP:IE_RR)

        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(IE_LP:IE_RR)
        COMPLEX(DP)::INT_MATCH(N(1):N(2), IE_LP : IE_RR)
        COMPLEX(DP)::INT_SMOOTH(N(1):N(2), IE_LP : IE_RR)
        INTEGER :: I 
        ASSOCIATE (Nterms=>SERIES(IE_LP)%Nterms)

#ifdef USE_OPEN_ACC
            !$ACC ENTER DATA  COPYIN(Layer)
            !$ACC ENTER DATA  COPYIN(Layer%Spherical_Layer)
            !$ACC ENTER DATA  COPYIN(Layer%Spherical_Layer%Rj1)
            !$ACC ENTER DATA  COPYIN(Layer%Spherical_Layer%Rh1)
            !$ACC ENTER DATA  COPYIN(Layer%Spherical_Layer%Rj2)
            !$ACC ENTER DATA  COPYIN(Layer%Spherical_Layer%Rh2)
            !$ACC ENTER DATA  COPYIN(Layer%Kappa_j)
            !$ACC ENTER DATA  COPYIN(Layer%Kappa_h)
            !$ACC ENTER DATA  COPYIN(Layer%a_bkg)
            !$ACC ENTER DATA  COPYIN(Layer%b_bkg)
            !$ACC ENTER DATA  COPYIN(Layer%sn)
            !$ACC ENTER DATA COPYIN(C_MAIN, C_RR)

#endif

#ifndef NO_SINGULARITY
            INT_MATCH=INTEGRATE_MATCH_SINGULAR_PART(Layer, N) 
#else
            INT_MATCH=C_ZERO
#endif




#ifndef UNIFORM_SPACE
            INT_SMOOTH=INTEGRATE_MATCH_SMOOTH_PART(Layer, N, C_MAIN, C_RR)
#else
            INT_SMOOTH=C_ZERO
#endif
            INT_MATCH=INT_MATCH+INT_SMOOTH
#ifndef TRUNCATED_SERIES
#ifndef no_asymp
            A_CORR=ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH(bkg, Layer)

            DO I=IE_LP, IE_RR
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(I), N, INT_MATCH(:,I)) 
            ENDDO

            
            SERIES(IE_LP)%A_CORR(Ir1)=A_CORR(IE_LP)
            SERIES(IE_LT)%A_CORR(Ir1)=A_CORR(IE_LT)
            SERIES(IE_LR)%A_CORR(Ir2)=A_CORR(IE_LR)
            SERIES(IE_RR)%A_CORR(Ir1)=A_CORR(IE_RR)
#endif
#endif
            SERIES(IE_LP)%S(N(1):N(2),Ir1)=INT_MATCH(N(1):N(2),IE_LP)
            SERIES(IE_LT)%S(N(1):N(2),Ir1)=INT_MATCH(N(1):N(2),IE_LT)
            SERIES(IE_LR)%S(N(1):N(2),Ir2)=INT_MATCH(N(1):N(2),IE_LR)
            SERIES(IE_RR)%S(N(1):N(2),Ir1)=INT_MATCH(N(1):N(2),IE_RR)

!#define restore_geom

#ifdef restore_geom
#ifndef no_asymp
            CALL TUNE_ASYMPS_MATCH(SERIES(IE_LP), Ir1, N)
            CALL TUNE_ASYMPS_MATCH(SERIES(IE_LT), Ir1, N)
            CALL TUNE_ASYMPS_MATCH(SERIES(IE_LR), Ir2, N)
            CALL TUNE_ASYMPS_MATCH(SERIES(IE_RR), Ir1, N)
#endif
#endif
        ENDASSOCIATE
    ENDSUBROUTINE

    FUNCTION INTEGRATE_MATCH_SINGULAR_PART(Layer, N) RESULT(RES) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN)::N(2)
        COMPLEX(DP) :: RES(N(1):N(2), IE_LP : IE_RR)
        INTEGER::K, I, K1, K2, N1, N2
        COMPLEX(DP) :: sigma, iwm
        REAL(DP) :: s

            iwm=Layer%Spherical_Layer%iwm
            sigma=Layer%Spherical_Layer%c_sigma
            s=Layer%Spherical_Layer%s

            K=MAX_HERMIT_N_SINGULARITY(s)
            RES=C_ZERO
            K1=MIN(K, N(2))
            K2=MAX(K+1,N(1))
#ifdef TRUNCATED_SERIES
            K1=N(2)
            K2=N(2)+1
#endif
            N1=N(1)
            N2=N(2)

#ifdef USE_OPEN_ACC
            !$ACC ENTER DATA COPYIN(sigma, iwm)
            !$ACC ENTER DATA COPYIN(RES)
            !$ACC  PARALLEL PRESENT(RES, Layer, sigma, iwm, Layer%Spherical_Layer, &
            !$ACC& Layer%Spherical_Layer%Rj1, &
            !$ACC& Layer%Spherical_Layer%Rh1,&
            !$ACC& Layer%Spherical_Layer%Rj2,&
            !$ACC& Layer%Spherical_Layer%Rh2,&
            !$ACC& Layer%Kappa_j,&
            !$ACC& Layer%Kappa_h,&
            !$ACC& Layer%a_bkg,&
            !$ACC& Layer%b_bkg,&
            !$ACC& Layer%sn)
            !$ACC  LOOP INDEPENDENT 
#endif

#if defined (USE_OPENMP) && !defined(USE_OPEN_ACC)
            !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(I)
            !$OMP DO SCHEDULE(GUIDED)
#endif 
            !$ACC PARALLEL LOOP
            DO I=N1,  K1
               RES(I, IE_LP)=-INTEGRATION_FOR_SMALL_SN_G_IE_LP_HERMIT(Layer, I)/sigma
               RES(I, IE_LT)=-INTEGRATION_FOR_SMALL_SN_G_IE_LT_HERMIT(Layer, I)*iwm    
               RES(I, IE_LR)=INTEGRATION_FOR_SMALL_SN_G_IE_LR_HERMIT(Layer, I)/sigma    
               RES(I, IE_RR)=-INTEGRATION_FOR_SMALL_SN_G_IE_RR_HERMIT(Layer, I)/sigma    
            ENDDO
#ifdef USE_OPEN_ACC
            !$ACC END LOOP
            !$ACC LOOP INDEPENDENT 
#endif

#if defined (USE_OPENMP) && !defined(USE_OPEN_ACC)
            !$OMP ENDDO
            !$OMP DO SCHEDULE(GUIDED)
#endif
            !$ACC PARALLEL LOOP
            DO I=K2, N2
                RES(I, IE_LP)=-INTEGRATION_FOR_SMALL_KR_G_IE_LP(Layer, I)/sigma    
                RES(I, IE_LT)=-INTEGRATION_FOR_SMALL_KR_G_IE_LT(Layer, I)*iwm    
                RES(I, IE_LR)=INTEGRATION_FOR_SMALL_KR_G_IE_LR(Layer, I)/sigma    
                RES(I, IE_RR)=-INTEGRATION_FOR_SMALL_KR_G_IE_RR(Layer, I)/sigma
            ENDDO
#ifdef USE_OPEN_ACC
            !$ACC END LOOP
            !$ACC LOOP INDEPENDENT 
#endif

#if defined (USE_OPENMP) && !defined(USE_OPEN_ACC)
            !$OMP ENDDO
            !$OMP DO SCHEDULE(GUIDED)
#endif
            !$ACC PARALLEL LOOP
            DO I=N1, N2
                RES(I,IE_LP) = RES(I,IE_LP)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                RES(I,IE_LT) = RES(I,IE_LT)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                RES(I,IE_LR) = RES(I,IE_LR)*(C_TWO*I+C_ONE)/PI4
                RES(I,IE_RR) = RES(I,IE_RR)*(C_TWO*I+C_ONE)/PI4
            ENDDO
#ifdef USE_OPEN_ACC
            !$ACC END LOOP
            !$ACC END PARALLEL
            !$ACC UPDATE HOST(RES)
#endif

#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
            !$OMP ENDDO
            !$OMP ENDPARALLEL
#endif
    ENDFUNCTION


#ifndef USE_OPENMP 
    FUNCTION INTEGRATE_MATCH_SMOOTH_PART( Layer, N,C_MAIN, C_RR) RESULT( RES) 
#else
        FUNCTION INTEGRATE_MATCH_SMOOTH_PART( Layer, N,C_MAIN, C_RR) RESULT( RES)
#endif
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN)::N(2)
        COMPLEX(DP), INTENT(IN)::  C_MAIN(4, 3, N(1) : N(2)), C_RR(4, N(1):N(2))
        COMPLEX(DP)::RES(N(1):N(2), 4)
        COMPLEX(DP)::  C(4,4), TMP(4) 
        INTEGER::I, N1, N2

        RES=C_ZERO
            N1=N(1) !FOR THE SAKE OF GPU !!! ??
            N2=N(2) 
#ifdef USE_OPEN_ACC
            !$ACC ENTER DATA CREATE(RES)
            !$ACC  PARALLEL PRESENT(RES, Layer, Layer%Spherical_Layer, &
            !$ACC& Layer%Spherical_Layer%Rj1, &
            !$ACC& Layer%Spherical_Layer%Rh1,&
            !$ACC& Layer%Spherical_Layer%Rj2,&
            !$ACC& Layer%Spherical_Layer%Rh2,&
            !$ACC& Layer%Kappa_j,&
            !$ACC& Layer%Kappa_h,&
            !$ACC& Layer%a_bkg,&
            !$ACC& Layer%b_bkg,&
            !$ACC& Layer%sn, C_MAIN, C_RR) 
            !$ACC  LOOP INDEPENDENT   PRIVATE(C, I, TMP)
#endif
#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I, C, TMP)
            !$OMP DO SCHEDULE(GUIDED)
#endif
            !$ACC PARALLEL LOOP PRIVATE(C, TMP, I)
            DO I=N1, N2
                C(:,1:3)=C_MAIN(:,:,I)
                C(:,4)=C_RR(:,I)
                TMP=INTEGRATE_MATCH_SMOOTH_PART_N(Layer, I, C)

                RES(I,IE_LP) = TMP(IE_LP)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                RES(I,IE_LT) = TMP(IE_LT)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                RES(I,IE_LR) = TMP(IE_LR)*(C_TWO*I+C_ONE)/PI4
                RES(I,IE_RR) = TMP(IE_RR)*(C_TWO*I+C_ONE)/PI4

            ENDDO
#ifdef USE_OPEN_ACC
            !$ACC END PARALLEL
            !$ACC UPDATE HOST(RES)
#endif
#if defined(USE_OPENMP) && !defined(USE_OPEN_ACC)
            !$OMP ENDDO
            !$OMP ENDPARALLEL
#endif
    ENDFUNCTION

   PURE FUNCTION INTEGRATE_MATCH_SMOOTH_PART_N(Layer, n, A) RESULT(RES)
       !$ACC ROUTINE SEQ
!        USE MULT_OR_ZERO_MODULE
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: A(4, 4)
        COMPLEX(DP)::RES(4)

        COMPLEX(DP)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2
        COMPLEX(DP)::W, K_bkg(2), W0, W1, W2
        INTEGER, PARAMETER :: modes(4)=[2,1,2,2]
!$acc declare create(modes)
        INTEGER, PARAMETER :: L_1_s(4)=[0,1,0,0]
!$acc declare create(L_1_s)
        INTEGER, PARAMETER :: L_2_s(4)=[0,1,0,0]
!$acc declare create(L_2_s)
        REAL(DP)::r3
        COMPLEX(DP) :: a_bkg0(2), b_bkg0(2), kappa_j0
        COMPLEX(DP) :: a_bkg(2), b_bkg(2)
        ASSOCIATE(z2=>Layer%Spherical_Layer%z2,&
                r=>Layer%Spherical_Layer%r2,&
                s=>Layer%Spherical_Layer%s,&
                z1=>Layer%Spherical_Layer%z1,&
                kappa_j=>Layer%kappa_j(n),&
                kappa_h=>Layer%kappa_h(n),&
                k2=>Layer%Spherical_Layer%k2,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma&
                )

            a_bkg=Layer%a_bkg(:,n)
            b_bkg=Layer%b_bkg(:,n)

            CALL CALCULATE_D_HJ_M(Layer, n, Dj1, Dh1, Dj2, Dh2, HJ1, HJ2)

            W=kappa_j*kappa_h
            W0=W
            kappa_j0=kappa_j
            a_bkg0=a_bkg
            b_bkg0=b_bkg

            CALL ZEROISE_WRT_ONE(MAXVAL(abs(a_bkg*b_bkg)),       W0)

            CALL ZEROISE_MULT(kappa_j, a_bkg0(modes(IE_LT)))
            CALL ZEROISE_MULT(kappa_j, b_bkg0(modes(IE_LT)))

            CALL ZEROISE_MULT(kappa_j, a_bkg0(modes(IE_LP)))
            CALL ZEROISE_MULT(kappa_j, b_bkg0(modes(IE_LP)))
            W1=W
            W2=W
            CALL ZEROISE_MULT(kappa_j, W1)
            CALL ZEROISE_MULT(kappa_j, W2)

            CALL ZEROISE_MULT(a_bkg0(modes(IE_LT)),b_bkg0(modes(IE_LT)), W1)
            CALL ZEROISE_MULT(a_bkg0(modes(IE_LP)),b_bkg0(modes(IE_LP)), W2)

            kappa_j0=kappa_j
            CALL ZEROISE_MULT(a_bkg0(modes(IE_LT)),b_bkg0(modes(IE_LT)), kappa_j0)
            CALL ZEROISE_MULT(ABS(a_bkg0(modes(IE_LT))*b_bkg0(modes(IE_LT))),ABS(HJ2)*ABS(kappa_j0)*ABS(R_ONE-s)**2, W1)
            CALL ZEROISE_MULT(ABS(a_bkg0(modes(IE_LT))*b_bkg0(modes(IE_LT))),ABS(HJ1)*ABS(kappa_j0)*ABS(R_ONE-s)**2, W1)

            CALL ZEROISE_MULT(ABS(a_bkg(modes(IE_LP))*b_bkg(modes(IE_LP))),ABS(HJ2)*ABS(kappa_j)*ABS(R_ONE-s)**2, W2)
            CALL ZEROISE_MULT(ABS(a_bkg(modes(IE_LP))*b_bkg(modes(IE_LP))),ABS(HJ1)*ABS(kappa_j)*ABS(R_ONE-s)**2, W2)

            K_bkg=C_ONE-a_bkg*b_bkg*W0
            K_bkg(1)=iwm/K_bkg(1)*C_IONE     !\eqref{t_mod}
            K_bkg(2)=-C_IONE/K_bkg(2)        !\eqref{p_mod}  and \eqref{scalars_pol}
            r3=r**3

            RES(IE_LP) = GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2,&
                &Dh1, Dh2, kappa_j,  W2,  a_bkg(modes(IE_LP)), b_bkg(modes(IE_LP)),&
                &s, L_1_s(IE_LP), L_2_s(IE_LP), IE_LP_SRC, IE_LP_RECV) 

            RES(IE_LP)=-RES(IE_LP)*K_bkg(modes(IE_LP))/sigma*r3

            RES(IE_LT)= GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j, W1,&
                &a_bkg0(modes(IE_LT)), b_bkg0(modes(IE_LT)), s,&
                L_1_s(IE_LT), L_1_s(IE_LT), IE_LT_SRC, IE_LT_RECV)

            RES(IE_LT)=RES(IE_LT)*K_bkg(modes(IE_LT))*r3*r**2

            RES(IE_LR)=GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j, W2,&
                &a_bkg(modes(IE_LR)), b_bkg(modes(IE_LR)), s,&
                L_1_s(IE_LR), L_2_s(IE_LR), IE_LR_SRC, IE_LR_RECV)

            RES(IE_LR)=RES(IE_LR)*K_bkg(modes(IE_LR))/sigma*r3

            RES(IE_RR)=GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j, W2,&
                &a_bkg(modes(IE_RR)), b_bkg(modes(IE_RR)), s,&
                L_1_s(IE_RR), L_2_s(IE_RR), IE_RR_SRC, IE_RR_RECV_MATCH)

            RES(IE_RR)=-RES(IE_RR)*K_bkg(modes(IE_RR))/sigma*r3

        ENDASSOCIATE

    ENDFUNCTION

    PURE SUBROUTINE CALCULATE_D_HJ_M(Layer, n, Dj1, Dh1, Dj2, Dh2, HJ1, HJ2)
        !$ACC ROUTINE SEQ
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(OUT)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2

        Dj1=LOG_DERIVATIVE_J_M(Layer%Spherical_Layer%Rj1(n), &
            Layer%Spherical_Layer%z1, n)

        Dj2=LOG_DERIVATIVE_J_M(Layer%Spherical_Layer%Rj2(n), &
            Layer%Spherical_Layer%z2, n)

        Dh1=LOG_DERIVATIVE_H_M(Layer%Spherical_Layer%Rh1(n), &
            Layer%Spherical_Layer%z1, n)

        Dh2=LOG_DERIVATIVE_H_M(Layer%Spherical_Layer%Rh2(n), &
            Layer%Spherical_Layer%z2, n)

        HJ1=MULT_HJ_M(Layer%Spherical_Layer%Rj1(n), &
            Layer%Spherical_Layer%Rh1(n), Layer%Spherical_Layer%z1)

        HJ2=MULT_HJ_M(Layer%Spherical_Layer%Rj2(n), &
            Layer%Spherical_Layer%Rh2(n), Layer%Spherical_Layer%z2)

    ENDSUBROUTINE

   PURE FUNCTION GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2,&
            &Dh1, Dh2, kappa_j,  W,  a_bkg, b_bkg, s, L_s, L_r, I_s, J_r) RESULT(RES) !\eqref{DOUBLE_INT_MATCH_SMOOTH}
!$ACC ROUTINE SEQ
        COMPLEX(DP), INTENT(IN)::A(4, 4)
        COMPLEX(DP), INTENT(IN)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j,  W
        COMPLEX(DP), INTENT(IN) ::  a_bkg, b_bkg
        REAL(DP), INTENT(IN)::s
        INTEGER, INTENT(IN)::L_s, L_r, I_s, J_r
        COMPLEX(DP)::RES
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
!$acc declare create(FUNC_X1)
        INTEGER, PARAMETER :: FUNC_X2=2
!$acc declare create(FUNC_X2)
        INTEGER, PARAMETER :: DER_X1=3
!$acc declare create(DER_X1)
        INTEGER, PARAMETER :: DER_X2=4
!$acc declare create(DER_X2)
        s1=R_ONE-s
        INCLUDE 'include/Radial/Double/DOUBLE_INT_MATCH_SMOOTH_INC.F90' !\eqref{DOUBLE_INT_MATCH_SMOOTH}
    END FUNCTION

   PURE FUNCTION INTEGRATE_NOT_MATCH_N(Src_factor, Layer_recv, A_recv, n, DIR) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: Src_factor(3)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer_recv
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: A_recv(4, 3)
        LOGICAL, INTENT(IN) :: DIR
        COMPLEX(DP)::RES(IE_LP:IE_RR)

        COMPLEX(DP) :: Recv_proxy(3)

        Recv_proxy=GET_INT_RECV_PROXIES_BND_N(Layer_recv, n, A_recv,   DIR)
        RES=C_ZERO
        
        RES(IE_LR)=-Src_factor(IE_LR_SRC)*Recv_proxy(IE_LR_RECV)

        IF ( DIR .EQV. AT_LAYER_BOTTOM ) THEN
            RES(IE_LP)=Src_factor(IE_LP_SRC)*Recv_proxy(IE_LP_RECV)/n/(n+C_ONE)
            RES(IE_LT)=Src_factor(IE_LT_SRC)*Recv_proxy(IE_LT_RECV)/n/(n+C_ONE)
            RES(IE_RR)=Src_factor(IE_RR_SRC)*Recv_proxy(IE_RR_RECV)*n*(n+C_ONE)
        ENDIF
        RES=RES*(C_TWO*n+C_ONE)/PI4
    ENDFUNCTION

END MODULE  SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
