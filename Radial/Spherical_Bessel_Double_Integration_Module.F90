MODULE  SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    
    USE SERIES_ASYMPTOTICS

    USE RADIAL_DATA_TYPES_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE RADIAL_DOUBLE_INT_INCLUDES

    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE

    IMPLICIT NONE


    PRIVATE


    PUBLIC :: DOUBLE_RADIAL_INTEGRATE_MATCH
    PUBLIC :: DOUBLE_RADIAL_INTEGRATE_MATCH2
CONTAINS

    FUNCTION DOUBLE_RADIAL_INTEGRATE_MATCH(bkg, Layer, N, Nterms, A_CORR) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN)::N(2), Nterms
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(OUT):: A_CORR(IE_LP:IE_RR)
        COMPLEX(DP)::RES(1:Nterms, IE_LP : IE_RR)
        INTEGER :: I
        RES=INTEGRATE_MATCH_SINGULAR_PART(Layer, N, Nterms) 
        RES=RES+INTEGRATE_MATCH_SMOOTH_PART(bkg, Layer, N, Nterms)
        A_CORR=ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH(bkg, Layer)
        DO I=IE_LP, IE_RR
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(I),Nterms, N, RES(:,I)) 
        ENDDO
    ENDFUNCTION

    SUBROUTINE DOUBLE_RADIAL_INTEGRATE_MATCH2(bkg, Layer, N, Ir_sr, SERIES) 
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN):: N(2), Ir_sr
        TYPE(TENSOR_COMPONENT_SERIES), INTENT(INOUT) :: SERIES(IE_LP:IE_RR)
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(IE_LP:IE_RR)
        COMPLEX(DP)::INT_MATCH(1:SERIES(IE_LP)%Nterms, IE_LP : IE_RR)
        INTEGER :: I, Ir1, Ir2
        ASSOCIATE (Nterms=>SERIES(IE_LP)%Nterms)

            INT_MATCH=INTEGRATE_MATCH_SINGULAR_PART(Layer, N, Nterms) 
            INT_MATCH=INT_MATCH+INTEGRATE_MATCH_SMOOTH_PART(bkg, Layer, N, Nterms)
            A_CORR=ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH(bkg, Layer)
            DO I=IE_LP, IE_RR
                CALL REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR(I),Nterms, N, INT_MATCH(:,I)) 
            ENDDO
            Ir1=(Ir_sr*(Ir_sr+1))/2
            Ir2=Ir_sr**2
            SERIES(IE_LP)%S(N(1):N(2),Ir1)=INT_MATCH(N(1):N(2),IE_LP)
            SERIES(IE_LT)%S(N(1):N(2),Ir1)=INT_MATCH(N(1):N(2),IE_LT)
            SERIES(IE_LR)%S(N(1):N(2),Ir2)=INT_MATCH(N(1):N(2),IE_LR)
            SERIES(IE_RR)%S(N(1):N(2),Ir1)=INT_MATCH(N(1):N(2),IE_RR)
            
            SERIES(IE_LP)%A_CORR(Ir1)=A_CORR(IE_LP)
            SERIES(IE_LT)%A_CORR(Ir1)=A_CORR(IE_LT)
            SERIES(IE_LR)%A_CORR(Ir2)=A_CORR(IE_LR)
            SERIES(IE_RR)%A_CORR(Ir1)=A_CORR(IE_RR)
        ENDASSOCIATE
    ENDSUBROUTINE

    FUNCTION INTEGRATE_MATCH_SINGULAR_PART(Layer, N, Nterms) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN)::N(2), Nterms
        COMPLEX(DP)::RES(1:Nterms, IE_LP : IE_RR)

        INTEGER::K, I, K1, K2
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                &s=>Layer%Spherical_Layer%s,&
                &iwm=>Layer%Spherical_Layer%iwm,&
                &sigma=>Layer%Spherical_Layer%c_sigma,&
                &r=>Layer%Spherical_Layer%r2&
                &)

            K=MAX(MIN_N_THRESHOLD, INT(ABS(z/SMALL_KRN_THRESHOLD)))

            
            RES=C_ZERO
            K1=MIN(K, N(2))
            K2=MAX(K+1,N(1))
            !$OMP PARALLEL DEFAULT(SHARED) PRIVATE(I)
            !$OMP DO SCHEDULE(GUIDED)
            DO I=N(1), K1
                RES(I, IE_LP)=-INTEGRATION_FOR_SMALL_SN_G_IE_LP_HERMIT(Layer, I)/sigma
                RES(I, IE_LT)=-INTEGRATION_FOR_SMALL_SN_G_IE_LT_HERMIT(Layer, I)*iwm    
                RES(I, IE_LR)=INTEGRATION_FOR_SMALL_SN_G_IE_LR_HERMIT(Layer, I)/sigma    
                RES(I, IE_RR)=-INTEGRATION_FOR_SMALL_SN_G_IE_RR_HERMIT(Layer, I)/sigma    
            ENDDO
            !$OMP ENDDO

            !$OMP DO SCHEDULE(GUIDED)
            DO I=K2, N(2)
                RES(I, IE_LP)=-INTEGRATION_FOR_SMALL_KR_G_IE_LP(Layer, I)/sigma    
                RES(I, IE_LT)=-INTEGRATION_FOR_SMALL_KR_G_IE_LT(Layer, I)*iwm    
                RES(I, IE_LR)=INTEGRATION_FOR_SMALL_KR_G_IE_LR(Layer, I)/sigma    
                RES(I, IE_RR)=-INTEGRATION_FOR_SMALL_KR_G_IE_RR(Layer, I)/sigma
            ENDDO
            !$OMP ENDDO


            !$OMP DO SCHEDULE(GUIDED)
            DO I=N(1), N(2)
                RES(I,IE_LP) = RES(I,IE_LP)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                RES(I,IE_LT) = RES(I,IE_LT)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                RES(I,IE_LR) = RES(I,IE_LR)*(C_TWO*I+C_ONE)/PI4
                RES(I,IE_RR) = RES(I,IE_RR)*(C_TWO*I+C_ONE)/PI4
            ENDDO
            !$OMP ENDDO
            !$OMP ENDPARALLEL
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION INTEGRATE_MATCH_SMOOTH_PART(bkg, Layer, N, Nterms) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN)::N(2), Nterms
        COMPLEX(DP)::RES(1:Nterms, 4)
        COMPLEX(DP)::  C(4,4) ,C_MAIN(4, 3, N(1) : N(2)), C_RR(4, N(1):N(2))
        COMPLEX(DP) :: sigma3(3)
        INTEGER::I
        sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma


        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                &s=>Layer%Spherical_Layer%s,&
                r=>Layer%Spherical_Layer%r2)


            C_MAIN =  GET_INTEGRATION_COEFFS_MAIN(z, s, N)
            C_RR = GET_INTEGRATION_COEFFS_IE_RR_MATCH(z, s, N)
            !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I, C)
            !$OMP DO SCHEDULE(GUIDED)
            DO I=N(1), N(2)
                C(:,1:3)=C_MAIN(:,:,I)
                C(:,4)=C_RR(:,I)
                RES(I,:)=INTEGRATE_MATCH_SMOOTH_PART_N(Layer, I, C)

                RES(I,IE_LP) = RES(I,IE_LP)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                RES(I,IE_LT) = RES(I,IE_LT)*(C_TWO*I+C_ONE)/I/(I+C_ONE)/PI4
                RES(I,IE_LR) = RES(I,IE_LR)*(C_TWO*I+C_ONE)/PI4
                RES(I,IE_RR) = RES(I,IE_RR)*(C_TWO*I+C_ONE)/PI4
            ENDDO
            !$OMP ENDDO
            !$OMP ENDPARALLEL


        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION INTEGRATE_MATCH_SMOOTH_PART_N(Layer, n, A) RESULT(RES)
!        USE MULT_OR_ZERO_MODULE
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: A(4, 4)
        COMPLEX(DP)::RES(4)

        COMPLEX(DP)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2
        COMPLEX(DP)::W, K_bkg(2), W0, W1, W2
        INTEGER, PARAMETER :: modes(4)=[2,1,2,2]
        INTEGER, PARAMETER :: L_1_s(4)=[0,1,0,0]
        INTEGER, PARAMETER :: L_2_s(4)=[0,1,0,0]
        REAL(DP)::r3
        COMPLEX(DP) :: a_bkg0(2), b_bkg0(2), kappa_j0
        ASSOCIATE(z2=>Layer%Spherical_Layer%z2,&
                r=>Layer%Spherical_Layer%r2,&
                s=>Layer%Spherical_Layer%s,&
                Rj1=>Layer%Spherical_Layer%Rj1(n),&
                Rj2=>Layer%Spherical_Layer%Rj2(n),&
                Rh1=>Layer%Spherical_Layer%Rh1(n),&
                Rh2=>Layer%Spherical_Layer%Rh2(n),&
                z1=>Layer%Spherical_Layer%z1,&
                kappa_j=>Layer%kappa_j(n),&
                kappa_h=>Layer%kappa_h(n),&
                k2=>Layer%Spherical_Layer%k2,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                a_bkg=>Layer%a_bkg(:,n),&
                b_bkg=>Layer%b_bkg(:,n)&
                )

            Dj1=LOG_DERIVATIVE_J_M(Rj1, z1, n)
            Dj2=LOG_DERIVATIVE_J_M(Rj2, z2, n)


            Dh1=LOG_DERIVATIVE_H_M(Rh1, z1, n)
            Dh2=LOG_DERIVATIVE_H_M(Rh2, z2, n)

            HJ1=MULT_HJ_M(Rj1, Rh1, z1)
            HJ2=MULT_HJ_M(Rj2, Rh2, z2)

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

        !    PRINT*, A(1,IE_LT_SRC), A(2,IE_LT_RECV), a_bkg(modes(IE_LT)), b_bkg(modes(IE_LT))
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
    FUNCTION INTEGRATE_MATCH_SMOOTH_PART_IE_RR_0(Layer) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        COMPLEX(DP)::RES

        COMPLEX(DP) :: A(4, 4)
        COMPLEX(DP)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2
        COMPLEX(DP)::W, K_bkg(2), W0
        INTEGER, PARAMETER :: modes(4)=[2,1,2,2]
        INTEGER, PARAMETER :: L_1_s(4)=[0,1,0,0]
        INTEGER, PARAMETER :: L_2_s(4)=[0,1,0,0]
        REAL(DP)::r3
        ASSOCIATE(z2=>Layer%Spherical_Layer%z2,&
                r=>Layer%Spherical_Layer%r2,&
                s=>Layer%Spherical_Layer%s,&
                Rj1=>Layer%Spherical_Layer%Rj1(0),&
                Rj2=>Layer%Spherical_Layer%Rj2(0),&
                Rh1=>Layer%Spherical_Layer%Rh1(0),&
                Rh2=>Layer%Spherical_Layer%Rh2(0),&
                z1=>Layer%Spherical_Layer%z1,&
                kappa_j=>Layer%kappa_j(0),&
                kappa_h=>Layer%kappa_h(0),&
                k2=>Layer%Spherical_Layer%k2,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                a_bkg=>Layer%a_bkg(:,0),&
                b_bkg=>Layer%b_bkg(:,0)&
                )

            !W=kappa_j*kappa_h
            W=Layer%Spherical_Layer%Kappa(0)
            W0=W
            CALL ZEROISE_WRT_ONE(MAXVAL(abs(a_bkg*b_bkg)),W0)
            K_bkg=C_ONE-a_bkg*b_bkg*W0
            K_bkg(1)=iwm/K_bkg(1)*C_IONE     !\eqref{t_mod}
            K_bkg(2)=-C_IONE/K_bkg(2)        !\eqref{p_mod}  and \eqref{scalars_pol}
            r3=r**3


            Dj1=LOG_DERIVATIVE_J_M(Rj1, z1, 0)
            Dj2=LOG_DERIVATIVE_J_M(Rj2, z2, 0)


            Dh1=LOG_DERIVATIVE_H_M(Rh1, z1, 0)
            Dh2=LOG_DERIVATIVE_H_M(Rh2, z2, 0)

            HJ1=MULT_HJ_M(Rj1, Rh1, z1)
            HJ2=MULT_HJ_M(Rj2, Rh2, z2)

            A=C_ZERO
            A(:,4:4) = GET_INTEGRATION_COEFFS_IE_RR_MATCH(z2, s, [0,0])
!            PRINT*, "AA", a_bkg
!            PRINT*,  kappa_j, kappa_h, Layer%Spherical_Layer%Kappa(0)
            RES=GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j, W,&
                &a_bkg(modes(IE_RR)), b_bkg(modes(IE_RR)), s,&
                L_1_s(IE_RR), L_2_s(IE_RR), IE_RR_SRC, IE_RR_RECV_MATCH)
            RES=-RES*K_bkg(modes(IE_RR))/sigma*r3

        ENDASSOCIATE




    ENDFUNCTION

    !PURE FUNCTION GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2,&
    FUNCTION GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2,&
            &Dh1, Dh2, kappa_j,  W,  a_bkg, b_bkg, s, L_s, L_r, I_s, J_r) RESULT(RES) !\eqref{DOUBLE_INT_MATCH_SMOOTH}
        COMPLEX(DP), INTENT(IN)::A(4, 4)
        COMPLEX(DP), INTENT(IN)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j,  W
        COMPLEX(DP), INTENT(IN) ::  a_bkg, b_bkg
        REAL(DP), INTENT(IN)::s
        INTEGER, INTENT(IN)::L_s, L_r, I_s, J_r
        COMPLEX(DP)::RES
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        s1=R_ONE-s
        INCLUDE 'include/Radial/Double/DOUBLE_INT_MATCH_SMOOTH_INC.F90' !\eqref{DOUBLE_INT_MATCH_SMOOTH}
    END FUNCTION


    PURE FUNCTION GET_INT_RECV_BELOW_SRC(A, Dj1, Dj2,&
            &Dh1, Dh2, kappa_j,  W,   b_bkg, s, L_r, J_r) RESULT(RES) !\eqref{INT_2}
        COMPLEX(DP), INTENT(IN)::A(4, 5)
        COMPLEX(DP), INTENT(IN):: Dj1, Dj2, Dh1, Dh2, kappa_j,  W
        COMPLEX(DP), INTENT(IN) ::   b_bkg
        REAL(DP), INTENT(IN)::s
        INTEGER, INTENT(IN):: L_r,  J_r
        COMPLEX(DP)::RES
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        s1=R_ONE-s
        INCLUDE 'include/Radial/Single/INT_2_INC.F90' !\eqref{INT_2}
    END FUNCTION

    PURE FUNCTION GET_INT_RECV_ABOVE_SRC(A, Dj1, Dj2,&
            &Dh1, Dh2, kappa_h,  W,  a_bkg,  s,  L_r,  J_r) RESULT(RES) !\eqref{INT_1}
        COMPLEX(DP), INTENT(IN)::A(4, 5)
        COMPLEX(DP), INTENT(IN):: Dj1, Dj2, Dh1, Dh2, kappa_h,  W
        COMPLEX(DP), INTENT(IN) ::  a_bkg
        REAL(DP), INTENT(IN)::s
        INTEGER, INTENT(IN):: L_r,  J_r
        COMPLEX(DP)::RES
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        s1=R_ONE-s
        INCLUDE 'include/Radial/Single/INT_1_INC.F90' !\eqref{INT_1}
    END FUNCTION



END MODULE  SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
