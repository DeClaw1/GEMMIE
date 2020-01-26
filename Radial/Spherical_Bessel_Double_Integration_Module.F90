MODULE  SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS

    USE RADIAL_DATA_TYPES_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE RADIAL_DOUBLE_INT_INCLUDES

    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE

    IMPLICIT NONE


    PRIVATE

    TYPE :: ASSYMP_CORRECTORS_TYPE
        COMPLEX(DP) :: G_A(IE_LP:IE_RR)=C_ZERO
        COMPLEX(DP) :: G_LR(3)=C_ZERO
        COMPLEX(DP) :: G_RR(3)=C_ZERO
        REAL(DP) :: s =-R_ONE
    ENDTYPE



!#define NON_REMOVE_A
    !#define remove_only_pow

    PUBLIC:: G_IE_LP_ASSYMPTOTIC
    PUBLIC:: G_IE_RR_SMOOTH_ASSYMPTOTIC
    PUBLIC:: G_IE_RR_SINGULAR_ASSYMPTOTIC

    PUBLIC :: DOUBLE_RADIAL_INTEGRATE_MATCH
    PUBLIC :: ASSYMP_CORRECTORS_TYPE
CONTAINS

    FUNCTION DOUBLE_RADIAL_INTEGRATE_MATCH(bkg, Layer, N, Nterms, A_CORR) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN)::N(2), Nterms
        TYPE(ASSYMP_CORRECTORS_TYPE ), INTENT(OUT):: A_CORR
        COMPLEX(DP) :: G_A1(IE_LP : IE_RR)
        COMPLEX(DP) :: G_ARR_1(2)
        COMPLEX(DP)  :: G_A2(7)
        COMPLEX(DP)  :: G_ARR_2(0:3)
        COMPLEX(DP)::RES(1:Nterms, IE_LP : IE_RR)
        G_A2=C_ZERO
        G_ARR_2=C_ZERO
        G_A1=C_ZERO
        G_ARR_1=C_ZERO
        RES=INTEGRATE_MATCH_SINGULAR_PART_ALL(Layer, N, Nterms, G_A1, G_ARR_1) 
        RES=RES+INTEGRATE_MATCH_SMOOTH_PART_ALL(bkg, Layer, N, Nterms, G_A2, G_ARR_2)
        A_CORR=PREPARE_ASSYMP_CORRECTORS(G_A1, G_A2, G_ARR_1, G_ARR_2)
        A_CORR%s=Layer%Spherical_Layer%s
    ENDFUNCTION

    FUNCTION PREPARE_ASSYMP_CORRECTORS(G_A1, G_A2, G_ARR_1, G_ARR_2) RESULT(RES)
        COMPLEX(DP), INTENT(IN) :: G_A1(4), G_A2(7),  G_ARR_1(0:1), G_ARR_2(0:3)
        TYPE(ASSYMP_CORRECTORS_TYPE ):: RES
        COMPLEX(DP) ::   B1(0:3), B2(4), B3(3)

        RES%G_A=(G_A1+G_A2(1:4))/PI4

        B1=G_ARR_2
        B1(0:1)=B1(0:1)+G_ARR_1
        
        B1=B1/PI4


        B2=G_ARR_2/PI4


        B3=G_A2(5:7)
        B3(1)=B3(1)+G_A1(IE_LR)
        
        RES%G_LR=B3/PI4
        RES%G_RR=B1(1:3)
        RES%G_A(IE_RR)=B1(0)
    ENDFUNCTION

    FUNCTION INTEGRATE_MATCH_SINGULAR_PART_ALL(Layer, N, Nterms, A, ARR) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN)::N(2), Nterms
        COMPLEX(DP), INTENT(OUT), OPTIONAL :: A(IE_LP : IE_RR)
        COMPLEX(DP), INTENT(OUT), OPTIONAL :: ARR(2)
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
            DO I=N(1), K1
                RES(I, IE_LP)=-INTEGRATION_FOR_SMALL_SN_G_IE_LP_HERMIT(Layer, I)/sigma
                RES(I, IE_LT)=-INTEGRATION_FOR_SMALL_SN_G_IE_LT_HERMIT(Layer, I)*iwm    
                RES(I, IE_LR)=-INTEGRATION_FOR_SMALL_SN_G_IE_LR_HERMIT(Layer, I)/sigma    
                RES(I, IE_RR)=-INTEGRATION_FOR_SMALL_SN_G_IE_RR_HERMIT(Layer, I)/sigma    
            ENDDO
            
            DO I=K2, N(2)
                RES(I, IE_LP)=-INTEGRATION_FOR_SMALL_KR_G_IE_LP(Layer, I)/sigma    
                RES(I, IE_LT)=-INTEGRATION_FOR_SMALL_KR_G_IE_LT(Layer, I)*iwm    
                RES(I, IE_LR)=-INTEGRATION_FOR_SMALL_KR_G_IE_LR(Layer, I)/sigma    
                RES(I, IE_RR)=-INTEGRATION_FOR_SMALL_KR_G_IE_RR(Layer, I)/sigma
            ENDDO

            IF (PRESENT(A)) THEN
                A(IE_LP)=G_IE_LP_ASSYMPTOTIC(r, s, sigma)
                A(IE_RR)=G_IE_RR_SINGULAR_ASSYMPTOTIC(r, s, sigma,0)
                A(IE_LR)=-G_IE_LP_ASSYMPTOTIC(r, s, sigma)/R_TWO
                ARR=G_IE_RR_SINGULAR_ASSYMPTOTIC_MULT(r, s, sigma)
            ENDIF

#ifndef NON_REMOVE_A
            DO I=N(1), N(2)
                RES(I, IE_LP)=RES(I, IE_LP)-G_IE_LP_ASSYMPTOTIC(r, s, sigma)
                RES(I, IE_LR)=RES(I, IE_LR)+G_IE_LP_ASSYMPTOTIC(r, s, sigma)/R_TWO/&
                    I/(I+R_ONE)
#ifdef remove_only_pow
                RES(I, IE_RR)=RES(I, IE_RR)-G_IE_RR_SINGULAR_ASSYMPTOTIC(r, s, sigma,I)
#else
                RES(I, IE_RR)=RES(I, IE_RR)-G_IE_RR_SINGULAR_ASSYMPTOTIC2(r, s, Layer%sn(I), sigma,I)
#endif
            ENDDO
#else
            IF (PRESENT(A)) A=C_ZERO 
            IF (PRESENT(ARR)) ARR=C_ZERO 
#endif
            !        PRINT*,"AA=complex", G_IE_LP_ASSYMPTOTIC(r, s, sigma)
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION INTEGRATE_MATCH_SMOOTH_PART_ALL(bkg, Layer, N, Nterms, A, ARR) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN)::N(2), Nterms
        COMPLEX(DP), INTENT(INOUT), OPTIONAL :: A(IE_LP:IE_RR+3)
        COMPLEX(DP), INTENT(INOUT), OPTIONAL :: ARR(0:3)
        COMPLEX(DP)::RES(1:Nterms, 4)
        COMPLEX(DP):: a_bkg(2), b_bkg(2), A0(4, 5, N(1) : N(2))
        COMPLEX(DP) :: sigma3(3)
        INTEGER::I
        sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                &s=>Layer%Spherical_Layer%s,&
                r=>Layer%Spherical_Layer%r2)

            A0 =  GET_Q_COEFFS_ALL(z, s, N)
            DO I=N(1), N(2)
                a_bkg=Layer%a_bkg(:,I)
                b_bkg=Layer%b_bkg(:,I)
                RES(I,:)=INTEGRATE_MATCH_SMOOTH_PART(Layer, I, a_bkg, b_bkg, A0(:,:, I))
#ifndef NON_REMOVE_A
#ifdef remove_only_pow
                RES(I, IE_LR)=RES(I, IE_LR)-G_LR_SMOOTH_ASSYMPTOTIC(r, s, sigma3,I)
                RES(I, IE_RR)=RES(I, IE_RR)-G_IE_RR_SMOOTH_ASSYMPTOTIC(r, s, sigma3,I)
#else
                RES(I, IE_LR)=RES(I, IE_LR)-G_LR_SMOOTH_ASSYMPTOTIC2(r, s, Layer%sn(I), sigma3,I)
                RES(I, IE_RR)=RES(I, IE_RR)-G_IE_RR_SMOOTH_ASSYMPTOTIC2(r, s, Layer%sn(I), sigma3, I)
#endif
#endif
            ENDDO

            ARR=C_ZERO
            IF (PRESENT(A)) THEN
                A(IE_LR) =  G_LR_SMOOTH_ASSYMPTOTIC(r, s, sigma3, 1)*R_TWO 
                A(IE_RR) =  G_IE_RR_SMOOTH_ASSYMPTOTIC(r, s, sigma3, 0)
#ifndef remove_only_pow
                A(IE_RR+1 : IE_RR+3) = G_LR_SMOOTH_ASSYMPTOTIC_MULT(r,s,sigma3)
              ! A(IE_RR+4 : IE_RR+5) = G_LR_SMOOTH_ASSYMPTOTIC_MULT2(r,s,sigma3)
                ARR= G_IE_RR_SMOOTH_ASSYMPTOTIC_MULT(r, s, sigma3 )
#else
                ARR=C_ZERO
#endif
            ENDIF
#ifdef NON_REMOVE_A
            A=C_ZERO
            ARR=C_ZERO
#endif
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION INTEGRATE_MATCH_SMOOTH_PART(Layer, n, a_bkg, b_bkg, A) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: a_bkg(2), b_bkg(2)
        COMPLEX(DP), INTENT(IN) :: A(4, 5)
        COMPLEX(DP)::RES(4)

        COMPLEX(DP)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2
        COMPLEX(DP)::W, K_bkg(2), W0
        INTEGER, PARAMETER :: modes(4)=[2,1,2,2]
        INTEGER, PARAMETER :: L_1_s(4)=[0,1,0,0]
        INTEGER, PARAMETER :: L_2_s(4)=[0,1,0,0]
        REAL(DP)::r3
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
                &sigma=>Layer%Spherical_Layer%c_sigma&
                &)

            W=kappa_j*kappa_h
            W0=W
            CALL ZEROISE_WRT_ONE(MAXVAL(abs(a_bkg*b_bkg)),W0)
            K_bkg=C_ONE-a_bkg*b_bkg*W0
            K_bkg(1)=iwm/K_bkg(1)*C_IONE     !\eqref{t_mod}
            K_bkg(2)=-C_IONE/K_bkg(2)        !\eqref{p_mod}  and \eqref{scalars_pol}
            r3=r**3


            Dj1=LOG_DERIVATIVE_J_M(Rj1, z1, n)
            Dj2=LOG_DERIVATIVE_J_M(Rj2, z2, n)


            Dh1=LOG_DERIVATIVE_H_M(Rh1, z1, n)
            Dh2=LOG_DERIVATIVE_H_M(Rh2, z2, n)

            HJ1=MULT_HJ_M(Rj1, Rh1, z1)
            HJ2=MULT_HJ_M(Rj2, Rh2, z2)


            RES(IE_LP) = GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2,&
                &Dh1, Dh2, kappa_j,  W,  a_bkg(modes(IE_LP)), b_bkg(modes(IE_LP)),&
                &s, L_1_s(IE_LP), L_2_s(IE_LP), 1, 1) 

            RES(IE_LP)=-RES(IE_LP)*K_bkg(modes(IE_LP))/sigma*r3

            RES(IE_LT)= GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j, W,&
                &a_bkg(modes(IE_LT)), b_bkg(modes(IE_LT)), s,&
                L_1_s(IE_LT), L_1_s(IE_LT), 2, 2)

            RES(IE_LT)=RES(IE_LT)*K_bkg(modes(IE_LT))*r3*r**2

            RES(IE_LR)=GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j, W,&
                &a_bkg(modes(IE_LR)), b_bkg(modes(IE_LR)), s,&
                L_1_s(IE_LR), L_2_s(IE_LR), 3, 1)

            RES(IE_LR)=-RES(IE_LR)*K_bkg(modes(IE_LR))/sigma*r3

            RES(IE_RR)=GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j, W,&
                &a_bkg(modes(IE_RR)), b_bkg(modes(IE_RR)), s,&
                L_1_s(IE_RR), L_2_s(IE_RR), 3, 4)

            RES(IE_RR)=-RES(IE_RR)*K_bkg(modes(IE_RR))/sigma*r3

        ENDASSOCIATE




    ENDFUNCTION

    PURE FUNCTION GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2,&
            &Dh1, Dh2, kappa_j,  W,  a_bkg, b_bkg, s, L_s, L_r, I_s, J_r) RESULT(RES) !\eqref{DOUBLE_INT_MATCH_SMOOTH}
        COMPLEX(DP), INTENT(IN)::A(4, 5)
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

    FUNCTION G_IE_LP_ASSYMPTOTIC(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES
        RES=-s*(s**2-C_THREE*s+C_THREE)*r**3/C_THREE/sigma
    ENDFUNCTION

    FUNCTION G_IE_RR_SINGULAR_ASSYMPTOTIC(r, s, sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES
        RES=(((s-C_TWO)*(s**2-s+C_ONE)*r**3))/sigma/(R_TWO*n+R_ONE)
    ENDFUNCTION

    FUNCTION G_IE_RR_SINGULAR_ASSYMPTOTIC2(r, s, sn, sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s, sn
        COMPLEX(DP), INTENT(IN)::sigma
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP) :: c
        c=G_IE_RR_SINGULAR_ASSYMPTOTIC(r, s, sigma, n)
        RES=c*(R_ONE+sn*(R_TWO*(s-R_ONE)**2)/((s-R_TWO)*(s**2-s+R_ONE)))
    ENDFUNCTION

    FUNCTION G_IE_RR_SINGULAR_ASSYMPTOTIC_MULT(r, s,  sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES(0:1)
        RES(0)=G_IE_RR_SINGULAR_ASSYMPTOTIC(r, s, sigma, 0)
        RES(1)=(R_TWO*(s-R_ONE)**2)/((s-R_TWO)*(s**2-s+R_ONE))
        RES(1)=RES(0)*RES(1)
    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASSYMPTOTIC(r, s, sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::a1, b1,s1
        a1=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
        b1=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        s1=(C_ONE-s)**3
        RES=(a1*s1+b1)*r**3/sigma(2)/(R_TWO*n+R_ONE)
    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASSYMPTOTIC2(r, s, sn , sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s, sn
        COMPLEX(DP), INTENT(IN)::sigma(3)
        INTEGER,  INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::a1, b1, c, s1, W(0:3)
        c=G_IE_RR_SMOOTH_ASSYMPTOTIC(r, s, sigma, n)
        RES=C_ZERO
        IF (ABS(c)>TINY(R_ONE) ) THEN 
            a1=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
            b1=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
            s1=R_ONE-s
            W(0) = (R_TWO*a1*b1*s1**3)/(b1*s1**3+a1)
            W(1) = -(s1*(R_TWO*a1*b1*s1**3-a1*s1**3+R_TWO*a1*b1-b1))&
                /(b1*s1**3+a1)
            W(2) = (R_TWO*(a1*b1-b1-a1)*s1**2)/(b1*s1**3+a1)
            W(3)=C_ONE
            RES=c*COMPUTE_POLYNOMIAL(W,sn)
        ENDIF

    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASSYMPTOTIC_MULT(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:3)
        COMPLEX(DP)::a1, b1, c, s1 
        c=G_IE_RR_SMOOTH_ASSYMPTOTIC(r, s, sigma, 0)
        RES=C_ZERO
        IF (ABS(c)>TINY(R_ONE) ) THEN 
            a1=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
            b1=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
            s1=R_ONE-s
            RES(0)=R_ONE
            RES(1)=(R_TWO*(a1*b1-b1-a1)*s1**2)/(b1*s1**3+a1)
            RES(2)=-(s1*(R_TWO*a1*b1*s1**3-a1*s1**3+R_TWO*a1*b1-b1))&
                /(b1*s1**3+a1)
            RES(3)=(R_TWO*a1*b1*s1**3)/(b1*s1**3+a1)
            RES=RES*c
        ENDIF
    ENDFUNCTION

    FUNCTION G_LR_SMOOTH_ASSYMPTOTIC(r, s, sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::a1, b1,s1
        a1=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
        b1=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        s1=(C_ONE-s)**3
        RES=-(a1*s1-b1)*r**3/sigma(2)/n/(n+R_ONE)/R_TWO
    ENDFUNCTION

    FUNCTION G_LR_SMOOTH_ASSYMPTOTIC2(r, s, sn , sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s, sn
        COMPLEX(DP), INTENT(IN)::sigma(3)
        INTEGER,  INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::a1, b1, c, s1
        c=G_LR_SMOOTH_ASSYMPTOTIC(r, s, sigma, n)
        RES=C_ZERO
        IF (ABS(c)>TINY(R_ONE) ) THEN 
            a1=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
            b1=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
            s1=(C_ONE-s)
            RES=c*(R_ONE-(R_TWO*(b1-a1)*s1**2)/(b1*s1**3-a1)*sn&
                -(s1*(a1*s1**3-b1))/(b1*s1**3-a1)*sn**2)
        ENDIF
    ENDFUNCTION

    FUNCTION G_LR_SMOOTH_ASSYMPTOTIC_MULT(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:2)
        COMPLEX(DP)::a1, b1, c, s1
        c=G_LR_SMOOTH_ASSYMPTOTIC(r, s, sigma, 1)*R_TWO
        RES=C_ZERO
        IF (ABS(c)>TINY(R_ONE) ) THEN 
            a1=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
            b1=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
            s1=(C_ONE-s)
            RES(0)= c
            RES(1)= - c*(R_TWO*(b1-a1)*s1**2)/(b1*s1**3-a1)
            RES(2)= - c*(s1*(a1*s1**3-b1))/(b1*s1**3-a1)
        ENDIF
    ENDFUNCTION



END MODULE  SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
