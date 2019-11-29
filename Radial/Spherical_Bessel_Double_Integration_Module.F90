MODULE  SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE SPHERICAL_BESSEL_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
    USE  RADIAL_DATA_TYPES_MODULE
    USE MODIFIED_FUNCTIONS_MODULE
    USE DEBUG_UTILITIES
    USE HORNER_SCHEME_MODULE
    USE LOGGER_MODULE
    IMPLICIT NONE
    PRIVATE
    REAL(DP), PARAMETER, PRIVATE::SMALL_SKR_THRESHOLD=1.0_DP !!!!!!
    REAL(DP), PARAMETER, PRIVATE::SMALL_KRN_THRESHOLD=0.25_DP
    REAL(DP), PARAMETER, PRIVATE::SMALL_SN_THRESHOLD=SMALL_SKR_THRESHOLD/SMALL_KRN_THRESHOLD

    LOGICAL, PARAMETER::LAYER_OK=.TRUE.
    LOGICAL, PARAMETER::LAYER_WRONG=.FALSE.


    INTEGER, PARAMETER, PRIVATE:: MIN_N_THRESHOLD=33

    INTEGER, PARAMETER::G_LAT_P=1
    INTEGER, PARAMETER::G_LAT_T=2
    INTEGER, PARAMETER::G_LAT_Z=3
    INTEGER, PARAMETER::G_ZZ=4

    INTEGER, PARAMETER, PRIVATE::K_SHIFT_LAT_P=2 
    INTEGER, PARAMETER, PRIVATE::K_SHIFT_LAT_T=4 
    INTEGER, PARAMETER, PRIVATE::K_SHIFT_LAT_Z=2 
    INTEGER, PARAMETER, PRIVATE::K_SHIFT_ZZ=4

    INTEGER, PARAMETER, PRIVATE:: CORR_K2_LAT_P=3
    INTEGER, PARAMETER, PRIVATE:: CORR_K2_LAT_T=5
    INTEGER, PARAMETER, PRIVATE:: CORR_K2_LAT_Z=3
    INTEGER, PARAMETER, PRIVATE:: CORR_K2_ZZ=3


    PRIVATE::LOG_DERIVATIVE_H_M, LOG_DERIVATIVE_J_M, MULT_HJ_M
!#define NON_REMOVE_A
!#define remove_only_pow
    PUBLIC:: INTEGRATE_MATCH_SINGULAR_PART_ALL
    PUBLIC:: INTEGRATE_MATCH_SMOOTH_PART2
    PUBLIC:: G_LAT_P_ASSYMPTOTIC
    PUBLIC:: G_ZZ_SMOOTH_ASSYMPTOTIC
    PUBLIC:: G_ZZ_SINGULAR_ASSYMPTOTIC
CONTAINS


    FUNCTION INTEGRATE_MATCH_SINGULAR_PART_ALL(Layer, N, Nterms, A, AZZ) RESULT(RES)
        TYPE (ANOMALY_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN)::N(2), Nterms
        COMPLEX(DP), INTENT(OUT), OPTIONAL :: A(G_LAT_P:G_ZZ)
        COMPLEX(DP), INTENT(OUT), OPTIONAL :: AZZ(2)
        COMPLEX(DP)::RES(1:Nterms, G_LAT_P:G_ZZ)

        REAL(DP)::zn, sn, sz
        COMPLEX(DP)::TMP1, TMP2
        INTEGER::K, I, K1, K2
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                &s=>Layer%Spherical_Layer%s,&
                &iwm=>Layer%Spherical_Layer%iwm,&
                &sigma=>Layer%Spherical_Layer%c_sigma,&
                &r=>Layer%Spherical_Layer%r2&
                &)
            IF (CHECK_LAYER_PARAMETERS(Layer) .EQV. LAYER_WRONG) THEN
                PRINT*, s*n, s*z, z/n
                PRINT*,"NOT IMPLEMENTED"
                CALL STOP_CALCUALTIONS()

            ENDIF
            K=MAX(MIN_N_THRESHOLD, INT(ABS(z/SMALL_KRN_THRESHOLD)))
            RES=C_ZERO
            K1=MIN(K, N(2))
            K2=MAX(K+1,N(1))
            DO I=N(1), K1
                RES(I, G_LAT_P)=-INTEGRATION_FOR_SMALL_SN_G_LAT_P_HERMIT(Layer, I)/sigma
                RES(I, G_LAT_T)=-INTEGRATION_FOR_SMALL_SN_G_LAT_T_HERMIT(Layer, I)*iwm    
                RES(I, G_LAT_Z)=-INTEGRATION_FOR_SMALL_SN_G_LAT_Z_HERMIT(Layer, I)/sigma    
                RES(I, G_ZZ)=INTEGRATION_FOR_SMALL_SN_G_ZZ_HERMIT(Layer, I)/sigma    
            ENDDO
            DO I=K2, N(2)
                RES(I, G_LAT_P)=-INTEGRATION_FOR_SMALL_KR_G_LAT_P(Layer, I)/sigma    
                RES(I, G_LAT_T)=-INTEGRATION_FOR_SMALL_KR_G_LAT_T(Layer, I)*iwm    
                RES(I, G_LAT_Z)=-INTEGRATION_FOR_SMALL_KR_G_LAT_Z(Layer, I)/sigma    
                RES(I, G_ZZ)=INTEGRATION_FOR_SMALL_KR_G_ZZ(Layer, I)/sigma
            ENDDO
            
            IF (PRESENT(A)) THEN
                A(G_LAT_P)=G_LAT_P_ASSYMPTOTIC(r, s, sigma)
                A(G_ZZ)=G_ZZ_SINGULAR_ASSYMPTOTIC(r, s, sigma,0)
                A(G_LAT_Z)=-G_LAT_P_ASSYMPTOTIC(r, s, sigma)/R_TWO
                AZZ=G_ZZ_SINGULAR_ASSYMPTOTIC_MULT(r, s, sigma)
            ENDIF

#ifndef NON_REMOVE_A
            DO I=N(1), N(2)
                RES(I, G_LAT_P)=RES(I, G_LAT_P)-G_LAT_P_ASSYMPTOTIC(r, s, sigma)
                RES(I, G_LAT_Z)=RES(I, G_LAT_Z)+G_LAT_P_ASSYMPTOTIC(r, s, sigma)/R_TWO/&
                    I/(I+R_ONE)
#ifdef remove_only_pow
               RES(I, G_ZZ)=RES(I, G_ZZ)-G_ZZ_SINGULAR_ASSYMPTOTIC(r, s, sigma,I)
#else
              RES(I, G_ZZ)=RES(I, G_ZZ)-G_ZZ_SINGULAR_ASSYMPTOTIC2(r, s, Layer%sn(I), sigma,I)
#endif
            ENDDO
#else
            IF (PRESENT(A)) A=C_ZERO 
            IF (PRESENT(AZZ)) AZZ=C_ZERO 
#endif
            !        PRINT*,"AA=complex", G_LAT_P_ASSYMPTOTIC(r, s, sigma)
        ENDASSOCIATE
    CONTAINS


        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_KR_G_LAT_P_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_KR_G_LAT_T_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_KR_G_LAT_Z_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_KR_G_ZZ_INC.F90'

        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_SN_G_LAT_P_HERMIT_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_SN_G_LAT_T_HERMIT_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_SN_G_LAT_Z_HERMIT_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_SN_G_ZZ_HERMIT_INC.F90'
    ENDFUNCTION

    FUNCTION INTEGRATE_MATCH_SMOOTH_PART2(bkg, Layer, N, Nterms, A, AZZ) RESULT(RES)
        USE LAYERED_MEDIA_MODULE
        TYPE (ANOMALY_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN)::N(2), Nterms
        COMPLEX(DP), INTENT(INOUT), OPTIONAL :: A(G_LAT_P:G_ZZ+5)
        COMPLEX(DP), INTENT(INOUT), OPTIONAL :: AZZ(0:3)
        COMPLEX(DP)::RES(1:Nterms, 4)
        COMPLEX(DP):: a_bkg(2), b_bkg(2), A0(4, 5, N(1) : N(2))
!        COMPLEX(DP):: a_bkg(2), b_bkg(2), A0(4, 5, 1:Nterms)
!        COMPLEX(DP)::b2(2,1:N)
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
                RES(I, G_LAT_Z)=RES(I, G_LAT_Z)-G_LR_SMOOTH_ASSYMPTOTIC(r, s, sigma3,I)
                RES(I, G_ZZ)=RES(I, G_ZZ)-G_ZZ_SMOOTH_ASSYMPTOTIC(r, s, sigma3,I)
#else
                RES(I, G_LAT_Z)=RES(I, G_LAT_Z)-G_LR_SMOOTH_ASSYMPTOTIC2(r, s, Layer%sn(I), sigma3,I)
                RES(I, G_ZZ)=RES(I, G_ZZ)-G_ZZ_SMOOTH_ASSYMPTOTIC2(r, s, Layer%sn(I), sigma3, I)
#endif
#endif
            ENDDO

            AZZ=C_ZERO
            IF (PRESENT(A)) THEN
                A(G_LAT_Z) =  G_LR_SMOOTH_ASSYMPTOTIC(r, s, sigma3, 1)*R_TWO 
                A(G_ZZ) =  G_ZZ_SMOOTH_ASSYMPTOTIC(r, s, sigma3, 0)
#ifndef remove_only_pow
                A(G_ZZ+1:G_ZZ+3) = G_LR_SMOOTH_ASSYMPTOTIC_MULT(r,s,sigma3)
                A(G_ZZ+4:G_ZZ+5) = G_LR_SMOOTH_ASSYMPTOTIC_MULT2(r,s,sigma3)
                AZZ= G_ZZ_SMOOTH_ASSYMPTOTIC_MULT(r, s, sigma3 )
#else
                AZZ=C_ZERO
#endif
            ENDIF
#ifdef NON_REMOVE_A
            A=C_ZERO
            AZZ=C_ZERO
#endif
        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION INTEGRATE_MATCH_SMOOTH_PART(Layer, n, a_bkg, b_bkg, A0) RESULT(RES)
        TYPE (ANOMALY_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN)::n
        COMPLEX(DP), INTENT(IN):: a_bkg(2), b_bkg(2)
        COMPLEX(DP), INTENT(IN), OPTIONAL::A0(4, 5)
        COMPLEX(DP)::RES(4)
        INTEGER::I, J

        COMPLEX(DP)::Q(0:3), A(4, 5)
        COMPLEX(DP)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2
        COMPLEX(DP)::W, K_bkg(2), W0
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
            K_bkg(1)=iwm/K_bkg(1)*C_IONE
            K_bkg(2)=-C_IONE/K_bkg(2)
            r3=r**3

            IF (PRESENT(A0)) THEN
                A=A0
            ELSE
                A=GET_Q_COEFFS(z2, s, n)
            ENDIF

            Dj1=LOG_DERIVATIVE_J_M(Rj1, z1, n)
            Dj2=LOG_DERIVATIVE_J_M(Rj2, z2, n)


            Dh1=LOG_DERIVATIVE_H_M(Rh1, z1, n)
            Dh2=LOG_DERIVATIVE_H_M(Rh2, z2, n)

            HJ1=MULT_HJ_M(Rj1, Rh1, z1)
            HJ2=MULT_HJ_M(Rj2, Rh2, z2)

            Q=GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2,&
                &a_bkg(2), b_bkg(2), s, 0, 0, 1, 1)

            RES(1)=COMBINE(Q, kappa_j, W)*r3
            RES(1)=-RES(1)*K_bkg(2)/sigma

            Q=GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2,&
                &a_bkg(1), b_bkg(1), s, 1, 1, 2, 2)

            RES(2)=COMBINE(Q, kappa_j, W)*r3*r*r
            RES(2)=RES(2)*K_bkg(1)

            Q=GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2,&
                &a_bkg(2), b_bkg(2), s, 0, 0, 3, 1)

            RES(3)=COMBINE(Q, kappa_j, W)*r3
            RES(3)=-RES(3)*K_bkg(2)/sigma

            Q=GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2, Dh1, Dh2,&
                &a_bkg(2), b_bkg(2), s, 0, 0, 3, 4)

            RES(4)=COMBINE(Q, kappa_j, W)*r3
            RES(4)=RES(4)*K_bkg(2)/sigma

        ENDASSOCIATE

    CONTAINS

        PURE FUNCTION COMBINE(Q, kappa_j, W) RESULT(RES)
            COMPLEX(DP), INTENT(IN)::Q(0:3), kappa_j, W
            COMPLEX(DP)::RES
            RES=Q(0)+Q(1)*kappa_j+Q(2)*W+Q(3)*W*kappa_j
        ENDFUNCTION


        PURE FUNCTION GET_SMOOTH_MATCH_COEFFS(A, HJ1, HJ2, Dj1, Dj2,&
                &Dh1, Dh2, a_bkg, b_bkg, s, L1, L2, I, J) RESULT(RES)
            COMPLEX(DP), INTENT(IN)::A(4, 5)
            COMPLEX(DP), INTENT(IN)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2, a_bkg, b_bkg
            REAL(DP), INTENT(IN)::s
            INTEGER, INTENT(IN)::L1, L2, I, J
            COMPLEX(DP)::RES(4)
            REAL(DP)::s1
            s1=R_ONE-s

            RES(1) = (-A(3, I)*A(3, J)*Dh1**2*HJ1*b_bkg*s**3*s1&
                &**(L2+L1))-A(1, I)*A(3, J)*Dh1*HJ1*b_bkg*s**3*s1**(L2+L1)-A(1, J)*A(3, I)&
                &*Dh1*HJ1*b_bkg*s**3*s1**(L2+L1)-A(1, I)*A(1, J)*HJ1*b_bkg*s**3*s1*&
                &*(L2+L1)+A(3, I)*A(3, J)*C_THREE*Dh1**2*HJ1*b_bkg*s**2*s1**(L2&
                &+L1)+A(1, I)*A(3, J)*C_THREE*Dh1*HJ1*b_bkg*s**2*s1**(L2+L1)+A(1, J)&
                &*A(3, I)*C_THREE*Dh1*HJ1*b_bkg*s**2*s1**(L2+L1)+A(1, I)*A(1, J)*C_THREE*HJ1*b_bkg*s&
                &**2*s1**(L2+L1)-A(3, I)*A(3, J)*C_THREE*Dh1**2*HJ1*b_bkg*s*s1&
                &**(L2+L1)-A(1, I)*A(3, J)*C_THREE*Dh1*HJ1*b_bkg*s*s1**(L2&
                &+L1)-A(1, J)*A(3, I)*C_THREE*Dh1*HJ1*b_bkg*s*s1**(L2+L1)-A(1, I)*A(1, J)&
                &*C_THREE*HJ1*b_bkg*s*s1**(L2+L1)+A(3, I)*A(3, J)*Dh1**2*HJ1*b_bkg*s1*&
                &*(L2+L1)+A(1, I)*A(3, J)*Dh1*HJ1*b_bkg*s1**(L2+L1)+A(1, J)*A(3, I)*Dh1*HJ1&
                &*b_bkg*s1**(L2+L1)+A(1, I)*A(1, J)*HJ1*b_bkg*s1**(L2+L1)+A(4, I)*A(4, J)&
                &*Dj2**2*HJ2*a_bkg+A(2, I)*A(4, J)*Dj2*HJ2*a_bkg+A(2, J)*A(4, I)&
                &*Dj2*HJ2*a_bkg+A(2, I)*A(2, J)*HJ2*a_bkg

            RES(2) = HJ2*s1**2*(A(3, J)*A(4, I)*Dh1*Dj2*a_bkg*b_bkg*s1&
                &**L2+A(1, J)*A(4, I)*Dj2*a_bkg*b_bkg*s1**L2+A(2, I)*A(3, J)*Dh1&
                &*a_bkg*b_bkg*s1**L2+A(1, J)*A(2, I)*a_bkg*b_bkg*s1**L2+A(3, J)*A(4, I)&
                &*Dh1*Dh2*b_bkg*s1**L2+A(1, J)*A(4, I)*Dh2*b_bkg*s1**L2+A(2, I)*A(3, J)&
                &*Dh1*b_bkg*s1**L2+A(1, J)*A(2, I)*b_bkg*s1**L2+A(3, J)*A(4, I)*Dj1*Dj2*a_bkg&
                &*s1**L2+A(1, J)*A(4, I)*Dj2*a_bkg*s1**L2+A(2, I)*A(3, J)*Dj1*a_bkg*s1&
                &**L2+A(1, J)*A(2, I)*a_bkg*s1**L2+A(3, I)*A(4, J)*Dh1*Dj2*a_bkg*b_bkg&
                &*s1**L1+A(1, I)*A(4, J)*Dj2*a_bkg*b_bkg*s1**L1+A(2, J)*A(3, I)&
                &*Dh1*a_bkg*b_bkg*s1**L1+A(1, I)*A(2, J)*a_bkg*b_bkg*s1**L1+A(3, I)&
                &*A(4, J)*Dh1*Dh2*b_bkg*s1**L1+A(1, I)*A(4, J)*Dh2*b_bkg*s1**L1+A(2, J)&
                &*A(3, I)*Dh1*b_bkg*s1**L1+A(1, I)*A(2, J)*b_bkg*s1**L1+A(3, I)*A(4, J)&
                &*Dj1*Dj2*a_bkg*s1**L1+A(1, I)*A(4, J)*Dj2*a_bkg*s1**L1+A(2, J)*A(3, I)&
                &*Dj1*a_bkg*s1**L1+A(1, I)*A(2, J)*a_bkg*s1**L1)

            RES(3) = (-A(3, I)*A(3, J)*C_TWO*Dh1*Dj1*HJ1*a_bkg*b_bkg*s**3&
                &*s1**(L2+L1))-A(1, I)*A(3, J)*Dj1*HJ1*a_bkg*b_bkg*s**3*s1&
                &**(L2+L1)-A(1, J)*A(3, I)*Dj1*HJ1*a_bkg*b_bkg*s**3*s1**(L2+L1)-A(1, I)&
                &*A(3, J)*Dh1*HJ1*a_bkg*b_bkg*s**3*s1**(L2+L1)-A(1, J)*A(3, I)*Dh1*HJ1&
                &*a_bkg*b_bkg*s**3*s1**(L2+L1)-A(1, I)*A(1, J)*C_TWO*HJ1*a_bkg*b_bkg*s**3&
                &*s1**(L2+L1)-A(3, I)*A(3, J)*Dj1**2*HJ1*a_bkg*s**3*s1*&
                &*(L2+L1)-A(1, I)*A(3, J)*Dj1*HJ1*a_bkg*s**3*s1**(L2+L1)-A(1, J)*A(3, I)*Dj1*HJ1*a_bkg&
                &*s**3*s1**(L2+L1)-A(1, I)*A(1, J)*HJ1*a_bkg*s**3*s1**(L2+L1)&
                &+6*A(3, I)*A(3, J)*Dh1*Dj1*HJ1*a_bkg*b_bkg*s**2*s1**(L2+L1)&
                &+A(1, I)*A(3, J)*C_THREE*Dj1*HJ1*a_bkg*b_bkg*s**2*s1**(L2+L1)+A(1, J)&
                &*A(3, I)*C_THREE*Dj1*HJ1*a_bkg*b_bkg*s**2*s1**(L2+L1)+A(1, I)*A(3, J)*C_THREE&
                &*Dh1*HJ1*a_bkg*b_bkg*s**2*s1**(L2+L1)+A(1, J)*A(3, I)*C_THREE*Dh1&
                &*HJ1*a_bkg*b_bkg*s**2*s1**(L2+L1)+6*A(1, I)*A(1, J)*HJ1*a_bkg*b_bkg*s**2&
                &*s1**(L2+L1)+A(3, I)*A(3, J)*C_THREE*Dj1**2*HJ1*a_bkg*s**2*s1*&
                &*(L2+L1)+A(1, I)*A(3, J)*C_THREE*Dj1*HJ1*a_bkg*s**2*s1**(L2+L1)&
                &+A(1, J)*A(3, I)*C_THREE*Dj1*HJ1*a_bkg*s**2*s1**(L2+L1)+A(1, I)*A(1, J)&
                &*C_THREE*HJ1*a_bkg*s**2*s1**(L2+L1)-6*A(3, I)*A(3, J)*Dh1*Dj1*HJ1*a_bkg&
                &*b_bkg*s*s1**(L2+L1)-A(1, I)*A(3, J)*C_THREE*Dj1*HJ1*a_bkg*b_bkg*s*s1&
                &**(L2+L1)-A(1, J)*A(3, I)*C_THREE*Dj1*HJ1*a_bkg*b_bkg*s*s1*&
                &*(L2+L1)-A(1, I)*A(3, J)*C_THREE*Dh1*HJ1*a_bkg*b_bkg*s*s1**(L2&
                &+L1)-A(1, J)*A(3, I)*C_THREE*Dh1*HJ1*a_bkg*b_bkg*s*s1**(L2+L1)-6*A(1, I)&
                &*A(1, J)*HJ1*a_bkg*b_bkg*s*s1**(L2+L1)-A(3, I)*A(3, J)*C_THREE*Dj1**2*HJ1*a_bkg&
                &*s*s1**(L2+L1)-A(1, I)*A(3, J)*C_THREE*Dj1*HJ1*a_bkg*s*s1&
                &**(L2+L1)-A(1, J)*A(3, I)*C_THREE*Dj1*HJ1*a_bkg*s*s1**(L2&
                &+L1)-A(1, I)*A(1, J)*C_THREE*HJ1*a_bkg*s*s1**(L2+L1)+A(3, I)*A(3, J)*C_TWO*Dh1*Dj1&
                &*HJ1*a_bkg*b_bkg*s1**(L2+L1)+A(1, I)*A(3, J)*Dj1*HJ1*a_bkg*b_bkg*s1*&
                &*(L2+L1)+A(1, J)*A(3, I)*Dj1*HJ1*a_bkg*b_bkg*s1**(L2+L1)+A(1, I)*A(3, J)&
                &*Dh1*HJ1*a_bkg*b_bkg*s1**(L2+L1)+A(1, J)*A(3, I)*Dh1*HJ1*a_bkg*b_bkg&
                &*s1**(L2+L1)+A(1, I)*A(1, J)*C_TWO*HJ1*a_bkg*b_bkg*s1**(L2&
                &+L1)+A(3, I)*A(3, J)*Dj1**2*HJ1*a_bkg*s1**(L2+L1)+A(1, I)*A(3, J)*Dj1*HJ1*a_bkg&
                &*s1**(L2+L1)+A(1, J)*A(3, I)*Dj1*HJ1*a_bkg*s1**(L2+L1)+A(1, I)&
                &*A(1, J)*HJ1*a_bkg*s1**(L2+L1)+A(4, I)*A(4, J)*C_TWO*Dh2*Dj2*HJ2&
                &*a_bkg*b_bkg+A(2, I)*A(4, J)*Dj2*HJ2*a_bkg*b_bkg+A(2, J)*A(4, I)*Dj2*HJ2&
                &*a_bkg*b_bkg+A(2, I)*A(4, J)*Dh2*HJ2*a_bkg*b_bkg+A(2, J)*A(4, I)*Dh2&
                &*HJ2*a_bkg*b_bkg+A(2, I)*A(2, J)*C_TWO*HJ2*a_bkg*b_bkg+A(4, I)*A(4, J)*Dh2*&
                &*2*HJ2*b_bkg+A(2, I)*A(4, J)*Dh2*HJ2*b_bkg+A(2, J)*A(4, I)*Dh2&
                &*HJ2*b_bkg+A(2, I)*A(2, J)*HJ2*b_bkg

            RES(4) = HJ2*a_bkg*b_bkg*s1**2*(A(3, J)*A(4, I)*Dh2*Dj1*s1&
                &**L2+A(2, I)*A(3, J)*Dj1*s1**L2+A(1, J)*A(4, I)*Dh2*s1**L2+A(1, J)*A(2, I)&
                &*s1**L2+A(3, I)*A(4, J)*Dh2*Dj1*s1**L1+A(2, J)*A(3, I)*Dj1*s1*&
                &*L1+A(1, I)*A(4, J)*Dh2*s1**L1+A(1, I)*A(2, J)*s1**L1)

        ENDFUNCTION
    ENDFUNCTION

    FUNCTION G_LAT_P_ASSYMPTOTIC(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES
        RES=-s*(s**2-C_THREE*s+C_THREE)*r**3/C_THREE/sigma
    ENDFUNCTION

    FUNCTION G_ZZ_SINGULAR_ASSYMPTOTIC(r, s, sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES
        RES=-(((s-C_TWO)*(s**2-s+C_ONE)*r**3))/sigma/(R_TWO*n+R_ONE)
    ENDFUNCTION

    FUNCTION G_ZZ_SINGULAR_ASSYMPTOTIC2(r, s, sn, sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s, sn
        COMPLEX(DP), INTENT(IN)::sigma
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP) :: c
        c=G_ZZ_SINGULAR_ASSYMPTOTIC(r, s, sigma, n)
        RES=c*(R_ONE+sn*(R_TWO*(s-R_ONE)**2)/((s-R_TWO)*(s**2-s+R_ONE)))
    ENDFUNCTION
    
    FUNCTION G_ZZ_SINGULAR_ASSYMPTOTIC_MULT(r, s,  sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES(0:1)
        COMPLEX(DP) :: c
        RES(0)=G_ZZ_SINGULAR_ASSYMPTOTIC(r, s, sigma, 0)
        RES(1)=(R_TWO*(s-R_ONE)**2)/((s-R_TWO)*(s**2-s+R_ONE))
        RES(1)=RES(0)*RES(1)
    ENDFUNCTION

    FUNCTION G_ZZ_SMOOTH_ASSYMPTOTIC(r, s, sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::a1, b1,s1
        a1=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
        b1=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        s1=(C_ONE-s)**3
        RES=-(a1*s1+b1)*r**3/sigma(2)/(R_TWO*n+R_ONE)
    ENDFUNCTION

    FUNCTION G_ZZ_SMOOTH_ASSYMPTOTIC2(r, s, sn , sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s, sn
        COMPLEX(DP), INTENT(IN)::sigma(3)
        INTEGER,  INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::a1, b1, c, s1, W(0:3)
        c=G_ZZ_SMOOTH_ASSYMPTOTIC(r, s, sigma, n)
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

    FUNCTION G_ZZ_SMOOTH_ASSYMPTOTIC_MULT(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:3)
        COMPLEX(DP)::a1, b1, c, s1 
        c=G_ZZ_SMOOTH_ASSYMPTOTIC(r, s, sigma, 0)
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
    
    FUNCTION G_LR_SMOOTH_ASSYMPTOTIC_MULT2(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(2)
        COMPLEX(DP)::a1, b1, c, s1
        a1=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
        b1=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        RES(1)=a1 
        RES(2)=b1 
    ENDFUNCTION
! SINGL
! (2*(s-1)**2)/((s-2)*(s**2-s+1)

! SMOOTH
!WWW(1) = -(2*(a*b-b-a)*(s-1)**2)/(b*s**3-3*b*s**2+3*b*s-b-a)
!WWW(2) = ((s-1)*(2*a*b*s**3-a*s**3-6*a*b*s**2+3*a*s**2+6*a*b*s-3*&
!&a*s-4*a*b+b+a))/(b*s**3-3*b*s**2+3*b*s-b-a)
!WWW(3) = (2*a*b*(s-1)**3)/(b*s**3-3*b*s**2+3*b*s-b-a)


    ELEMENTAL FUNCTION INTEGRATE_MATCH_1_0(z, s) RESULT(RES) !assuming |z|>>0
        COMPLEX(DP), INTENT(IN)::z
        REAL(DP), INTENT(IN)::s
        COMPLEX(DP)::RES
        COMPLEX(DP)::ES, ES1, U, ES2, ES12, U2
        U=C_ONE/z
        U2=U*U
        ES=EXP_Z(C_IONE*s*z)
        ES1=EXP_Z(C_IONE*(C_ONE-s)*z)
        ES2=ES*ES
        ES12=ES1*ES1
        RES=(s*(U*((C_ONE-ES12*ES2)*U-C_IONE*C_TWO)*s&
            &+U*((ES*(C_TWO*ES-C_TWO)*ES12+C_TWO*ES-C_TWO)*U&
            &+C_IONE*C_TWO))+(((C_TWO-ES)*ES-C_ONE)*ES12&
            &-C_TWO*ES+C_TWO)*U2)/C_TWO
        RES=RES/(C_ONE-s)/(C_ONE-s)
    ENDFUNCTION

    ELEMENTAL    FUNCTION LOG_DERIVATIVE_J_M(Rj, z, n) RESULT(D)
        COMPLEX(DP), INTENT(IN)::Rj, z
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::D
        D=-Rj*z*z+n
    ENDFUNCTION

    ELEMENTAL    FUNCTION LOG_DERIVATIVE_H_M(Rh, z, n) RESULT(D)
        COMPLEX(DP), INTENT(IN)::Rh, z
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::D
        D=-Rh+n
    ENDFUNCTION

    ELEMENTAL FUNCTION MULT_HJ_M(Rj, Rh, z) RESULT(HJ)
        COMPLEX(DP), INTENT(IN)::Rj, Rh, z
        COMPLEX(DP)::HJ
        HJ=C_IONE/(z*z*Rj-Rh)
    ENDFUNCTION

    FUNCTION CHECK_LAYER_PARAMETERS(Layer) RESULT(RES)
        TYPE (ANOMALY_LAYER_TYPE), INTENT(IN)::Layer
        LOGICAL::RES
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                &s=>Layer%Spherical_Layer%s,&
                &iwm=>Layer%Spherical_Layer%iwm,&
                &sigma=>Layer%Spherical_Layer%c_sigma,&
                &r=>Layer%Spherical_Layer%r2&
                &)
            RES=LAYER_OK
            IF (MIN_N_THRESHOLD > SMALL_SN_THRESHOLD/s) THEN
                RES=LAYER_WRONG
                RETURN
            ENDIF
            IF (ABS(z/SMALL_KRN_THRESHOLD)>    SMALL_SN_THRESHOLD/s) THEN
                RES=LAYER_WRONG
                RETURN
            ENDIF
        ENDASSOCIATE
    ENDFUNCTION    
END MODULE  SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
