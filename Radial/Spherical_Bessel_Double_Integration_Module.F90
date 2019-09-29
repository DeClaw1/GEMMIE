MODULE  SPHERICAL_BESSEL_DOUBLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE SPHERICAL_BESSEL_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE LAYERED_MEDIA_MODULE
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
    !#    define NON_REMOVE_A
    PUBLIC:: INTEGRATE_MATCH_SINGULAR_PART
    PUBLIC:: INTEGRATE_MATCH_SINGULAR_PART_ALL
    PUBLIC:: INTEGRATE_MATCH_SMOOTH_PART2
    PUBLIC:: G_LAT_P_ASSYMPTOTIC
CONTAINS

    FUNCTION INTEGRATE_MATCH_SINGULAR_PART(Layer, n) RESULT(RES)
        TYPE (ANOMALY_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES(G_LAT_P:G_ZZ)
        REAL(DP)::zn, sn, sz
        COMPLEX(DP)::TMP1, TMP2
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                &s=>Layer%Spherical_Layer%s,&
                &iwm=>Layer%Spherical_Layer%iwm,&
                &sigma=>Layer%Spherical_Layer%c_sigma,&
                &r=>Layer%Spherical_Layer%r2&
                &)
            zn=ABS(z/n)
            sn=ABS(s*n)
            sz=ABS(s*z)
            IF (zn<SMALL_KRN_THRESHOLD .AND. n>MIN_N_THRESHOLD  ) THEN 
                RES(G_LAT_P)=INTEGRATION_FOR_SMALL_KR_G_LAT_P(Layer, n)    
                RES(G_LAT_T)=INTEGRATION_FOR_SMALL_KR_G_LAT_T(Layer, n)    
                RES(G_LAT_Z)=INTEGRATION_FOR_SMALL_KR_G_LAT_Z(Layer, n)    
                RES(G_ZZ)=INTEGRATION_FOR_SMALL_KR_G_ZZ(Layer, n)

            ELSEIF (sn <SMALL_SN_THRESHOLD .AND. sz <SMALL_SKR_THRESHOLD ) THEN
                RES(G_LAT_P)=INTEGRATION_FOR_SMALL_SN_G_LAT_P_HERMIT(Layer, n)    
                RES(G_LAT_T)=INTEGRATION_FOR_SMALL_SN_G_LAT_T_HERMIT(Layer, n)    
                RES(G_LAT_Z)=INTEGRATION_FOR_SMALL_SN_G_LAT_Z_HERMIT(Layer, n)    
                RES(G_ZZ)=INTEGRATION_FOR_SMALL_SN_G_ZZ_HERMIT(Layer, n)
            ELSE
                PRINT*, s*n, s*z, z/n
                PRINT*,"NOT IMPLEMENTED"
                STOP
            ENDIF

            RES(G_LAT_P)=-RES(G_LAT_P)/sigma
            RES(G_LAT_T)=RES(G_LAT_T)*iwm
            RES(G_LAT_Z)=-RES(G_LAT_Z)/sigma
            RES(G_ZZ)=RES(G_ZZ)/sigma


            RES(G_LAT_P)=RES(G_LAT_P)-G_LAT_P_ASSYMPTOTIC(r, s, sigma)

        ENDASSOCIATE
    CONTAINS

        !        INCLUDE 'Double/DOUBLE_SMALL_SN_G_LAT_P_INC.F90'
        !        INCLUDE 'Double/DOUBLE_SMALL_SN_G_LAT_T_INC.F90'
        !        INCLUDE 'Double/DOUBLE_SMALL_SN_G_LAT_Z_INC.F90'
        !        INCLUDE 'Double/DOUBLE_SMALL_SN_G_ZZ_INC.F90'

        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_KR_G_LAT_P_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_KR_G_LAT_T_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_KR_G_LAT_Z_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_KR_G_ZZ_INC.F90'

        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_SN_G_LAT_P_HERMIT_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_SN_G_LAT_T_HERMIT_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_SN_G_LAT_Z_HERMIT_INC.F90'
        INCLUDE 'include/Radial/Double/DOUBLE_SMALL_SN_G_ZZ_HERMIT_INC.F90'
    ENDFUNCTION

    FUNCTION INTEGRATE_MATCH_SINGULAR_PART_ALL(Layer, N) RESULT(RES)
        TYPE (ANOMALY_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN)::N
        COMPLEX(DP)::RES(1:N, G_LAT_P:G_ZZ)
        REAL(DP)::zn, sn, sz
        COMPLEX(DP)::TMP1, TMP2
        INTEGER::K, I
        INTEGER::NN(1:N)
        NN=[(I, I=1, N, 1)]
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

            RES(1:K, G_LAT_P)=-INTEGRATION_FOR_SMALL_SN_G_LAT_P_HERMIT(Layer, NN(1:K))/sigma    
            RES(1:K, G_LAT_T)=INTEGRATION_FOR_SMALL_SN_G_LAT_T_HERMIT(Layer, NN(1:K))*iwm    
            RES(1:K, G_LAT_Z)=-INTEGRATION_FOR_SMALL_SN_G_LAT_Z_HERMIT(Layer, NN(1:K))/sigma    
            RES(1:K, G_ZZ)=INTEGRATION_FOR_SMALL_SN_G_ZZ_HERMIT(Layer, NN(1:K))/sigma    

            RES(K+1:, G_LAT_P)=-INTEGRATION_FOR_SMALL_KR_G_LAT_P(Layer, NN(K+1:))/sigma    
            RES(K+1:, G_LAT_T)=INTEGRATION_FOR_SMALL_KR_G_LAT_T(Layer, NN(K+1:))*iwm    
            RES(K+1:, G_LAT_Z)=-INTEGRATION_FOR_SMALL_KR_G_LAT_Z(Layer, NN(K+1:))/sigma    
            RES(K+1:, G_ZZ)=INTEGRATION_FOR_SMALL_KR_G_ZZ(Layer, NN(K+1:))/sigma

#ifndef NON_REMOVE_A
            RES(:, G_LAT_P)=RES(:, G_LAT_P)-G_LAT_P_ASSYMPTOTIC(r, s, sigma)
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

    FUNCTION INTEGRATE_MATCH_SMOOTH_PART2(bkg, Layer, N) RESULT(RES)
        USE LAYERED_MEDIA_MODULE
        TYPE (ANOMALY_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        INTEGER, INTENT(IN)::N
        COMPLEX(DP)::RES(1:N, 4)
        COMPLEX(DP):: a_bkg(2), b_bkg(2), A0(4, 5, 1:N)
        COMPLEX(DP)::b2(2,1:N)
        REAL(DP)::tmp
        INTEGER::I
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                &s=>Layer%Spherical_Layer%s)
            A0=GET_Q_COEFFS_ALL(z, s, N)
            CALL LOGGER ("TEST NEW B")
!            b2=CALCULATE_B_AT_LAYER(bkg%Layers,bkg%Nl-1,N)
!            CALL LOGGER ("END TEST")
            tmp=R_ZERO
            DO I=1, N
!                a_bkg=CALCULATE_A_FOR_BKG(bkg%Layers, bkg%Nl-1, I)
!                b_bkg=CALCULATE_B_FOR_BKG(bkg%Layers, bkg%Nl-1, I)
                 a_bkg=Layer%a_bkg(:,I)
                 b_bkg=Layer%b_bkg(:,I)
 !               tmp=tmp+SUM(ABS(b2(:,I)/b_bkg-R_ONE))
        !         IF (I <10 )        PRINT*, I, a_bkg
                RES(I,:)=INTEGRATE_MATCH_SMOOTH_PART(Layer, I, a_bkg, b_bkg, A0(:,:, I))
            ENDDO
            CALL LOGGER ("END TEST 2")
!                PRINT*,"ttt", tmp 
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
            K_bkg(1)=iwm/K_bkg(1)
            K_bkg(2)=C_ONE/K_bkg(2)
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
        RES=-C_IONE*s*(s**2-C_THREE*s+C_THREE)*r**3/C_THREE/sigma
    ENDFUNCTION

    FUNCTION G_ZZ_SINGULAR_ASSYMPTOTIC(r, s, sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES
        RES=-((C_IONE*(s-C_TWO)*(s**2-s+C_ONE)*r**3))/C_TWO/sigma/n
    ENDFUNCTION

    FUNCTION G_ZZ_SMOOTH_ASSYMPTOTIC(r, s, sigma, n) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        INTEGER, INTENT(IN)::n
        COMPLEX(DP)::RES
        COMPLEX(DP)::a1, b1
        a1=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
        b1=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        RES=(C_IONE*(b1*s**3-C_THREE*b1*s**2+C_THREE*b1*s-b1-a1)&
            &*r**3)/C_TWO/sigma(2)/n
    ENDFUNCTION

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
