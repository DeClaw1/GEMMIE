MODULE  SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE SPHERICAL_BESSEL_MODULE
    USE HORNER_SCHEME_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE RADIAL_DOUBLE_INT_INCLUDES
    USE LAYERED_MEDIA_MODULE
    IMPLICIT NONE
    PRIVATE

!-------------------- MUST be consisted with generated code ---------------------------------!    
    INTEGER,  PARAMETER :: SRC_TYPE_0_1=1
    INTEGER,  PARAMETER :: SRC_TYPE_0_0=2
    INTEGER,  PARAMETER :: SRC_TYPE_1_1=3
    INTEGER,  PARAMETER :: SRC_TYPE_2_0_M=4
!---------------------------------------------------------------------------------------------!
    INTEGER, PARAMETER :: T_mod=1
    INTEGER, PARAMETER :: P_mod=2
!--------------------------------------------------------------------------------------------!
    INTEGER, PARAMETER :: FUNC_1=1
    INTEGER, PARAMETER :: FUNC_2=2
    INTEGER, PARAMETER :: DER_1=3

    INTEGER, PARAMETER :: SRC_POWS(3)=[3, 2, 2]
    INTEGER, PARAMETER :: SRC_TYPES(3)=[SRC_TYPE_0_1, SRC_TYPE_0_0, SRC_TYPE_1_1]
!--------------------------------------------------------------------------------------------!


    INTEGER, PUBLIC, PARAMETER :: IE_LP_SRC=SRC_TYPE_1_1
    INTEGER, PUBLIC, PARAMETER :: IE_LT_SRC=SRC_TYPE_0_1
    INTEGER, PUBLIC, PARAMETER :: IE_LR_SRC=SRC_TYPE_0_0
    INTEGER, PUBLIC, PARAMETER :: IE_RR_SRC=SRC_TYPE_0_0

    INTEGER, PUBLIC, PARAMETER :: IE_LP_RECV=SRC_TYPE_1_1
    INTEGER, PUBLIC, PARAMETER :: IE_LT_RECV=SRC_TYPE_0_1
    INTEGER, PUBLIC, PARAMETER :: IE_LR_RECV=SRC_TYPE_1_1
    INTEGER, PUBLIC, PARAMETER :: IE_RR_RECV=SRC_TYPE_0_0
    INTEGER, PUBLIC, PARAMETER :: IE_RR_RECV_MATCH=SRC_TYPE_2_0_M


    INTEGER, PARAMETER :: RC_E_LP_SRC(2)=[DER_1,  P_mod]
    INTEGER, PARAMETER :: RC_E_LT_SRC(2)=[FUNC_1, T_mod]
    INTEGER, PARAMETER :: RC_E_LR_SRC(2)=[FUNC_2, P_mod]
    INTEGER, PARAMETER :: RC_E_RL_SRC(2)=[DER_1,  P_mod]
    INTEGER, PARAMETER :: RC_E_RR_SRC(2)=[FUNC_2, P_mod]

    INTEGER, PARAMETER :: RC_H_LP_SRC(2)=[DER_1,  P_mod]
    INTEGER, PARAMETER :: RC_H_LT_SRC(2)=[FUNC_1, T_mod]
    INTEGER, PARAMETER :: RC_H_LR_SRC(2)=[FUNC_2, P_mod]
    INTEGER, PARAMETER :: RC_H_RL_SRC(2)=[FUNC_1, T_mod]


    TYPE :: ASSYMP_CORRECTORS_TYPE
        COMPLEX(DP) :: G_A(IE_LP:IE_RR)=C_ZERO ! ?
        COMPLEX(DP) :: C_ASSYMP_1(0:2)=C_ZERO
        COMPLEX(DP) :: C_ASSYMP_2(0:3)=C_ZERO
        COMPLEX(DP) :: C_ASSYMP_3(0:3)=C_ZERO
        REAL(DP) :: s =-R_ONE
    ENDTYPE


    PUBLIC :: ASSYMP_CORRECTORS_TYPE
    PUBLIC :: GET_INTEGRATION_COEFFS_MAIN, GET_INTEGRATION_COEFFS_IE_RR_MATCH 
    PUBLIC :: GET_PROXY_FIELD_AT_SRC_TOP_N, INTEGRATE_RADIAL_D2O
CONTAINS




    FUNCTION GET_INTEGRATION_COEFFS_MAIN(z,s, N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN):: N(2)
        COMPLEX(DP)::RES(4, 3, N(1):N(2))
        INTEGER::K,I
        K=MAX(MIN_N_THRESHOLD,INT(ABS(z/SMALL_KRN_THRESHOLD)))
        RES=C_ZERO
        DO I=N(1), MIN(K, N(2))
            RES(:,:,I)=GET_Q_COEFFS_SMALL_SN_MAIN(z,s,I)
        ENDDO
        DO I=MAX(K+1, N(1)), N(2)
            RES(:,:,I)=GET_Q_COEFFS_LARGE_N_MAIN(z,s,I)
        ENDDO
    ENDFUNCTION


    FUNCTION GET_Q_COEFFS_LARGE_N_MAIN(z,s,n) RESULT(RES)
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

    FUNCTION GET_Q_COEFFS_SMALL_SN_MAIN(z,s,n) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::RES(4,3)
        INCLUDE 'include/Radial/Single/G_SINGLE_HERMIT_1.F90'
        INCLUDE 'include/Radial/Single/G_SINGLE_HERMIT_2.F90'
        INCLUDE 'include/Radial/Single/G_SINGLE_HERMIT_3.F90'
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

    FUNCTION GET_INTEGRATION_COEFFS_IE_RR_MATCH(z,s, N) RESULT(RES)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN):: N(2)
        COMPLEX(DP)::RES(4, N(1):N(2))
        INTEGER::K,I
        K=MAX(MIN_N_THRESHOLD,INT(ABS(z/SMALL_KRN_THRESHOLD)))
        RES=C_ZERO
        DO I=N(1), MIN(K, N(2))
            RES(:,I)=GET_Q_COEFFS_SMALL_SN_IE_RR_MATCH(z,s,I)
        ENDDO
        DO I=MAX(K+1, N(1)), N(2)
            RES(:,I)=GET_Q_COEFFS_LARGE_N_IE_RR_MATCH(z,s,I)
        ENDDO
    ENDFUNCTION


    FUNCTION GET_Q_COEFFS_LARGE_N_IE_RR_MATCH(z,s,n) RESULT(RES)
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

    FUNCTION GET_Q_COEFFS_SMALL_SN_IE_RR_MATCH(z,s,n) RESULT(C)
        COMPLEX(DP),INTENT(IN)::z
        REAL(DP),INTENT(IN)::s
        INTEGER,INTENT(IN)::n
        COMPLEX(DP)::C(4)
        COMPLEX(DP)::RES(4, 4:4)
        INCLUDE 'include/Radial/Single/G_SINGLE_HERMIT_4.F90'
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


    FUNCTION INTEGRATE_RADIAL_D2O(bkg, rad_op, I_s, L_obs,  N, A_CORR) RESULT(RES)
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_s, L_obs, N(2)
        TYPE(ASSYMP_CORRECTORS_TYPE), INTENT(OUT) :: A_CORR
        COMPLEX(DP) :: RES(1:rad_op%N, RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: A(4, 3, N(1) : N(2))
        INTEGER :: I
        A_CORR%G_A=C_ZERO
        A_CORR%C_ASSYMP_1=C_ZERO
        A_CORR%C_ASSYMP_2=C_ZERO
        A_CORR%C_ASSYMP_3=C_ZERO

        ASSOCIATE(&
                z=>rad_op%Layers(I_s)%Spherical_Layer%z2,&
                s=>rad_op%Layers(I_s)%Spherical_Layer%s&
                )
            A =  GET_INTEGRATION_COEFFS_MAIN(z, s, N)
            IF (rad_op%Layers(I_s)%I_bkg <= L_obs) THEN

                DO I=N(1), N(2)
                    RES(I,:)=INTEGRATE_RADIAL_D2O_RECV_ABOVE_SRC_N(bkg, rad_op, I_s, L_obs, I, A(:,:,I))
                ENDDO
            ELSE
                DO I=N(1), N(2)
                    !                RES(I,:)=INTEGRATE_RADIAL_D2O_RECV_BELOW_SRC_N(bkg, rad_op, I_s, L_obs, I, A(:,:,I))
                ENDDO
            ENDIF
        ENDASSOCIATE
    ENDFUNCTION



    FUNCTION INTEGRATE_RADIAL_D2O_RECV_ABOVE_SRC_N(bkg, rad_op, I_s, L_obs, n, A ) RESULT(RES)
        ! I_s in terms of rad_op, L_obs in        terms of bkg
        TYPE(BACKGROUND_TYPE), INTENT(IN) :: bkg
        TYPE(RADIAL_OPERATOR_TYPE), INTENT(IN) :: rad_op
        INTEGER, INTENT(IN) :: I_s, L_obs, n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        COMPLEX(DP) :: RES(RC_E_LP: RC_H_RL)
        COMPLEX(DP) :: src_part(FUNC_1:DER_1,2)
        COMPLEX(DP) :: E_recv_part(RC_E_LP:RC_E_RR)
        COMPLEX(DP) :: H_recv_part(RC_H_LP:RC_H_RL)
        COMPLEX(DP) :: cont(2)
        COMPLEX(DP) :: Y_recv(2)
        INTEGER ::I , J_s, I_obs

        J_s=rad_op%Layers(I_s)%I_bkg
        I_obs=L_obs-J_s+2 !??
        ASSOCIATE(&
                Src_Layer=>rad_op%Layers(I_s),&
                Recv_Layer=>rad_op%Layers(I_obs)&
                )
            src_part=GET_PROXY_FIELD_AT_SRC_TOP_N(Src_Layer, n, A)
            Y_recv=GET_ADMITANCE_AT_LAYER_BOTTOM(Recv_Layer,n)
            E_recv_part=GET_ELECTRICAL_FIELD_FOR_RECV_AT_LAYER_BOTTOM_MULTS_N(Recv_Layer,Y_recv, n)
            H_recv_part=GET_MAGNETIC_FIELD_FOR_RECV_AT_LAYER_BOTTOM_MULTS_N(Recv_Layer,Y_recv, n)
            DO I=I_s+1, I_obs-1
                cont=CONTINUE_FIELD_UP(rad_op%Layers(I),n)
                src_part(:, T_mod)=src_part(:, T_mod)*cont(T_mod)
                src_part(:, P_mod)=src_part(:, P_mod)*cont(P_mod)
            ENDDO

            RES(RC_E_LP)=E_recv_part(RC_E_LP)*src_part(RC_E_LP_SRC(1), RC_E_LP_SRC(2))
            RES(RC_E_LT)=E_recv_part(RC_E_LT)*src_part(RC_E_LT_SRC(1), RC_E_LT_SRC(2))
            RES(RC_E_LR)=E_recv_part(RC_E_LR)*src_part(RC_E_LR_SRC(1), RC_E_LR_SRC(2))
            RES(RC_E_RL)=E_recv_part(RC_E_RL)*src_part(RC_E_RL_SRC(1), RC_E_RL_SRC(2))
            RES(RC_E_RR)=E_recv_part(RC_E_RR)*src_part(RC_E_RR_SRC(1), RC_E_RR_SRC(2))

            RES(RC_H_LP)=H_recv_part(RC_H_LP)*src_part(RC_H_LP_SRC(1), RC_H_LP_SRC(2))
            RES(RC_H_LT)=H_recv_part(RC_H_LT)*src_part(RC_H_LT_SRC(1), RC_H_LT_SRC(2))
            RES(RC_H_LR)=H_recv_part(RC_H_LR)*src_part(RC_H_LR_SRC(1), RC_H_LR_SRC(2))
            RES(RC_H_RL)=H_recv_part(RC_H_RL)*src_part(RC_H_RL_SRC(1), RC_H_RL_SRC(2))
        ENDASSOCIATE                         
    ENDFUNCTION

    FUNCTION GET_ELECTRICAL_FIELD_FOR_RECV_AT_LAYER_BOTTOM_MULTS_N(Layer,Y, n) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        COMPLEX(DP), INTENT(IN) :: Y(2)
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP) :: RES(RC_E_LP:RC_E_RR) 
        COMPLEX(DP) :: NRM
        ASSOCIATE(&
                r=>Layer%Spherical_Layer%r1,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma&
                )
            NRM=(C_TWO*n+C_ONE)/PI4
            RES(RC_E_LP)=Y(P_mod)/r/sigma/n/(n+C_ONE)*NRM
            RES(RC_E_LT)=iwm/n/(n+C_ONE)*NRM
            RES(RC_E_LR)=Y(P_mod)/r/sigma*NRM
            RES(RC_E_RL)=C_ONE/r/sigma*NRM
            RES(RC_E_RR)=n*(n+C_ONE)/r/r/sigma*NRM  ! ???
        ENDASSOCIATE
    ENDFUNCTION



    FUNCTION GET_MAGNETIC_FIELD_FOR_RECV_AT_LAYER_BOTTOM_MULTS_N(Layer, Y,  n) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        COMPLEX(DP), INTENT(IN) :: Y(2)
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP) :: RES(RC_H_LP:RC_H_RL) 
        COMPLEX(DP) :: NRM
        ASSOCIATE(&
                r=>Layer%Spherical_Layer%r1,&
                iwm=>Layer%Spherical_Layer%iwm&
                )
            NRM=(C_TWO*n+C_ONE)*NRM
            RES(RC_H_LP)=C_ONE/r/n/(n+C_ONE)*NRM
            RES(RC_H_LT)=Y(T_mod)*iwm/r/n/(n+C_ONE)*NRM
            RES(RC_H_LR)=C_ONE/r*NRM
            RES(RC_H_RL)=C_ONE/r/r*NRM
        ENDASSOCIATE
    ENDFUNCTION



    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_N(Layer, n, A) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP), INTENT(IN) :: A(4, 3)
        COMPLEX(DP)::RES(FUNC_1:DER_1, 2) ! for two modes

        COMPLEX(DP)::HJ1, HJ2, Dj1, Dj2, Dh1, Dh2
        COMPLEX(DP)::W, K_bkg(2), W0


        INTEGER :: I, J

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

            W=kappa_j*kappa_h
            W0=W
            CALL ZEROISE_WRT_ONE(MAXVAL(abs(a_bkg*b_bkg)),W0)
            K_bkg=C_ONE-a_bkg*b_bkg*W0
            K_bkg(1)=C_IONE/K_bkg(1)    !normalized by iwm for correct work at w=0 
            K_bkg(2)=-C_IONE/K_bkg(2)   !normalized by \sigma(r') due to obvious practical reasons ) 

            Dj1=LOG_DERIVATIVE_J_M(Rj1, z1, n)
            Dj2=LOG_DERIVATIVE_J_M(Rj2, z2, n)


            Dh1=LOG_DERIVATIVE_H_M(Rh1, z1, n)
            Dh2=LOG_DERIVATIVE_H_M(Rh2, z2, n)

            HJ1=MULT_HJ_M(Rj1, Rh1, z1)
            HJ2=MULT_HJ_M(Rj2, Rh2, z2)
            DO I=T_mod, P_mod
                DO J=FUNC_1, DER_1
                    RES(J, I) = GET_FIELDS_AT_SRC_TOP(A, HJ2, Dj1, Dj2,&
                        &Dh1, Dh2, kappa_j,  W,  a_bkg(I), b_bkg(I),&
                        &s, SRC_POWS(J), SRC_TYPES(J))*r**SRC_POWS(J)
                ENDDO
            ENDDO 
            RES(:, T_mod)=RES(:, T_mod)*K_bkg(T_mod)
            RES(:, P_mod)=RES(:, P_mod)*K_bkg(P_mod)
        ENDASSOCIATE

    ENDFUNCTION


    PURE FUNCTION GET_FIELDS_AT_SRC_TOP(A,  HJ2, Dj1, Dj2,&
            &Dh1, Dh2, kappa_j,  W,  a_bkg, b_bkg, s, L_s,  I_s) RESULT(RES) !\eqref{F_X2}
        COMPLEX(DP), INTENT(IN)::A(4, 3)
        COMPLEX(DP), INTENT(IN):: HJ2, Dj1, Dj2, Dh1, Dh2, kappa_j,  W
        COMPLEX(DP), INTENT(IN) ::  a_bkg, b_bkg
        REAL(DP), INTENT(IN)::s
        INTEGER, INTENT(IN)::L_s,  I_s
        COMPLEX(DP)::RES
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        s1=R_ONE-s
        !\eqref{F_X2}
        RES = C_ZERO
        RES = RES-C_ONE*A(FUNC_X1,I_s)*HJ2*(a_bkg+C_ONE)*(b_bkg+C_ONE)*kappa_j*s1**(L_s+2)
        RES = A(FUNC_X2,I_s)*HJ2*(a_bkg+C_ONE)*(W*b_bkg+C_ONE)+RES
        RES = RES-C_ONE*A(DER_X1,I_s)*HJ2*(a_bkg+C_ONE)&
            &*(Dh1*b_bkg+Dj1)*kappa_j*s1**(L_s+2)
        RES = A(DER_X2,I_s)*HJ2*(a_bkg+C_ONE)*(Dh2*W*b_bkg+Dj2)+RES
    END FUNCTION

    PURE FUNCTION GET_FIELDS_AT_SRC_BOTTOM(A, HJ1,  Dj1, Dj2,& 
            &Dh1, Dh2, kappa_h,  W,  a_bkg, b_bkg, s, L_s,  I_s) RESULT(RES) !\eqref{F_X1}
        COMPLEX(DP), INTENT(IN)::A(4, 5)
        COMPLEX(DP), INTENT(IN)::HJ1,  Dj1, Dj2, Dh1, Dh2, kappa_h,  W
        COMPLEX(DP), INTENT(IN) ::  a_bkg, b_bkg
        REAL(DP), INTENT(IN)::s
        INTEGER, INTENT(IN)::L_s, I_s
        COMPLEX(DP)::RES
        REAL(DP)::s1
        INTEGER, PARAMETER :: FUNC_X1=1
        INTEGER, PARAMETER :: FUNC_X2=2
        INTEGER, PARAMETER :: DER_X1=3
        INTEGER, PARAMETER :: DER_X2=4
        s1=R_ONE-s
        !\eqref{F_X1}
        RES = C_ZERO
        RES = RES-C_ONE*A(FUNC_X1,I_s)*HJ1*(W*a_bkg+C_ONE)*(b_bkg+C_ONE)*s1**(L_s+2)
        RES = A(FUNC_X2,I_s)*HJ1*(a_bkg+C_ONE)*(b_bkg+C_ONE)*kappa_h+RES
        RES = RES-C_ONE*A(DER_X1,I_s)*HJ1*(Dj1*W*a_bkg+Dh1)&
            &*(b_bkg+C_ONE)*s1**(L_s+2)
        RES = A(DER_X2,I_s)*HJ1*(Dj2*a_bkg+Dh2)*(b_bkg+C_ONE)*kappa_h+RES
    END FUNCTION

END MODULE  SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
