MODULE SERIES_ASYMPTOTICS
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE HORNER_SCHEME_MODULE
    USE RADIAL_DATA_TYPES_MODULE

    USE MPI_UTILITIES_MODULE
    USE LOGGER_MODULE

    IMPLICIT NONE

    PRIVATE
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_0=0
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_1_0=1
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_1=2
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_2=3
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_3=4

    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_1_2=5
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_1_2_3=6
    INTEGER, PARAMETER, PUBLIC :: ASYMP_TYPE_2_3=7

    INTEGER, PARAMETER, PUBLIC :: ASYMP_POW_1=1
    INTEGER, PARAMETER, PUBLIC :: ASYMP_POW_0=2
    INTEGER, PARAMETER, PUBLIC :: ASYMP_POW_p1=3

    INTEGER, PARAMETER, PUBLIC :: A_IND_BY_TYPE(ASYMP_TYPE_0:ASYMP_TYPE_3)&
        =[-1, -1, ASYMP_POW_1, ASYMP_POW_0, ASYMP_POW_p1]


    INTEGER, PARAMETER, PUBLIC :: IE_LP_ASYMP=ASYMP_TYPE_1_0
    INTEGER, PARAMETER, PUBLIC :: IE_LT_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: IE_LR_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: IE_RR_ASYMP=ASYMP_TYPE_1_2


    INTEGER, PARAMETER, PUBLIC :: RC_E_LP_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: RC_E_LT_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: RC_E_LR_ASYMP=ASYMP_TYPE_1_2_3
    INTEGER, PARAMETER, PUBLIC :: RC_E_RL_ASYMP=ASYMP_TYPE_1_2
    INTEGER, PARAMETER, PUBLIC :: RC_E_RR_ASYMP=ASYMP_TYPE_1_2_3

    INTEGER, PARAMETER, PUBLIC :: RC_H_LP_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: RC_H_LT_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: RC_H_LR_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: RC_H_RL_ASYMP=ASYMP_TYPE_1

    LOGICAL, PARAMETER :: FIX_ONLY_FIRST=.FALSE.
    LOGICAL, PARAMETER :: FIX_ALL=.TRUE.



    TYPE :: ASYMP_CORRECTORS_TYPE
        INTEGER :: ASYMP_TYPE=ASYMP_TYPE_0
        COMPLEX(DP) :: A=C_ZERO 
        COMPLEX(DP) :: CORR(0:3,1:3)=C_ZERO
        COMPLEX(DP) :: CORR_SMALL(0:3,1:3)=C_ZERO
        COMPLEX(DP) :: A0=C_ZERO
        REAL(DP) :: s =-R_ONE
        INTEGER  :: K_max=-1
        REAL(DP) :: s_c=-R_ONE 
    ENDTYPE

    PUBLIC :: ASYMP_CORRECTORS_TYPE, REMOVE_ASYMPTOTICS_FROM_SERIES
    PUBLIC :: ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH
    PUBLIC :: ELECTRICAL_FIELD_FOR_RECV_AT_NEXT_LAYER_ASYMP
    PUBLIC :: ASYMPTOTTICS_FX2
CONTAINS

    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR,  N_loc , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(INOUT) :: A_CORR
        INTEGER, INTENT(IN) :: N_loc(2)
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(N_loc(1): N_loc(2))
        IF (A_CORR%K_max>= N_loc(1) ) THEN
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR, N_loc, FIX_ONLY_FIRST , SC_SERIES)
        ENDIF
        CALL REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR,  N_loc , FIX_ALL  ,SC_SERIES)
        A_CORR%CORR=A_CORR%CORR+A_CORR%CORR_SMALL
    ENDSUBROUTINE

    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES_ALL(A_CORR,  N_loc, FIX_TYPE , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        INTEGER, INTENT(IN) :: N_loc(2)
        LOGICAL, INTENT(IN) :: FIX_TYPE
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(N_loc(1):N_loc(2) )
        INTEGER :: A_type

        A_type=A_CORR%ASYMP_TYPE
        SELECT CASE (A_type) 
        CASE(ASYMP_TYPE_0)
            RETURN
        CASE(ASYMP_TYPE_1_0, ASYMP_TYPE_1, ASYMP_TYPE_2, ASYMP_TYPE_3)
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, A_type,    N_loc, FIX_TYPE , SC_SERIES)
        CASE (ASYMP_TYPE_1_2)
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, ASYMP_TYPE_1, N_loc, FIX_TYPE , SC_SERIES)
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, ASYMP_TYPE_2, N_loc, FIX_TYPE , SC_SERIES)
        CASE (ASYMP_TYPE_1_2_3)                                                      
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, ASYMP_TYPE_1, N_loc, FIX_TYPE , SC_SERIES)
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, ASYMP_TYPE_2, N_loc, FIX_TYPE , SC_SERIES)
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, ASYMP_TYPE_3, N_loc, FIX_TYPE , SC_SERIES)
        CASE (ASYMP_TYPE_2_3)                                                     
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, ASYMP_TYPE_2, N_loc, FIX_TYPE , SC_SERIES)
            CALL REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, ASYMP_TYPE_3, N_loc, FIX_TYPE , SC_SERIES)
        CASE DEFAULT
            CALL LOGGER_ERROR("WRONG TYPE FOR ASYMPTOTICS")
            CALL FINALIZE_GEMMIE()
            STOP 6 
        ENDSELECT
    ENDSUBROUTINE


    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES_SINGLE_TYPE(A_CORR, A_type ,  N_loc, FIX_TYPE , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        INTEGER, INTENT(IN) ::A_type, N_loc(2)
        LOGICAL, INTENT(IN) :: FIX_TYPE
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(N_loc(1): N_loc(2))
        REAL(DP) :: s1, sn
        INTEGER :: I, K, J
        COMPLEX(DP) :: C(0:3,1:3)
        IF (FIX_TYPE .EQV. FIX_ONLY_FIRST) THEN 
            K=MIN(N_loc(2), A_CORR%K_max)
            C=A_CORR%CORR_SMALL
        ELSE
            K=N_loc(2)
            C=A_CORR%CORR
        ENDIF
        J=A_IND_BY_TYPE(A_type)
        ASSOCIATE( s=>A_CORR%s)
            SELECT CASE (A_type) 
            CASE(ASYMP_TYPE_0)
                RETURN
            CASE(ASYMP_TYPE_1_0)
                IF (FIX_TYPE .EQV. FIX_ONLY_FIRST) THEN 
                    DO I=N_loc(1),K
                        SC_SERIES(I)=SC_SERIES(I)-A_CORR%A*(C_TWO*I+C_ONE)/I/(I+C_ONE)
                    ENDDO
                ENDIF
            CASE(ASYMP_TYPE_1)
                s1=R_ONE-s
                sn=s1**N_loc(1)
                DO I=N_loc(1),K
                    SC_SERIES(I)=SC_SERIES(I)-(C_TWO*I+C_ONE)/I/(I+C_ONE)*&
                        (MULT_OR_ZERO(sn,MULT_OR_ZERO(sn,MULT_OR_ZERO(sn, C(3,J))+C(2,J))+C&
                        &(1,J))+C(0,J))
                    sn=MULT_OR_ZERO(sn, s1)
                ENDDO
            CASE(ASYMP_TYPE_2)
                s1=R_ONE-s
                sn=s1**N_loc(1)
                DO I=N_loc(1),K
                    SC_SERIES(I)=SC_SERIES(I)-(MULT_OR_ZERO(sn,(MULT_OR_ZERO(sn,&
                        (MULT_OR_ZERO(sn, C(3, J))+C(2, J)))&
                        +C(1, J)))+C(0, J))
                    sn=MULT_OR_ZERO(sn,s1)
                ENDDO
            CASE(ASYMP_TYPE_3)
                s1=R_ONE-s
                sn=s1**N_loc(1)
                DO I=N_loc(1), K
                    SC_SERIES(I)=SC_SERIES(I)-(C_TWO*I+C_ONE)*&
                        (MULT_OR_ZERO(sn,(MULT_OR_ZERO(sn,&
                        (MULT_OR_ZERO(sn, C(3, J))+C(2, J)))&
                        +C(1, J)))+C(0, J))

                    sn=MULT_OR_ZERO(sn, s1)
                ENDDO
            CASE DEFAULT
                PRINT*, A_type
                CALL LOGGER_ERROR("WRONG TYPE FOR ASYMPTOTICS")
                CALL FINALIZE_GEMMIE()
                STOP 6 
            ENDSELECT
        ENDASSOCIATE
    ENDSUBROUTINE


    FUNCTION ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH(bkg, Layer) RESULT(A_CORR)
        USE RADIAL_DOUBLE_INT_INCLUDES
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(IE_LP:IE_RR)
        COMPLEX(DP) :: TMP_LR, TMP_RR(0:1), sigma3(3)

        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&!,&
!                sigma3=>bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma&
                )

        sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma
            A_CORR(:)%K_max=MAX(MIN_N_THRESHOLD, INT(ABS(z/SMALL_KRN_THRESHOLD)))

            A_CORR(:)%s=s
            A_CORR(IE_LT)%ASYMP_TYPE=IE_LT_ASYMP

            A_CORR(IE_LP)%ASYMP_TYPE=IE_LP_ASYMP
            A_CORR(IE_LP)%A=G_IE_LP_ASYMPTOTIC(r, s, sigma)



            A_CORR(IE_LR)%ASYMP_TYPE=IE_LR_ASYMP

            TMP_LR=G_IE_LP_ASYMPTOTIC(r, s, sigma)/R_TWO

            A_CORR(IE_LR)%CORR_SMALL(0, ASYMP_POW_1)=TMP_LR
            A_CORR(IE_LR)%CORR_SMALL(1:, ASYMP_POW_1)=C_ZERO

            A_CORR(IE_LR)%CORR(0:2, ASYMP_POW_1) = G_IE_LR_SMOOTH_ASYMPTOTIC_COEFFS_BY_SN(r,s,sigma3)
            A_CORR(IE_LR)%CORR(3, ASYMP_POW_1)=C_ZERO

            A_CORR(IE_LR)%A=A_CORR(IE_LR)%CORR(0, ASYMP_POW_1)

            A_CORR(IE_RR)%ASYMP_TYPE=IE_RR_ASYMP
            TMP_RR=G_IE_RR_SINGULAR_ASYMPTOTIC_MULT(r, s, sigma)
            A_CORR(IE_RR)%CORR_SMALL(0:1, ASYMP_POW_0)=TMP_RR
            TMP_RR=G_IE_RR_SINGULAR_ASYMPTOTIC_2(r,z, s, sigma)
            A_CORR(IE_RR)%CORR_SMALL(0:1, ASYMP_POW_1)=TMP_RR


            A_CORR(IE_RR)%CORR(:,ASYMP_POW_0)= G_IE_RR_SMOOTH_ASYMPTOTICS_POW_0(r, s,  sigma3)
            A_CORR(IE_RR)%CORR(:,ASYMP_POW_1)= G_IE_RR_SMOOTH_ASYMPTOTICS_POW_1(r, s, z,  sigma3)

            A_CORR(IE_RR)%A0=-(INTEGRATION_FOR_SMALL_SN_G_IE_RR_HERMIT(Layer, 0))/&
                &Layer%Spherical_Layer%c_sigma/PI4    
            A_CORR(IE_RR)%A=C_ZERO

        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION ASYMPTOTTICS_FX2(bkg, Layer) RESULT(A_CORR)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(RC_E_LP:RC_H_RL)
        COMPLEX(DP) :: a, b
        COMPLEX(DP) :: Kt, Kp, sigma3(3)
        INTEGER :: I
        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2&
                )

            sigma3=bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma
            CALL GET_POLOIDAL_AB(sigma3, a ,b)
            DO I=RC_E_LP, RC_H_RL
                A_CORR(I)%CORR=C_ZERO
                A_CORR(I)%CORR_SMALL=C_ZERO
                A_CORR(I)%A=C_ZERO
                A_CORR(I)%A0=C_ZERO
            ENDDO

            
            INCLUDE "include/Radial/Single/ASYMP_F_X2_INC.F90"
            Kt=iwm
            Kp=C_ONE/sigma

            A_CORR(RC_E_LP)%CORR=-A_CORR(RC_E_LP)%CORR*Kp/PI4
            A_CORR(RC_E_LT)%CORR=A_CORR(RC_E_LT)%CORR*Kt/PI4
            A_CORR(RC_E_LR)%CORR=-A_CORR(RC_E_LR)%CORR*Kp/PI4
            A_CORR(RC_E_RL)%CORR=-A_CORR(RC_E_RL)%CORR*Kp/PI4
            A_CORR(RC_E_RR)%CORR=-A_CORR(RC_E_RR)%CORR*Kp/PI4


            A_CORR(RC_H_LP)%CORR=-A_CORR(RC_H_LP)%CORR*Kp/PI4
            A_CORR(RC_H_LT)%CORR=A_CORR(RC_H_LT)%CORR*Kt/PI4
            A_CORR(RC_H_LR)%CORR=-A_CORR(RC_H_LR)%CORR*Kp/PI4
            A_CORR(RC_H_RL)%CORR=-A_CORR(RC_H_RL)%CORR/PI4

            A_CORR(RC_E_LP)%A=-A_CORR(RC_E_LP)%A*Kp/PI4
            A_CORR(RC_E_LR)%A=-A_CORR(RC_E_LR)%A*Kp/PI4
            A_CORR(RC_E_RL)%A=-A_CORR(RC_E_RL)%A*Kp/PI4
            A_CORR(RC_E_RR)%A=-A_CORR(RC_E_RR)%A*Kp/PI4


            A_CORR(RC_H_LR)%A=-A_CORR(RC_H_LR)%A*Kp/PI4
            A_CORR(RC_H_RL)%A=A_CORR(RC_H_RL)%A/PI4

        ENDASSOCIATE
!#endif
    ENDFUNCTION

    FUNCTION G_IE_LP_ASYMPTOTIC(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES
        RES=-s*(s**2-C_THREE*s+C_THREE)*r**3/C_THREE/sigma/PI4
    ENDFUNCTION

    FUNCTION G_IE_RR_SINGULAR_ASYMPTOTIC(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES
        RES=(((s-C_TWO)*(s**2-s+C_ONE)*r**3))/sigma/PI4
    ENDFUNCTION

    FUNCTION G_IE_RR_SINGULAR_ASYMPTOTIC_2(r,z, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::z, sigma
        COMPLEX(DP)::RES(2)


        RES(1)=(s*((6.0_DP-2.0_DP*s)*s-6.0_DP))/3.0_DP+&
            z**2*(s*(s*(s*((5.0_DP-s)*s-10.0_DP)+10.0_DP)-5.0_DP))/5.0_DP

        RES(2)=((s-C_TWO)*(s-C_ONE)**2*s)/4.0_DP*z**2

        RES=-RES*r**3/sigma/PI4
    ENDFUNCTION



    FUNCTION G_IE_RR_SINGULAR_ASYMPTOTIC_MULT(r, s,  sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES(0:1)
        RES(0)=G_IE_RR_SINGULAR_ASYMPTOTIC(r, s, sigma)
        RES(1)=(R_TWO*(s-R_ONE)**2)/((s-R_TWO)*(s**2-s+R_ONE))
        RES(1)=RES(0)*RES(1)
    ENDFUNCTION

    SUBROUTINE GET_POLOIDAL_AB(sigma, a, b)
        COMPLEX(DP), INTENT(IN) :: sigma(3)
        COMPLEX(DP), INTENT(OUT) :: a, b
        a=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        b=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
    ENDSUBROUTINE



    FUNCTION G_IE_RR_SMOOTH_ASYMPTOTIC_PARAMS(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:3)
        COMPLEX(DP)::a, b, s1 
        s1=(C_ONE-s)
        RES=C_ZERO
        CALL GET_POLOIDAL_AB(sigma, a ,b)
        IF (ABS(a) > TINY(s) .OR. ABS(b) >TINY(s)) THEN
            RES(0) = ((b*s1**3+a)*r**3)/sigma(2)/PI4
            RES(1) = (C_TWO*(a*b-b-a)*s1**2)/(b*s1**3+a)
            RES(2) = -(s1*(C_TWO*a*b*s1**3-a*s1**3+C_TWO*a*b-b))/(b*s1**3+a)
            RES(3) = (C_TWO*a*b*s1**3)/(b*s1**3+a)
        ENDIF
    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASYMPTOTIC_COEFFS_BY_SN(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:3)
        RES=G_IE_RR_SMOOTH_ASYMPTOTIC_PARAMS(r, s, sigma)

        RES(1:)=RES(0)*RES(1:)
    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASYMPTOTICS_POW_1(r, s, z, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::z, sigma(3)
        COMPLEX(DP)::RES(4)

        COMPLEX(DP) :: a, b
        REAL(DP) :: s1
        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES=C_ZERO
        IF (ABS(a) > TINY(s) .OR. ABS(b) >TINY(s)) THEN
            s1=R_ONE-s
            RES(1) = 2.5E-1_DP*(1.E+0_DP*b*((-1.E+0_DP*b)-7.E+0_DP)&
                &*r**3*s1**3+1.E+0_DP*a*(a+7.E+0_DP)*r**3)
            RES(2) = 2.5E-1_DP*(1.E+0_DP*s1**2*(1.E&
                &+0_DP*(1.E+0_DP*(a-1.E+0_DP)*b-1.E+0_DP*a)*r**3*s1**2+1.E+0_DP&
                &*(1.E+0_DP*(1.E+0_DP-1.E+0_DP*a)*b+a)*r**3)*z**2+1.E+0_DP*(1.E+0_DP&
                &*b*(1.E+0_DP*(2.E+0_DP-2.E+0_DP*a)*b+2.E+0_DP*a&
                &**2+1.3999999999999999E+1_DP)+1.E+0_DP*a*((-2.E+0_DP*a)-1.3999999999999999E+1_DP))&
                &*r**3*s1**2)
            RES(3) = 2.5E-1_DP*(1.E+0_DP*s1*(1.E+0_DP*s1**2&
                &*(1.E+0_DP*s1*(1.E+0_DP*(a-2.E+0_DP*a*b)*r**3*s1**2+1.E+0_DP&
                &*(2.E+0_DP*a*b-1.E+0_DP*a)*r**3)+1.E+0_DP*(1.E+0_DP-2.E+0_DP*a)*b*r&
                &**3)+1.E+0_DP*(2.E+0_DP*a-1.E+0_DP)*b*r**3)*z**2+1.E&
                &+0_DP*s1*(1.E+0_DP*(1.E+0_DP*b*(2.E+0_DP*a*b-2.E+0_DP*a**2)+1.E+0_DP&
                &*a*(a+7.E+0_DP))*r**3*s1**3+1.E+0_DP*b*(1.E+0_DP&
                &*(2.E+0_DP*a-1.E+0_DP)*b-2.E+0_DP*a**2-7.E+0_DP)*r**3))
            RES(4) = 2.5E-1_DP*(1.E+0_DP*s1**3*(3.E+0_DP*a*b*r*&
                &*3*s1**2-3.E+0_DP*a*b*r**3)*z**2+1.E+0_DP*b*(2.E+0_DP*a**2-2.E+0_DP*a*b)*r**3*s1**3)
        ENDIF
        RES=-RES/sigma(2)/PI4
    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASYMPTOTICS_POW_0(r, s,  sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(4)

        COMPLEX(DP) :: a, b
        REAL(DP) :: s1
        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES=C_ZERO
        IF (ABS(a) > TINY(s) .OR. ABS(b) >TINY(s)) THEN
            s1=R_ONE-s
            RES(1) = -r**3*(b*s1**3+a)
            RES(2) = -2.0_DP*(a*b-b-a)*r**3*s1**2
            RES(3) = r**3*s1*(2.0_DP*a*b*s1**3-a*s1**3+2.0_DP*a*b-b)
            RES(4) = -2.0_DP*a*b*r**3*s1**3
        ENDIF
        RES=-RES/sigma(2)/PI4
    ENDFUNCTION


    FUNCTION G_IE_LR_SMOOTH_ASYMPTOTIC_PARAMS(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:2)
        COMPLEX(DP)::a, b, s1 
        s1=(C_ONE-s)
        CALL GET_POLOIDAL_AB(sigma, a ,b)

        IF (ABS(a) > TINY(s) .OR. ABS(b) >TINY(s)) THEN
            RES(0) = ((b*s1**3-a)*r**3)/4.0_DP/sigma(2)/PI4
            RES(1) = -(R_TWO*(b-a)*s1**2)/(b*s1**3-a)
            RES(2) = -(s1*(a*s1**3-b))/(b*s1**3-a)
        ENDIF
    ENDFUNCTION


    FUNCTION G_IE_LR_SMOOTH_ASYMPTOTIC_COEFFS_BY_SN(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:2)
        RES=G_IE_LR_SMOOTH_ASYMPTOTIC_PARAMS(r, s, sigma)
        RES(0)=RES(0)*R_TWO
        RES(1:)=RES(0)*RES(1:)
    ENDFUNCTION

    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_T(r,s) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP)::RES(0:1) 


        RES(0) = -5.E-1_DP*r**2
        RES(1) = 5.E-1_DP*(1.E+0_DP*s*(1.E+0_DP*r*&
            &*2*s-2.E+0_DP*r**2)+r**2)

    ENDFUNCTION


    FUNCTION ELECTRICAL_FIELD_FOR_RECV_AT_NEXT_LAYER_ASYMP(Layer, sigma3) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        COMPLEX(DP), INTENT(IN) :: sigma3(3)
        TYPE(ASYMP_CORRECTORS_TYPE) :: RES (RC_E_LP:RC_E_RR) 
        COMPLEX(DP) :: TMP(0:2), TMP2(0:2)
        ASSOCIATE(&
                r=>Layer%Spherical_Layer%r2,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                s=>Layer%Spherical_Layer%s,&
                z=>Layer%Spherical_Layer%z2&
                )
            RES(:)%s=s
            !          RES(RC_E_LP)=-Y(P_mod)/r/sigma/n/(n+C_ONE)*NRM
            RES(RC_E_LP)%ASYMP_TYPE=RC_E_LP_ASYMP
            TMP=GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_1_1_P_1(r, s,  sigma3)
            RES(RC_E_LP)%CORR(0:2, ASYMP_POW_1)=TMP/sigma/r/r


            RES(RC_E_LT)%ASYMP_TYPE=RC_E_LT_ASYMP

            !            RES(RC_E_LT)=iwm/n/r/(n+C_ONE)*NRM
            RES(RC_E_LR)%ASYMP_TYPE=RC_E_LR_ASYMP

            RES(RC_E_LR)%CORR(0:2,ASYMP_POW_p1)=GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_0(r,s, sigma3)
            TMP=GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_1(r,s, z, sigma3)
            RES(RC_E_LR)%CORR(0:2,ASYMP_POW_0)=R_TWO*TMP
            RES(RC_E_LR)%CORR(0:2,ASYMP_POW_1)=GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_2(r,s,z, sigma3)+&
                TMP/R_TWO

            RES(RC_E_LR)%CORR=RES(RC_E_LR)%CORR/r/r/sigma

            !            RES(RC_E_LR)=Y(P_mod)/r/sigma*NRM
            RES(RC_E_RL)%ASYMP_TYPE=RC_E_RL_ASYMP
            TMP=GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_1_1_P_1(r, s,  sigma3)
            RES(RC_E_RL)%CORR(0:2, ASYMP_POW_0)=TMP*R_TWO
            RES(RC_E_LR)%CORR(0:2, ASYMP_POW_1)=GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_1_1_P_2(r,s,z, sigma3)+&
                TMP(0:2)/R_TWO
            RES(RC_E_RL)%CORR=RES(RC_E_RL)%CORR/r/r/sigma

            RES(RC_E_RR)%ASYMP_TYPE=RC_E_RR_ASYMP
            TMP=GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_1(r,s, z, sigma3)
            TMP2=GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_2(r,s, z, sigma3)

            RES(RC_E_RR)%CORR(0:2,ASYMP_POW_p1)=TMP
            RES(RC_E_LR)%CORR(0:2,ASYMP_POW_0)=C_TWO*(TMP+TMP2)
            RES(RC_E_LR)%CORR(0:2,ASYMP_POW_1)=GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_2(r,s,z, sigma3)+&
                TMP/C_TWO+TMP2*C_THREE/C_TWO
            RES(RC_E_RL)%CORR=RES(RC_E_RL)%CORR/r/r/sigma ! ???
            !            RES(RC_E_RR)=n*(n+C_ONE)/r/r/sigma*NRM  ! ???
        ENDASSOCIATE
    ENDFUNCTION
#ifdef ttt 
    FUNCTION GET_MAGNETIC_FIELD_FOR_RECV_AT_NEXT_LAYER_BOTTOM_MULTS_N(Layer, Y,  n) RESULT(RES)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        COMPLEX(DP), INTENT(IN) :: Y(2)
        INTEGER, INTENT(IN) :: n
        COMPLEX(DP) :: RES(RC_H_LP:RC_H_RL) 
        COMPLEX(DP) :: NRM
        ASSOCIATE(&
                r=>Layer%Spherical_Layer%r1,&
                iwm=>Layer%Spherical_Layer%iwm&
                )
            NRM=(C_TWO*n+C_ONE)/PI4
            RES(RC_H_LP)=-C_ONE/r/n/(n+C_ONE)*NRM
            RES(RC_H_LT)=Y(T_mod)*iwm/r/n/(n+C_ONE)*NRM
            RES(RC_H_LR)=C_ONE/r*NRM
            RES(RC_H_RL)=C_ONE/r/r*NRM
        ENDASSOCIATE
    ENDFUNCTION
#endif

    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_1_P(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) 

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES=C_ZERO
        RES(0) = 5.E-1_DP*((-1.E+0_DP*a)-1.E+0_DP)*r**3
        RES(1) = 5.E-1_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r*&
            &*3*s+1.E+0_DP*(1.E+0_DP*((-3.E+0_DP*a)-3.E+0_DP)*b+3.E+0_DP*a&
            &+3.E+0_DP)*r**3)+1.E+0_DP*(1.E+0_DP*(3.E+0_DP*a&
            &+3.E+0_DP)*b-3.E+0_DP*a-3.E+0_DP)*r**3)+1.E+0_DP*(1.E+0_DP*((-1.E+0_DP&
            &*a)-1.E+0_DP)*b+a+1.E+0_DP)*r**3)
        RES(2) = 5.E-1_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E&
            &+0_DP)*b*r**3*s+1.E+0_DP*(a+1.E+0_DP)*b*r**3)

    ENDFUNCTION

    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_T_1(r, s) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP)::RES(0:1) ! for two modes

        RES(0) = -5.E-1_DP*r**2
        RES(1) = 5.E-1_DP*(1.E+0_DP*s*(1.E+0_DP*r*&
            &*2*s-2.E+0_DP*r**2)+r**2)
    ENDFUNCTION


    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_0(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES=C_ZERO
        RES(0) = 5.E-1_DP*((-1.E+0_DP*a)-1.E+0_DP)*r**2
        RES(1) = 5.E-1_DP*(1.E+0_DP*s&
            &*(1.E+0_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+a+1.E+0_DP)*r**2*s&
            &+1.E+0_DP*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b-2.E+0_DP*a-2.E+0_DP)*r&
            &**2)+1.E+0_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+a+1.E+0_DP)*r**2)
        RES(2) = 5.E-1_DP*(1.E+0_DP*((-1.E+0_DP*a)-1.E&
            &+0_DP)*b*r**2*s+1.E+0_DP*(a+1.E+0_DP)*b*r**2)

    ENDFUNCTION
    !  3 
    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_1(r,s, z, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN) :: z 
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES(0) = 2.5E-1_DP*(1.E+0_DP*a*(a+6.E+0_DP)+5.E+0_DP)*r**2
        RES(1) = 1.25E-1_DP*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*s*(1.E+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)&
            &*r**2*s*z**2+1.E+0_DP*(1.E+0_DP*((-4.E+0_DP*a)-4.E&
            &+0_DP)*b+4.E+0_DP*a+4.E+0_DP)*r**2*z**2)+1.E+0_DP*(1.E&
            &+0_DP*(5.E+0_DP*a+5.E+0_DP)*b-5.E+0_DP*a-5.E+0_DP)*r**2*z**2+1.E&
            &+0_DP*(1.E+0_DP*b*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b+1.E&
            &+0_DP*a*(2.E+0_DP*a-2.E+0_DP)-4.E+0_DP)+1.E+0_DP&
            &*a*((-2.E+0_DP*a)-1.2E+1_DP)-1.E+1_DP)*r**2)+1.E+0_DP*(1.E+0_DP*((-2.E&
            &+0_DP*a)-2.E+0_DP)*b+2.E+0_DP*a+2.E+0_DP)*r**2*z**2+1.E+0_DP&
            &*(1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E+0_DP)*b+1.E+0_DP*a&
            &*(4.E+0_DP-4.E+0_DP*a)+8.E+0_DP)+1.E+0_DP*a*(4.E+0_DP*a+2.4E+1_DP)+2.E&
            &+1_DP)*r**2)+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*((-2.E&
            &+0_DP*a)-2.E+0_DP)*b+1.E+0_DP*a*(2.E+0_DP*a-2.E+0_DP)-4.E+0_DP)&
            &+1.E+0_DP*a*((-2.E+0_DP*a)-1.2E+1_DP)-1.E+1_DP)*r**2)
        RES(2) = 2.5E-1_DP*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*(a+1.E+0_DP)*b*r**2*s*z**2+1.E+0_DP*((-3.E+0_DP*a)-3.E&
            &+0_DP)*b*r**2*z**2)+1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b*r**2*z&
            &**2+1.E+0_DP*b*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)&
            &*b+1.E+0_DP*a*(a-1.E+0_DP)-2.E+0_DP)*r**2)+1.E+0_DP*b*(1.E+0_DP*(a&
            &+1.E+0_DP)*b+1.E+0_DP*a*(1.E+0_DP-1.E+0_DP*a)+2.E+0_DP)*r**2)
    ENDFUNCTION

    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_0_0_P_2(r, s, z, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN) :: z 
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES(0) = 3.125E-2_DP*(1.E+0_DP*z**2*(1.E&
            &+0_DP*(a+1.E+0_DP)*r**2*z**2+1.E+0_DP*(1.E+0_DP&
            &*a*((-4.E+0_DP*a)-2.E+1_DP)-1.6E+1_DP)*r**2)+1.E+0_DP*(1.E+0_DP*a&
            &*(1.E+0_DP&
            &*a*((-4.E+0_DP*a)-2.7999999999999997E+1_DP)-1.0800000000000001E+2_DP)-8.400000000000001E+1_DP)*r**2)
        RES(1) = 3.125E-2_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*z**2*(1.E+0_DP*(1.E+0_DP&
            &*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a+4.E+0_DP)*r**2*z**2+1.E+0_DP&
            &*(1.E+0_DP*b*(1.E+0_DP*((-8.E+0_DP*a)-8.E+0_DP)*b+1.E+0_DP&
            &*a*(8.E+0_DP*a+4.8E+1_DP)+4.E+1_DP)+1.E&
            &+0_DP*a*((-8.E+0_DP*a)-1.0400000000000001E+2_DP)-9.6E+1_DP)*r**2)+1.E+0_DP*s*z**2&
            &*(1.E+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r**2*z*&
            &*2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)*b&
            &+1.E+0_DP*a*((-2.E+0_DP*a)-1.2E+1_DP)-1.E+1_DP)+1.E+0_DP*a&
            &*(2.E+0_DP*a+2.6E+1_DP)+2.4E+1_DP)*r**2))+1.E+0_DP*z**2*(1.E+0_DP&
            &*(1.E+0_DP*(6.E+0_DP*a+6.E+0_DP)*b-6.E+0_DP*a-6.E+0_DP)*r**2*z&
            &**2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(6.E+0_DP*a+6.E&
            &+0_DP)*b+1.E+0_DP*a*((-1.3999999999999999E&
            &+1_DP*a)-8.400000000000001E+1_DP)-7.E+1_DP)+1.E+0_DP*a*(1.3999999999999999E&
            &+1_DP*a+1.5E+2_DP)+1.3599999999999998E+2_DP)*r**2)+1.E+0_DP*(1.E+0_DP*b&
            &*(1.E+0_DP*b*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a*&
            &*2-4.E+0_DP)+1.E+0_DP*a*((-4.E+0_DP*a**2)-8.E+0_DP)-1.2E+1_DP)+1.E&
            &+0_DP*a*(1.E+0_DP*a*(4.E&
            &+0_DP*a+2.7999999999999997E+1_DP)+1.0800000000000001E+2_DP)+8.400000000000001E+1_DP)*r**2)+1.E+0_DP*z&
            &**2*(1.E+0_DP*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a+4.E+0_DP)&
            &*r**2*z**2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(4.E&
            &+0_DP*a+4.E+0_DP)*b+1.E+0_DP*a*(1.2E+1_DP*a+7.2E+1_DP)&
            &+6.E+1_DP)+1.E+0_DP*a*((-1.2E+1_DP*a)-9.199999999999999E+1_DP)-8.E+1_DP)&
            &*r**2)+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*b*(1.E+0_DP*(8.E&
            &+0_DP*a+8.E+0_DP)*b-8.E+0_DP*a**2+8.E+0_DP)+1.E+0_DP*a*(8.E+0_DP&
            &*a**2+1.6E+1_DP)+2.4E+1_DP)+1.E+0_DP*a&
            &*(1.E+0_DP*a*((-8.E+0_DP*a)-5.599999999999999E+1_DP)-2.1600000000000003E+2_DP)-1.68E&
            &+2_DP)*r**2)+1.E+0_DP*z**2*(1.E+0_DP*(1.E+0_DP*(a&
            &+1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r**2*z**2+1.E+0_DP*(1.E+0_DP&
            &*b*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b+1.E+0_DP*a&
            &*((-4.E+0_DP*a)-2.4E+1_DP)-2.E+1_DP)+1.E+0_DP*a*(4.E+0_DP*a+2.E+1_DP)+1.6E+1_DP)&
            &*r**2)+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*b*(1.E+0_DP&
            &*((-4.E+0_DP*a)-4.E+0_DP)*b+4.E+0_DP*a**2-4.E+0_DP)+1.E+0_DP*a&
            &*((-4.E+0_DP*a**2)-8.E+0_DP)-1.2E+1_DP)+1.E+0_DP*a*(1.E&
            &+0_DP*a*(4.E+0_DP*a+2.7999999999999997E&
            &+1_DP)+1.0800000000000001E+2_DP)+8.400000000000001E+1_DP)*r**2)
        RES(2) = 3.125E-2_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*s*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b*r**2&
            &*s*z**4+1.E+0_DP*(1.E+1_DP*a+1.E+1_DP)*b*r**2*z**4)+1.E&
            &+0_DP*z**2*(1.E+0_DP*((-1.6E+1_DP*a)-1.6E+1_DP)*b*r**2*z*&
            &*2+1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E+0_DP)*b-4.E+0_DP*a**2&
            &+4.E+0_DP)*r**2))+1.E+0_DP*z**2*(1.E+0_DP*(8.E+0_DP*a+8.E+0_DP)*b*r*&
            &*2*z**2+1.E+0_DP*b*(1.E+0_DP*((-1.2E+1_DP*a)-1.2E+1_DP)&
            &*b+1.2E+1_DP*a**2-1.2E+1_DP)*r**2))+1.E+0_DP*z**2*(1.E+0_DP*(a+1.E&
            &+0_DP)*b*r**2*z**2+1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a&
            &+4.E+0_DP)*b+1.E+0_DP*a*((-1.2E+1_DP*a)-2.4E+1_DP)-1.2E+1_DP)*r*&
            &*2)+1.E+0_DP*b*(1.E+0_DP*b*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)&
            &*b+4.E+0_DP*a**2-4.E+0_DP)+1.E+0_DP*a*((-4.E+0_DP*a&
            &**2)-8.E+0_DP)-1.2E+1_DP)*r**2)+1.E+0_DP*z**2*(1.E+0_DP*((-1.E+0_DP*a)-1.E&
            &+0_DP)*b*r**2*z**2+1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E&
            &+0_DP)*b+1.E+0_DP*a*(4.E+0_DP*a+2.4E+1_DP)+2.E+1_DP)*r**2)&
            &+1.E+0_DP*b*(1.E+0_DP*b*(1.E+0_DP*(4.E+0_DP*a+4.E+0_DP)*b-4.E+0_DP&
            &*a**2+4.E+0_DP)+1.E+0_DP*a*(4.E+0_DP*a**2+8.E+0_DP)+1.2E+1_DP)*r**2)
    ENDFUNCTION

    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_1_1_P_1(r, s,  sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES(0) = 5.E-1_DP*((-1.E+0_DP*a)-1.E+0_DP)*r**2
        RES(1) = 5.E-1_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b+a+1.E+0_DP)*r**2*s+1.E&
            &+0_DP*(1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b-2.E+0_DP*a-2.E+0_DP)*r**2)&
            &+1.E+0_DP*(1.E+0_DP*(a+1.E+0_DP)*b+a+1.E+0_DP)*r**2)
        RES(2) = 5.E-1_DP*(1.E+0_DP*(a+1.E+0_DP)*b*r&
            &**2*s+1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b*r**2)

    ENDFUNCTION


    FUNCTION GET_PROXY_FIELD_AT_SRC_TOP_ASYMP_1_1_P_2(r, s, z, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN) :: z 
        COMPLEX(DP), INTENT(IN):: sigma(3)
        COMPLEX(DP)::RES(0:2) ! for two modes

        COMPLEX(DP) :: a, b

        CALL GET_POLOIDAL_AB(sigma, a ,b)
        !  2 

        RES(0) = 2.5E-1_DP*(1.E+0_DP*a*(a+4.E+0_DP)+3.E+0_DP)*r**2
        RES(1) = 1.25E-1_DP*(1.E+0_DP*s*(1.E+0_DP&
            &*s*(1.E+0_DP*s*(1.E+0_DP*(1.E+0_DP*((-1.E+0_DP&
            &*a)-1.E+0_DP)*b-1.E+0_DP*a-1.E+0_DP)*r**2*s*z**2+1.E+0_DP*(1.E+0_DP*(4.E&
            &+0_DP*a+4.E+0_DP)*b+4.E+0_DP*a+4.E+0_DP)*r**2*z**2)&
            &+1.E+0_DP*(1.E+0_DP*((-5.E+0_DP*a)-5.E+0_DP)*b-5.E+0_DP*a-5.E+0_DP)*r**2*z&
            &**2+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(2.E+0_DP*a+2.E+0_DP)&
            &*b+1.E+0_DP*a*(2.E+0_DP-2.E+0_DP*a)+4.E+0_DP)+1.E&
            &+0_DP*a*((-2.E+0_DP*a)-8.E+0_DP)-6.E+0_DP)*r**2)+1.E+0_DP*(1.E+0_DP*(2.E&
            &+0_DP*a+2.E+0_DP)*b+2.E+0_DP*a+2.E+0_DP)*r**2*z**2+1.E&
            &+0_DP*(1.E+0_DP*b*(1.E+0_DP*((-4.E+0_DP*a)-4.E+0_DP)*b+1.E&
            &+0_DP*a*(4.E+0_DP*a-4.E+0_DP)-8.E+0_DP)+1.E+0_DP*a*(4.E+0_DP*a+1.6E&
            &+1_DP)+1.2E+1_DP)*r**2)+1.E+0_DP*(1.E+0_DP*b*(1.E+0_DP*(2.E&
            &+0_DP*a+2.E+0_DP)*b+1.E+0_DP*a*(2.E+0_DP-2.E+0_DP*a)+4.E&
            &+0_DP)+1.E+0_DP*a*((-2.E+0_DP*a)-8.E+0_DP)-6.E+0_DP)*r**2)
        RES(2) = 2.5E-1_DP*(1.E+0_DP*s*(1.E&
            &+0_DP*s*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b*r**2*s*z**2+1.E&
            &+0_DP*(3.E+0_DP*a+3.E+0_DP)*b*r**2*z**2)+1.E+0_DP*((-2.E+0_DP*a)-2.E+0_DP)*b*r&
            &**2*z**2+1.E+0_DP*b*(1.E+0_DP*(a+1.E+0_DP)*b&
            &+1.E+0_DP*a*(1.E+0_DP-1.E+0_DP*a)+2.E+0_DP)*r**2)+1.E+0_DP&
            &*b*(1.E+0_DP*((-1.E+0_DP*a)-1.E+0_DP)*b+1.E+0_DP*a*(a-1.E+0_DP)-2.E+0_DP)*r**2)

    ENDFUNCTION
ENDMODULE
