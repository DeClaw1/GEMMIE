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

    INTEGER, PARAMETER, PUBLIC :: IE_LP_ASYMP=ASYMP_TYPE_1_0
    INTEGER, PARAMETER, PUBLIC :: IE_LT_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: IE_LR_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: IE_RR_ASYMP=ASYMP_TYPE_2


    INTEGER, PARAMETER, PUBLIC :: RC_E_LP_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: RC_E_LT_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: RC_E_LR_ASYMP=ASYMP_TYPE_2
    INTEGER, PARAMETER, PUBLIC :: RC_E_RL_ASYMP=ASYMP_TYPE_2
    INTEGER, PARAMETER, PUBLIC :: RC_E_RR_ASYMP=ASYMP_TYPE_3

    INTEGER, PARAMETER, PUBLIC :: RC_H_LP_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: RC_H_LT_ASYMP=ASYMP_TYPE_0
    INTEGER, PARAMETER, PUBLIC :: RC_H_LR_ASYMP=ASYMP_TYPE_1
    INTEGER, PARAMETER, PUBLIC :: RC_H_RL_ASYMP=ASYMP_TYPE_1





    TYPE :: ASYMP_CORRECTORS_TYPE
        INTEGER :: ASYMP_TYPE=ASYMP_TYPE_0
        COMPLEX(DP) :: A=C_ZERO 
        COMPLEX(DP) :: C(0:3)=C_ZERO
        REAL(DP) :: s =-R_ONE
    ENDTYPE

    PUBLIC :: ASYMP_CORRECTORS_TYPE, REMOVE_ASYMPTOTICS_FROM_SERIES
        PUBLIC :: ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH
    CONTAINS

    SUBROUTINE REMOVE_ASYMPTOTICS_FROM_SERIES(A_CORR, N, N_loc , SC_SERIES)
        TYPE(ASYMP_CORRECTORS_TYPE), INTENT(IN) :: A_CORR
        INTEGER, INTENT(IN) ::N, N_loc(2)
        COMPLEX(DP), INTENT(INOUT) :: SC_SERIES(1:N)
        REAL(DP) :: s1, sn
        INTEGER :: I
        ASSOCIATE(C=>A_CORR%C, A=>A_CORR%A, s=>A_CORR%s)
            SELECT CASE (A_CORR%ASYMP_TYPE) 
            CASE(ASYMP_TYPE_0)
                RETURN
            CASE(ASYMP_TYPE_1_0)
                DO I=N_loc(1),N_loc(2)
                    SC_SERIES(I)=SC_SERIES(I)-A*(C_TWO*I+C_ONE)/I/(I+C_ONE)
                ENDDO
            CASE(ASYMP_TYPE_1)
                s1=R_ONE-s
                sn=s1**N_loc(1)
                DO I=N_loc(1),N_loc(2)
                    SC_SERIES(I)=SC_SERIES(I)-(C_TWO*I+C_ONE)/I/(I+C_ONE)*&
                        (sn*(sn*C(2)+C(1))+C(0))
                    sn=sn*s1
                ENDDO
            CASE(ASYMP_TYPE_2)
                s1=R_ONE-s
                sn=s1**N_loc(1)
                DO I=N_loc(1),N_loc(2)
                    SC_SERIES(I)=SC_SERIES(I)-(sn*(sn*(C(3)*sn+C(2))+C(1))+C(0))
                    sn=sn*s1
                ENDDO
            CASE(ASYMP_TYPE_3)
                s1=R_ONE-s
                sn=s1**N_loc(1)
                DO I=N_loc(1),N_loc(2)
                    SC_SERIES(I)=SC_SERIES(I)-(C_TWO*I+C_ONE)*&
                        (sn*(sn*(C(3)*sn+C(2))+C(1))+C(0))
                    sn=sn*s1
                ENDDO
            CASE DEFAULT
                CALL LOGGER_ERROR("WRONG TYPE FOR ASSYMPTOTICS")
                CALL FINALIZE_GEMMIE()
                STOP 6 
            ENDSELECT
        ENDASSOCIATE
    ENDSUBROUTINE

    FUNCTION ASYMPTOTTICS_DOUBLE_INTEGRATION_MATCH(bkg, Layer) RESULT(A_CORR)
        TYPE (OPERATOR_LAYER_TYPE), INTENT(IN)::Layer
        TYPE(BACKGROUND_TYPE), INTENT(IN)::bkg
        TYPE(ASYMP_CORRECTORS_TYPE):: A_CORR(IE_LP:IE_RR)
        COMPLEX(DP) :: TMP_LR, TMP_RR(0:1)

        ASSOCIATE(z=>Layer%Spherical_Layer%z2,&
                s=>Layer%Spherical_Layer%s,&
                iwm=>Layer%Spherical_Layer%iwm,&
                sigma=>Layer%Spherical_Layer%c_sigma,&
                r=>Layer%Spherical_Layer%r2,&
                sigma3=>bkg%Layers(Layer%I_bkg-1:Layer%I_bkg+1)%c_sigma&
                )

            A_CORR(:)%s=s
            A_CORR(IE_LT)%ASYMP_TYPE=IE_LT_ASYMP

            A_CORR(IE_LP)%ASYMP_TYPE=IE_LP_ASYMP
            A_CORR(IE_LP)%A=G_IE_LP_ASSYMPTOTIC(r, s, sigma)

            A_CORR(IE_LR)%ASYMP_TYPE=IE_LR_ASYMP

            TMP_LR=G_IE_LP_ASSYMPTOTIC(r, s, sigma)/R_TWO
            A_CORR(IE_LR)%C(0:2) = G_IE_LR_SMOOTH_ASSYMPTOTIC_COEFFS_BY_SN(r,s,sigma3)
            A_CORR(IE_LR)%C(0)=A_CORR(IE_LR)%C(0)+TMP_LR
            A_CORR(IE_LR)%A=A_CORR(IE_LR)%C(0)

            A_CORR(IE_RR)%ASYMP_TYPE=IE_RR_ASYMP
            TMP_RR=G_IE_RR_SINGULAR_ASSYMPTOTIC_MULT(r, s, sigma)
            A_CORR(IE_RR)%C= G_IE_RR_SMOOTH_ASSYMPTOTIC_COEFFS_BY_SN(r, s, sigma3)
            A_CORR(IE_RR)%C(0:1)=A_CORR(IE_RR)%C(0:1)+TMP_RR
            A_CORR(IE_RR)%A=A_CORR(IE_RR)%C(0)
        ENDASSOCIATE
    ENDFUNCTION


    FUNCTION G_IE_LP_ASSYMPTOTIC(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES
        RES=-s*(s**2-C_THREE*s+C_THREE)*r**3/C_THREE/sigma/PI4
    ENDFUNCTION

    FUNCTION G_IE_RR_SINGULAR_ASSYMPTOTIC(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES
        RES=(((s-C_TWO)*(s**2-s+C_ONE)*r**3))/sigma/PI4
    ENDFUNCTION


    FUNCTION G_IE_RR_SINGULAR_ASSYMPTOTIC_MULT(r, s,  sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma
        COMPLEX(DP)::RES(0:1)
        RES(0)=G_IE_RR_SINGULAR_ASSYMPTOTIC(r, s, sigma)
        RES(1)=(R_TWO*(s-R_ONE)**2)/((s-R_TWO)*(s**2-s+R_ONE))
        RES(1)=RES(0)*RES(1)
    ENDFUNCTION

    SUBROUTINE GET_POLOIDAL_AB(sigma, a, b)
        COMPLEX(DP), INTENT(IN) :: sigma(3)
        COMPLEX(DP), INTENT(OUT) :: a, b
        a=(sigma(3)-sigma(2))/(sigma(3)+sigma(2))
        b=(sigma(1)-sigma(2))/(sigma(1)+sigma(2))
    ENDSUBROUTINE



    FUNCTION G_IE_RR_SMOOTH_ASSYMPTOTIC_PARAMS(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:3)
        COMPLEX(DP)::a, b, s1 
        s1=(C_ONE-s)
        CALL GET_POLOIDAL_AB(sigma, a ,b)
        RES(0) = ((b*s1**3+a)*r**3)/sigma(2)/PI4
        RES(1) = (C_TWO*(a*b-b-a)*s1**2)/(b*s1**3+a)
        RES(2) = -(s1*(C_TWO*a*b*s1**3-a*s1**3+C_TWO*a*b-b))/(b*s1**3+a)
        RES(3) = (C_TWO*a*b*s1**3)/(b*s1**3+a)
    ENDFUNCTION

    FUNCTION G_IE_RR_SMOOTH_ASSYMPTOTIC_COEFFS_BY_SN(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:3)
        RES=G_IE_RR_SMOOTH_ASSYMPTOTIC_PARAMS(r, s, sigma)

        RES(1:)=RES(0)*RES(1:)
    ENDFUNCTION




    FUNCTION G_IE_LR_SMOOTH_ASSYMPTOTIC_PARAMS(r, s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:2)
        COMPLEX(DP)::a, b, s1 
        s1=(C_ONE-s)
        CALL GET_POLOIDAL_AB(sigma, a ,b)

        RES(0) = ((b*s1**3-a)*r**3)/4.0_DP/sigma(2)/PI4
        RES(1) = -(R_TWO*(b-a)*s1**2)/(b*s1**3-a)
        RES(2) = -(s1*(a*s1**3-b))/(b*s1**3-a)
    ENDFUNCTION


    FUNCTION G_IE_LR_SMOOTH_ASSYMPTOTIC_COEFFS_BY_SN(r,s, sigma) RESULT(RES)
        REAL(DP), INTENT(IN)::r, s
        COMPLEX(DP), INTENT(IN)::sigma(3)
        COMPLEX(DP)::RES(0:2)
        RES=G_IE_LR_SMOOTH_ASSYMPTOTIC_PARAMS(r, s, sigma)
        RES(0)=RES(0)*R_TWO
        RES(1:)=RES(0)*RES(1:)
    ENDFUNCTION
ENDMODULE
