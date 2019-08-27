!Author=Mikhail Kruglyakov
!Created=Tue 16 Oct 2018 08:25:55 PM CEST
!Formulas from ../Notes/lateral_integration.pdf
MODULE  GLOBAL_LATERAL_INTEGRATION_COEFFICIENTS_MODULE
    !USE GLOBAL_LATERAL_INTEGRATION_1D_MODULE
    USE LEGENDRE_POLYNOMIALS_MODULE
    USE LATERAL_DATA_TYPES_MODULE
    USE PRECISION_CONTROL_MODULE
    IMPLICIT NONE
    PUBLIC
    INTEGER,PARAMETER,PUBLIC::I0=1 
    INTEGER,PARAMETER,PUBLIC::IC=2 
    INTEGER,PARAMETER,PUBLIC::ID0=3 
    INTEGER,PARAMETER,PUBLIC::IDC=4 

    INTEGER,PARAMETER,PUBLIC::JS=1 
    INTEGER,PARAMETER,PUBLIC::JC=2 
    INTEGER,PARAMETER,PUBLIC::J0=3
    INTEGER,PARAMETER,PUBLIC::JDS=4 
    INTEGER,PARAMETER,PUBLIC::JDC=5 
    INTEGER,PARAMETER,PUBLIC::JD0=6
CONTAINS
    SUBROUTINE LOAD_COEFFS_DI(CR,alpha,GAMMA_SHIFT,A,B,ETA) !\eqref{ coeffs_DI }  (38)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),DIMENSION(PolS:PolD),INTENT(OUT)::A,B,ETA
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/coeffs_DI.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE LOAD_COEFFS_DTHETA_DI(CR,alpha,GAMMA_SHIFT,DA,DB,ETA) !\eqref{ coeffs_der_theta_DI }  (43)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),DIMENSION(PolS:PolD),INTENT(OUT)::DA,DB,ETA
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/coeffs_der_theta_DI.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE LOAD_COEFFS_DJ(CR,alpha,GAMMA_SHIFT,A,B,ZETA,XI) !\eqref{coeffs_DJ}  (48)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),DIMENSION(PolS:PolD),INTENT(OUT)::B
        REAL(DP),DIMENSION(PolS:PolD,JS:JC),INTENT(OUT)::ZETA
        REAL(DP),INTENT(OUT)::A,XI
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/coeffs_DJ.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE LOAD_COEFFS_DTHETA_DJ(CR,alpha,GAMMA_SHIFT,B,DA,DB,DXI) !\eqref{coeffs_der_theta_DJ}  (52)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(OUT)::B
        REAL(DP),DIMENSION(PolS:PolD),INTENT(OUT)::DA,DB,DXI
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/coeffs_der_theta_DJ.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE LOAD_COEFFS_DPHI_DJ(CR,alpha,GAMMA_SHIFT,B,DA,DB) !\eqref{coeffs_der_phi_DJ}  (56)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),INTENT(IN)::alpha,GAMMA_SHIFT
        REAL(DP),INTENT(OUT)::B
        REAL(DP),DIMENSION(PolS:PolD),INTENT(OUT)::DA,DB
        ASSOCIATE(& 
                INCLUDE "include/Lateral/associate_CR.F90"
            &)
            INCLUDE "include/Lateral/coeffs_der_phi_DJ.F90"
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE LOAD_COEFFS_B(CR,PSI,DELTA) !\eqref{coeffs_B}  (30)
        TYPE(CELL_RECV_TRIG_DATA),INTENT(IN)::CR
        REAL(DP),DIMENSION(PolS:PolD),INTENT(OUT)::DELTA,PSI
        ASSOCIATE(& 
                &skappa=>CR%SinKappa,ckappa=>CR%CosKappa,&
                &stau=>CR%SinTau,ctau=>CR%CosTau,&
                &skappa2=>CR%SinKappa2,ckappa2=>CR%CosKappa2,&
                &stau2=>CR%SinTau2,ctau2=>CR%CosTau2&
                &)
            INCLUDE "include/Lateral/coeffs_B.F90"
        END ASSOCIATE
    ENDSUBROUTINE
ENDMODULE  GLOBAL_LATERAL_INTEGRATION_COEFFICIENTS_MODULE
