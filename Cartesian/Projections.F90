MODULE PROJECTIONS_MODULE
    IMPLICIT NONE
    PRIVATE
!-------------------------------------------------------------------------------------!    
#ifdef SINGLE
    INTEGER, PARAMETER :: DP  = SELECTED_REAL_KIND(5) 
#else
#ifdef QUAD
    INTEGER, PARAMETER :: DP  = SELECTED_REAL_KIND(30) 
#else
    INTEGER, PARAMETER :: DP  = SELECTED_REAL_KIND(15) 
#endif
#endif
    REAL(DP),PARAMETER:: R_ONE =1.0_DP 
    REAL(DP),PARAMETER:: R_TWO =2.0_DP 
    REAL(DP),PARAMETER:: R_HALF =0.5_DP 
    REAL(DP), PARAMETER:: PI =3.1415926535897932384626433832795029_DP 
    REAL(DP), PARAMETER:: HALF_PI =PI/2.0_DP 

!--------------------------------------------------------------------------------------!

    INTEGER, PARAMETER :: LCC_R=1 
    INTEGER, PARAMETER :: LCC_phi0=2  
    INTEGER, PARAMETER :: LCC_n=3     
    INTEGER, PARAMETER :: LCC_rho0=4  
    INTEGER, PARAMETER :: LCC_F=5     

    INTEGER, PARAMETER :: TM_R=1 
    INTEGER, PARAMETER :: TM_phi0=2  
    INTEGER, PARAMETER :: TM_theta0=3     
    INTEGER, PARAMETER :: TM_k0=4  
    INTERFACE

        SUBROUTINE PROJECT_FROM_SPH_TO_CART(theta, phi, x, y, add_data)
            IMPORT DP 
            REAL(DP), INTENT(IN) :: theta, phi
            REAL(DP), INTENT(OUT) :: x, y
            REAL(DP), INTENT(IN) :: add_data(:)
        ENDSUBROUTINE

        SUBROUTINE PROJECT_FROM_CART_TO_SPH(x, y, theta, phi, add_data)
            IMPORT DP 
            REAL(DP), INTENT(IN) :: x, y
            REAL(DP), INTENT(OUT) :: theta, phi
            REAL(DP), INTENT(IN) :: add_data(:)
        ENDSUBROUTINE

        FUNCTION GET_CONVERGENCE_ANGLE(x, y, add_data) RESULT(RES)
            IMPORT DP 
            REAL(DP), INTENT(IN) :: x, y
            REAL(DP), INTENT(IN) :: add_data(:)
            REAL(DP) :: RES
        ENDFUNCTION
    ENDINTERFACE

    TYPE PROJ_SUB
        PROCEDURE(PROJECT_FROM_SPH_TO_CART), POINTER, NOPASS :: SPH_TO_CART=>NULL()
        PROCEDURE(PROJECT_FROM_CART_TO_SPH), POINTER, NOPASS :: CART_TO_SPH=>NULL()
        PROCEDURE(GET_CONVERGENCE_ANGLE), POINTER, NOPASS :: GET_ANGLE_CART=>NULL()
        PROCEDURE(GET_CONVERGENCE_ANGLE), POINTER, NOPASS :: GET_ANGLE_SPH=>NULL()
        REAL(DP) :: add_data(5)
    ENDTYPE

    PUBLIC :: PROJECT_FROM_SPH_TO_CART, PROJECT_FROM_CART_TO_SPH
    PUBLIC :: PROJ_SUB

    PUBLIC :: PREPARE_ADD_DATA_FOR_LCC
    PUBLIC :: PREPARE_ADD_DATA_FOR_TM

    PUBLIC :: TRANSVERSE_MERCATOR_PROJ_SPH_TO_CART
    PUBLIC :: TRANSVERSE_MERCATOR_PROJ_CART_TO_SPH

    PUBLIC :: CONFORMAL_CON_LAMBERT_PROJ_SPH_TO_CART
    PUBLIC :: CONFORMAL_CON_LAMBERT_PROJ_CART_TO_SPH

    PUBLIC :: PREPARE_SUB_PROJ_LCC
    PUBLIC :: PREPARE_SUB_PROJ_TM


CONTAINS

    SUBROUTINE TRANSVERSE_MERCATOR_PROJ_SPH_TO_CART(theta, phi, x,y, add_data)
        REAL(DP), INTENT(IN) :: theta, phi
        REAL(DP), INTENT(OUT) :: x, y
        REAL(DP), INTENT(IN) :: add_data(:)
        REAL(DP) :: R, theta0, dphi, k0
        R=add_data(TM_R)
        dphi=phi-add_data(TM_phi0)
        theta0=add_data(TM_theta0)
        k0=add_data(TM_k0)
        x=R*ATAN(TAN(HALF_PI-theta)/COS(dphi))-R*(HALF_PI-theta0)
        y=R_HALF*R*LOG( (R_ONE+sin(dphi)*SIN(theta))/(R_ONE-SIN(dphi)*SIN(theta)))
        x=x*k0
        y=y*k0
    ENDSUBROUTINE

    SUBROUTINE TRANSVERSE_MERCATOR_PROJ_CART_TO_SPH(x,y, theta, phi, add_data)
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP), INTENT(OUT) :: theta, phi
        REAL(DP), INTENT(IN) :: add_data(:)
        REAL(DP) :: R, theta0,  x1, k0,y1
        R=add_data(TM_R)
        theta0=add_data(TM_theta0)
        k0=add_data(TM_k0)
        x1=x/R/k0+(HALF_PI-theta0)
        y1=y/R/k0

        theta=HALF_PI-ASIN(SIN(x1)/COSH(y1))
        phi=ATAN2(SINH(y1), COS(x1))+add_data(TM_phi0)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_ADD_DATA_FOR_TM(R, theta0, phi0, k0, add_data)
        REAL(DP), INTENT(IN) :: R, theta0, phi0, k0
        REAL(DP), INTENT(OUT) :: add_data(:)

        add_data(TM_R)=R
        add_data(TM_phi0)=phi0
        add_data(TM_theta0)=theta0
        add_data(TM_k0)=k0
    ENDSUBROUTINE

    SUBROUTINE CONFORMAL_CON_LAMBERT_PROJ_SPH_TO_CART(theta, phi, x,y, add_data)
        REAL(DP), INTENT(IN) :: theta, phi
        REAL(DP), INTENT(OUT) :: x, y
        REAL(DP), INTENT(IN) :: add_data(:)
        REAL(DP) :: R,  phi0, n, rho0, F
        REAL(DP) ::  rho
        R=add_data(LCC_R)
        phi0=add_data(LCC_phi0)
        n=add_data(LCC_n)
        rho0=add_data(LCC_rho0)
        F=add_data(LCC_F)

        rho=R*F/( (TAN((PI-theta)/R_TWO))**n)
        x=rho0-rho*COS(n*(phi-phi0))
        y=rho*SIN(n*(phi-phi0))
    ENDSUBROUTINE

    SUBROUTINE CONFORMAL_CON_LAMBERT_PROJ_CART_TO_SPH(x, y, theta, phi, add_data)
        REAL(DP), INTENT(IN) :: x, y
        REAL(DP), INTENT(OUT) :: theta, phi
        REAL(DP), INTENT(IN) :: add_data(:)
        REAL(DP) :: R,  phi0, n, rho0, F
        REAL(DP) ::  rho, x1, s

        R=add_data(LCC_R)
        phi0=add_data(LCC_phi0)
        n=add_data(LCC_n)
        rho0=add_data(LCC_rho0)
        F=add_data(LCC_F)

        x1=rho0-x
        rho=SIGN(SQRT(x1**2+y**2),n)
        rho=(rho/R/F)**(-R_ONE/n)
        theta=PI-R_TWO*ATAN(rho)

        s=SIGN(R_ONE,n)
        phi=ATAN2(s*y,s*x1)

        phi=phi/n+phi0
    ENDSUBROUTINE

    FUNCTION GET_CONVERGENCE_ANGLE_LCC_SPH(theta, phi, add_data) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta, phi
        REAL(DP), INTENT(IN) :: add_data(:)
        REAL(DP) :: RES
        REAL(DP) :: n, phi1, cos_p, sin_p
        n=add_data(LCC_n)
        phi1=phi-add_data(LCC_phi0)
        cos_p=COS(n*phi1)
        sin_p=-SIN(n*phi1)
        RES=ATAN2(sin_p, cos_p)
    ENDFUNCTION

    FUNCTION GET_CONVERGENCE_ANGLE_TM_SPH(theta, phi, add_data) RESULT(RES)
        REAL(DP), INTENT(IN) :: theta, phi
        REAL(DP), INTENT(IN) :: add_data(:)
        REAL(DP) :: RES
        REAL(DP) :: phi1, cos_p, sin_p, cos_t
        phi1=phi-add_data(TM_phi0)
        cos_p=COS(phi1)
        sin_p=SIN(phi1)
        cos_t=COS(theta)
        RES=ATAN2(sin_p*cos_t, cos_p)
    ENDFUNCTION

    SUBROUTINE PREPARE_SUB_PROJ_LCC(R, theta1, theta2, theta0, phi0,PROJ )
        REAL(DP), INTENT(IN) :: R, theta1, theta2, theta0, phi0
        TYPE(PROJ_SUB), INTENT(OUT) :: PROJ
        CALL PREPARE_ADD_DATA_FOR_LCC(R, theta1, theta2, theta0, phi0, PROJ%add_data)
        PROJ%CART_TO_SPH=>CONFORMAL_CON_LAMBERT_PROJ_CART_TO_SPH
        PROJ%SPH_TO_CART=>CONFORMAL_CON_LAMBERT_PROJ_SPH_TO_CART
        PROJ%GET_ANGLE_SPH=>GET_CONVERGENCE_ANGLE_LCC_SPH
        PROJ%GET_ANGLE_CART=>NULL()
    ENDSUBROUTINE

    SUBROUTINE PREPARE_SUB_PROJ_TM(R, theta0, phi0,k0,  PROJ )
        REAL(DP), INTENT(IN) :: R,theta0, phi0, k0
        TYPE(PROJ_SUB), INTENT(OUT) :: PROJ
        CALL PREPARE_ADD_DATA_FOR_TM(R, theta0, phi0, k0, PROJ%add_data)
        PROJ%CART_TO_SPH=>TRANSVERSE_MERCATOR_PROJ_CART_TO_SPH
        PROJ%SPH_TO_CART=>TRANSVERSE_MERCATOR_PROJ_SPH_TO_CART
        PROJ%GET_ANGLE_SPH=>GET_CONVERGENCE_ANGLE_TM_SPH
        PROJ%GET_ANGLE_CART=>NULL()
    ENDSUBROUTINE

    SUBROUTINE PREPARE_ADD_DATA_FOR_LCC(R, theta1, theta2, theta0, phi0, add_data)
        REAL(DP), INTENT(IN) :: R, theta1, theta2, theta0, phi0
        REAL(DP), INTENT(OUT) :: add_data(:)
        REAL(DP) :: n,  rho0, F
        n=LOG(SIN(theta1)/SIN(theta2))
        n=n/LOG( TAN ((PI-theta2)/R_TWO)/TAN((PI-theta1)/R_TWO))
        F=SIN(theta1)*(TAN((PI-theta1)/R_TWO))**n/n
        rho0=R*F/( (TAN((PI-theta0)/R_TWO))**n)

        add_data(LCC_R)=R
        add_data(LCC_phi0)=phi0
        add_data(LCC_n)=n
        add_data(LCC_rho0)=rho0
        add_data(LCC_F)=F
    ENDSUBROUTINE

ENDMODULE
