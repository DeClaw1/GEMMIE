MODULE PROJECTIONS_MODULE
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE CTL_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    IMPLICIT NONE
    PRIVATE
    
    REAL(DP), PARAMETER :: PId4=PI/4.0_DP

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
    ENDINTERFACE


    CONTAINS

    SUBROUTINE MERCATOR_PROJ_SPH_TO_CART(theta, phi, x,y, add_data)
            REAL(DP), INTENT(IN) :: theta, phi
            REAL(DP), INTENT(OUT) :: x, y
            REAL(DP), INTENT(IN) :: add_data(:)
            REAL(DP) :: R, theta0, phi0
            REAL(DP) :: theta1, phi1
            R=add_data(1)
            theta0=add_data(2)
            phi0=add_data(3)

            x=R*(theta1-theta0)
            y=R*LOG(TAN(PId4+phi1/2.0_DP))
    ENDSUBROUTINE

    SUBROUTINE MERCATOR_PROJ_CART_TO_SPH(x,y, theta, phi, add_data)
            REAL(DP), INTENT(OUT) :: x, y
            REAL(DP), INTENT(IN) :: theta, phi
            REAL(DP), INTENT(IN) :: add_data(:)
    ENDSUBROUTINE

    SUBROUTINE CONFORMAL_CON_LAMBERT_PROJ_SPH_TO_CART(theta, phi, x,y, add_data)
            REAL(DP), INTENT(IN) :: theta, phi
            REAL(DP), INTENT(OUT) :: x, y
            REAL(DP), INTENT(IN) :: add_data(:)
            REAL(DP) :: R,  phi0, n, rho0, F
            REAL(DP) ::  rho
            R=add_data(1)
            phi0=add_data(2)
            n=add_data(3)
            rho0=add_data(4)
            F=add_data(5)
            
            rho=R*F/( (TAN(PId4+theta/R_TWO))**n)
            x=rho0-rho*COS(n*(phi-phi0))
            y=rho*SIN(n*(phi-phi0))
    ENDSUBROUTINE

    SUBROUTINE CONFORMAL_CON_LAMBERT_PROJ_CART_TO_SPH(x, y, theta, phi, add_data)
            REAL(DP), INTENT(IN) :: x, y
            REAL(DP), INTENT(OUT) :: theta, phi
            REAL(DP), INTENT(IN) :: add_data(:)
            REAL(DP) :: R,  phi0, n, rho0, F
            REAL(DP) ::  rho, x1
            R=add_data(1)
            phi0=add_data(2)
            n=add_data(3)
            rho0=add_data(4)
            F=add_data(5)

            x1=rho0-x
            phi=ATAN2(y,x1)/n+phi0
            rho=SQRT(x1**2+y**2)
            rho=(rho/R/F)**(-R_ONE/n)
            theta=R_TWO*(ATAN(rho)-Pid4)

    ENDSUBROUTINE

    SUBROUTINE PREPARE_ADD_DATA_FOR_CCL(R, theta1, theta2, theta0, phi0, add_data)
            REAL(DP), INTENT(IN) :: R, theta1, theta2, theta0, phi0
            REAL(DP), INTENT(OUT) :: add_data(:)
            REAL(DP) :: n,  rho0, F
            n=LOG(COS(theta1)/COS(theta2))
            n=n/LOG( TAN (PId4+theta2/R_TWO)/TAN(Pid4+theta1/R_TWO))
            F=COS(theta1)*(TAN(PId4+theta1/R_TWO))**n/n
            rho0=R*F/( (TAN(PId4+theta0/R_TWO))**n)
            add_data(1)=R
            add_data(2)=phi0
            add_data(3)=n
            add_data(4)=rho0
            add_data(5)=F
    ENDSUBROUTINE

ENDMODULE
