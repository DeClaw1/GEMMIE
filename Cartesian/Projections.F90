MODULE PROJECTIONS_MODULE
    USE, INTRINSIC :: ISO_FORTRAN_ENV
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE CTL_TYPES_MODULE
    IMPLICIT NONE
    PRIVATE
    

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

    TYPE PROJ_SUB
        PROCEDURE(PROJECT_FROM_SPH_TO_CART), POINTER, NOPASS :: SPH_TO_CART
        PROCEDURE(PROJECT_FROM_CART_TO_SPH), POINTER, NOPASS :: CART_TO_SPH
        REAL(DP) :: add_data(5)
    ENDTYPE

    PUBLIC :: PROJECT_FROM_SPH_TO_CART, PROJECT_FROM_CART_TO_SPH
    PUBLIC :: PROJ_SUB

    PUBLIC :: PREPARE_ADD_DATA_FOR_LCC

    PUBLIC :: CONFORMAL_CON_LAMBERT_PROJ_SPH_TO_CART
    PUBLIC :: CONFORMAL_CON_LAMBERT_PROJ_CART_TO_SPH

    PUBLIC ::PROJECT_SCALAR_FIELD_FROM_SPH_TO_CART
    PUBLIC :: PROJECT_CONDUCTIVITY
    CONTAINS

    SUBROUTINE MERCATOR_PROJ_SPH_TO_CART(theta, phi, x,y, add_data)
            REAL(DP), INTENT(IN) :: theta, phi
            REAL(DP), INTENT(OUT) :: x, y
            REAL(DP), INTENT(IN) :: add_data(:)
            REAL(DP) :: R, theta0, phi0
            REAL(DP) :: theta1, phi1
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

            R=add_data(1)
            phi0=add_data(2)
            n=add_data(3)
            rho0=add_data(4)
            F=add_data(5)

            x1=rho0-x
            rho=SIGN(SQRT(x1**2+y**2),n)
            rho=(rho/R/F)**(-R_ONE/n)
            theta=PI-R_TWO*ATAN(rho)

            s=SIGN(R_ONE,n)
            phi=ATAN2(s*y,s*x1)
            
            phi=phi/n+phi0
    ENDSUBROUTINE

    SUBROUTINE PREPARE_ADD_DATA_FOR_LCC(R, theta1, theta2, theta0, phi0, add_data)
            REAL(DP), INTENT(IN) :: R, theta1, theta2, theta0, phi0
            REAL(DP), INTENT(OUT) :: add_data(:)
            REAL(DP) :: n,  rho0, F
            n=LOG(SIN(theta1)/SIN(theta2))
            n=n/LOG( TAN ((PI-theta2)/R_TWO)/TAN((PI-theta1)/R_TWO))
            F=SIN(theta1)*(TAN((PI-theta1)/R_TWO))**n/n
            rho0=R*F/( (TAN((PI-theta0)/R_TWO))**n)
            
            add_data(1)=R
            add_data(2)=phi0
            add_data(3)=n
            add_data(4)=rho0
            add_data(5)=F
    ENDSUBROUTINE

    SUBROUTINE PROJECT_SCALAR_FIELD_FROM_SPH_TO_CART(x,y, PROJ, dphi, dtheta, sc_field , val)
        REAL(DP), INTENT(IN) :: x, y
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(IN) :: dphi, dtheta, sc_field(:, 0:, 0:)
        REAL(DP), INTENT(OUT) :: val(:)
        REAL(DP) :: theta, phi
        INTEGER :: Itheta, Iphi
        CALL PROJ%CART_TO_SPH(x, y, theta, phi, PROJ%add_data)
        Itheta=FLOOR(theta/dtheta)
        Iphi=FLOOR(phi/dphi)
        Iphi=MODULO(Iphi, SIZE(sc_field,3))
        val=sc_field(:, Itheta, Iphi)
    ENDSUBROUTINE

    SUBROUTINE PROJECT_CONDUCTIVITY(Cart_anomaly, dphi, dtheta, sph_siga, PROJ, cart_siga)
        USE CARTESIAN_DATA_TYPES
        USE GAUSS_INTEGRATION_MODULE
        TYPE (CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Cart_anomaly
        REAL(DP), INTENT(IN) :: dphi, dtheta
        REAL(DP), INTENT(IN) :: sph_siga(:,:,:)
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(OUT) :: cart_siga(:,:,:)
        INTEGER, PARAMETER :: Ngauss=8
        INTEGER :: Ix, Iy, Ixg, Iyg
        REAL(DP) :: xg(Ngauss), Wx(Ngauss)
        REAL(DP) ::  yg(Ngauss), Wy(Ngauss)
        REAL(DP) :: x, y, sg(SIZE(cart_siga,1))
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, Cart_anomaly%dx, xg, Wx)
        Wx=Wx/Cart_anomaly%dx
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, Cart_anomaly%dy, yg, Wy)
        Wy=Wy/Cart_anomaly%dy
        cart_siga=R_ZERO
        DO Iy=1, Cart_anomaly%Ny
            DO Ix=1, Cart_anomaly%Nx
                DO Iyg=1, Ngauss
                    y=Cart_anomaly%dy*(Iy-1)-Cart_anomaly%Y_origin+yg(Iyg)
                    DO Ixg=1, Ngauss
                        x=Cart_anomaly%dx*(Ix-1)-Cart_anomaly%X_origin+xg(Ixg)
                        CALL PROJECT_SCALAR_FIELD_FROM_SPH_TO_CART(&
                            x,y, PROJ, dphi, dtheta, sph_siga, sg)
                        cart_siga(:,Ix, Iy)=cart_siga(:,Ix,Iy)&
                            +sg*Wx(Ixg)*Wy(Iyg)
                    ENDDO
                ENDDO 
            ENDDO
        ENDDO
    ENDSUBROUTINE


ENDMODULE
