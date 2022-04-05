MODULE  CARTESIAN_DATA_TYPES
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS 
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE CHECK_MEMORY
    USE TIMER_MODULE
    
    IMPLICIT NONE
    PRIVATE 


    TYPE :: CART_DOMAIN_SHAPE_TYPE
        INTEGER  :: Nx,Ny,Nz
        INTEGER  :: Ny_loc(2)=[-1,-2]
        INTEGER :: Px=0, Py=0, Pz=0
        REAL(DP) :: dx,dy
        REAL(DP), ALLOCATABLE :: z(:)
        REAL(DP), ALLOCATABLE :: dz(:)
        REAL(DP) :: X_origin=R_ZERO
        REAL(DP) :: Y_origin=R_ZERO
    ENDTYPE

    TYPE :: CART_RECEIVERS_TYPE
        REAL(DP), ALLOCATABLE :: depths(:)
        REAL(DP), ALLOCATABLE :: xshifts(:)
        REAL(DP), ALLOCATABLE :: yshifts(:)
        REAL(DP) :: x_bnd(2)=[-HUGE(R_ONE), HUGE(R_ONE)]
        REAL(DP) :: y_bnd(2)=[-HUGE(R_ONE), HUGE(R_ONE)]
    ENDTYPE

    INTERFACE GET_CELL_INDEX
        MODULE PROCEDURE GET_CELL_INDEX1_U
        MODULE PROCEDURE GET_CELL_INDEX2_U
    ENDINTERFACE

    PUBLIC :: CART_DOMAIN_SHAPE_TYPE
    PUBLIC :: CART_RECEIVERS_TYPE
    PUBLIC :: GET_CELL_INDEX
CONTAINS

    FUNCTION GET_CELL_INDEX1_U(x, dx, x_origin) RESULT(RES)
        REAL(DP), INTENT(IN) :: x
        REAL(DP), INTENT(IN) :: dx, x_origin
        INTEGER :: RES
        REAL(DP) :: x1
        x1=x+x_origin
        
        IF (x1>=R_ZERO)  THEN
            x1=x1/dx
            RES=CEILING(x1)
        ELSE
            RES=0
        ENDIF
    ENDFUNCTION

    FUNCTION GET_CELL_INDEX2_U(x, dx, x_origin) RESULT(RES)
        REAL(DP), INTENT(IN) :: x(2)
        REAL(DP), INTENT(IN) :: dx, x_origin
        INTEGER :: RES(2)
        RES(1)=GET_CELL_INDEX(x(1)+dx*R_ACCURACY,dx, x_origin)
        RES(2)=GET_CELL_INDEX(x(2)-dx*R_ACCURACY,dx, x_origin)
    ENDFUNCTION
ENDMODULE
