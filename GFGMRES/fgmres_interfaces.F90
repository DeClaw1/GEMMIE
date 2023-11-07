MODULE  FGMRES_INTERFACES
    USE, INTRINSIC :: iso_c_binding

    IMPLICIT NONE
    INTEGER, PARAMETER ::DP = SELECTED_REAL_KIND(15)
    LOGICAL, PARAMETER::FLEXIBLE=.TRUE.
    LOGICAL, PARAMETER::TRUE_RESIDUAL_AT_RESTART=.TRUE.
    LOGICAL, PARAMETER::ITERATIVE_RESIDUAL_AT_RESTART=.FALSE.

    INTEGER,PARAMETER::CONVERGED=1
    INTEGER,PARAMETER::NON_TRUE_CONVERGED=2

    INTEGER,PARAMETER::NON_CONVERGED=-1
    INTEGER,PARAMETER::INPROCESS=-2
    INTEGER,PARAMETER::INTERUPTED=-3

    INTEGER,PARAMETER::INTERUPT_SOLVER=1  
    INTEGER,PARAMETER::NOINTERUPT=-1
    TYPE RESULT_INFO
        INTEGER:: Iterations
        REAL(DP)::bea
        REAL(DP)::be
        INTEGER:: stat
    ENDTYPE

    TYPE GMRES_PARAMETERS
        INTEGER:: MaxIt
        REAL(DP)::tol
        LOGICAL::RESTART_RESIDUAL
    ENDTYPE

    INTERFACE 
        SUBROUTINE MATRIX_VECTOR_MULT_CMPLX(A,v_in,v_out)
            IMPORT DP
            CLASS(*), POINTER, INTENT(IN) :: A
            COMPLEX(DP),INTENT(IN)::v_in(:)
            COMPLEX(DP),INTENT(INOUT)::v_out(:)
        ENDSUBROUTINE

        SUBROUTINE MANY_DOT_PRODUCTS_CMPLX(M,v,N,res,func_inst)
            IMPORT  DP
            COMPLEX(DP), INTENT(IN):: M(:,:)
            COMPLEX(DP), INTENT(IN):: v(:)
            INTEGER    , INTENT(IN):: N
            COMPLEX(DP),  INTENT(INOUT):: res(:)
            CLASS(*), POINTER, INTENT(IN) :: func_inst
        ENDSUBROUTINE

        SUBROUTINE MATRIX_VECTOR_MULT_REAL(A,v_in,v_out)
            IMPORT DP
            CLASS(*), POINTER, INTENT(IN) :: A
            REAL(DP),INTENT(IN)::v_in(:)
            REAL(DP),INTENT(INOUT)::v_out(:)
        ENDSUBROUTINE

        SUBROUTINE MANY_DOT_PRODUCTS_REAL(M,v,N,res,func_inst)
            IMPORT  DP
            REAL(DP), INTENT(IN):: M(:,:)
            REAL(DP), INTENT(IN):: v(:)
            INTEGER , INTENT(IN):: N
            REAL(DP),  INTENT(INOUT):: res(:)
            CLASS(*), POINTER, INTENT(IN) :: func_inst
        ENDSUBROUTINE

        FUNCTION InformAboutIteration(info) RESULT(interp)
            IMPORT RESULT_INFO
            TYPE(RESULT_INFO),INTENT(IN)::info
            INTEGER::interp
            !Possibility to interupt solver after analyze of info
        ENDFUNCTION
        
        SUBROUTINE SET_NEW_TOLERANCE(A, tol_new, tol_old) 
            IMPORT DP
            CLASS(*), POINTER, INTENT(IN) :: A
            REAL(DP), INTENT(IN) ::tol_new
            REAL(DP), INTENT(OUT) ::tol_old
        ENDSUBROUTINE

    ENDINTERFACE

    PRIVATE:: DP

ENDMODULE
