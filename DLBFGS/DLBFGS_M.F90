MODULE  DISTRIBUTED_LBFGS_MODULE
    USE, INTRINSIC :: iso_c_binding

    IMPLICIT NONE
    PRIVATE

    INTEGER, PARAMETER ::DP = SELECTED_REAL_KIND(15)

    REAL(DP), PARAMETER :: R_ZERO=0.0_DP
    REAL(DP), PARAMETER :: R_ONE=1.0_DP

    INTEGER, PARAMETER::CONVERGED=1
    INTEGER, PARAMETER::NON_CONVERGED=-1

    INTEGER, PARAMETER::INTERUPTED=-3

    INTERFACE

        SUBROUTINE MULT_INV_HESSIAN_SUB(H, v_in, v_out)
            IMPORT DP
            CLASS(*), POINTER, INTENT(IN) :: H
            REAL(DP),INTENT(IN)::v_in(:)
            REAL(DP),INTENT(INOUT)::v_out(:)
        ENDSUBROUTINE

        SUBROUTINE CALC_DOT_PRODUCT_SUB(a, b, res, func_inst)
            IMPORT  DP
            REAL(DP), INTENT(IN):: a(:), b(:)
            REAL(DP),  INTENT(OUT):: res
            CLASS(*), POINTER, INTENT(IN) :: func_inst
        ENDSUBROUTINE

    ENDINTERFACE


    TYPE :: LBFGS_DATA_TYPE
        INTEGER :: L_mem, N_u, N_loc
        REAL(DP), ALLOCATABLE :: y(:,:), s(:,:)
        REAL(DP), ALLOCATABLE :: rho(:), alpha(:)
        REAL(DP), ALLOCATABLE  :: q(:)
        REAL(DP), ALLOCATABLE :: xk(:), gk(:)
        INTEGER :: K=0
        PROCEDURE( MULT_INV_HESSIAN_SUB), POINTER, NOPASS :: Mult_H=>NULL()
        PROCEDURE( CALC_DOT_PRODUCT_SUB), POINTER, NOPASS :: CALC_DP=>NULL()
        CLASS(*), POINTER :: A
    ENDTYPE

    PUBLIC :: LBFGS_DATA_TYPE
    PUBLIC :: INITIATE_LBFGS
    PUBLIC :: UPDATE_LBFGS_MEM
    PUBLIC :: CALC_SEARCH_DIRECTION 
    PUBLIC :: SIMPLE_DOT_PRODUCT
    
    PUBLIC :: MULT_INV_HESSIAN_SUB
    PUBLIC :: CALC_DOT_PRODUCT_SUB
    CONTAINS

        SUBROUTINE INITIATE_LBFGS(L_mem, N_u, N_loc, pH, pDP, pA, lbfgs)
            INTEGER, INTENT(IN) :: L_mem, N_u, N_loc
            PROCEDURE( MULT_INV_HESSIAN_SUB), POINTER, INTENT(IN) :: pH
            PROCEDURE( CALC_DOT_PRODUCT_SUB), POINTER, INTENT(IN) :: pDP
            CLASS(*), POINTER, INTENT(IN) :: pA
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            lbfgs%L_mem=L_mem
            lbfgs%N_u=N_u
            lbfgs%N_loc=N_loc
            lbfgs%Mult_H=>pH
            lbfgs%CALC_DP=>pDP
            lbfgs%A=>pA
            lbfgs%K=0
            ALLOCATE(lbfgs%y(N_loc, 0:L_mem-1))
            ALLOCATE(lbfgs%s(N_loc, 0:L_mem-1))
            ALLOCATE(lbfgs%rho(0:L_mem-1), lbfgs%alpha(0:L_mem-1))
            ALLOCATE(lbfgs%q(N_loc))
            ALLOCATE(lbfgs%xk(N_loc))
            ALLOCATE(lbfgs%gk(N_loc))
            lbfgs%y=R_ZERO    
            lbfgs%s=R_ZERO  
            lbfgs%rho=R_ZERO
            lbfgs%alpha=R_ZERO
            lbfgs%q=R_ZERO  
            lbfgs%xk=R_ZERO  
            lbfgs%gk=R_ZERO  
        ENDSUBROUTINE

        SUBROUTINE UPDATE_LBFGS_MEM(lbfgs, x, g)
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            REAL(DP), INTENT(IN) :: x(:), g(:)
            INTEGER :: J
            J=MODULO(lbfgs%K, lbfgs%L_mem)
            lbfgs%s(:, J)=x-lbfgs%xk
            lbfgs%y(:, J)=g-lbfgs%gk
            CALL lbfgs%CALC_DP(lbfgs%y(:,J), lbfgs%s(:,J), lbfgs%rho(J),  lbfgs%A)
            lbfgs%rho(J)=R_ONE/lbfgs%rho(J)
            lbfgs%xk=x
            lbfgs%gk=g
            lbfgs%K=lbfgs%K+1
        ENDSUBROUTINE


        SUBROUTINE CALC_SEARCH_DIRECTION(lbfgs,  p_out)
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            REAL(DP), INTENT(INOUT) :: p_out(:)
            REAL(DP) :: tmp
            INTEGER :: I, J, N1
            
            lbfgs%q=-lbfgs%gk
            N1=MAX(0, lbfgs%K-lbfgs%L_mem)
            DO I=lbfgs%K-1, N1 , -1
                J=MODULO(I, lbfgs%L_mem)
                CALL lbfgs%CALC_DP(lbfgs%s(:,J), lbfgs%q, tmp,  lbfgs%A)
                lbfgs%alpha(J)=lbfgs%rho(J)*tmp
                lbfgs%q=lbfgs%q-lbfgs%alpha(J)*lbfgs%y(:, J)
            ENDDO

            IF (ASSOCIATED(lbfgs%Mult_H)) THEN
                CALL lbfgs%Mult_H(lbfgs%A, lbfgs%q, p_out)
            ELSEIF (lbfgs%K>1) THEN
                J=MODULO(lbfgs%K-1, lbfgs%L_mem)
                CALL lbfgs%CALC_DP(lbfgs%y(:,J), lbfgs%y(:,J), tmp,  lbfgs%A)
                tmp=R_ONE/lbfgs%rho(J)/tmp
                p_out=tmp*lbfgs%q
            ENDIF

            DO I=N1, lbfgs%K-1
                J=MODULO(I, lbfgs%L_mem)
                CALL lbfgs%CALC_DP(lbfgs%y(:,J), p_out, tmp,  lbfgs%A)
                tmp=tmp*lbfgs%rho(J)
                p_out=p_out+lbfgs%s(:,J)*(lbfgs%alpha(J)-tmp)
            ENDDO
        ENDSUBROUTINE

        SUBROUTINE SIMPLE_DOT_PRODUCT(a, b, res, func_inst)
            REAL(DP), INTENT(IN):: a(:), b(:)
            REAL(DP),  INTENT(OUT):: res
            CLASS(*), POINTER, INTENT(IN) :: func_inst
            res=DOT_PRODUCT(a, b)
        ENDSUBROUTINE
ENDMODULE
