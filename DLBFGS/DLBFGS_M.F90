MODULE  DISTRIBUTED_LBFGS_MODULE
    USE, INTRINSIC :: iso_c_binding

    IMPLICIT NONE
    PRIVATE

    INTEGER, PARAMETER ::DP = SELECTED_REAL_KIND(15)

    REAL(DP), PARAMETER :: R_ZERO=0.0_DP
    REAL(DP), PARAMETER :: R_ONE=1.0_DP

    REAL(DP), PARAMETER:: PI =3.1415926535897932384626433832795029_DP 
    INTEGER, PARAMETER::CONVERGED=1
    INTEGER, PARAMETER::NON_CONVERGED=-1

    INTEGER, PARAMETER::INTERUPTED=-3
    
    TYPE :: LBFGS_DATA_TYPE
        INTEGER :: L_mem, N_u, N_loc
        REAL(DP), ALLOCATABLE :: y(:,:), s(:,:)
        REAL(DP), ALLOCATABLE :: rho(:), alpha(:)
        REAL(DP), ALLOCATABLE  :: q(:), p(:)
        REAL(DP), ALLOCATABLE :: xk(:), gk(:)
        REAL(DP) :: f
        REAL(DP) :: gk_nrm=-R_ONE, p_nrm=-R_ONE, pg=R_ZERO, theta=HUGE(R_ONE)
        INTEGER :: K=0
        PROCEDURE( MULT_INV_HESSIAN_SUB), POINTER, NOPASS :: Mult_H=>NULL()
        PROCEDURE( CALC_DOT_PRODUCT_SUB), POINTER, NOPASS :: CALC_DP=>NULL()
        CLASS(*), POINTER :: A
    ENDTYPE

    INTERFACE

        SUBROUTINE MULT_INV_HESSIAN_SUB(H, s, y, v_in, v_out)
            IMPORT DP
            CLASS(*), POINTER, INTENT(IN) :: H
            REAL(DP), INTENT(IN) :: s(:), y(:)
            REAL(DP), INTENT(IN)::v_in(:)
            REAL(DP), INTENT(INOUT)::v_out(:)
        ENDSUBROUTINE

        SUBROUTINE CALC_DOT_PRODUCT_SUB(a, b, res, func_inst)
            IMPORT  DP
            REAL(DP), INTENT(IN):: a(:), b(:)
            REAL(DP),  INTENT(OUT):: res
            CLASS(*), POINTER, INTENT(IN) :: func_inst
        ENDSUBROUTINE

        SUBROUTINE STORE_LBFGS_TO_DISK_SUB( dlbfgs )
            IMPORT LBFGS_DATA_TYPE
            TYPE(LBFGS_DATA_TYPE ), INTENT(IN) :: dlbfgs
        ENDSUBROUTINE

    ENDINTERFACE



    PUBLIC :: LBFGS_DATA_TYPE
    PUBLIC :: INITIATE_LBFGS, ALLOCATE_LBFGS_ARRAYS
    PUBLIC :: UPDATE_LBFGS_MEM
    PUBLIC :: CALC_SEARCH_DIRECTION 
    PUBLIC :: SIMPLE_DOT_PRODUCT
    PUBLIC :: SIMPLE_MULT_INV_HESSIAN
    
    PUBLIC :: MULT_INV_HESSIAN_SUB
    PUBLIC :: CALC_DOT_PRODUCT_SUB
    PUBLIC :: STORE_LBFGS_TO_DISK_SUB
    CONTAINS

        SUBROUTINE INITIATE_LBFGS(L_mem, N_u, N_loc, pH, pDP, pA, lbfgs)
            INTEGER, INTENT(IN) :: L_mem, N_u, N_loc
            PROCEDURE( MULT_INV_HESSIAN_SUB), POINTER, INTENT(IN) :: pH
            PROCEDURE( CALC_DOT_PRODUCT_SUB), POINTER, INTENT(IN) :: pDP
            CLASS(*), POINTER, INTENT(IN) :: pA
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            CALL ALLOCATE_LBFGS_ARRAYS(L_mem, N_u, N_loc, lbfgs)
            lbfgs%Mult_H=>pH
            lbfgs%CALC_DP=>pDP
            lbfgs%A=>pA
        ENDSUBROUTINE

        SUBROUTINE ALLOCATE_LBFGS_ARRAYS(L_mem, N_u, N_loc, lbfgs)
            INTEGER, INTENT(IN) :: L_mem, N_u, N_loc
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            lbfgs%L_mem=L_mem
            lbfgs%N_u=N_u
            lbfgs%N_loc=N_loc
            lbfgs%Mult_H=>NULL()
            lbfgs%CALC_DP=>NULL()
            lbfgs%A=>NULL()
            lbfgs%K=0
            ALLOCATE(lbfgs%y(N_loc, 0:L_mem-1))
            ALLOCATE(lbfgs%s(N_loc, 0:L_mem-1))
            ALLOCATE(lbfgs%rho(0:L_mem-1), lbfgs%alpha(0:L_mem-1))
            ALLOCATE(lbfgs%q(N_loc))
            ALLOCATE(lbfgs%p(N_loc))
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

        SUBROUTINE UPDATE_LBFGS_MEM(lbfgs, x, g, f, g_nrm)
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            REAL(DP), INTENT(IN) :: x(:), g(:)
            REAL(DP), INTENT(IN) :: f
            REAL(DP), INTENT(OUT), OPTIONAL :: g_nrm
            INTEGER :: J
            J=MODULO(lbfgs%K, lbfgs%L_mem)
            lbfgs%s(:, J)=x-lbfgs%xk
            lbfgs%y(:, J)=g-lbfgs%gk
            CALL lbfgs%CALC_DP(lbfgs%y(:,J), lbfgs%s(:,J), lbfgs%rho(J),  lbfgs%A)
            lbfgs%rho(J)=R_ONE/lbfgs%rho(J)
            lbfgs%xk=x
            lbfgs%gk=g
            lbfgs%K=lbfgs%K+1
            lbfgs%f=f
            CALL lbfgs%CALC_DP(g, g, lbfgs%gk_nrm,  lbfgs%A)
            lbfgs%gk_nrm=SQRT(lbfgs%gk_nrm)
            IF (PRESENT(g_nrm)) g_nrm=lbfgs%gk_nrm
        ENDSUBROUTINE


        SUBROUTINE CALC_SEARCH_DIRECTION(lbfgs,  p_out, force_simple)
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            REAL(DP), INTENT(INOUT) :: p_out(:)
            LOGICAL, INTENT(IN) :: force_simple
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

            IF (lbfgs%K>0) THEN
                J=MODULO(lbfgs%K-1, lbfgs%L_mem)

                IF (ASSOCIATED(lbfgs%Mult_H) .AND. .NOT. force_simple)  THEN
                    CALL lbfgs%Mult_H(lbfgs%A,&
                        lbfgs%s(:,J), lbfgs%y(:,J),&
                        lbfgs%q, p_out)
                ELSE
                    CALL lbfgs%CALC_DP(lbfgs%y(:,J), lbfgs%y(:,J), tmp,  lbfgs%A)
                    tmp=R_ONE/lbfgs%rho(J)/tmp
                    p_out=tmp*lbfgs%q
                ENDIF
            ELSEIF (ASSOCIATED(lbfgs%Mult_H) .AND. .NOT. force_simple)  THEN
                CALL lbfgs%Mult_H(lbfgs%A,&
                    lbfgs%s(:, 0), lbfgs%y(:, 0),&
                    lbfgs%q, p_out)
                CALL lbfgs%CALC_DP(lbfgs%gk, lbfgs%gk, lbfgs%gk_nrm,  lbfgs%A)
                lbfgs%gk_nrm=SQRT(lbfgs%gk_nrm)
            ELSE
                p_out=lbfgs%q
            ENDIF

            DO I=N1, lbfgs%K-1
                J=MODULO(I, lbfgs%L_mem)
                CALL lbfgs%CALC_DP(lbfgs%y(:,J), p_out, tmp,  lbfgs%A)
                tmp=tmp*lbfgs%rho(J)
                p_out=p_out+lbfgs%s(:,J)*(lbfgs%alpha(J)-tmp)
            ENDDO
            CALL lbfgs%CALC_DP(p_out, p_out, lbfgs%p_nrm,  lbfgs%A)
            lbfgs%p_nrm=SQRT(lbfgs%p_nrm)
            CALL lbfgs%CALC_DP(p_out, lbfgs%gk, lbfgs%pg,  lbfgs%A)

            lbfgs%theta=-lbfgs%pg/lbfgs%p_nrm/lbfgs%gk_nrm
            lbfgs%theta=MIN(lbfgs%theta, R_ONE)
            lbfgs%theta=MAX(lbfgs%theta, -R_ONE)
            lbfgs%theta=ACOS(lbfgs%theta)/PI*180.0_DP
            lbfgs%p=p_out
        ENDSUBROUTINE

        SUBROUTINE SIMPLE_DOT_PRODUCT(a, b, res, func_inst)
            REAL(DP), INTENT(IN):: a(:), b(:)
            REAL(DP),  INTENT(OUT):: res
            CLASS(*), POINTER, INTENT(IN) :: func_inst
            res=DOT_PRODUCT(a, b)
        ENDSUBROUTINE

        SUBROUTINE SIMPLE_MULT_INV_HESSIAN(H, s, y, v_in, v_out)
            CLASS(*), POINTER, INTENT(IN) :: H
            REAL(DP), INTENT(IN) :: s(:), y(:)
            REAL(DP), INTENT(IN)::v_in(:)
            REAL(DP), INTENT(INOUT)::v_out(:)
            REAL(DP) :: tmp1, tmp2
            tmp1=DOT_PRODUCT(y,y)
            tmp2=DOT_PRODUCT(y,s)
            v_out=v_in*tmp2/tmp1
        ENDSUBROUTINE
ENDMODULE
