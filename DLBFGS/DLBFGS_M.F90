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
    
    INTEGER, PARAMETER :: NO_DATA = -1
    
    TYPE :: LBFGS_DATA_TYPE
        INTEGER :: L_mem, N_u, N_loc
        REAL(DP), ALLOCATABLE :: y(:,:), s(:,:)
        REAL(DP), ALLOCATABLE :: rho(:), alpha(:)
        REAL(DP), ALLOCATABLE  :: q(:), p(:)
        REAL(DP), ALLOCATABLE :: xk(:), gk(:)
        REAL(DP) :: f
        REAL(DP) :: gk_nrm=-R_ONE, p_nrm=-R_ONE, pg=R_ZERO, theta=HUGE(R_ONE)
        INTEGER :: K=NO_DATA
        PROCEDURE( MULT_INV_HESSIAN_SUB), POINTER, NOPASS :: Mult_H=>NULL()
        PROCEDURE( CALC_DOT_PRODUCT_SUB), POINTER, NOPASS :: CALC_DP=>NULL()
        CLASS(*), POINTER :: A
        REAL(DP) :: alpha0=R_ONE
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
    PUBLIC :: CALC_SEARCH_DIRECTION, CALC_DP_PG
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
            lbfgs%L_mem = L_mem
            lbfgs%N_u = N_u
            lbfgs%N_loc = N_loc
            lbfgs%Mult_H => NULL()
            lbfgs%CALC_DP => NULL()
            lbfgs%A => NULL()
            lbfgs%K = NO_DATA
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
            REAL(DP) :: a, y2, s2, b
            INTEGER :: J
            REAL(DP), PARAMETER :: COS_TH=0.00001_DP
            REAL(DP), PARAMETER :: ZERO_STEP=1e-10_DP
            LOGICAL :: upd
            IF (lbfgs%K == NO_DATA) THEN
                CALL SET_X_GRAG(lbfgs, x, g, f)
                IF (PRESENT(g_nrm)) g_nrm=lbfgs%gk_nrm
                lbfgs%K=0
                RETURN
            ENDIF
            J=MODULO(lbfgs%K, lbfgs%L_mem)
            lbfgs%s(:, J)=x-lbfgs%xk
            lbfgs%y(:, J)=g-lbfgs%gk
            CALL lbfgs%CALC_DP(lbfgs%y(:,J), lbfgs%s(:,J), a,  lbfgs%A)
            CALL lbfgs%CALC_DP(lbfgs%y(:,J), lbfgs%y(:,J), y2,  lbfgs%A)
            CALL lbfgs%CALC_DP(lbfgs%s(:,J), lbfgs%s(:,J), s2,  lbfgs%A)
            upd=s2 > ZERO_STEP .AND. y2 > ZERO_STEP .AND. a  > ZERO_STEP
            b=a/SQRT(y2*s2)
            upd=upd .AND. b > COS_TH
            IF ( upd  ) THEN
                lbfgs%K=lbfgs%K+1
                lbfgs%rho(J)=R_ONE/a
            ENDIF
            lbfgs%xk=x
            lbfgs%gk=g
            lbfgs%f=f
            CALL lbfgs%CALC_DP(g, g, lbfgs%gk_nrm,  lbfgs%A)
            lbfgs%gk_nrm=SQRT(lbfgs%gk_nrm)
            CALL SET_X_GRAG(lbfgs, x, g, f)
            IF (PRESENT(g_nrm)) g_nrm=lbfgs%gk_nrm
        ENDSUBROUTINE
        
        SUBROUTINE SET_X_GRAG(lbfgs, x, g, f)
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            REAL(DP), INTENT(IN) :: x(:), g(:)
            REAL(DP), INTENT(IN) :: f
            lbfgs%xk=x
            lbfgs%gk=g
            lbfgs%f=f
            CALL lbfgs%CALC_DP(g, g, lbfgs%gk_nrm,  lbfgs%A)
            lbfgs%gk_nrm=SQRT(lbfgs%gk_nrm)
        ENDSUBROUTINE


        RECURSIVE SUBROUTINE CALC_SEARCH_DIRECTION(lbfgs,  p_out, force_sc, q0)
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            REAL(DP), INTENT(INOUT) :: p_out(:)
            LOGICAL, INTENT(IN) :: force_sc
            REAL(DP), INTENT(IN), OPTIONAL :: q0(:)
            REAL(DP) :: tmp
            INTEGER :: I, J, N1
            LOGICAL :: use_H0_sub, use_sc
            REAL(DP) :: q_nrm, p_nrm, pq
            REAL(DP), PARAMETER :: COS_TH=0.00001_DP
            use_H0_sub=ASSOCIATED(lbfgs%Mult_H) .AND. .NOT. force_sc
            use_sc=.NOT. use_H0_sub
            IF (PRESENT(q0)) THEN
                lbfgs%q=-q0
            ELSE
                lbfgs%q=-lbfgs%gk
            ENDIF
            N1=MAX(0, lbfgs%K-lbfgs%L_mem)
            DO I=lbfgs%K-1, N1 , -1
                J=MODULO(I, lbfgs%L_mem)
                CALL lbfgs%CALC_DP(lbfgs%s(:,J), lbfgs%q, tmp,  lbfgs%A)
                lbfgs%alpha(J)=lbfgs%rho(J)*tmp
                lbfgs%q=lbfgs%q-lbfgs%alpha(J)*lbfgs%y(:, J)
            ENDDO

            IF (use_H0_sub) THEN
                J=0
                IF (lbfgs%K>0)  J=MODULO(lbfgs%K-1, lbfgs%L_mem)
                CALL lbfgs%Mult_H(lbfgs%A,&
                    lbfgs%s(:,J), lbfgs%y(:,J),&
                    lbfgs%q, p_out)
                CALL lbfgs%CALC_DP(lbfgs%q, lbfgs%q, q_nrm,  lbfgs%A)
                CALL lbfgs%CALC_DP(p_out, p_out,  p_nrm,  lbfgs%A)
                CALL lbfgs%CALC_DP(p_out, lbfgs%q, pq,  lbfgs%A)
                tmp=pq/SQRT(q_nrm*p_nrm)
                use_sc= tmp <COS_TH
            ENDIF

            IF (use_sc) THEN
                IF (lbfgs%K>0) THEN
                    J=MODULO(lbfgs%K-1, lbfgs%L_mem)
                    CALL lbfgs%CALC_DP(lbfgs%y(:,J), lbfgs%y(:,J), tmp,  lbfgs%A)
                    tmp=R_ONE/lbfgs%rho(J)/tmp
                    p_out=tmp*lbfgs%q
                ELSE
                    p_out=lbfgs%q
                ENDIF
            ENDIF

            DO I=N1, lbfgs%K-1
                J=MODULO(I, lbfgs%L_mem)
                CALL lbfgs%CALC_DP(lbfgs%y(:,J), p_out, tmp,  lbfgs%A)
                tmp=tmp*lbfgs%rho(J)
                p_out=p_out+lbfgs%s(:,J)*(lbfgs%alpha(J)-tmp)
            ENDDO
!#define cull_p
#ifdef cull_p
            CALL CULL_P(lbfgs, p_out)
#endif
            IF (PRESENT(q0)) THEN
                CALL CALC_DP_PG2(lbfgs,  p_out)
            ELSE
                CALL CALC_DP_PG(lbfgs,  p_out)
            ENDIF
            lbfgs%p=p_out
        ENDSUBROUTINE
        
        SUBROUTINE CALC_DP_PG(lbfgs,  p_out)
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            REAL(DP), INTENT(INOUT) :: p_out(:)
            REAL(DP) :: COS_TH=0.00001_DP

            CALL lbfgs%CALC_DP(p_out, p_out, lbfgs%p_nrm,  lbfgs%A)
            lbfgs%p_nrm=SQRT(lbfgs%p_nrm)
            CALL lbfgs%CALC_DP(p_out, lbfgs%gk, lbfgs%pg,  lbfgs%A)

            lbfgs%theta=-lbfgs%pg/lbfgs%p_nrm/lbfgs%gk_nrm
           IF (lbfgs%theta < COS_TH) THEN
               p_out=-lbfgs%gk
               lbfgs%theta=-1e3_DP
               CALL lbfgs%CALC_DP(p_out, p_out, lbfgs%p_nrm,  lbfgs%A)
               lbfgs%p_nrm=SQRT(lbfgs%p_nrm)
               CALL lbfgs%CALC_DP(p_out, lbfgs%gk, lbfgs%pg,  lbfgs%A)
           ELSE
                lbfgs%theta=MIN(lbfgs%theta, R_ONE)
                lbfgs%theta=MAX(lbfgs%theta, -R_ONE)
                lbfgs%theta=ACOS(lbfgs%theta)/PI*180.0_DP
            ENDIF
        ENDSUBROUTINE
        
        SUBROUTINE CALC_DP_PG2(lbfgs,  p_out)
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            REAL(DP), INTENT(INOUT) :: p_out(:)

            CALL lbfgs%CALC_DP(p_out, p_out, lbfgs%p_nrm,  lbfgs%A)
            lbfgs%p_nrm=SQRT(lbfgs%p_nrm)
            CALL lbfgs%CALC_DP(p_out, lbfgs%gk, lbfgs%pg,  lbfgs%A)

            lbfgs%theta=-lbfgs%pg/lbfgs%p_nrm/lbfgs%gk_nrm
            lbfgs%theta=MIN(lbfgs%theta, R_ONE)
            lbfgs%theta=MAX(lbfgs%theta, -R_ONE)
            lbfgs%theta=ACOS(lbfgs%theta)/PI*180.0_DP
        ENDSUBROUTINE

        SUBROUTINE CULL_P(lbfgs, p)
            TYPE (LBFGS_DATA_TYPE), INTENT(INOUT) :: lbfgs
            REAL(DP), INTENT(INOUT) :: p(:)
            REAL(DP) :: p_av, x, y
            INTEGER :: I
            REAL(DP), PARAMETER :: TH=2.0_DP
            CALL lbfgs%CALC_DP(p, p, lbfgs%p_nrm,  lbfgs%A)
            lbfgs%p_nrm=SQRT(lbfgs%p_nrm)
            p_av=lbfgs%p_nrm/SQRT(REAL(lbfgs%N_u, DP))
            p_av=p_av*TH
            DO I=1, SIZE(p)
                y=ABS(p(I))
                x=MIN(y, p_av)
                p(I)=SIGN(x, p(I))
            ENDDO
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
