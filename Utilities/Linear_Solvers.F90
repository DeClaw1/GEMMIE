MODULE  LINEAR_SOLVERS
    USE PRECISION_CONTROL_MODULE
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    IMPLICIT NONE
    PRIVATE
      TYPE LAPACK_BANDED_MATRIX
          INTEGER :: N, ku, kl
          COMPLEX(DP), ALLOCATABLE::AB(:,:)
          COMPLEX(DP) :: lambda
      ENDTYPE
      PUBLIC:: SOLVE_BANDED_SYSTEM
CONTAINS
    SUBROUTINE SOLVE_BANDED_SYSTEM(ku, kl, AB, B)
      INTEGER, INTENT(IN) :: ku, kl
      COMPLEX(DP), INTENT(IN) ::AB(:,:)
      COMPLEX(DP), INTENT(INOUT) ::B(:)
      COMPLEX(DP)  ::X(SIZE(B))
      TYPE(SEQ_FGMRES_DATA)::seq_solver
      PROCEDURE (MatrixVectorMult),POINTER::Apply
      PROCEDURE (MatrixVectorMult),POINTER::Apply2
      PROCEDURE (MANYDOTPRODUCTS),POINTER::MANYDP
      PROCEDURE (InformAboutIteration),POINTER::InformMe
      TYPE(GMRES_PARAMETERS)::params
      TYPE(RESULT_INFO)::info
      TYPE (LAPACK_BANDED_MATRIX), TARGET ::M  
      COMPLEX(DP) :: X0(SIZE(B))
      TYPE(C_PTR):: pA
      INTEGER:: N, MM(1), Nloc
      N=SIZE(B)

      Apply=>APPLY_BANDED
      Apply2=>APPLY_BANDED_REG
      MANYDP=>CALC_DOT_PRODUCT
      InformMe=>Information
      params%MaxIt=1
      params%Tol=1e-8
      params%RESTART_RESIDUAL=.FALSE.

      MM(SIZE(MM))=N
      Nloc=N
      PRINT*, N
      CALL INIT_SEQ_FGMRES(seq_solver, Nloc, MM, SIZE(MM), params)

      ALLOCATE(M%AB(SIZE(AB,1),SIZE(AB,2)))
      M%AB=AB
      M%ku=ku
      M%kl=kl
      M%N=SIZE(B)
      pA=C_LOC(M)
#define regularization
#ifndef regularization
      CALL SET_OPERATORS(seq_solver,Apply,MANYDP,informMe,pA)


      X0=C_ZERO
      CALL SEQ_FGMRES_SOLVE(seq_solver, X, X0, B, info)
#else
      M%lambda=1d-12
      CALL SET_OPERATORS(seq_solver, Apply2, MANYDP, informMe, pA)
      X=B
      CALL APPLY_BANDED (pA, X, B)
      X0=C_ZERO
      CALL SEQ_FGMRES_SOLVE(seq_solver, X, X0, B, info)
#endif

      CALL DELETE_SEQ_FGMRES(seq_solver)
      B=X 
  ENDSUBROUTINE


    SUBROUTINE APPLY_BANDED (pA,v_in,v_out)
      TYPE(C_PTR),INTENT(IN)::pA
      COMPLEX(DP),INTENT(IN)::v_in(:)
      COMPLEX(DP),INTENT(INOUT)::v_out(:)
      TYPE(LAPACK_BANDED_MATRIX),POINTER::M
      INTEGER::K, N
      CALL C_F_POINTER(pA, M)
      K=SIZE(M%AB,1)
      N=M%N
      CALL ZGBMV( 'N', K, N, M%kl, M%ku, C_ONE, M%AB, K, v_in, &
          1, C_ZERO, v_out, 1)
    ENDSUBROUTINE


    SUBROUTINE APPLY_BANDED_REG (pA,v_in,v_out)
      TYPE(C_PTR),INTENT(IN)::pA
      COMPLEX(DP),INTENT(IN)::v_in(:)
      COMPLEX(DP),INTENT(INOUT)::v_out(:)
      TYPE(LAPACK_BANDED_MATRIX),POINTER::M
      COMPLEX(DP) ::TMP(SIZE(v_in))
      INTEGER::K, N
      CALL C_F_POINTER(pA, M)
      K=SIZE(M%AB,1)
      N=M%N
      CALL ZGBMV( 'N', K, N, M%kl, M%ku, C_ONE, M%AB, K, v_in, &
          1, C_ZERO, tmp, 1)
      v_out=v_in
      CALL ZGBMV( 'C', K, N, M%kl, M%ku, C_ONE, M%AB, K, tmp, &
          1, M%lambda, v_out, 1)
    ENDSUBROUTINE


    SUBROUTINE CALC_DOT_PRODUCT(Matrix,v,K,res,ptr)
      COMPLEX(DP),  INTENT(IN):: Matrix(:,:)
      COMPLEX(DP),  INTENT(IN):: v(:)
      INTEGER    , INTENT(IN):: K
      COMPLEX(DP),  INTENT(INOUT):: res(:)
      TYPE(C_PTR),INTENT(IN)::ptr
      INTEGER::N
      N=SIZE(v)
      CALL ZGEMV('C', N, K, C_ONE, Matrix, N, v, 1, C_ZERO, res, 1)

    ENDSUBROUTINE

      FUNCTION Information(info) RESULT(interp)
          TYPE(RESULT_INFO),INTENT(IN)::info
          INTEGER::interp
          CHARACTER(LEN=2048,KIND=C_CHAR)::message 
          WRITE (message,'(A, I7, A, ES10.3E3)') "FGMRES outer  iteration:", info%Iterations,&
              & " Arnoldy misfit: ", info%bea
 !         CALL Logger(message)
!            PRINT*, "%",  trim(message)
          interp=NOINTERUPT
      ENDFUNCTION

END MODULE  LINEAR_SOLVERS
