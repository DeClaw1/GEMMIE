!Copyright (c) 2016 Mikhail Kruglyakov 
!This file is part of GFGMRES.

!GFGMRES is free software: you can redistribute it and/or modify
!it under the terms of the GNU General Public License as published by
!the Free Software Foundation, either version 2 of the License.

!GFGMRES is distributed in the hope that it will be useful,
!but WITHOUT ANY WARRANTY; without even the implied warranty of
!MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!GNU General Public License for more details.

!You should have received a copy of the GNU General Public License
!along with GFGMRES.  If not, see <http://www.gnu.org/licenses/>.

MODULE SEQ_FGMRES
    USE UTILITIES, ONLY: REALPARM
    USE FGMRES
    USE FGMRES_INTERFACES
    IMPLICIT NONE        
    PRIVATE
    TYPE SEQ_FGMRES_DATA_CMPLX
        INTEGER::Depth
        TYPE (FGMRES_DATA_CMPLX),POINTER::solvers(:)
    ENDTYPE

    TYPE SEQ_FGMRES_DATA_REAL
        INTEGER::Depth
        TYPE (FGMRES_DATA_REAL),POINTER::solvers(:)
    ENDTYPE

    PROCEDURE (MATRIX_VECTOR_MULT_CMPLX),POINTER::null_operator_cmplx=>NULL()
    PROCEDURE (MATRIX_VECTOR_MULT_REAL),POINTER::null_operator_real=>NULL()
    PROCEDURE (InformAboutIteration),POINTER::null_inform=>NULL()

    INTERFACE INIT_SEQ_FGMRES
        MODULE PROCEDURE INIT_SEQ_FGMRES_CMPLX
        MODULE PROCEDURE INIT_SEQ_FGMRES_REAL
    ENDINTERFACE 

    INTERFACE SET_OPERATORS
        MODULE PROCEDURE SET_OPERATORS_CMPLX
        MODULE PROCEDURE SET_OPERATORS_REAL
    ENDINTERFACE 

    INTERFACE SEQ_FGMRES_SOLVE
        MODULE PROCEDURE SEQ_FGMRES_SOLVE_CMPLX
        MODULE PROCEDURE SEQ_FGMRES_SOLVE_REAL
    ENDINTERFACE 

    INTERFACE SET_DP_INSTANCE
        MODULE PROCEDURE SET_DP_INSTANCE_CMPLX
        MODULE PROCEDURE SET_DP_INSTANCE_REAL
    ENDINTERFACE 

    INTERFACE DELETE_SEQ_FGMRES
        MODULE PROCEDURE DELETE_SEQ_FGMRES_CMPLX
        MODULE PROCEDURE DELETE_SEQ_FGMRES_REAL
    ENDINTERFACE

    INTERFACE SET_MV_OPERATOR
        MODULE PROCEDURE SET_MV_OPERATOR_CMPLX
        MODULE PROCEDURE SET_MV_OPERATOR_REAL
    ENDINTERFACE 

    PUBLIC:: SEQ_FGMRES_DATA_CMPLX, SEQ_FGMRES_DATA_REAL
    PUBLIC:: INIT_SEQ_FGMRES, SET_OPERATORS, SEQ_FGMRES_SOLVE
    PUBLIC:: SET_DP_INSTANCE
    PUBLIC:: DELETE_SEQ_FGMRES
    PUBLIC :: SEQ_FGMRES_SOLVE_CMPLX, SEQ_FGMRES_SOLVE_REAL

    PUBLIC :: SET_MV_OPERATOR
CONTAINS

    SUBROUTINE INIT_SEQ_FGMRES_CMPLX(solver, N, M, depth, params, l)
        TYPE(SEQ_FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::N,depth,M(depth)
        TYPE(GMRES_PARAMETERS),INTENT(IN)::params
        INTEGER(C_INTPTR_T),INTENT(OUT),OPTIONAL::l
        TYPE(FGMRES_DATA_CMPLX),POINTER::gsolver
        INTEGER::I
        INTEGER(C_INTPTR_T)::length,full_length
        solver%Depth=depth
        ALLOCATE(solver%solvers(Depth))
        gsolver=>solver%solvers(Depth)
        CALL ALLOCATE_FGMRES(gsolver,N,M(depth),.FALSE.,full_length)
        gsolver%params=params
        gsolver%params%Maxit=1

        NULLIFY(solver%solvers(Depth)%FF%PrecondLeft)
        NULLIFY(solver%solvers(Depth)%MLeft)
        DO I=Depth-1,1,-1
            CALL  ALLOCATE_FGMRES(solver%solvers(I),N,&
                &M(I),.TRUE.,length)
            full_length=full_length+length
            solver%solvers(I)%FF%PrecondRight=>FGMRES_BASED_PRECONDITIONER_CMPLX
            solver%solvers(I)%MRight=>solver%solvers(I+1)
            NULLIFY(solver%solvers(I)%MLeft)
            NULLIFY(solver%solvers(I)%FF%PrecondLeft)
            solver%solvers(I)%params=params
            solver%solvers(I)%params%MaxIt=1
        ENDDO
        solver%solvers(1)%params%MaxIt=params%MaxIt
        IF (PRESENT(l)) l=full_length
    ENDSUBROUTINE

    SUBROUTINE INIT_SEQ_FGMRES_REAL(solver, N, M, depth, params, l)
        TYPE(SEQ_FGMRES_DATA_REAL),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::N,depth,M(depth)
        TYPE(GMRES_PARAMETERS),INTENT(IN)::params
        INTEGER(C_INTPTR_T),INTENT(OUT),OPTIONAL::l
        TYPE(FGMRES_DATA_REAL),POINTER::gsolver
        INTEGER::I
        INTEGER(C_INTPTR_T)::length,full_length
        solver%Depth=depth
        ALLOCATE(solver%solvers(Depth))
        gsolver=>solver%solvers(Depth)
        CALL ALLOCATE_FGMRES(gsolver,N,M(depth),.FALSE.,full_length)
        gsolver%params=params
        gsolver%params%Maxit=1

        NULLIFY(solver%solvers(Depth)%FF%PrecondLeft)
        NULLIFY(solver%solvers(Depth)%MLeft)
        DO I=Depth-1,1,-1
            CALL  ALLOCATE_FGMRES(solver%solvers(I),N,&
                &M(I),.TRUE.,length)
            full_length=full_length+length
            solver%solvers(I)%FF%PrecondRight=>FGMRES_BASED_PRECONDITIONER_REAL
            solver%solvers(I)%MRight=>solver%solvers(I+1)
            NULLIFY(solver%solvers(I)%MLeft)
            NULLIFY(solver%solvers(I)%FF%PrecondLeft)
            solver%solvers(I)%params=params
            solver%solvers(I)%params%MaxIt=1
        ENDDO
        solver%solvers(1)%params%MaxIt=params%MaxIt
        IF (PRESENT(l)) l=full_length
    ENDSUBROUTINE

    SUBROUTINE SET_OPERATORS_CMPLX(solver, apply, dp, inform_proc, A)
        TYPE(SEQ_FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        PROCEDURE(MATRIX_VECTOR_MULT_CMPLX),POINTER,INTENT(IN)::apply
        PROCEDURE(MANY_DOT_PRODUCTS_CMPLX),POINTER,INTENT(IN)::dp
        PROCEDURE (InformAboutIteration),POINTER,INTENT(IN)::Inform_proc
        CLASS(*), POINTER, INTENT(IN)::A
        TYPE(FGMRES_DATA_CMPLX), POINTER::gsolver
        INTEGER::I,Depth
        CLASS(*), POINTER :: TMP
        NULLIFY(TMP)
        Depth=solver%Depth
        gsolver=>solver%solvers(Depth)
        CALL Set_FGMRES_Operators(gsolver,apply,null_operator_cmplx,&
            &null_operator_cmplx, dp,null_inform,&
            &A, TMP, TMP)

        DO I=solver%Depth-1,1,-1
            CALL SET_MV_OPERATOR(solver, I, apply, A)

            NULLIFY(solver%solvers(I)%FF%PrecondLeft)
            NULLIFY(solver%solvers(I)%MLeft)
            solver%solvers(I)%FF%MANYDP=>dp
            solver%solvers(I)%FF%Inform=>null_inform
        ENDDO
        solver%solvers(1)%FF%Inform=>Inform_proc
    ENDSUBROUTINE

    SUBROUTINE SET_MV_OPERATOR_CMPLX(solver, K, apply, A)
        TYPE(SEQ_FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        INTEGER, INTENT(IN) :: K
        PROCEDURE(MATRIX_VECTOR_MULT_CMPLX),POINTER,INTENT(IN)::apply
        CLASS(*), POINTER, INTENT(IN)::A
        solver%solvers(K)%FF%ApplyOperator=>apply
        solver%solvers(K)%A=>A
    ENDSUBROUTINE

    SUBROUTINE SET_MV_OPERATOR_REAL(solver, K,  apply, A)
        TYPE(SEQ_FGMRES_DATA_REAL),INTENT(INOUT)::solver
        INTEGER, INTENT(IN) :: K
        PROCEDURE(MATRIX_VECTOR_MULT_REAL),POINTER,INTENT(IN)::apply
        CLASS(*), POINTER, INTENT(IN)::A
        solver%solvers(K)%FF%ApplyOperator=>apply
        solver%solvers(K)%A=>A
    ENDSUBROUTINE

    SUBROUTINE SET_OPERATORS_REAL(solver,apply,dp,inform_proc,A)
        TYPE(SEQ_FGMRES_DATA_REAL),INTENT(INOUT)::solver
        PROCEDURE(MATRIX_VECTOR_MULT_REAL),POINTER,INTENT(IN)::apply
        PROCEDURE(MANY_DOT_PRODUCTS_REAL),POINTER,INTENT(IN)::dp
        PROCEDURE (InformAboutIteration),POINTER,INTENT(IN)::Inform_proc
        CLASS(*), POINTER, INTENT(IN)::A
        TYPE(FGMRES_DATA_REAL), POINTER::gsolver
        INTEGER::I,Depth
        CLASS(*), POINTER :: TMP
        NULLIFY(TMP)
        Depth=solver%Depth
        gsolver=>solver%solvers(Depth)
        CALL Set_FGMRES_Operators(gsolver,apply,null_operator_real,&
            &null_operator_real, dp,null_inform,&
            &A, TMP, TMP)

        DO I=solver%Depth-1,1,-1
            CALL SET_MV_OPERATOR(solver, I, apply, A)
            
            NULLIFY(solver%solvers(I)%FF%PrecondLeft)
            NULLIFY(solver%solvers(I)%MLeft)
            solver%solvers(I)%FF%MANYDP=>dp
            solver%solvers(I)%FF%Inform=>null_inform
        ENDDO
        solver%solvers(1)%FF%Inform=>Inform_proc
    ENDSUBROUTINE


    SUBROUTINE SET_RIGHT_PRECONDTIONER_CMPLX(solver,precond_right, M2)
        TYPE(SEQ_FGMRES_DATA_CMPLX),INTENT(IN)::solver
        PROCEDURE(MATRIX_VECTOR_MULT_CMPLX),POINTER,INTENT(IN)::precond_right
        CLASS(*), POINTER, INTENT(INOUT)::M2
        TYPE(FGMRES_DATA_CMPLX),POINTER::gsolver
        INTEGER::Depth
        Depth=solver%Depth
        gsolver=>solver%solvers(Depth)
        IF (.NOT. ASSOCIATED(precond_right))&
            NULLIFY(gsolver%FF%PrecondRight)
        gsolver%Mright=>M2
    ENDSUBROUTINE

    SUBROUTINE SET_RIGHT_PRECONDTIONER_REAL(solver,precond_right, M2)
        TYPE(SEQ_FGMRES_DATA_REAL),INTENT(IN)::solver
        PROCEDURE(MATRIX_VECTOR_MULT_REAL),POINTER,INTENT(IN)::precond_right
        CLASS(*), POINTER, INTENT(INOUT)::M2
        TYPE(FGMRES_DATA_REAL),POINTER::gsolver
        INTEGER::Depth
        Depth=solver%Depth
        gsolver=>solver%solvers(Depth)
        IF (.NOT. ASSOCIATED(precond_right))&
            NULLIFY(gsolver%FF%PrecondRight)
        gsolver%Mright=>M2
    ENDSUBROUTINE

    SUBROUTINE SET_LEFT_PRECONDITIONER_CMPLX(solver,precond_left, M1)
        TYPE(SEQ_FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        PROCEDURE(MATRIX_VECTOR_MULT_CMPLX),POINTER,INTENT(IN)::precond_left
        CLASS(*), POINTER, INTENT(INOUT)::M1
        INTEGER::I

        DO I=solver%Depth,1,-1
            solver%solvers(I)%FF%PrecondLeft=>precond_left
            IF (.NOT. ASSOCIATED(precond_left))&
                NULLIFY(solver%solvers(I)%FF%PrecondLeft)
            solver%solvers(I)%MLeft=>M1
        ENDDO
    ENDSUBROUTINE
    SUBROUTINE SET_LEFT_PRECONDITIONER_REAL(solver,precond_left, M1)
        TYPE(SEQ_FGMRES_DATA_REAL),INTENT(INOUT)::solver
        PROCEDURE(MATRIX_VECTOR_MULT_REAL),POINTER,INTENT(IN)::precond_left
        CLASS(*), POINTER, INTENT(INOUT)::M1
        INTEGER::I

        DO I=solver%Depth,1,-1
            solver%solvers(I)%FF%PrecondLeft=>precond_left
            IF (.NOT. ASSOCIATED(precond_left))&
                NULLIFY(solver%solvers(I)%FF%PrecondLeft)
            solver%solvers(I)%MLeft=>M1
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SET_DP_INSTANCE_CMPLX(solver, dpinstance)
        TYPE(SEQ_FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        CLASS(*), POINTER, INTENT(IN)::dpinstance
        INTEGER::I,Depth
        Depth=solver%Depth
        DO I=1,Depth
            solver%solvers(I)%dpinstance=>dpinstance
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SET_DP_INSTANCE_REAL(solver, dpinstance)
        TYPE(SEQ_FGMRES_DATA_REAL),INTENT(INOUT)::solver
        CLASS(*), POINTER, INTENT(IN)::dpinstance
        INTEGER::I,Depth
        Depth=solver%Depth
        DO I=1,Depth
            solver%solvers(I)%dpinstance=>dpinstance
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SEQ_FGMRES_SOLVE_CMPLX(solver,x,x0,b,info)
        TYPE(SEQ_FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        COMPLEX(REALPARM),INTENT(INOUT):: x(solver%solvers(1)%Nloc)
        COMPLEX(REALPARM),INTENT(IN)   :: x0(solver%solvers(1)%Nloc)
        COMPLEX(REALPARM),INTENT(IN)   :: b(solver%solvers(1)%Nloc)
        TYPE(RESULT_INFO),INTENT(OUT)::info
        CALL GMRES_SOLVE(solver%solvers(1),x,x0,b,info)
    ENDSUBROUTINE

    SUBROUTINE SEQ_FGMRES_SOLVE_REAL(solver,x,x0,b,info)
        TYPE(SEQ_FGMRES_DATA_REAL),INTENT(INOUT)::solver
        REAL(REALPARM),INTENT(INOUT):: x(solver%solvers(1)%Nloc)
        REAL(REALPARM),INTENT(IN)   :: x0(solver%solvers(1)%Nloc)
        REAL(REALPARM),INTENT(IN)   :: b(solver%solvers(1)%Nloc)
        TYPE(RESULT_INFO),INTENT(OUT)::info
        CALL GMRES_SOLVE(solver%solvers(1),x,x0,b,info)
    ENDSUBROUTINE

    SUBROUTINE DELETE_SEQ_FGMRES_CMPLX(solver)
        TYPE(SEQ_FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        INTEGER::I
        DO I=solver%Depth,1,-1
            CALL DEALLOCATE_FGMRES(solver%solvers(I))
        ENDDO
        DEALLOCATE(solver%solvers)
        solver%Depth=-1
    ENDSUBROUTINE

    SUBROUTINE DELETE_SEQ_FGMRES_REAL(solver)
        TYPE(SEQ_FGMRES_DATA_REAL),INTENT(INOUT)::solver
        INTEGER::I
        DO I=solver%Depth,1,-1
            CALL DEALLOCATE_FGMRES(solver%solvers(I))
        ENDDO
        DEALLOCATE(solver%solvers)
        solver%Depth=-1
    ENDSUBROUTINE

    RECURSIVE    SUBROUTINE FGMRES_BASED_PRECONDITIONER_CMPLX(solver,v_in,v_out)
        CLASS(*), POINTER, INTENT(IN) :: solver
        COMPLEX(REALPARM),INTENT(IN)::v_in(:)
        COMPLEX(REALPARM),INTENT(INOUT)::v_out(:)
        TYPE(RESULT_INFO)::info
        SELECT TYPE(solver)
            TYPE IS (FGMRES_DATA_CMPLX)
                CALL GMRES_SOLVE(solver,v_out,v_in,v_in,info)
        ENDSELECT
    ENDSUBROUTINE

    RECURSIVE    SUBROUTINE FGMRES_BASED_PRECONDITIONER_REAL(solver,v_in,v_out)
        CLASS(*), POINTER, INTENT(IN) :: solver
        REAL(REALPARM),INTENT(IN)::v_in(:)
        REAL(REALPARM),INTENT(INOUT)::v_out(:)
        TYPE(RESULT_INFO)::info
        SELECT TYPE(solver)
            TYPE IS (FGMRES_DATA_REAL)
                CALL GMRES_SOLVE(solver,v_out,v_in,v_in,info)
        ENDSELECT
    ENDSUBROUTINE
ENDMODULE
