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
    TYPE SEQ_FGMRES_DATA
        INTEGER::Depth
        TYPE (FGMRES_DATA),POINTER::solvers(:)
    ENDTYPE

    PROCEDURE (MatrixVectorMult),POINTER::null_operator=>NULL()
    PROCEDURE (InformAboutIteration),POINTER::null_inform=>NULL()

    PUBLIC:: SEQ_FGMRES_DATA
    PUBLIC:: INIT_SEQ_FGMRES,SET_OPERATORS,SEQ_FGMRES_SOLVE
    PUBLIC:: SET_DP_INSTANCE
    PUBLIC:: DELETE_SEQ_FGMRES
CONTAINS

    SUBROUTINE INIT_SEQ_FGMRES(solver,N,M,depth,params,l)
        TYPE(SEQ_FGMRES_DATA),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::N,depth,M(depth)
        TYPE(GMRES_PARAMETERS),INTENT(IN)::params
        INTEGER(C_INTPTR_T),INTENT(OUT),OPTIONAL::l
        TYPE(FGMRES_DATA),POINTER::gsolver
        INTEGER::I
        INTEGER(C_INTPTR_T)::length,full_length
        solver%Depth=depth
        ALLOCATE(solver%solvers(Depth))
        gsolver=>solver%solvers(Depth)
        CALL AllocateFGMRES(gsolver,N,M(depth),.FALSE.,full_length)
        gsolver%params=params
        gsolver%params%Maxit=1

        NULLIFY(solver%solvers(Depth)%FF%PrecondLeft)
#ifndef WRAP_VOID_POINTER
        NULLIFY(solver%solvers(Depth)%MLeft)
#else
        solver%solvers(Depth)%MLeft%C=>NULL()
#endif
        DO I=Depth-1,1,-1
            CALL  AllocateFGMRES(solver%solvers(I),N,&
                &M(I),.TRUE.,length)
            full_length=full_length+length
            solver%solvers(I)%FF%PrecondRight=>FGMRES_BASED_PRECONDITIONER
#ifndef WRAP_VOID_POINTER
            solver%solvers(I)%MRight=>solver%solvers(I+1)
            NULLIFY(solver%solvers(I)%MLeft)
#else
            solver%solvers(I)%MRight%C=>solver%solvers(I+1)
            NULLIFY(solver%solvers(I)%MLeft%C)
#endif
            NULLIFY(solver%solvers(I)%FF%PrecondLeft)
            solver%solvers(I)%params=params
            solver%solvers(I)%params%MaxIt=1
        ENDDO
        solver%solvers(1)%params%MaxIt=params%MaxIt
        IF (PRESENT(l)) l=full_length
    ENDSUBROUTINE

    SUBROUTINE SET_OPERATORS(solver,apply,dp,inform_proc,A)
        TYPE(SEQ_FGMRES_DATA),INTENT(INOUT)::solver
        PROCEDURE(MatrixVectorMult),POINTER,INTENT(IN)::apply
        PROCEDURE(MANYDOTPRODUCTS),POINTER,INTENT(IN)::dp
        PROCEDURE (InformAboutIteration),POINTER,INTENT(IN)::Inform_proc
#ifndef WRAP_VOID_POINTER
        CLASS(*), POINTER, INTENT(IN)::A
#else
       TYPE (VOID_WRAPPER), INTENT(IN) :: A
#endif
        TYPE(FGMRES_DATA), POINTER::gsolver
        INTEGER::I,Depth
#ifndef WRAP_VOID_POINTER
        CLASS(*), POINTER :: TMP
        NULLIFY(TMP)
#else
       TYPE (VOID_WRAPPER) :: TMP
        NULLIFY(TMP%C)
#endif
        Depth=solver%Depth
        gsolver=>solver%solvers(Depth)
        CALL Set_FGMRES_Operators(gsolver,apply,null_operator,&
            &null_operator,dp,null_inform,&
            &A, TMP, TMP)

        DO I=solver%Depth-1,1,-1
            solver%solvers(I)%FF%ApplyOperator=>apply
            NULLIFY(solver%solvers(I)%FF%PrecondLeft)
#ifndef WRAP_VOID_POINTER
            solver%solvers(I)%A=>A
            NULLIFY(solver%solvers(I)%MLeft)
#else
            solver%solvers(I)%A%C=>A%C
            solver%solvers(I)%MLeft%C=>NULL()
#endif
            solver%solvers(I)%FF%MANYDP=>dp
            solver%solvers(I)%FF%Inform=>null_inform
        ENDDO
        solver%solvers(1)%FF%Inform=>Inform_proc
    ENDSUBROUTINE

    SUBROUTINE SET_RIGHT_PRECONDTIONER(solver,precond_right, M2)
        TYPE(SEQ_FGMRES_DATA),INTENT(IN)::solver
        PROCEDURE(MatrixVectorMult),POINTER,INTENT(IN)::precond_right
        CLASS(*), POINTER, INTENT(INOUT)::M2
        TYPE(FGMRES_DATA),POINTER::gsolver
        INTEGER::Depth
        Depth=solver%Depth
        gsolver=>solver%solvers(Depth)
        IF (.NOT. ASSOCIATED(precond_right))&
            NULLIFY(gsolver%FF%PrecondRight)
#ifndef WRAP_VOID_POINTER
        gsolver%Mright=>M2
#else
        gsolver%Mright%C=>M2
#endif
    ENDSUBROUTINE

    SUBROUTINE SET_LEFT_PRECONDITIONER(solver,precond_left, M1)
        TYPE(SEQ_FGMRES_DATA),INTENT(INOUT)::solver
        PROCEDURE(MatrixVectorMult),POINTER,INTENT(IN)::precond_left
        CLASS(*), POINTER, INTENT(INOUT)::M1
        INTEGER::I

        DO I=solver%Depth,1,-1
            solver%solvers(I)%FF%PrecondLeft=>precond_left
            IF (.NOT. ASSOCIATED(precond_left))&
                NULLIFY(solver%solvers(I)%FF%PrecondLeft)
#ifndef WRAP_VOID_POINTER
            solver%solvers(I)%MLeft=>M1
#else
            solver%solvers(I)%MLeft%C=>M1
#endif
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SET_DP_INSTANCE(solver,dpinstance)
        TYPE(SEQ_FGMRES_DATA),INTENT(INOUT)::solver
#ifndef WRAP_VOID_POINTER
        CLASS(*), POINTER, INTENT(IN)::dpinstance
#else
            TYPE(VOID_WRAPPER), INTENT(IN) :: dpinstance
#endif
        INTEGER::I,Depth
        Depth=solver%Depth
        DO I=1,Depth
#ifndef WRAP_VOID_POINTER
            solver%solvers(I)%dpinstance=>dpinstance
#else
            solver%solvers(I)%dpinstance%C=>dpinstance%C
#endif
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE SEQ_FGMRES_SOLVE(solver,x,x0,b,info)
        TYPE(SEQ_FGMRES_DATA),INTENT(INOUT)::solver
        COMPLEX(REALPARM),INTENT(INOUT):: x(solver%solvers(1)%Nloc)
        COMPLEX(REALPARM),INTENT(IN)   :: x0(solver%solvers(1)%Nloc)
        COMPLEX(REALPARM),INTENT(IN)   :: b(solver%solvers(1)%Nloc)
        TYPE(RESULT_INFO),INTENT(OUT)::info
        CALL GMRES_SOLVE(solver%solvers(1),x,x0,b,info)
    ENDSUBROUTINE

    SUBROUTINE DELETE_SEQ_FGMRES(solver)
        TYPE(SEQ_FGMRES_DATA),INTENT(INOUT)::solver
        INTEGER::I
        DO I=solver%Depth,1,-1
            CALL DeallocateFGMRES(solver%solvers(I))
        ENDDO
        DEALLOCATE(solver%solvers)
        solver%Depth=-1
    ENDSUBROUTINE

#ifndef WRAP_VOID_POINTER
    RECURSIVE    SUBROUTINE FGMRES_BASED_PRECONDITIONER(solver,v_in,v_out)
        CLASS(*), POINTER, INTENT(INOUT) :: solver
        COMPLEX(REALPARM),INTENT(IN)::v_in(:)
        COMPLEX(REALPARM),INTENT(INOUT)::v_out(:)
        TYPE(RESULT_INFO)::info
        SELECT TYPE(solver)
        TYPE IS (FGMRES_DATA)
            CALL GMRES_SOLVE(solver,v_out,v_in,v_in,info)
        ENDSELECT
    ENDSUBROUTINE
#else
    RECURSIVE    SUBROUTINE FGMRES_BASED_PRECONDITIONER(solver,v_in,v_out)
	TYPE(VOID_WRAPPER), INTENT(IN) :: solver
        COMPLEX(REALPARM),INTENT(IN)::v_in(:)
        COMPLEX(REALPARM),INTENT(INOUT)::v_out(:)
        TYPE(RESULT_INFO)::info
        CLASS(*), POINTER :: ptr
        ptr=>solver%C
        SELECT TYPE(ptr)
        TYPE IS (FGMRES_DATA)
            CALL GMRES_SOLVE(ptr,v_out,v_in,v_in,info)
        ENDSELECT
    ENDSUBROUTINE
#endif
ENDMODULE
