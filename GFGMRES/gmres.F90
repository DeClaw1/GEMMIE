MODULE FGMRES
    USE UTILITIES
    USE FGMRES_INTERFACES
    USE, INTRINSIC :: iso_c_binding
#define USE_GEMMIE_ALLOC

#ifdef USE_GEMMIE_ALLOC
    USE ALIGNED_MEMORY_MANAGER
#endif
    IMPLICIT NONE
    PRIVATE
    REAL(REALPARM):: RHS_ZERO_THRESHOLD=SQRT(TINY(1.0_REALPARM))
    INTEGER,PARAMETER:: NumberOfIGSIterations=3

    TYPE FUNCS_CONTAINER_CMPLX
        PROCEDURE (MATRIX_VECTOR_MULT_CMPLX),POINTER, NOPASS::ApplyOperator=>NULL()  
        PROCEDURE (MATRIX_VECTOR_MULT_CMPLX),POINTER, NOPASS::PrecondLeft =>NULL()
        PROCEDURE (MATRIX_VECTOR_MULT_CMPLX), POINTER, NOPASS::PrecondRight =>NULL()
        PROCEDURE (MANY_DOT_PRODUCTS_CMPLX), POINTER, NOPASS::MANYDP=>NULL()
        PROCEDURE (InformAboutIteration), POINTER, NOPASS::Inform=>NULL()
        PROCEDURE (SET_NEW_TOLERANCE), POINTER, NOPASS:: Set_Tolerance=>NULL()
    ENDTYPE

    TYPE FUNCS_CONTAINER_REAL
        PROCEDURE (MATRIX_VECTOR_MULT_REAL),POINTER, NOPASS::ApplyOperator=>NULL()  
        PROCEDURE (MATRIX_VECTOR_MULT_REAL),POINTER, NOPASS::PrecondLeft =>NULL()
        PROCEDURE (MATRIX_VECTOR_MULT_REAL), POINTER, NOPASS::PrecondRight =>NULL()
        PROCEDURE (MANY_DOT_PRODUCTS_REAL), POINTER, NOPASS::MANYDP=>NULL()
        PROCEDURE (InformAboutIteration), POINTER, NOPASS::Inform=>NULL()
        PROCEDURE (SET_NEW_TOLERANCE), POINTER, NOPASS:: Set_Tolerance=>NULL()
    ENDTYPE

    TYPE FGMRES_DATA_CMPLX
        LOGICAL::FLEX
        REAL(DP) :: adaptive_sc=10.0_DP
#ifdef USE_GEMMIE_ALLOC
        COMPLEX(REALPARM), POINTER :: x(:)
        COMPLEX(REALPARM), POINTER :: y(:)
        COMPLEX(REALPARM), POINTER :: r0(:)
        COMPLEX(REALPARM), POINTER :: w(:)
        COMPLEX(REALPARM), POINTER :: dotproducts(:)
        COMPLEX(REALPARM), POINTER :: KrylovBasis(:,:)
        COMPLEX(REALPARM), POINTER :: Hessenberg(:,:)
        COMPLEX(REALPARM), POINTER :: PrecondKrylovBasis(:,:)
        COMPLEX(REALPARM), POINTER :: GivensRotSin(:) 
        REAL(REALPARM), POINTER :: GivensRotCos(:)
#else
        COMPLEX(REALPARM), ALLOCATABLE :: x(:)
        COMPLEX(REALPARM), ALLOCATABLE :: y(:)
        COMPLEX(REALPARM), ALLOCATABLE :: r0(:)
        COMPLEX(REALPARM), ALLOCATABLE :: w(:)
        COMPLEX(REALPARM), ALLOCATABLE :: dotproducts(:)
        COMPLEX(REALPARM), ALLOCATABLE :: KrylovBasis(:,:)
        COMPLEX(REALPARM), ALLOCATABLE :: Hessenberg(:,:)
        COMPLEX(REALPARM), ALLOCATABLE :: PrecondKrylovBasis(:,:)
        COMPLEX(REALPARM), ALLOCATABLE :: GivensRotSin(:) 
        REAL(REALPARM), ALLOCATABLE :: GivensRotCos(:)
#endif
        INTEGER::Nloc
        INTEGER::BasisSize
        INTEGER::Iternum
        TYPE(GMRES_PARAMETERS)::params
        TYPE(RESULT_INFO)::info
        TYPE (FUNCS_CONTAINER_CMPLX ) :: FF
        
        CLASS(*), POINTER :: A
        CLASS(*), POINTER :: Mleft
        CLASS(*), POINTER :: Mright
        CLASS(*), POINTER ::dpinstance
    END TYPE

    TYPE FGMRES_DATA_REAL
        LOGICAL::FLEX
#ifdef USE_GEMMIE_ALLOC
        REAL(REALPARM),POINTER::x(:)
        REAL(REALPARM),POINTER::y(:)
        REAL(REALPARM),POINTER::r0(:)
        REAL(REALPARM),POINTER::w(:)
        REAL(REALPARM),POINTER::dotproducts(:)
        REAL(REALPARM),POINTER::KrylovBasis(:,:)
        REAL(REALPARM),POINTER::Hessenberg(:,:)
        REAL(REALPARM),POINTER::PrecondKrylovBasis(:,:)
        REAL(REALPARM),POINTER::GivensRotSin(:) 
        REAL(REALPARM),POINTER::GivensRotCos(:)
#else
        REAL(REALPARM),ALLOCATABLE::x(:)
        REAL(REALPARM),ALLOCATABLE::y(:)
        REAL(REALPARM),ALLOCATABLE::r0(:)
        REAL(REALPARM),ALLOCATABLE::w(:)
        REAL(REALPARM),ALLOCATABLE::dotproducts(:)
        REAL(REALPARM),ALLOCATABLE::KrylovBasis(:,:)
        REAL(REALPARM),ALLOCATABLE::Hessenberg(:,:)
        REAL(REALPARM),ALLOCATABLE::PrecondKrylovBasis(:,:)
        REAL(REALPARM),ALLOCATABLE::GivensRotSin(:) 
        REAL(REALPARM),ALLOCATABLE::GivensRotCos(:)
#endif
        INTEGER::Nloc
        INTEGER::BasisSize
        INTEGER::Iternum
        TYPE(GMRES_PARAMETERS)::params
        TYPE(RESULT_INFO)::info
        TYPE (FUNCS_CONTAINER_REAL ) :: FF
        
        CLASS(*), POINTER :: A
        CLASS(*), POINTER :: Mleft
        CLASS(*), POINTER :: Mright
        CLASS(*), POINTER ::dpinstance
    END TYPE

    INTERFACE ALLOCATE_FGMRES
        MODULE PROCEDURE ALLOCATE_FGMRES_CMPLX
        MODULE PROCEDURE ALLOCATE_FGMRES_REAL
    ENDINTERFACE

    INTERFACE SET_FGMRES_OPERATORS
        MODULE PROCEDURE SET_FGMRES_OPERATORS_CMPLX
        MODULE PROCEDURE SET_FGMRES_OPERATORS_REAL
    ENDINTERFACE

    INTERFACE CALCULATE_VECTOR_NORM
        MODULE PROCEDURE CalculateVectorNorm_CMPLX
        MODULE PROCEDURE CalculateVectorNorm_REAL
    ENDINTERFACE

    INTERFACE CALCULATEDOTPRODUCT
        MODULE PROCEDURE CalculateDotProduct_CMPLX
        MODULE PROCEDURE CalculateDotProduct_REAL
    ENDINTERFACE

    INTERFACE INFORM
        MODULE PROCEDURE Inform_CMPLX
        MODULE PROCEDURE Inform_REAL
    ENDINTERFACE

    INTERFACE ApplyOperator
        MODULE PROCEDURE ApplyOperator_CMPLX
        MODULE PROCEDURE ApplyOperator_REAL
    ENDINTERFACE

    INTERFACE ApplyLeftPreconditioner
        MODULE PROCEDURE ApplyLeftPreconditioner_CMPLX
        MODULE PROCEDURE ApplyLeftPreconditioner_REAL
    ENDINTERFACE

    INTERFACE ApplyRightPreconditioner
        MODULE PROCEDURE ApplyRightPreconditioner_CMPLX
        MODULE PROCEDURE ApplyRightPreconditioner_REAL
    ENDINTERFACE

    INTERFACE MAIN_GMRES_LOOP
        MODULE PROCEDURE MAIN_GMRES_LOOP_CMPLX
        MODULE PROCEDURE MAIN_GMRES_LOOP_REAL
    ENDINTERFACE

    INTERFACE UPDATE_KRYLOV_SUBSPACE
        MODULE PROCEDURE UPDATE_KRYLOV_SUBSPACE_CMPLX
        MODULE PROCEDURE UPDATE_KRYLOV_SUBSPACE_REAL
    ENDINTERFACE

    INTERFACE APPLY_GIVENS_ROTATIONS
        MODULE PROCEDURE APPLY_GIVENS_ROTATIONS_CMPLX
        MODULE PROCEDURE APPLY_GIVENS_ROTATIONS_REAL
    ENDINTERFACE

    INTERFACE PREPARATIONS_FOR_RESTART
        MODULE PROCEDURE PREPARATIONS_FOR_RESTART_CMPLX
        MODULE PROCEDURE PREPARATIONS_FOR_RESTART_REAL
    ENDINTERFACE

    INTERFACE CONSTRUCT_CURRENT_SOLUTION
        MODULE PROCEDURE ConstructCurrentSolution_CMPLX
        MODULE PROCEDURE ConstructCurrentSolution_REAL
    ENDINTERFACE

    INTERFACE GMRES_FINALIZATION
        MODULE PROCEDURE GMRES_FINALIZATION_CMPLX
        MODULE PROCEDURE GMRES_FINALIZATION_REAL
    ENDINTERFACE

    INTERFACE CalculateSolutionProjectionToKrylovSubspace
        MODULE PROCEDURE CalculateSolutionProjectionToKrylovSubspace_CMPLX
        MODULE PROCEDURE CalculateSolutionProjectionToKrylovSubspace_REAL
    ENDINTERFACE

    INTERFACE GMRES_SOLVE
        MODULE PROCEDURE GMRES_SOLVE_CMPLX 
        MODULE PROCEDURE GMRES_SOLVE_REAL 
    ENDINTERFACE

    INTERFACE DEALLOCATE_FGMRES
        MODULE PROCEDURE DeallocateFGMRES_CMPLX
        MODULE PROCEDURE DeallocateFGMRES_REAL
    ENDINTERFACE

    PUBLIC:: FGMRES_DATA_CMPLX, FGMRES_DATA_REAL
    PUBLIC :: ALLOCATE_FGMRES, SET_FGMRES_OPERATORS
    PUBLIC ::  GMRES_SOLVE,  DEALLOCATE_FGMRES
    PUBLIC :: RESULT_INFO
CONTAINS


    SUBROUTINE ALLOCATE_FGMRES_CMPLX(solver,n,m,flex,l)
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::n,m
        LOGICAL,OPTIONAL,INTENT(IN)::flex
        INTEGER(C_INTPTR_T),INTENT(OUT),OPTIONAL::l
        INTEGER(C_INTPTR_T)::length
        INTEGER(C_INTPTR_T):: m1, m2
        solver%Nloc=n
        solver%BasisSize=m
#ifdef USE_GEMMIE_ALLOC
        m1=m
        CALL ALLOCATE_GEMMIE_BUFFER(m1,  solver%dotproducts)
        m1=m+1
        CALL ALLOCATE_GEMMIE_BUFFER(m1, m1, solver%Hessenberg)
        m2=n
        CALL ALLOCATE_GEMMIE_BUFFER(m2, m1,  solver%KrylovBasis)
        m1=m
        CALL ALLOCATE_GEMMIE_BUFFER(m2, solver%x)
        CALL ALLOCATE_GEMMIE_BUFFER(m1, solver%y)
        CALL ALLOCATE_GEMMIE_BUFFER(m2, solver%w)
        CALL ALLOCATE_GEMMIE_BUFFER(m2, solver%r0)
        CALL ALLOCATE_GEMMIE_BUFFER(m1, solver%GivensRotCos)
        CALL ALLOCATE_GEMMIE_BUFFER(m1,  solver%GivensRotSin)
        solver%PrecondKrylovBasis=>NULL()
#else
        ALLOCATE(solver%dotproducts(m))
        ALLOCATE(solver%Hessenberg(m+1,m+1))
        ALLOCATE(solver%KrylovBasis(n,m+1))
        ALLOCATE(solver%x(n),solver%y(m),solver%w(n),solver%r0(n))
        ALLOCATE(solver%GivensRotCos(m),solver%GivensRotSin(m))
#endif
        solver%dotproducts=C_ZERO
        solver%Hessenberg=C_ZERO
        solver%KrylovBasis=C_ZERO
        solver%x=C_ZERO
        solver%y=C_ZERO
        solver%w=C_ZERO
        solver%w=C_ZERO
        solver%r0=C_ZERO
        solver%GivensRotSin=C_ZERO
        solver%GivensRotCos=R_ZERO

        length=4*m+(m+1)**2+n*(m+1)+3*n
        IF (PRESENT(flex)) THEN
            IF(flex .EQV. FLEXIBLE) THEN
#ifdef USE_GEMMIE_ALLOC
        m2=n
        m1=m
        CALL ALLOCATE_GEMMIE_BUFFER(m2, m1,  solver%PrecondKrylovBasis)
#else
                ALLOCATE(solver%PrecondKrylovBasis(n,m))
#endif
                solver%PrecondKrylovBasis=C_ZERO
                length=length+m*n
            ENDIF
            solver%FLEX=flex
        ELSE
            solver%FLEX=.NOT. FLEXIBLE
        ENDIF
        IF (PRESENT(l)) l=length
    ENDSUBROUTINE

    SUBROUTINE ALLOCATE_FGMRES_REAL(solver,n,m,flex,l)
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::n,m
        LOGICAL,OPTIONAL,INTENT(IN)::flex
        INTEGER(C_INTPTR_T),INTENT(OUT),OPTIONAL::l
        INTEGER(C_INTPTR_T)::length
        INTEGER(C_INTPTR_T):: m1, m2
        solver%Nloc=n
        solver%BasisSize=m
#ifdef USE_GEMMIE_ALLOC
        m1=m
        CALL ALLOCATE_GEMMIE_BUFFER(m1,  solver%dotproducts)
        m1=m+1
        CALL ALLOCATE_GEMMIE_BUFFER(m1, m1, solver%Hessenberg)
        m2=n
        CALL ALLOCATE_GEMMIE_BUFFER(m2, m1,  solver%KrylovBasis)
        m1=m
        CALL ALLOCATE_GEMMIE_BUFFER(m2, solver%x)
        CALL ALLOCATE_GEMMIE_BUFFER(m1, solver%y)
        CALL ALLOCATE_GEMMIE_BUFFER(m2, solver%w)
        CALL ALLOCATE_GEMMIE_BUFFER(m2, solver%r0)
        CALL ALLOCATE_GEMMIE_BUFFER(m1, solver%GivensRotCos)
        CALL ALLOCATE_GEMMIE_BUFFER(m1, solver%GivensRotSin)
        solver%PrecondKrylovBasis=>NULL()
#else
        ALLOCATE(solver%dotproducts(m))
        ALLOCATE(solver%Hessenberg(m+1,m+1))
        ALLOCATE(solver%KrylovBasis(n,m+1))
        ALLOCATE(solver%x(n),solver%y(m),solver%w(n),solver%r0(n))
        ALLOCATE(solver%GivensRotCos(m),solver%GivensRotSin(m))
#endif
        solver%dotproducts=R_ZERO
        solver%Hessenberg=R_ZERO
        solver%KrylovBasis=R_ZERO
        solver%x=R_ZERO
        solver%y=R_ZERO
        solver%w=R_ZERO
        solver%w=R_ZERO
        solver%r0=R_ZERO
        solver%GivensRotSin=R_ZERO
        solver%GivensRotCos=R_ZERO

        length=4*m+(m+1)**2+n*(m+1)+3*n
        IF (PRESENT(flex)) THEN
            IF(flex .EQV. FLEXIBLE) THEN
#ifdef USE_GEMMIE_ALLOC
        m2=n
        m1=m
        CALL ALLOCATE_GEMMIE_BUFFER(m2, m1,  solver%PrecondKrylovBasis)
#else
                ALLOCATE(solver%PrecondKrylovBasis(n,m))
#endif
                solver%PrecondKrylovBasis=R_ZERO
                length=length+m*n
            ENDIF
            solver%FLEX=flex
        ELSE
            solver%FLEX=.NOT. FLEXIBLE
        ENDIF
        IF (PRESENT(l)) l=length
    ENDSUBROUTINE

    SUBROUTINE SET_FGMRES_OPERATORS_CMPLX(solver,apply,precond_right,precond_left,dot_pr,inform_proc,A,M1,M2)
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        PROCEDURE(MATRIX_VECTOR_MULT_CMPLX), POINTER, INTENT(IN)::apply
        PROCEDURE(MATRIX_VECTOR_MULT_CMPLX), POINTER, INTENT(IN)::precond_right
        PROCEDURE(MATRIX_VECTOR_MULT_CMPLX), POINTER, INTENT(IN)::precond_left
        PROCEDURE(MANY_DOT_PRODUCTS_CMPLX),  POINTER, INTENT(IN)::dot_pr
        PROCEDURE (InformAboutIteration),    POINTER, INTENT(IN)::Inform_proc
        CLASS(*), POINTER, INTENT(IN) :: A, M1, M2
        
            solver%FF%ApplyOperator=>apply
        solver%FF%PrecondLeft=>precond_left
        solver%FF%PrecondRight=>precond_Right
        IF (.NOT. ASSOCIATED(precond_right)) NULLIFY(solver%FF%PrecondRight)
        IF (.NOT. ASSOCIATED(precond_left)) NULLIFY(solver%FF%PrecondLeft)
        solver%A=>A
        solver%MLeft=>M1
        solver%MRight=>M2
        NULLIFY(solver%dpinstance)
        solver%FF%MANYDP=>dot_pr
        solver%FF%Inform=>Inform_proc
        IF (.NOT. ASSOCIATED(Inform_proc)) NULLIFY(solver%FF%Inform)
    ENDSUBROUTINE

    SUBROUTINE SET_FGMRES_OPERATORS_REAL(solver,apply,precond_right,precond_left,dot_pr,inform_proc,A,M1,M2)
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
        PROCEDURE(MATRIX_VECTOR_MULT_REAL), POINTER, INTENT(IN)::apply
        PROCEDURE(MATRIX_VECTOR_MULT_REAL), POINTER, INTENT(IN)::precond_right
        PROCEDURE(MATRIX_VECTOR_MULT_REAL), POINTER, INTENT(IN)::precond_left
        PROCEDURE(MANY_DOT_PRODUCTS_REAL),  POINTER, INTENT(IN)::dot_pr
        PROCEDURE (InformAboutIteration),    POINTER, INTENT(IN)::Inform_proc
        CLASS(*), POINTER, INTENT(IN) :: A, M1, M2
        
            solver%FF%ApplyOperator=>apply
        solver%FF%PrecondLeft=>precond_left
        solver%FF%PrecondRight=>precond_Right
        IF (.NOT. ASSOCIATED(precond_right)) NULLIFY(solver%FF%PrecondRight)
        IF (.NOT. ASSOCIATED(precond_left)) NULLIFY(solver%FF%PrecondLeft)
        solver%A=>A
        solver%MLeft=>M1
        solver%MRight=>M2
        NULLIFY(solver%dpinstance)
        solver%FF%MANYDP=>dot_pr
        solver%FF%Inform=>Inform_proc
        IF (.NOT. ASSOCIATED(Inform_proc)) NULLIFY(solver%FF%Inform)
    ENDSUBROUTINE

    RECURSIVE   SUBROUTINE GMRES_SOLVE_CMPLX(solver,x,x0,b,info)
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        COMPLEX(REALPARM),INTENT(INOUT)::x(:)
        COMPLEX(REALPARM),INTENT(IN)::b(:),x0(:)
        TYPE(RESULT_INFO),INTENT(OUT)::info
        IF (SIZE(x)==solver%Nloc) THEN
            CALL GMRES_SOLVE_CMPLX_1(solver, x, x0, b, info)
        ELSE
            IF (SIZE(x) < solver%Nloc) THEN
                PRINT*, SIZE(x), solver%Nloc, solver%BasisSize, '???'
                STOP 555
            ENDIF
            CALL GMRES_SOLVE_CMPLX_1(solver, x(1:solver%Nloc), &
                x0(1:solver%Nloc), b(1:solver%Nloc), info)
            x(solver%Nloc+1:)=b(solver%Nloc+1:)
        ENDIF
    ENDSUBROUTINE
    
    RECURSIVE   SUBROUTINE GMRES_SOLVE_REAL(solver,x,x0,b,info)
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
        REAL(REALPARM), INTENT(INOUT) :: x(:)
        REAL(REALPARM), INTENT(IN) :: b(:), x0(:)
        TYPE(RESULT_INFO),INTENT(OUT)::info
        IF (SIZE(x)==solver%Nloc) THEN
            CALL GMRES_SOLVE_REAL_1(solver, x, x0, b, info)
        ELSE
            CALL GMRES_SOLVE_REAL_1(solver, x(1:solver%Nloc), &
                x0(1:solver%Nloc), b(1:solver%Nloc), info)
            x(solver%Nloc+1:)=b(solver%Nloc+1:)
        ENDIF
    ENDSUBROUTINE

    RECURSIVE   SUBROUTINE GMRES_SOLVE_CMPLX_1(solver,x,x0,b,info)
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        COMPLEX(REALPARM),INTENT(INOUT)::x(:)
        COMPLEX(REALPARM),INTENT(IN)::b(:),x0(:)
        TYPE(RESULT_INFO),INTENT(OUT)::info
        INTEGER :: Itnum,Iter
        REAL(REALPARM)::bn,sb,sPb
        REAL(REALPARM)::beta
        REAL(REALPARM)::be,bea
        INTEGER::I, jH
        INTEGER::N,M
        ASSOCIATE(&
                &r0=>solver%r0,&
                &w=>solver%w,&
                &KrylovBasis=>solver%KrylovBasis,&
                &Hessenberg=>solver%Hessenberg)

            Hessenberg=C_ZERO
            N=solver%Nloc
            M=solver%BasisSize
            solver%Iternum=0
            Itnum=0
            Iter=0
            be=-R_ONE
            bea=-R_ONE


            bn=CALCULATE_VECTOR_NORM(solver,b)
            IF (bn< RHS_ZERO_THRESHOLD) THEN
                x=C_ZERO
                info%stat=CONVERGED
                info%Iterations=0
                RETURN
            ENDIF
            !!!!!!!!!!!!---   Scales for preconditioned/unpreconditioned systems. Not!implemented
            sb=bn
            sPb=bn
            !!!!!!!!!!!!-----------------------!!!!!!!!!!!!!!!!!!!!!
            CALL ZCOPY(N,x0,ONE,x,ONE) 
            CALL ApplyOperator(solver,x0,r0)
            DO I=1,N
                r0(I)=b(I)-r0(I)
            ENDDO

            CALL ApplyLeftPreconditioner(solver,r0,w)
            beta=CALCULATE_VECTOR_NORM(solver,w)

            IF (beta/sb< solver%params%Tol) THEN
                info%stat=CONVERGED
                info%be=beta/sb
                info%Iterations=0
                RETURN
            ENDIF
            Iter=0

            DO 
                Hessenberg(1,M+1)=beta

                DO I=1,N
                    KrylovBasis(I,1)=w(I)/beta
                ENDDO
                DO I=1,M
                    Hessenberg(I+1,M+1)=C_ZERO
                ENDDO
                jH=1
                CALL MAIN_GMRES_LOOP(solver, bn, jH, bea)
                IF (bea<0) THEN
                    info=solver%info
                    info%stat=INTERUPTED
                    RETURN
                ELSEIF (bea <solver%params%Tol) THEN
                    CALL GMRES_FINALIZATION(solver,jH, sPb, b,x, be)
                    info%stat=solver%Info%stat
                    info%Iterations=solver%Iternum
                    info%be=be
                    info%bea=bea
                    RETURN
                ENDIF


                Iter=Iter+1

                IF (Iter >=solver%params%MaxIt) EXIT

                CALL PREPARATIONS_FOR_RESTART(solver, b, x, jH, beta)
            ENDDO
            CALL GMRES_FINALIZATION(solver,jH, sPb, b,x, be)
            info%bea=bea
            info%be=be
            info%Iterations=solver%Iternum
            info%stat=NON_CONVERGED
        END ASSOCIATE
    ENDSUBROUTINE

    RECURSIVE   SUBROUTINE GMRES_SOLVE_REAL_1(solver,x,x0,b,info)
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
        REAL(REALPARM),INTENT(INOUT)::x(:)
        REAL(REALPARM),INTENT(IN)::b(:),x0(:)
        TYPE(RESULT_INFO),INTENT(OUT)::info
        INTEGER :: Itnum,Iter
        REAL(REALPARM)::bn,sb,sPb
        REAL(REALPARM)::beta
        REAL(REALPARM)::be,bea
        INTEGER::I, jH
        INTEGER::N,M
        ASSOCIATE(&
                &r0=>solver%r0,&
                &w=>solver%w,&
                &KrylovBasis=>solver%KrylovBasis,&
                &Hessenberg=>solver%Hessenberg)

            Hessenberg=R_ZERO
            N=solver%Nloc
            M=solver%BasisSize
            solver%Iternum=0
            Itnum=0
            Iter=0
            be=-R_ONE
            bea=-R_ONE


            bn=CALCULATE_VECTOR_NORM(solver,b)
            IF (bn< RHS_ZERO_THRESHOLD) THEN
                x=R_ZERO
                info%stat=CONVERGED
                info%Iterations=0
                RETURN
            ENDIF
            !!!!!!!!!!!!---   Scales for preconditioned/unpreconditioned systems. Not!implemented
            sb=bn
            sPb=bn
            !!!!!!!!!!!!-----------------------!!!!!!!!!!!!!!!!!!!!!
            CALL DCOPY(N,x0,ONE,x,ONE) 
            CALL ApplyOperator(solver,x0,r0)
            DO I=1,N
                r0(I)=b(I)-r0(I)
            ENDDO

            CALL ApplyLeftPreconditioner(solver,r0,w)
            beta=CALCULATE_VECTOR_NORM(solver,w)

            IF (beta/sb< solver%params%Tol) THEN
                info%stat=CONVERGED
                info%be=beta/sb
                info%Iterations=0
                RETURN
            ENDIF
            Iter=0

            DO 
                Hessenberg(1,M+1)=beta

                DO I=1,N
                    KrylovBasis(I,1)=w(I)/beta
                ENDDO
                DO I=1,M
                    Hessenberg(I+1,M+1)=C_ZERO
                ENDDO
                jH=1
                CALL MAIN_GMRES_LOOP(solver, bn, jH, bea)
                IF (bea<0) THEN
                    info=solver%info
                    info%stat=INTERUPTED
                    RETURN
                ELSEIF (bea <solver%params%Tol) THEN
                    CALL GMRES_FINALIZATION(solver,jH, sPb, b,x, be)
                    info%stat=solver%Info%stat
                    info%Iterations=solver%Iternum
                    info%be=be
                    info%bea=bea
                    RETURN
                ENDIF


                Iter=Iter+1

                IF (Iter >=solver%params%MaxIt) EXIT

                CALL PREPARATIONS_FOR_RESTART(solver, b, x, jH, beta)
            ENDDO
            CALL GMRES_FINALIZATION(solver,jH, sPb, b,x, be)
            info%bea=bea
            info%be=be
            info%Iterations=solver%Iternum
            info%stat=NON_CONVERGED
        END ASSOCIATE
    ENDSUBROUTINE


    RECURSIVE   SUBROUTINE  MAIN_GMRES_LOOP_CMPLX(solver,bn, jH, bea)
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        REAL(REALPARM),INTENT(IN)::bn
        INTEGER,INTENT(INOUT)::jH
        REAL(REALPARM), INTENT(OUT)::bea

        REAL(REALPARM)::dnormres
        REAL(REALPARM) :: tol0, tol_tmp
        INTEGER::N,M
        INTEGER::interp
        ASSOCIATE(&
                &w=>solver%w,&
                &r0=>solver%r0,&
                &KrylovBasis=>solver%KrylovBasis,&
                &Hessenberg=>solver%Hessenberg,&
                &dotproducts=>solver%dotproducts,&
                &GivensRotSin=>solver%GivensRotSin,&
                &GivensRotCos=>solver%GivensRotCos&
                &)
            bea=-R_ONE
            N=solver%Nloc
            M=solver%BasisSize
            IF (ASSOCIATED(solver%Mright)) THEN
                IF (ASSOCIATED(solver%FF%Set_Tolerance)) THEN
                    CALL solver%FF%Set_Tolerance(solver%Mright, -R_ONE, tol0)
                ENDIF
            ENDIF

            DO    
                CALL UPDATE_KRYLOV_SUBSPACE(solver, jH)
                CALL APPLY_GIVENS_ROTATIONS(solver,  jH)

                dnormres=ABS(Hessenberg(jH+1,M+1))

                bea = dnormres / bn;

                solver%IterNum=solver%IterNum+1
                solver%info%bea=bea
                solver%info%iterations=solver%IterNum
                solver%info%stat=INPROCESS
                interp=Inform(solver)
                IF (interp==INTERUPT_SOLVER) THEN
                    bea=-R_ONE
                    RETURN
                ENDIF

                jH=jH+1
                IF ( (bea < solver%params%Tol).OR. (jH>M)) EXIT
                IF (ASSOCIATED(solver%Mright)) THEN
                    IF (ASSOCIATED(solver%FF%Set_Tolerance)) THEN
                        CALL solver%FF%Set_Tolerance(solver%Mright, bea/solver%adaptive_sc, tol_tmp)
                    ENDIF
                ENDIF
            ENDDO
        END ASSOCIATE
        IF (ASSOCIATED(solver%Mright)) THEN
            IF (ASSOCIATED(solver%FF%Set_Tolerance)) THEN
                CALL solver%FF%Set_Tolerance(solver%Mright, tol0, tol_tmp)
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE  UPDATE_KRYLOV_SUBSPACE_CMPLX(solver, jH)
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH

        INTEGER::Northo
        REAL(REALPARM)::dloo,dnormw

        INTEGER::I 
#ifdef IBM_polus
        REAL(DP) ::DZNRM2
#endif
        ASSOCIATE(&
                w=>solver%w,&
                r0=>solver%r0,&
                KrylovBasis=>solver%KrylovBasis,&
                Hessenberg=>solver%Hessenberg,&
                dotproducts=>solver%dotproducts,&
                M=>solver%BasisSize,&
                N=>solver%Nloc&
                &)

            CALL ApplyRightPreconditioner(solver,KrylovBasis(:,jH),w, jH)

            CALL ApplyOperator(solver,w,r0)
            CALL ApplyLeftPreconditioner(solver,r0,w)
            DO I=1,jH
                Hessenberg(I, jH) = C_ZERO
            ENDDO

            dloo=R_ZERO 
            Northo=ZERO
            DO
                Northo=Northo+1

                CALL   CalculateDotProduct(solver,KrylovBasis,&
                    &w,jH,dotproducts)

                CALL ZAXPY(jH,C_ONE,dotproducts,ONE,Hessenberg(:,jH),ONE)
                
                IF (N>0) THEN
                    CALL ZGEMV('N', N, jH, -C_ONE, KrylovBasis, N, dotproducts, ONE, C_ONE, w, ONE)
                ENDIF
                dloo=DZNRM2(jH, dotproducts, ONE)

                dnormw = CALCULATE_VECTOR_NORM(solver,w)
                IF ((2.0_DP*dnormw>dloo) .OR. (Northo > NumberOfIGSIterations)) EXIT
            ENDDO  

            Hessenberg(jH+1, jH) = dnormw


            DO I=1,N 
                KrylovBasis(I,jH+1)=w(I)/dnormw
            ENDDO

        END ASSOCIATE
    ENDSUBROUTINE

    RECURSIVE   SUBROUTINE  MAIN_GMRES_LOOP_REAL(solver,bn, jH, bea)
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
        REAL(REALPARM),INTENT(IN)::bn
        INTEGER,INTENT(INOUT)::jH
        REAL(REALPARM), INTENT(OUT)::bea

        REAL(REALPARM)::dnormres

        INTEGER::N,M
        INTEGER::interp
        ASSOCIATE(&
                &w=>solver%w,&
                &r0=>solver%r0,&
                &KrylovBasis=>solver%KrylovBasis,&
                &Hessenberg=>solver%Hessenberg,&
                &dotproducts=>solver%dotproducts,&
                &GivensRotSin=>solver%GivensRotSin,&
                &GivensRotCos=>solver%GivensRotCos&
                &)
            bea=-R_ONE
            N=solver%Nloc
            M=solver%BasisSize

            DO    
                CALL UPDATE_KRYLOV_SUBSPACE(solver, jH)
                CALL APPLY_GIVENS_ROTATIONS(solver,  jH)

                dnormres=ABS(Hessenberg(jH+1,M+1))

                bea = dnormres / bn;

                solver%IterNum=solver%IterNum+1
                solver%info%bea=bea
                solver%info%iterations=solver%IterNum
                solver%info%stat=INPROCESS
                interp=Inform(solver)
                IF (interp==INTERUPT_SOLVER) THEN
                    bea=-R_ONE
                    RETURN
                ENDIF

                jH=jH+1
                IF ( (bea < solver%params%Tol).OR. (jH>M)) EXIT
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE  UPDATE_KRYLOV_SUBSPACE_REAL(solver, jH)
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH

        INTEGER::Northo
        REAL(REALPARM)::dloo,dnormw

        INTEGER::I 
        ASSOCIATE(&
                w=>solver%w,&
                r0=>solver%r0,&
                KrylovBasis=>solver%KrylovBasis,&
                Hessenberg=>solver%Hessenberg,&
                dotproducts=>solver%dotproducts,&
                M=>solver%BasisSize,&
                N=>solver%Nloc&
                &)

            CALL ApplyRightPreconditioner(solver,KrylovBasis(:,jH),w, jH)

            CALL ApplyOperator(solver,w,r0)
            CALL ApplyLeftPreconditioner(solver,r0,w)
            DO I=1,jH
                Hessenberg(I, jH) = R_ZERO
            ENDDO

            dloo=R_ZERO 
            Northo=ZERO
            DO
                Northo=Northo+1

                CALL   CalculateDotProduct(solver,KrylovBasis,&
                    &w,jH,dotproducts)

                CALL DAXPY(jH, R_ONE, dotproducts, ONE, Hessenberg(:,jH), ONE)

                CALL DGEMV('N', N, jH, -R_ONE, KrylovBasis, N, dotproducts, ONE, R_ONE, w, ONE)

                dloo=DNRM2(jH,dotproducts,ONE)

                dnormw = CALCULATE_VECTOR_NORM(solver,w)
                IF ((2.0_DP*dnormw>dloo) .OR. (Northo > NumberOfIGSIterations)) EXIT
            ENDDO  

            Hessenberg(jH+1, jH) = dnormw


            DO I=1,N 
                KrylovBasis(I,jH+1)=w(I)/dnormw
            ENDDO

        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE  APPLY_GIVENS_ROTATIONS_CMPLX(solver,  jH)
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH

        COMPLEX(REALPARM)::H1, H2

        INTEGER::I 
        ASSOCIATE(&
                Hessenberg=>solver%Hessenberg,&
                GivensRotSin=>solver%GivensRotSin,&
                GivensRotCos=>solver%GivensRotCos, &
                M=>solver%BasisSize&
                &)

            DO I=1,jH-1
                CALL    ZROT(ONE,Hessenberg(I:I, jH), ONE,&
                    &Hessenberg(I + 1:I+1, jH),ONE, GivensRotCos(I), GivensRotSin(I))
            ENDDO

            H1=Hessenberg(jH, jH)
            H2=Hessenberg(jH + 1, jH)
            CALL ZROTG(H1, H2, GivensRotCos(jH),GivensRotSin(jH))


            CALL ZROT(ONE,Hessenberg(jH:jH, M+1),ONE,&
                &Hessenberg(jH + 1:jH +1, M+1),ONE ,GivensRotCos(jH), GivensRotSin(jH))

            CALL ZROT(ONE,Hessenberg(jH:jH, jH),ONE,&
                &Hessenberg(jH + 1:jH+1, jH),ONE ,GivensRotCos(jH), GivensRotSin(jH))

            Hessenberg(jH + 1, jH) =C_ZERO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE  APPLY_GIVENS_ROTATIONS_REAL(solver,  jH)
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH

        COMPLEX(REALPARM)::H1, H2

        INTEGER::I 
        ASSOCIATE(&
                Hessenberg=>solver%Hessenberg,&
                GivensRotSin=>solver%GivensRotSin,&
                GivensRotCos=>solver%GivensRotCos, &
                M=>solver%BasisSize&
                &)

            DO I=1,jH-1
                CALL    DROT(ONE,Hessenberg(I:I, jH), ONE,&
                    &Hessenberg(I + 1: I+1, jH), ONE, GivensRotCos(I), GivensRotSin(I))
            ENDDO

            H1=Hessenberg(jH, jH)
            H2=Hessenberg(jH + 1, jH)
            CALL DROTG(H1, H2, GivensRotCos(jH), GivensRotSin(jH))


            CALL DROT(ONE,Hessenberg(jH:jH, M+1),ONE,&
                &Hessenberg(jH + 1:jH+1, M+1),ONE ,GivensRotCos(jH), GivensRotSin(jH))

            CALL DROT(ONE,Hessenberg(jH:jH, jH),ONE,&
                &Hessenberg(jH + 1:jH+1, jH),ONE ,GivensRotCos(jH), GivensRotSin(jH))

            Hessenberg(jH + 1, jH) =R_ZERO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE PREPARATIONS_FOR_RESTART_CMPLX(solver, rhs, solution, jH, beta)
        TYPE(FGMRES_DATA_CMPLX), INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH
        COMPLEX(REALPARM), INTENT(IN)::rhs(:)
        COMPLEX(REALPARM), INTENT(INOUT)::solution(:)
        REAL(REALPARM), INTENT(OUT) :: beta            
        INTEGER::M,N
        INTEGER::I,J
        N=solver%Nloc
        M=solver%BasisSize
        ASSOCIATE(&
                &x=>solver%x(1:N),&
                &w=>solver%w(1:N),&
                &r0=>solver%r0(1:N),&
                &Hessenberg=>solver%Hessenberg,&
                &KrylovBasis=>solver%KrylovBasis,&
                &GivensRotSin=>solver%GivensRotSin,&
                &GivensRotCos=>solver%GivensRotCos&
                &)
            CALL CONSTRUCT_CURRENT_SOLUTION(solver,jH,solution)

            IF (solver%params%RESTART_RESIDUAL .EQV.  TRUE_RESIDUAL_AT_RESTART) THEN
                CALL ZCOPY(N,x,ONE,w,ONE)
                CALL ApplyOperator(solver,w,r0)
                DO I=1,N
                    r0(I)=rhs(I)-r0(I)
                ENDDO
                CALL ApplyLeftPreconditioner(solver,r0,w)
                beta=CALCULATE_VECTOR_NORM(solver,w)
            ELSE
                beta=ABS(Hessenberg(M+1,M+1))
                DO J=M,1,-1
                    Hessenberg(J,M+1)=C_ZERO
                    CALL ZROT(ONE,Hessenberg(J,M+1),ONE,Hessenberg(J+1,M+1),&
                        &ONE,GivensRotCos(J),-GivensRotSin(J))
                ENDDO
                IF (N > 0) THEN
                    CALL ZGEMV('N',N,M+1,C_ONE,KrylovBasis,N,Hessenberg(:,M+1),ONE,C_ZERO,w,ONE)
                ENDIF
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE PREPARATIONS_FOR_RESTART_REAL(solver, rhs, solution, jH, beta)
        TYPE(FGMRES_DATA_REAL), INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH
        REAL(REALPARM), INTENT(IN)::rhs(:)
        REAL(REALPARM), INTENT(INOUT)::solution(:)
        REAL(REALPARM), INTENT(OUT) :: beta            
        INTEGER::M,N
        INTEGER::I,J
        N=solver%Nloc
        M=solver%BasisSize
        ASSOCIATE(&
                &x=>solver%x(1:N),&
                &w=>solver%w(1:N),&
                &r0=>solver%r0(1:N),&
                &Hessenberg=>solver%Hessenberg,&
                &KrylovBasis=>solver%KrylovBasis,&
                &GivensRotSin=>solver%GivensRotSin,&
                &GivensRotCos=>solver%GivensRotCos&
                &)
            CALL CONSTRUCT_CURRENT_SOLUTION(solver,jH,solution)

            IF (solver%params%RESTART_RESIDUAL .EQV.  TRUE_RESIDUAL_AT_RESTART) THEN
                CALL DCOPY(N,x,ONE,w,ONE)
                CALL ApplyOperator(solver,w,r0)
                DO I=1,N
                    r0(I)=rhs(I)-r0(I)
                ENDDO
                CALL ApplyLeftPreconditioner(solver,r0,w)
                beta=CALCULATE_VECTOR_NORM(solver,w)
            ELSE
                beta=ABS(Hessenberg(M+1,M+1))
                DO J=M,1,-1
                    Hessenberg(J,M+1)=C_ZERO
                    CALL DROT(ONE,Hessenberg(J,M+1),ONE,Hessenberg(J+1,M+1),&
                        &ONE,GivensRotCos(J),-GivensRotSin(J))
                ENDDO
                CALL DGEMV('N',N,M+1, R_ONE, KrylovBasis, N, Hessenberg(:,M+1),ONE,R_ZERO, w, ONE)
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE GMRES_FINALIZATION_CMPLX(solver,jH, sPb, rhs, solution, misfit_nrm) 
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH
        REAL(REALPARM),INTENT(IN)::sPb
        COMPLEX(REALPARM), INTENT(IN)::rhs(:)
        COMPLEX(REALPARM), INTENT(INOUT)::solution(:)
        REAL(REALPARM), INTENT(OUT):: misfit_nrm
        REAL(REALPARM)::TrueResNorm
        INTEGER::N,M
        INTEGER::I 
        N=solver%Nloc
        M=solver%BasisSize
        ASSOCIATE(&
                &x=>solver%x,&
                &r0=>solver%r0,&
                &w=>solver%w,&
                &Hessenberg=>solver%Hessenberg&
                )
            CALL CONSTRUCT_CURRENT_SOLUTION(solver,jH, solution)

            CALL ZCOPY(N,solution,ONE,w,ONE)
            CALL ApplyOperator(solver,w,r0)
            DO I=1,N
                r0(I)=rhs(I)-r0(I)
                w(I)=r0(I)
            ENDDO

            TrueResNorm=CALCULATE_VECTOR_NORM(solver,w)
            misfit_nrm=TrueResNorm/sPb
            IF (misfit_nrm>=solver%params%Tol) THEN
                solver%info%stat=NON_TRUE_CONVERGED
            ELSE
                solver%info%stat=CONVERGED

            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE GMRES_FINALIZATION_REAL(solver,jH, sPb, rhs, solution, misfit_nrm) 
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH
        REAL(REALPARM),INTENT(IN)::sPb
        REAL(REALPARM), INTENT(IN)::rhs(:)
        REAL(REALPARM), INTENT(INOUT)::solution(:)
        REAL(REALPARM), INTENT(OUT):: misfit_nrm
        REAL(REALPARM)::TrueResNorm
        INTEGER::N,M
        INTEGER::I 
        N=solver%Nloc
        M=solver%BasisSize
        ASSOCIATE(&
                &x=>solver%x,&
                &r0=>solver%r0,&
                &w=>solver%w,&
                &Hessenberg=>solver%Hessenberg&
                )
            CALL CONSTRUCT_CURRENT_SOLUTION(solver,jH, solution)

            CALL DCOPY(N,solution,ONE,w,ONE)
            CALL ApplyOperator(solver,w,r0)
            DO I=1,N
                r0(I)=rhs(I)-r0(I)
                w(I)=r0(I)
            ENDDO

            TrueResNorm=CALCULATE_VECTOR_NORM(solver,w)
            misfit_nrm=TrueResNorm/sPb
            IF (misfit_nrm>=solver%params%Tol) THEN
                solver%info%stat=NON_TRUE_CONVERGED
            ELSE
                solver%info%stat=CONVERGED

            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE  ConstructCurrentSolution_CMPLX(solver,jH,solution)
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH
        COMPLEX(REALPARM), INTENT(INOUT)::solution(:)
        INTEGER::N,M
        INTEGER::I 
        INTEGER::L
        N=solver%Nloc
        M=solver%BasisSize
        ASSOCIATE(&
                &x=>solver%x(1:N),&
                &y=>solver%y(1:M),&
                &r0=>solver%r0(1:N),&
                &Hessenberg=>solver%Hessenberg&
                )


            L=jH-1


            CALL ZCOPY(L,Hessenberg(:,M+1),ONE,y,ONE)
            CALL ZTRSV('U','N','N',L,Hessenberg,M+1,y,ONE)

            CALL CalculateSolutionProjectionToKrylovSubspace(solver,L)

            DO I=1,N
                x(I)=r0(I)+solution(I)
                solution(I)=x(I)
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE  ConstructCurrentSolution_REAL(solver,jH,solution)
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH
        REAL(REALPARM), INTENT(INOUT)::solution(:)
        INTEGER::N,M
        INTEGER::I 
        INTEGER::L
        N=solver%Nloc
        M=solver%BasisSize
        ASSOCIATE(&
                &x=>solver%x(1:N),&
                &y=>solver%y(1:M),&
                &r0=>solver%r0(1:N),&
                &Hessenberg=>solver%Hessenberg&
                )

            L=jH-1

            CALL DCOPY(L,Hessenberg(:,M+1),ONE,y,ONE)
            CALL DTRSV('U','N','N',L,Hessenberg,M+1,y,ONE)

            CALL CalculateSolutionProjectionToKrylovSubspace(solver,L)

            DO I=1,N
                x(I)=r0(I)+solution(I)
                solution(I)=x(I)
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE CalculateSolutionProjectionToKrylovSubspace_CMPLX(solver,jH)
        TYPE(FGMRES_DATA_CMPLX), INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH
        INTEGER::N,M
        N=solver%Nloc
        M=solver%BasisSize
        ASSOCIATE(&
                &r0=>solver%r0(1:N),&
                &x=>solver%x(1:N),&
                &y=>solver%y(1:M)&
                &)
            IF (solver%flex .EQV.  FLEXIBLE) THEN
                IF (N==0) RETURN
                CALL ZGEMV('N',N,jH,C_ONE,&
                    &solver%PrecondKrylovBasis,N,y,ONE,C_ZERO,x,ONE)
                CALL ZCOPY(solver%Nloc,x,ONE,r0,ONE)
            ELSE
                IF (N>0) THEN
                    CALL ZGEMV('N',N,jH,C_ONE,&
                        &solver%KrylovBasis,N,y,ONE,C_ZERO,x,ONE)
                ENDIF
                CALL ApplyRightPreconditioner(solver,x,r0,jH)
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CalculateSolutionProjectionToKrylovSubspace_REAL(solver,jH)
        TYPE(FGMRES_DATA_REAL), INTENT(INOUT)::solver
        INTEGER,INTENT(IN)::jH
        INTEGER::N,M
        N=solver%Nloc
        M=solver%BasisSize
        ASSOCIATE(&
                &r0=>solver%r0(1:N),&
                &x=>solver%x(1:N),&
                &y=>solver%y(1:M)&
                &)
            IF (solver%flex .EQV.  FLEXIBLE) THEN
                IF (N==0) RETURN
                CALL DGEMV('N',N,jH, R_ONE,&
                    &solver%PrecondKrylovBasis,N,y,ONE, R_ZERO,x,ONE)
                CALL DCOPY(solver%Nloc,x,ONE,r0,ONE)
            ELSE
                IF (N>0) THEN
                    CALL DGEMV('N',N,jH, R_ONE,&
                        &solver%KrylovBasis,N,y,ONE, R_ZERO,x,ONE)
                ENDIF
                CALL ApplyRightPreconditioner(solver,x,r0,jH)
            ENDIF
        END ASSOCIATE
    ENDSUBROUTINE



    RECURSIVE   SUBROUTINE ApplyRightPreconditioner_CMPLX(solver,v_in,v_out,K)
        TYPE(FGMRES_DATA_CMPLX), INTENT(INOUT)::solver
        COMPLEX(REALPARM), INTENT(IN)::v_in(:)
        COMPLEX(REALPARM), INTENT(INOUT)::v_out(:)
        INTEGER,INTENT(IN)::K
        IF (ASSOCIATED(solver%FF%PrecondRight)) THEN
            CALL solver%FF%PrecondRight(solver%MRight,v_in,v_out)
        ELSE
            CALL ZCOPY(solver%Nloc,v_in,ONE,v_out,ONE)
        ENDIF
        IF  (solver%flex .EQV. FLEXIBLE) THEN
            CALL   ZCOPY(solver%Nloc,v_out,ONE,&
                &solver%PrecondKrylovBasis(:,K),ONE)
        ENDIF
    ENDSUBROUTINE


    RECURSIVE   SUBROUTINE ApplyRightPreconditioner_REAL(solver,v_in,v_out,K)
        TYPE(FGMRES_DATA_REAL), INTENT(INOUT)::solver
        REAL(REALPARM), INTENT(IN)::v_in(:)
        REAL(REALPARM), INTENT(INOUT)::v_out(:)
        INTEGER,INTENT(IN)::K
        IF (ASSOCIATED(solver%FF%PrecondRight)) THEN
            CALL solver%FF%PrecondRight(solver%MRight,v_in,v_out)
        ELSE
            CALL DCOPY(solver%Nloc,v_in,ONE,v_out,ONE)
        ENDIF
        IF  (solver%flex .EQV. FLEXIBLE) THEN
            CALL   DCOPY(solver%Nloc,v_out,ONE,&
                &solver%PrecondKrylovBasis(:,K),ONE)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE ApplyOperator_CMPLX(solver,v_in,v_out)
        TYPE(FGMRES_DATA_CMPLX), INTENT(INOUT)::solver
        COMPLEX(REALPARM), INTENT(IN)::v_in(:)
        COMPLEX(REALPARM), INTENT(INOUT)::v_out(:)
        CALL solver%FF%ApplyOperator(solver%A,v_in,v_out)
    ENDSUBROUTINE

    SUBROUTINE ApplyOperator_REAL(solver,v_in,v_out)
        TYPE(FGMRES_DATA_REAL), INTENT(INOUT)::solver
        REAL(REALPARM), INTENT(IN)::v_in(:)
        REAL(REALPARM), INTENT(INOUT)::v_out(:)
        CALL solver%FF%ApplyOperator(solver%A,v_in,v_out)
    ENDSUBROUTINE

    SUBROUTINE ApplyLeftPreconditioner_CMPLX(solver,v_in,v_out)
        TYPE(FGMRES_DATA_CMPLX), INTENT(INOUT)::solver
        COMPLEX(REALPARM), INTENT(IN)::v_in(:)
        COMPLEX(REALPARM), INTENT(INOUT)::v_out(:)
        IF (ASSOCIATED(solver%FF%PrecondLeft)) THEN
            CALL solver%FF%PrecondLeft(solver%MLeft,v_in,v_out)
        ELSE
            CALL ZCOPY(solver%Nloc,v_in,ONE,v_out,ONE)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE ApplyLeftPreconditioner_REAL(solver,v_in,v_out)
        TYPE(FGMRES_DATA_REAL), INTENT(INOUT)::solver
        REAL(REALPARM), INTENT(IN)::v_in(:)
        REAL(REALPARM), INTENT(INOUT)::v_out(:)
        IF (ASSOCIATED(solver%FF%PrecondLeft)) THEN
            CALL solver%FF%PrecondLeft(solver%MLeft,v_in,v_out)
        ELSE
            CALL DCOPY(solver%Nloc,v_in,ONE,v_out,ONE)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE CalculateDotProduct_CMPLX(solver,m,v,K,res)
        TYPE(FGMRES_DATA_CMPLX), INTENT(IN)::solver
        COMPLEX(REALPARM), INTENT(IN)::m(:,:)
        COMPLEX(REALPARM), INTENT(IN)::v(:)
        COMPLEX(REALPARM), INTENT(INOUT)::res(:)
        INTEGER,INTENT(IN)::K
        CALL solver%FF%MANYDP(m,v,K,res,solver%dpinstance)
    ENDSUBROUTINE

    SUBROUTINE CalculateDotProduct_REAL(solver,m,v,K,res)
        TYPE(FGMRES_DATA_REAL), INTENT(IN)::solver
        REAL(REALPARM), INTENT(IN)::m(:,:)
        REAL(REALPARM), INTENT(IN)::v(:)
        REAL(REALPARM), INTENT(INOUT)::res(:)
        INTEGER,INTENT(IN)::K
        CALL solver%FF%MANYDP(m,v,K,res,solver%dpinstance)
    ENDSUBROUTINE


    FUNCTION CalculateVectorNorm_CMPLX(solver,v) RESULT(res)
        TYPE(FGMRES_DATA_CMPLX),INTENT(IN)::solver
        COMPLEX(REALPARM),INTENT(IN)::v(:)
        COMPLEX(REALPARM)::m(SIZE(v),1)
        COMPLEX(REALPARM)::tt(1)
        REAL(REALPARM)::res
        m(:,1)=v
        CALL solver%FF%MANYDP(m,v,ONE,tt,solver%dpinstance)
        res=SQRT(REAL(tt(1), REALPARM))
    ENDFUNCTION

    FUNCTION CalculateVectorNorm_REAL(solver,v) RESULT(res)
        TYPE(FGMRES_DATA_REAL),INTENT(IN)::solver
        REAL(REALPARM),INTENT(IN)::v(:)
        REAL(REALPARM)::m(SIZE(v),1)
        REAL(REALPARM)::tt(1)
        REAL(REALPARM)::res
        m(:,1)=v
        CALL solver%FF%MANYDP(m,v,ONE,tt,solver%dpinstance)
        res=SQRT(REAL(tt(1), REALPARM))
    ENDFUNCTION

    FUNCTION Inform_CMPLX(solver) RESULT(res) 
        TYPE(FGMRES_DATA_CMPLX), INTENT(IN)::solver
        INTEGER::res
        res=NOINTERUPT
        IF (ASSOCIATED(solver%FF%Inform)) THEN
            res=solver%FF%Inform(solver%info)
        ENDIF
    ENDFUNCTION

    FUNCTION Inform_REAL(solver) RESULT(res) 
        TYPE(FGMRES_DATA_REAL), INTENT(IN)::solver
        INTEGER::res
        res=NOINTERUPT
        IF (ASSOCIATED(solver%FF%Inform)) THEN
            res=solver%FF%Inform(solver%info)
        ENDIF
    ENDFUNCTION



    SUBROUTINE DeallocateFGMRES_CMPLX(solver)
        TYPE(FGMRES_DATA_CMPLX),INTENT(INOUT)::solver
#ifdef USE_GEMMIE_ALLOC
        CALL FREE_GEMMIE_BUFFER(solver%x)
        CALL FREE_GEMMIE_BUFFER(solver%y)
        CALL FREE_GEMMIE_BUFFER(solver%w)
        CALL FREE_GEMMIE_BUFFER(solver%r0)
        CALL FREE_GEMMIE_BUFFER(solver%dotproducts)
        CALL FREE_GEMMIE_BUFFER(solver%KrylovBasis)
        CALL FREE_GEMMIE_BUFFER(solver%PrecondKrylovBasis)
        CALL FREE_GEMMIE_BUFFER(solver%Hessenberg)
        CALL FREE_GEMMIE_BUFFER(solver%GivensRotCos)
        CALL FREE_GEMMIE_BUFFER(solver%GivensRotSin)
#else
        CALL Free(solver%x)
        CALL Free(solver%y)
        CALL Free(solver%w)
        CALL Free(solver%r0)
        CALL Free(solver%dotproducts)
        CALL Free(solver%KrylovBasis)
        CALL Free(solver%PrecondKrylovBasis)
        CALL Free(solver%Hessenberg)
        CALL Free(solver%GivensRotCos)
        CALL Free(solver%GivensRotSin)
#endif
    ENDSUBROUTINE

    SUBROUTINE DeallocateFGMRES_REAL(solver)
        TYPE(FGMRES_DATA_REAL),INTENT(INOUT)::solver
#ifdef USE_GEMMIE_ALLOC
        CALL FREE_GEMMIE_BUFFER(solver%x)
        CALL FREE_GEMMIE_BUFFER(solver%y)
        CALL FREE_GEMMIE_BUFFER(solver%w)
        CALL FREE_GEMMIE_BUFFER(solver%r0)
        CALL FREE_GEMMIE_BUFFER(solver%dotproducts)
        CALL FREE_GEMMIE_BUFFER(solver%KrylovBasis)
        CALL FREE_GEMMIE_BUFFER(solver%PrecondKrylovBasis)
        CALL FREE_GEMMIE_BUFFER(solver%Hessenberg)
        CALL FREE_GEMMIE_BUFFER(solver%GivensRotCos)
        CALL FREE_GEMMIE_BUFFER(solver%GivensRotSin)
#else
        CALL Free(solver%x)
        CALL Free(solver%y)
        CALL Free(solver%w)
        CALL Free(solver%r0)
        CALL Free(solver%dotproducts)
        CALL Free(solver%KrylovBasis)
        CALL Free(solver%PrecondKrylovBasis)
        CALL Free(solver%Hessenberg)
        CALL Free(solver%GivensRotCos)
        CALL Free(solver%GivensRotSin)
#endif
    ENDSUBROUTINE
    !-----------------------------------------------------------------------------------------------------------------------------!


END MODULE
