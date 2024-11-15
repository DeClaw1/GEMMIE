MODULE LINEAR_ALGEBRA_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE INFORMATION_MODULE
    USE ALIGNED_MEMORY_MANAGER
    IMPLICIT NONE
    PRIVATE
        
    INTERFACE 
        SUBROUTINE CALC_DOT_PRODUCT_TYPE(a, b, res, func_inst)
            IMPORT  DP
            REAL(DP), INTENT(IN):: a(:), b(:)
            REAL(DP),  INTENT(OUT):: res
            CLASS(*), POINTER, INTENT(IN) :: func_inst
        ENDSUBROUTINE
    ENDINTERFACE

    INTERFACE DISTRIBUTED_MV_PRODUCT
        MODULE PROCEDURE DISTRIBUTED_MV_PRODUCT_CMPLX
        MODULE PROCEDURE DISTRIBUTED_MV_PRODUCT_REAL
    ENDINTERFACE

    INTERFACE DISTRIBUTED_DOT_PRODUCT
        MODULE PROCEDURE DISTRIBUTED_DOT_PRODUCT_CMPLX
        MODULE PROCEDURE DISTRIBUTED_DOT_PRODUCT_REAL
    ENDINTERFACE

    INTERFACE SOLVE_BY_FGMRES
        MODULE PROCEDURE SOLVE_BY_FGMRES_CMPLX
        MODULE PROCEDURE SOLVE_BY_FGMRES_REAL
    ENDINTERFACE
    
    INTERFACE SOLVE_BY_CG
        MODULE PROCEDURE SOLVE_BY_CG_REAL
        MODULE PROCEDURE SOLVE_BY_CG_REAL_RS
    ENDINTERFACE


    PUBLIC :: DISTRIBUTED_MV_PRODUCT
    PUBLIC :: DISTRIBUTED_DOT_PRODUCT
    PUBLIC :: SOLVE_BY_FGMRES_REAL
    PUBLIC :: SIMPLE_INFORMER
    PUBLIC :: PRINT_SOLVING_INFO
    PUBLIC :: SOLVE_BY_FGMRES
    PUBLIC :: CALC_DOT_PRODUCT_TYPE
    PUBLIC :: SOLVE_BY_CG
    PUBLIC :: MATRIX_VECTOR_MULT_REAL
         
CONTAINS

    SUBROUTINE SOLVE_BY_FGMRES_REAL(pA,fgmres_ctl, b_rhs, x_guess, x_sol, Apply, mDP, info0)
        CLASS(*), POINTER, INTENT(IN) :: pA
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        REAL(DP), INTENT(IN) :: b_rhs(:)
        REAL(DP), INTENT(IN) :: x_guess(:)
        REAL(DP), INTENT(INOUT) :: x_sol(:)
        PROCEDURE (MATRIX_VECTOR_MULT_REAL), POINTER, INTENT(IN):: Apply
        PROCEDURE (MANY_DOT_PRODUCTS_REAL), POINTER, INTENT(IN):: mDP
        TYPE(RESULT_INFO), OPTIONAL, INTENT(OUT) :: info0
        TYPE(SEQ_FGMRES_DATA_REAL)::seq_solver
        PROCEDURE (InformAboutIteration), POINTER :: InformMe
        TYPE(GMRES_PARAMETERS)::params
        TYPE(RESULT_INFO)::info
        INTEGER :: MM(2)
        INTEGER :: Nloc
        INTEGER(C_INTPTR_T):: buff_size
        CHARACTER(len=1024):: message

        InformMe=>SIMPLE_INFORMER

        params%MaxIt=fgmres_ctl%fgmres_maxit
        params%Tol=fgmres_ctl%misfit
        params%RESTART_RESIDUAL=.FALSE.

        MM(1)=fgmres_ctl%fgmres_buf
        MM(2)=fgmres_ctl%gmres_buf

        Nloc=SIZE(x_sol)

        CALL INIT_SEQ_FGMRES(seq_solver,Nloc, MM, 2, params, buff_size)
        WRITE (message,*) 'Solver needs',  REAL(buff_size)*8e0_DP/1024/1024/1024, 'Gb for workspace'
        CALL LOGGER(message)

        CALL SET_OPERATORS(seq_solver, Apply, mDP,informMe, pA)
        CALL SET_DP_INSTANCE(seq_solver,pA)

        CALL SEQ_FGMRES_SOLVE(seq_solver, x_sol, x_guess, b_rhs, info)

        CALL DELETE_SEQ_FGMRES(seq_solver)

        CALL PRINT_SOLVING_INFO(info)
        IF (PRESENT(info0)) info0=info
    ENDSUBROUTINE

    SUBROUTINE SOLVE_BY_FGMRES_CMPLX(pA, fgmres_ctl, b_rhs, x_guess, x_sol, Apply, mDP)
        CLASS(*), POINTER, INTENT(IN) :: pA
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: b_rhs(:)
        COMPLEX(DP), INTENT(IN) :: x_guess(:)
        COMPLEX(DP), INTENT(INOUT) :: x_sol(:)
        PROCEDURE (MATRIX_VECTOR_MULT_CMPLX), POINTER, INTENT(IN):: Apply
        PROCEDURE (MANY_DOT_PRODUCTS_CMPLX), POINTER, INTENT(IN):: mDP
        TYPE(SEQ_FGMRES_DATA_CMPLX)::seq_solver
        PROCEDURE (InformAboutIteration), POINTER :: InformMe
        TYPE(GMRES_PARAMETERS)::params
        TYPE(RESULT_INFO)::info
        INTEGER :: MM(2)
        INTEGER :: Nloc
        INTEGER(C_INTPTR_T):: buff_size
        CHARACTER(len=1024):: message

        InformMe=>SIMPLE_INFORMER

        params%MaxIt=fgmres_ctl%fgmres_maxit
        params%Tol=fgmres_ctl%misfit
        params%RESTART_RESIDUAL=.FALSE.

        MM(1)=fgmres_ctl%fgmres_buf
        MM(2)=fgmres_ctl%gmres_buf

        Nloc=SIZE(x_sol)

        CALL INIT_SEQ_FGMRES(seq_solver,Nloc, MM, 2, params, buff_size)
        WRITE (message,*) 'Solver needs',  REAL(buff_size)*16e0_DP/1024/1024/1024, 'Gb for workspace'
        CALL LOGGER(message)

        CALL SET_OPERATORS(seq_solver, Apply, mDP,informMe, pA)
        CALL SET_DP_INSTANCE(seq_solver,pA)

        CALL SEQ_FGMRES_SOLVE(seq_solver, x_sol, x_guess, b_rhs, info)

        CALL DELETE_SEQ_FGMRES(seq_solver)
        CALL PRINT_SOLVING_INFO(info)
    END SUBROUTINE

    SUBROUTINE PRINT_SOLVING_INFO(info)
        TYPE(RESULT_INFO), INTENT(IN) ::info
        CHARACTER(len=1024):: message
        CHARACTER(LEN=*), PARAMETER  :: info_fmt = "(A, I6, A, ES10.2E2)"
        CHARACTER(LEN=*), PARAMETER  :: info_fmt2 = "(A, I6, A, ES10.2E2, A,  ES10.2E2)"

        SELECT CASE (info%stat) 
            CASE(CONVERGED)
                WRITE(message,info_fmt) 'GFGMRES converged in', info%Iterations, &
                    &' iterations with misfit:',info%be 
            CASE(NON_TRUE_CONVERGED) 
                WRITE(message,info_fmt2) 'GFGMRES  more or less converged in', info%Iterations, &
                    &' iterations with Arnoldy misfit',info%bea, &
                    &' and true misfit', info%be   
            CASE (NON_CONVERGED)  
                WRITE(message,info_fmt) 'GFGMRES has NOT converged in', info%Iterations, &
                    &' iterations with Arnoldy  misfit:',info%bea  
            CASE DEFAULT 
                CALL LOGGER_ERROR( 'Unknown behaviour of GFGMRES')
                CALL FINALIZE_GEMMIE()
                STOP 4
        ENDSELECT
        CALL LOGGER(message)
    ENDSUBROUTINE


    SUBROUTINE DISTRIBUTED_MV_PRODUCT_CMPLX(M, v, K, res, mpi)
        COMPLEX(DP),  INTENT(IN):: M(:,:)
        COMPLEX(DP),  INTENT(IN):: v(:)
        INTEGER    ,  INTENT(IN):: K
        COMPLEX(DP),  INTENT(INOUT):: res(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER::N
        INTEGER, PARAMETER :: ONE=1
        N=SIZE(v)

        res=R_ZERO
        IF (N > 0 ) THEN
            CALL ZGEMV('C', N, K, C_ONE, M, N, v, ONE, C_ZERO, res, ONE)
        ENDIF
        CALL GET_ARRAY_SUM(res(1:K), mpi)

    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_MV_PRODUCT_REAL(M, v, K, res, mpi)
        REAL(DP),  INTENT(IN):: M(:,:)
        REAL(DP),  INTENT(IN):: v(:)
        INTEGER    ,  INTENT(IN):: K
        REAL(DP),  INTENT(INOUT):: res(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        INTEGER::N
        INTEGER, PARAMETER :: ONE=1
        N=SIZE(v)

        res=R_ZERO
        IF (N > 0 ) THEN
            CALL DGEMV('T', N, K, R_ONE, M, N, v, ONE, R_ZERO, res, ONE)
        ENDIF
        CALL GET_ARRAY_SUM(res(1:K), mpi)

    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_DOT_PRODUCT_CMPLX(q, v, res, mpi)
        COMPLEX(DP),  INTENT(IN):: q(:)
        COMPLEX(DP),  INTENT(IN):: v(:)
        COMPLEX(DP),  INTENT(INOUT):: res
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP) :: tmp(1)
        INTEGER::N
        INTEGER, PARAMETER :: ONE=1
        N=SIZE(v)

        res=C_ZERO
        IF (N > 0 ) THEN
            CALL ZGEMV('C', N, ONE, C_ONE, q, N, v, ONE, C_ZERO, tmp, ONE)
        ENDIF
        res=tmp(1)
        CALL GET_SUM(res, mpi)

    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_DOT_PRODUCT_REAL(q, v, res, mpi)
        REAL(DP),  INTENT(IN):: q(:)
        REAL(DP),  INTENT(IN):: v(:)
        REAL(DP),  INTENT(INOUT):: res
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        REAL(DP) :: tmp(1)
        INTEGER::N
        INTEGER, PARAMETER :: ONE=1
        N=SIZE(v)
        res=R_ZERO
        IF (N > 0 ) THEN
            CALL DGEMV('T', N, ONE, R_ONE, q, N, v, ONE, R_ZERO,tmp, ONE)
            res=tmp(1)
        ENDIF
        CALL GET_SUM(res, mpi)
    ENDSUBROUTINE

    FUNCTION SIMPLE_INFORMER(info) RESULT(interp)
        TYPE(RESULT_INFO),INTENT(IN)::info
        INTEGER::interp
        CHARACTER(LEN=2048,KIND=C_CHAR)::message 
        WRITE (message,'(A, I7, A, ES10.3E3)') "FGMRES outer  iteration:", info%Iterations,&
            & " Arnoldy misfit: ", info%bea
        CALL LOGGER(message)
        interp=NOINTERUPT
    ENDFUNCTION
    
    SUBROUTINE SOLVE_BY_CG_REAL(pA, tol, b_rhs, x_sol, Apply, calc_DP)
        CLASS(*), POINTER, INTENT(IN) :: pA
        REAL(DP), INTENT(IN) :: tol
        REAL(DP), INTENT(IN) :: b_rhs(:)
        REAL(DP), INTENT(INOUT) :: x_sol(:)
        PROCEDURE (MATRIX_VECTOR_MULT_REAL), POINTER, INTENT(IN):: Apply
        PROCEDURE (CALC_DOT_PRODUCT_TYPE), POINTER, INTENT(IN):: calc_DP
        REAL(DP) :: alpha, beta, q, r2, r_nrm, b_nrm
        REAL(DP), POINTER :: r(:), p(:), ap(:)
        INTEGER :: k
        INTEGER, PARAMETER :: K_max=2000

        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(x_sol),  r)
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(x_sol),  p)
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(x_sol),  ap)
        
        CALL Apply(pA, x_sol, r)
        r=b_rhs-r
        CALL calc_DP(r, r, r2, pA)
        CALL calc_DP(b_rhs, b_rhs, b_nrm, pA)
        b_nrm=SQRT(b_nrm)
        r_nrm=SQRT(r2)
        IF ( r_nrm/b_nrm  < tol ) THEN
            CALL PRINTF_LOG('Number of GC interations: ', 0)
            CALL FREE_GEMMIE_BUFFER(r)
            CALL FREE_GEMMIE_BUFFER(p)
            CALL FREE_GEMMIE_BUFFER(ap)
            RETURN
        ENDIF
        p=r
        k=0
        DO WHILE (k < K_max)
            CALL Apply(pA, p, ap)
            CALL calc_DP(p, ap, q, pA)
         
            alpha=r2/q
            x_sol=x_sol+alpha*p
            r=r-alpha*ap
            beta=r2
            CALL calc_DP(r, r, r2, pA)
            r_nrm=SQRT(r2)
            IF ( r_nrm/b_nrm  < tol ) THEN
         !       CALL PRINTF_LOG('Number of CG interations: ', k)
                EXIT
            ENDIF
            beta=r2/beta
            p=r+beta*p
            k=k+1
!            CALL PRINTF_LOG('CG misfit: ', [r_nrm/b_nrm, k*R_ONE])
        ENDDO
        !IF (k==K_max) THEN
        !    CALL PRINTF_LOG('CG misfit: ', [r_nrm/b_nrm, k*R_ONE])
        !ENDIF
        
        CALL Apply(pA, x_sol, r)
        r=b_rhs-r
        CALL calc_DP(r, r, r2, pA)
        r_nrm=SQRT(r2)
        !IF (k>=N_iter(2)) THEN
            CALL PRINTF_LOG('CG misfit: ', [r_nrm/b_nrm, k*R_ONE])
        !ENDIF
        CALL FREE_GEMMIE_BUFFER(r)
        CALL FREE_GEMMIE_BUFFER(p)
        CALL FREE_GEMMIE_BUFFER(ap)
    ENDSUBROUTINE
    
    SUBROUTINE SOLVE_BY_CG_REAL_RS(pA, tol, N_iter, b_rhs, x_sol, Apply, calc_DP)
        CLASS(*), POINTER, INTENT(IN) :: pA
        REAL(DP), INTENT(IN) :: tol
        INTEGER, INTENT(IN) :: N_iter(2)
        REAL(DP), INTENT(IN) :: b_rhs(:)
        REAL(DP), INTENT(INOUT) :: x_sol(:)
        PROCEDURE (MATRIX_VECTOR_MULT_REAL), POINTER, INTENT(IN):: Apply
        PROCEDURE (CALC_DOT_PRODUCT_TYPE), POINTER, INTENT(IN):: calc_DP
        REAL(DP) :: alpha, beta, q, r2, r_nrm, b_nrm
        REAL(DP), POINTER :: r(:), p(:), ap(:)
        INTEGER :: k, k2

        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(x_sol),  r)
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(x_sol),  p)
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(x_sol),  ap)
        
        CALL Apply(pA, x_sol, r)
        r=b_rhs-r
        CALL calc_DP(r, r, r2, pA)
        CALL calc_DP(b_rhs, b_rhs, b_nrm, pA)
        b_nrm=SQRT(b_nrm)
        r_nrm=SQRT(r2)
        IF ( r_nrm/b_nrm  < tol ) THEN
            CALL PRINTF_LOG('Number of GC interations: ', 0)
            CALL FREE_GEMMIE_BUFFER(r)
            CALL FREE_GEMMIE_BUFFER(p)
            CALL FREE_GEMMIE_BUFFER(ap)
            RETURN
        ENDIF
        p=r
        k=0
       ALL_ITER: DO WHILE (k < N_iter(2))
            k2=0
            IF (k/=0) THEN
                CALL Apply(pA, x_sol, r)
                r=b_rhs-r
                CALL calc_DP(r, r, r2, pA)
                p=r
                r_nrm=SQRT(r2)
            ENDIF

            DO WHILE (k2 <N_iter(1))
                CALL Apply(pA, p, ap)
                CALL calc_DP(p, ap, q, pA)

                alpha=r2/q
                x_sol=x_sol+alpha*p
                r=r-alpha*ap
                beta=r2
                CALL calc_DP(r, r, r2, pA)
                r_nrm=SQRT(r2)
                IF ( r_nrm/b_nrm  < tol ) THEN
!                    CALL PRINTF_LOG('Number of CG interations: ', k)
                    EXIT ALL_ITER
                ENDIF
                beta=r2/beta
                p=r+beta*p
                k=k+1
                k2=k2+1
            ENDDO
        ENDDO ALL_ITER
                
        CALL Apply(pA, x_sol, r)
        r=b_rhs-r
        CALL calc_DP(r, r, r2, pA)
        r_nrm=SQRT(r2)
        !IF (k>=N_iter(2)) THEN
            CALL PRINTF_LOG('CG RS misfit: ', [r_nrm/b_nrm, k*R_ONE])
        !ENDIF
        CALL FREE_GEMMIE_BUFFER(r)
        CALL FREE_GEMMIE_BUFFER(p)
        CALL FREE_GEMMIE_BUFFER(ap)
    ENDSUBROUTINE

END MODULE  
