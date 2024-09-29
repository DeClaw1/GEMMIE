MODULE SLAE_SOLVER
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE TIMER_MODULE
    USE A2A_OPERATOR_MODULE
    USE CARTESIAN_OPERATORS_MODULE
    USE APPLY_OPERATOR_A2A_MODULE
    USE MPI_UTILITIES_MODULE
    USE GLOBE_SOURCES
    USE CHECK_MEMORY 
    USE INFORMATION_MODULE
    USE LINEAR_ALGEBRA_MODULE
    USE ALIGNED_MEMORY_MANAGER
    USE ARRAYS_UTILITIES
    USE PRECONDITIONERS
    IMPLICIT NONE
    PRIVATE

    INTERFACE SOLVE_IE
        MODULE PROCEDURE SOLVE_IE_SPH
        MODULE PROCEDURE SOLVE_IE_CART
    ENDINTERFACE
    
    INTERFACE UPDATE_GUESS_BY_U_PART
        MODULE PROCEDURE UPDATE_GUESS_BY_SOL_FOR_UP_REC_CART
    ENDINTERFACE

    TYPE PRECOND_DATA
        TYPE(FGMRES_DATA_CMPLX), POINTER :: solver=>NULL()
        CLASS(*), POINTER :: Main_OP=>NULL()
        INTEGER :: PRECOND_TP=PRECOND_NO
    ENDTYPE

    PUBLIC :: UPDATE_GUESS_BY_U_PART
    PUBLIC :: UPDATE_GUESS_BY_SOL_FOR_LOW_CONTRAST_CART
    PUBLIC :: SOLVE_IE
CONTAINS

    SUBROUTINE SOLVE_IE_SPH(A2A_OP, fgmres_ctl, E_bkg, E_sol, E0)
        TYPE(OPERATOR_D2D_MATCH), TARGET,  INTENT(INOUT) :: A2A_OP
        TYPE (FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: E_bkg(:,:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: E_sol(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E0(:,:,:,:)
        COMPLEX(DP), POINTER :: p2(:, :)
        !COMPLEX(DP)  ::  E_guess(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
         !   A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
       ! COMPLEX(DP) ::  E_rhs(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
       !     A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), POINTER  ::  E_guess(:,:,:,: )
        COMPLEX(DP), POINTER  ::  E_rhs(:,:,:,: )
        CLASS(*), POINTER :: pA
        REAL(DP) :: time1
        INTEGER :: L(2)
        time1=GetTime()

        CALL LOGGER('IE solving starts')
        L=SIZE(E_sol)
        CALL ALLOCATE_GEMMIE_BUFFER(L(1), 2, p2)

        E_guess(1: A2A_OP%IE_OP%Domain%Nr, &
            1: A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )&
            =>p2(:,1)

        E_rhs(1: A2A_OP%IE_OP%Domain%Nr, &
            1: A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )&
            =>p2(:,2)

        CALL SHOW_FGMRES_DATA(fgmres_ctl)

        A2A_OP%Mult_counter=0

        A2A_OP%FFT_TIMER%T=R_ZERO
        A2A_OP%ZGEMV_TIMER%T=R_ZERO

        CALL PREPARE_RHS_SPH(A2A_OP, E_bkg, E_rhs)

        IF (ALLOCATED(E0)) THEN
            CALL PREPARE_E_GUESS_SPH(A2A_OP, E0, E_guess)
        ELSE
            E_guess=E_rhs
        ENDIF
        pA=>A2A_OP
        L=SIZE(E_rhs)
        CALL RUN_FGMRES(pA, A2A_OP%ie_op%mpi, fgmres_ctl, L, E_rhs, E_guess, E_sol)

        !CALL RUN_FGMRES_SPH(A2A_OP, fgmres_ctl, E_rhs_sph, E_guess_sph, E_sol_sph)

        CALL FINALIZE_SOLUTION_SPH(A2A_OP, E_sol)
        CALL FREE_GEMMIE_BUFFER(p2)
        CALL PRINT_STATS_SPH(A2A_OP, time1)
    END SUBROUTINE

    SUBROUTINE RUN_FGMRES_SPH(A2A_OP,fgmres_ctl, E_rhs_sph, E_guess_sph, E_sol_sph)
        TYPE(Operator_D2D_MATCH), TARGET, INTENT(INOUT)::A2A_OP
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN)::E_guess_sph(:,:,:,:)
        COMPLEX(DP), INTENT(IN) ::  E_rhs_sph(:,:,:,:)

        COMPLEX(DP), INTENT(INOUT)::E_sol_sph(:,:,:,:)

        TYPE(SEQ_FGMRES_DATA_CMPLX)::seq_solver
        PROCEDURE (MATRIX_VECTOR_MULT_CMPLX), POINTER:: Apply
        PROCEDURE (MANY_DOT_PRODUCTS_CMPLX), POINTER:: MANYDP
        PROCEDURE (InformAboutIteration), POINTER :: InformMe
        TYPE(GMRES_PARAMETERS)::params
        TYPE(RESULT_INFO)::info
        INTEGER :: MM(2)
        INTEGER :: Nloc
        INTEGER(C_INTPTR_T):: buff_size
        CLASS(*), POINTER :: pA
        CHARACTER(len=1024):: message

        Apply=>APPLY_A2A_WRAPPER
        MANYDP=>DISTRIBUTED_DOT_PRODUCT_WRP
        InformMe=>SIMPLE_INFORMER

        params%MaxIt=fgmres_ctl%fgmres_maxit
        params%Tol=fgmres_ctl%misfit
        params%RESTART_RESIDUAL=.FALSE.

        MM(1)=fgmres_ctl%fgmres_buf
        MM(2)=fgmres_ctl%gmres_buf

        Nloc=SIZE(E_sol_sph)

        CALL INIT_SEQ_FGMRES(seq_solver,Nloc,MM,2,params, buff_size)
        WRITE (message,*) 'Solver needs',  REAL(buff_size)*16e0_DP/1024/1024/1024, 'Gb for workspace'
        CALL LOGGER(message)

#ifndef WRAP_VOID_POINTER
        pA=>A2A_OP
#else
        pA%C=>A2A_OP
#endif
        CALL SET_OPERATORS(seq_solver,Apply,MANYDP,informMe, pA)
        CALL SET_DP_INSTANCE(seq_solver,pA)

        CALL CHECK_MEM("FGMRES is starting ..", A2A_OP%IE_OP%mpi)
        CALL SEQ_FGMRES_SOLVE_WRP(seq_solver, Nloc, E_sol_sph, E_guess_sph, E_rhs_sph, info)
        CALL CHECK_MEM("SOLVED", A2A_OP%IE_OP%mpi)

        CALL DELETE_SEQ_FGMRES(seq_solver)

        CALL PRINT_SOLVING_INFO(info)
    END SUBROUTINE
    
    SUBROUTINE SEQ_FGMRES_SOLVE_WRP(solver, Nloc, x, x0, b, info)
        TYPE(SEQ_FGMRES_DATA_CMPLX), INTENT(INOUT)::solver
        INTEGER :: Nloc
        COMPLEX(DP), INTENT(INOUT):: x(Nloc)
        COMPLEX(DP), INTENT(IN)   :: x0(Nloc)
        COMPLEX(DP), INTENT(IN)   :: b(Nloc)
        TYPE(RESULT_INFO), INTENT(OUT)::info
        CALL SEQ_FGMRES_SOLVE(solver, x, x0, b, info)
    ENDSUBROUTINE


    SUBROUTINE PREPARE_RHS_SPH(A2A_OP, E_in, E_out)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(OUT):: E_out(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        REAL(DP) ::  S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta)
                        DO K=E_THETA, E_R
#ifndef not_use_cie
                            E_out(Ir, Itheta, K, Iphi)= E_in(Ir, Itheta, K, Iphi)*S*A2A_OP%sq_sigb(Ir) ! ??
#else
                            E_out(Ir, Itheta, K, Iphi)= E_in(Ir, Itheta, K, Iphi)*S ! ??
#endif
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE RUN_FGMRES(A2A_OP, mpi, fgmres_ctl, Nloc, E_rhs, E_guess, E_sol)
        CLASS(*), POINTER, INTENT(IN) :: A2A_OP
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        INTEGER, INTENT(IN) :: Nloc(2)
        COMPLEX(DP), INTENT(IN)::E_guess(Nloc(1))
        COMPLEX(DP), INTENT(IN) ::  E_rhs(Nloc(1))
        COMPLEX(DP), INTENT(INOUT)::E_sol(Nloc(1))

        TYPE(SEQ_FGMRES_DATA_CMPLX)::seq_solver
        PROCEDURE (MATRIX_VECTOR_MULT_CMPLX), POINTER:: Apply
        PROCEDURE (MANY_DOT_PRODUCTS_CMPLX), POINTER:: MANYDP
        PROCEDURE (InformAboutIteration), POINTER :: InformMe
        TYPE(GMRES_PARAMETERS)::params
        TYPE(RESULT_INFO)::info
        INTEGER :: MM(2), N_prec, I
        INTEGER(C_INTPTR_T):: buff_size
        CLASS(*), POINTER :: pA
        CHARACTER(len=1024):: message

        Apply=>APPLY_A2A_WRAPPER
        MANYDP=>DISTRIBUTED_DOT_PRODUCT_WRP
        InformMe=>SIMPLE_INFORMER

        params%MaxIt=fgmres_ctl%fgmres_maxit
        params%Tol=fgmres_ctl%misfit
        params%RESTART_RESIDUAL=.FALSE.

        MM(1)=fgmres_ctl%fgmres_buf
        MM(2)=fgmres_ctl%gmres_buf
        SELECTCASE (fgmres_ctl%PRECOND_TYPE) 
            CASE(PRECOND_NO, PRECOND_DIAG, PRECOND_BLOCK_DIAG) 
                IF (MM(2)==0) THEN
                    CALL INIT_SEQ_FGMRES(seq_solver, Nloc(2), MM(1:1), 1, params, buff_size)
                ELSE
                    CALL INIT_SEQ_FGMRES(seq_solver, Nloc(2), MM, 2, params, buff_size)
                ENDIF
            CASE (PRECOND_UBLOCK)
                CALL INIT_FGMRES_BLOCK_PRECONDITIONERS(fgmres_ctl, Nloc(2), seq_solver, A2A_OP, buff_size)
                N_prec=SIZE(fgmres_ctl%M)+1
                DO I=2, N_prec
                    seq_solver%solvers(I)%params%MaxIt=fgmres_ctl%N_max(I-1)
                ENDDO
            CASE(PRECOND_LOW_CONTRAST)
                IF (MM(2)==0) THEN
                    CALL INIT_SEQ_FGMRES(seq_solver, Nloc(2), MM(1:1), 1, params, buff_size)
                ELSE
                    CALL INIT_SEQ_FGMRES(seq_solver, Nloc(2), MM, 2, params, buff_size)
                ENDIF
        !        CALL INIT_FGMRES_LC_PRECONDITIONERS(fgmres_ctl, Nloc(2), seq_solver, A2A_OP, buff_size)
        ENDSELECT
        
        CALL SHOW_FGMRES_DATA(fgmres_ctl)
        WRITE (message,*) 'Solver needs',  REAL(buff_size)*16e0_DP/1024/1024/1024, 'Gb for workspace'
        CALL LOGGER(message)

#ifndef WRAP_VOID_POINTER
        pA=>A2A_OP
#else
        pA%C=>A2A_OP
#endif
        CALL SET_OPERATORS(seq_solver, Apply, MANYDP, informMe, pA)
        CALL SET_PRECONDITIONERS(seq_solver, fgmres_ctl%PRECOND_TYPE,  pA)

        CALL SET_DP_INSTANCE(seq_solver, pA)
        CALL CHECK_MEM("FGMRES is starting ..", mpi)
        CALL SEQ_FGMRES_SOLVE_CMPLX(seq_solver, E_sol, E_guess, E_rhs, info)
        CALL CHECK_MEM("SOLVED", mpi)
        CALL BARRIER()
        CALL DELETE_SEQ_FGMRES(seq_solver)

        CALL PRINT_SOLVING_INFO(info)
    END SUBROUTINE
    
    SUBROUTINE PREALLOCATE_MEM_FOR_FGMRES( mpi, fgmres_ctl, Nloc)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        INTEGER, INTENT(IN) :: Nloc
        TYPE(SEQ_FGMRES_DATA_CMPLX)::seq_solver
        PROCEDURE (MATRIX_VECTOR_MULT_CMPLX), POINTER:: Apply
        PROCEDURE (MANY_DOT_PRODUCTS_CMPLX), POINTER:: MANYDP
        PROCEDURE (InformAboutIteration), POINTER :: InformMe
        TYPE(GMRES_PARAMETERS)::params
        INTEGER :: MM(2)
        INTEGER(C_INTPTR_T):: buff_size
        CHARACTER(len=1024):: message

        Apply=>APPLY_A2A_WRAPPER
        MANYDP=>DISTRIBUTED_DOT_PRODUCT_WRP
        InformMe=>SIMPLE_INFORMER

        params%MaxIt=fgmres_ctl%fgmres_maxit
        params%Tol=fgmres_ctl%misfit
        params%RESTART_RESIDUAL=.FALSE.

        MM(1)=fgmres_ctl%fgmres_buf
        MM(2)=fgmres_ctl%gmres_buf
        IF (MM(2)==0) THEN
            CALL INIT_SEQ_FGMRES(seq_solver, Nloc, MM(1:1), 1, params, buff_size)
        ELSE
            CALL INIT_SEQ_FGMRES(seq_solver, Nloc, MM, 2, params, buff_size)
        ENDIF
        
        CALL SHOW_FGMRES_DATA(fgmres_ctl)
        WRITE (message,*) 'Solver needs',  REAL(buff_size)*16e0_DP/1024/1024/1024, 'Gb for workspace'
        CALL LOGGER(message)

        CALL CHECK_MEM("", mpi)

        CALL DELETE_SEQ_FGMRES(seq_solver)

    END SUBROUTINE

    SUBROUTINE SET_PRECONDITIONERS(seq_solver, prec_tp, A2A_OP)
        TYPE(SEQ_FGMRES_DATA_CMPLX), INTENT(INOUT) :: seq_solver
        INTEGER, INTENT(IN) :: prec_tp
        CLASS(*), POINTER, INTENT(IN) :: A2A_OP
        IF (prec_tp==PRECOND_NO) RETURN
        SELECT TYPE(A2A_OP)
            TYPE IS (OPERATOR_D2D_MATCH_CART) 
                CALL SET_PRECONDITIONERS_CART(seq_solver, prec_tp, A2A_OP)
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE SET_PRECONDITIONERS_CART(seq_solver, prec_tp, A2A_OP)
        TYPE(SEQ_FGMRES_DATA_CMPLX), INTENT(INOUT) :: seq_solver
        INTEGER, INTENT(IN) :: prec_tp
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: A2A_OP
        SELECTCASE (prec_tp) 
            CASE (PRECOND_DIAG)
                seq_solver%solvers(seq_solver%Depth)%FF%PrecondRight=>APPLY_A2A_WRAPPER 
                seq_solver%solvers(seq_solver%Depth)%Mright=>A2A_OP%PREC_OP
            CASE (PRECOND_BLOCK_DIAG) 
            CASE (PRECOND_UBLOCK)
                CALL SET_UBLOCK_PRECOND_CART(seq_solver, A2A_OP)
            CASE (PRECOND_LOW_CONTRAST)
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE SET_LOW_CONTRAST_PRECOND_CART(seq_solver, A2A_OP)
        TYPE(SEQ_FGMRES_DATA_CMPLX), INTENT(INOUT) :: seq_solver
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: A2A_OP
        INTEGER ::  K
        TYPE(PRECOND_DATA), POINTER :: P_D

        ALLOCATE(P_D)
        P_D%PRECOND_TP=PRECOND_LOW_CONTRAST
        P_D%Main_OP=>A2A_OP
        K=seq_solver%Depth
        P_D%solver=>seq_solver%solvers(K)
        seq_solver%solvers(K-1)%FF%PrecondRight=>APPLY_A2A_WRAPPER 
        seq_solver%solvers(K-1)%Mright=>P_D
        seq_solver%solvers(K-1)%FF%Set_Tolerance=>UPDATE_TOLERANCE_WRP
    ENDSUBROUTINE
    
    SUBROUTINE SET_UBLOCK_PRECOND_CART(seq_solver, A2A_OP)
        TYPE(SEQ_FGMRES_DATA_CMPLX), INTENT(INOUT) :: seq_solver
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: A2A_OP
        TYPE(OPERATOR_D2D_MATCH_CART), POINTER  :: pA
        INTEGER :: I
        TYPE(PRECOND_DATA), POINTER :: P_D
        pA=>A2A_OP
        DO I=2, seq_solver%Depth
            IF (ASSOCIATED(pA%PREC_A2A)) THEN
                ALLOCATE(P_D)
!                pA%PREC_OP=>P_D
                P_D%Main_OP=>pA
                P_D%solver=>seq_solver%solvers(I)
                seq_solver%solvers(I-1)%FF%PrecondRight=>APPLY_A2A_WRAPPER 
                seq_solver%solvers(I-1)%Mright=>P_D
                seq_solver%solvers(I-1)%FF%Set_Tolerance=>UPDATE_TOLERANCE_WRP
                seq_solver%solvers(I)%A=>pA%PREC_A2A
                pA=>pA%PREC_A2A
            ELSE
                seq_solver%solvers(I)%A=>pA
            ENDIF
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE INIT_FGMRES_BLOCK_PRECONDITIONERS(fgmres_ctl, Nloc, seq_solver, A2A_OP, buff_size)
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        INTEGER, INTENT(IN) :: Nloc
        TYPE(SEQ_FGMRES_DATA_CMPLX), INTENT(INOUT) :: seq_solver
        CLASS(*), POINTER, INTENT(IN) :: A2A_OP
        INTEGER(C_INTPTR_T), INTENT(OUT) :: buff_size
            SELECT TYPE(A2A_OP)
                TYPE IS (OPERATOR_D2D_MATCH_CART) 
                    CALL INIT_FGMRES_BLOCK_PRECONDITIONERS_CART(fgmres_ctl,&
                       Nloc, seq_solver, A2A_OP, buff_size)
            ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE INIT_FGMRES_LC_PRECONDITIONERS(fgmres_ctl, Nloc, seq_solver, A2A_OP, buff_size)
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        INTEGER, INTENT(IN) :: Nloc
        TYPE(SEQ_FGMRES_DATA_CMPLX), INTENT(INOUT) :: seq_solver
        CLASS(*), POINTER, INTENT(IN) :: A2A_OP
        INTEGER(C_INTPTR_T), INTENT(OUT) :: buff_size
            SELECT TYPE(A2A_OP)
                TYPE IS (OPERATOR_D2D_MATCH_CART) 
                    CALL INIT_FGMRES_LOW_CONTRAST_PREC_CART(fgmres_ctl,&
                       Nloc, seq_solver, A2A_OP, buff_size)
            ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE INIT_FGMRES_BLOCK_PRECONDITIONERS_CART (fgmres_ctl, Nloc, seq_solver, A2A_OP, buff_size)
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        INTEGER, INTENT(IN) :: Nloc
        TYPE(SEQ_FGMRES_DATA_CMPLX), INTENT(INOUT) :: seq_solver
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(IN) :: A2A_OP
        INTEGER(C_INTPTR_T), INTENT(OUT) :: buff_size
        TYPE(OPERATOR_D2D_MATCH_CART), POINTER  :: pA
        INTEGER :: I, Nu(SIZE(fgmres_ctl%Nz)+1), MM(SIZE(fgmres_ctl%Nz)+1)
        TYPE(GMRES_PARAMETERS)::params
        pA=>A2A_OP
        Nu(1)=Nloc
        DO I=2, SIZE(fgmres_ctl%Nz)+1 
            IF (ASSOCIATED(pA%PREC_A2A)) THEN
                Nu(I)=(Nloc*pA%PREC_A2A%ie_op%col%Nz)/A2A_OP%ie_op%col%Nz
                pA=>pA%PREC_A2A
            ELSE
                Nu(I)=pA%Nu
            ENDIF
        ENDDO
        params%MaxIt=fgmres_ctl%fgmres_maxit
        params%Tol=fgmres_ctl%misfit
        params%RESTART_RESIDUAL=.FALSE.
        MM(1)=fgmres_ctl%fgmres_buf
        MM(2:)=fgmres_ctl%M
        CALL INIT_SEQ_FGMRES(seq_solver, Nu, MM, params, buff_size)
    ENDSUBROUTINE
    
    SUBROUTINE INIT_FGMRES_LOW_CONTRAST_PREC_CART (fgmres_ctl, Nloc, seq_solver, A2A_OP, buff_size)
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        INTEGER, INTENT(IN) :: Nloc
        TYPE(SEQ_FGMRES_DATA_CMPLX), INTENT(INOUT) :: seq_solver
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(IN) :: A2A_OP
        INTEGER(C_INTPTR_T), INTENT(OUT) :: buff_size
        TYPE(OPERATOR_D2D_MATCH_CART), POINTER  :: pA
        INTEGER ::  MM(3)
        TYPE(GMRES_PARAMETERS)::params
        pA=>A2A_OP
        params%MaxIt=fgmres_ctl%fgmres_maxit
        params%Tol=fgmres_ctl%misfit
        params%RESTART_RESIDUAL=.FALSE.
        MM(1)=fgmres_ctl%fgmres_buf
        MM(2)=fgmres_ctl%gmres_buf
        MM(3)=fgmres_ctl%M(1)
        CALL INIT_SEQ_FGMRES(seq_solver, Nloc, MM, 3,  params, buff_size)
    ENDSUBROUTINE


#ifndef NO_PGIEM2G 
    !J_BNDS(:,1)=[1, 1, 0,0,0,   1,  Domain%Ny_loc(1)]
    !J_BNDS(:,2)=[Domain%Nz, 3, Pz, Px, Py,  Domain%Nx,   Domain%Ny_loc(2)]
    
    SUBROUTINE SOLVE_IE_CART(A2A_OP, fgmres_ctl, E_bkg, E_sol, E0)
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: A2A_OP
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: E_bkg(:,:,:,:,:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: E_sol(:,:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E0(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: p2(:, :)
        COMPLEX(DP), POINTER :: pE_rhs(:), pE_guess(:), pE_sol(:)
        CLASS(*), POINTER :: pA
        INTEGER :: L, Nloc2(2)
        REAL(DP) :: time1
        time1=GetTime()
        CALL LOGGER('IE solving starts')

        L=SIZE(E_bkg)
        CALL ALLOCATE_GEMMIE_BUFFER(L, 3, p2)

        pE_rhs=>p2(:, 1)
        pE_guess=>p2(:, 2)
        pE_sol=>p2(:, 3)

        CALL PREPARE_RHS_CART(A2A_OP, E_bkg, pE_rhs)
        IF (ALLOCATED(E0)) THEN
            CALL PREPARE_E_GUESS_CART(A2A_OP, E0, pE_guess)
        ELSE
            pE_guess=pE_rhs
        ENDIF
    
        pA=>A2A_OP 
        CALL DROP_INTERNAL_COUNTERS(A2A_OP)
        CALL UPDATE_E_GUESS_BY_SCALING_CART(A2A_OP, pE_rhs, pE_guess)

        Nloc2=SIZE(pE_rhs)
        CALL RUN_FGMRES(pA, A2A_OP%mpi, fgmres_ctl, Nloc2, &
            pE_rhs, pE_guess, pE_sol)

        CALL FINALIZE_SOLUTION_CART(A2A_OP, pE_sol, E_sol)

        CALL FREE_GEMMIE_BUFFER(p2)
        CALL PRINT_STATS_CART(A2A_OP, time1)
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE UPDATE_GUESS_BY_SOL_FOR_UP_REC_CART(A2A_OP, UP_A2A_OP,  fgmres_ctl, E_bkg, E_guess)
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: A2A_OP
        TYPE(OPERATOR_D2D_MATCH_CART), POINTER,  INTENT(IN) :: UP_A2A_OP
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: E_bkg(:,:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: E_guess(:,:,:,:,:,:,:)
        INTEGER :: Nloc
        IF (.NOT. ASSOCIATED(UP_A2A_OP)) RETURN

        IF (ASSOCIATED(A2A_OP%PREC_A2A, UP_A2A_OP)) THEN
            Nloc=SIZE(E_bkg)
            CALL PREALLOCATE_MEM_FOR_FGMRES( A2A_OP%mpi, fgmres_ctl, Nloc)
        ENDIF

        CALL UPDATE_GUESS_BY_SOL_FOR_UP_REC_CART(A2A_OP, UP_A2A_OP%PREC_A2A, &
            fgmres_ctl, E_bkg, E_guess)
        CALL UPDATE_GUESS_BY_SOL_FOR_UP_CART(A2A_OP, UP_A2A_OP, fgmres_ctl, E_bkg, E_guess)
    ENDSUBROUTINE

    SUBROUTINE UPDATE_GUESS_BY_SOL_FOR_UP_CART(M_A2A_OP, W_A2A_OP, fgmres_ctl, E_bkg, E_guess)
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: M_A2A_OP
        TYPE(OPERATOR_D2D_MATCH_CART), POINTER,  INTENT(IN) :: W_A2A_OP
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: E_bkg(:,:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: E_guess(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: p2(:, :)
        COMPLEX(DP), POINTER :: pE_rhs(:), pE_guess(:), pE_sol(:)
        TYPE (FGMRES_CTL_TYPE) :: fgmres_ctl2
        CLASS(*), POINTER :: pA
        INTEGER :: L, Nloc2(2)
        INTEGER :: S2(7,2)
        REAL(DP) :: time1
        IF (.NOT. ASSOCIATED(W_A2A_OP)) RETURN
        time1=GetTime()
        CALL LOGGER('Start to update initial guess by solving IE for upper part of model')
        fgmres_ctl2%misfit=fgmres_ctl%misfit
        fgmres_ctl2%fgmres_buf=fgmres_ctl%fgmres_buf
        fgmres_ctl2%gmres_buf=fgmres_ctl%gmres_buf
        fgmres_ctl2%PRECOND_TYPE=PRECOND_NO

        L=SIZE(E_bkg)
        CALL ALLOCATE_GEMMIE_BUFFER(L, 3, p2)

        pE_rhs=>p2(:, 1)
        pE_guess=>p2(:, 2)
        pE_sol=>p2(:, 3)

        CALL PREPARE_RHS_CART(M_A2A_OP, E_bkg, pE_rhs)
        IF (ALLOCATED(E_guess)) THEN
            CALL PREPARE_E_GUESS_CART(M_A2A_OP, E_guess, pE_guess)
        ELSE
            S2(:, 1)=LBOUND(E_bkg)
            S2(:, 2)=UBOUND(E_bkg)
            CALL REALLOCATE_IF_SHAPE_DIFFERENT(E_guess, S2)
            pE_guess=pE_rhs
        ENDIF
    
        pA=>W_A2A_OP 
        CALL DROP_INTERNAL_COUNTERS(W_A2A_OP) 
        Nloc2(1)=SIZE(pE_rhs)
        Nloc2(2)=SIZE(pE_rhs)*W_A2A_OP%ie_op%col%Nz/M_A2A_OP%ie_op%col%Nz

        CALL UPDATE_E_GUESS_BY_SCALING_CART(M_A2A_OP, pE_rhs, pE_guess)
        CALL UPDATE_RHS_FOR_UPPER_PART (M_A2A_OP, Nloc2(2), pE_guess,  pE_rhs)

        CALL RUN_FGMRES(pA, W_A2A_OP%mpi, fgmres_ctl2, Nloc2, &
            pE_rhs, pE_guess, pE_sol)

        CALL PREPARE_RHS_CART(M_A2A_OP, E_bkg, pE_rhs)
        CALL UPDATE_LOWER_PART (M_A2A_OP, Nloc2(2), pE_rhs,  pE_sol)

        CALL UPDATE_E_GUESS_BY_SCALING_CART(M_A2A_OP, pE_rhs, pE_guess, pE_sol)

        CALL FINALIZE_SOLUTION_CART(M_A2A_OP, pE_sol, E_guess)
        CALL FREE_GEMMIE_BUFFER(p2)
        CALL PRINT_STATS_CART(W_A2A_OP, time1)
    ENDSUBROUTINE
    
    SUBROUTINE UPDATE_GUESS_BY_SOL_FOR_LOW_CONTRAST_CART(A2A_OP, fgmres_ctl, E_bkg, E_guess)
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: A2A_OP
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: E_bkg(:,:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: E_guess(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: p2(:, :)
        COMPLEX(DP), POINTER :: pE_rhs(:), pE_guess(:), pE_sol(:)
        TYPE (FGMRES_CTL_TYPE) :: fgmres_ctl2
        CLASS(*), POINTER :: pA
        INTEGER :: L, Nloc2(2)
        INTEGER :: S2(7,2)
        REAL(DP) :: time1
        time1=GetTime()
        CALL LOGGER('Start to update initial guess by solving IE for low contrast  model')
        fgmres_ctl2%misfit=fgmres_ctl%misfit
        fgmres_ctl2%fgmres_buf=fgmres_ctl%fgmres_buf
        fgmres_ctl2%gmres_buf=fgmres_ctl%gmres_buf
        fgmres_ctl2%PRECOND_TYPE=PRECOND_NO
        fgmres_ctl2%fgmres_maxit=1

        L=SIZE(E_bkg)
        CALL ALLOCATE_GEMMIE_BUFFER(L, 3, p2)

        pE_rhs=>p2(:, 1)
        pE_guess=>p2(:, 2)
        pE_sol=>p2(:, 3)

        CALL PREPARE_RHS_CART(A2A_OP, E_bkg, pE_rhs)

        IF (ALLOCATED(E_guess)) THEN
            CALL PREPARE_E_GUESS_CART(A2A_OP, E_guess, pE_guess)
        ELSE
            S2(:, 1)=LBOUND(E_bkg)
            S2(:, 2)=UBOUND(E_bkg)
            CALL REALLOCATE_IF_SHAPE_DIFFERENT(E_guess, S2)
            pE_guess=pE_rhs
        ENDIF
    
        pA=>A2A_OP 
        Nloc2=SIZE(pE_rhs)

        CALL SHRINK_SIGA_TO_LOW_CONTRAST(A2A_OP, fgmres_ctl%max_c)
        CALL DROP_INTERNAL_COUNTERS(A2A_OP)
        CALL RUN_FGMRES(pA, A2A_OP%mpi, fgmres_ctl2, Nloc2, &
            pE_rhs, pE_guess, pE_sol)
        CALL RESTORE_IE_OP_SIGA(A2A_OP)

        CALL FINALIZE_SOLUTION_CART(A2A_OP, pE_sol, E_guess)
        CALL FREE_GEMMIE_BUFFER(p2)
        CALL PRINT_STATS_CART(A2A_OP, time1)
    ENDSUBROUTINE


    SUBROUTINE PRINT_STATS_CART(A2A_OP, time1)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        REAL(DP), INTENT(IN) :: time1
        REAL(DP) :: time2
        time2=GetTime()

        CALL LOGGER('Solving has been finished')
        CALL PRINT_CALC_TIME('Total time:                               ', &
            time2-time1)
        CALL PRINT_CALC_TIME('Time for multiplications:                 ', &
            A2A_OP%ie_op%counter%apply)
        CALL PRINT_CALC_TIME('Time for dot products:                    ', &
            A2A_OP%ie_op%counter%dotprod)
        CALL PRINT_CALC_TIME('Average dot product:                      ', &
            A2A_OP%ie_op%counter%dotprod/A2A_OP%ie_op%counter%dotprod_num)
        CALL PRINT_CALC_TIME('Average fftw forward:                     ', &
            A2A_OP%ie_op%counter%mult_fftw/A2A_OP%ie_op%counter%mult_num)
        CALL PRINT_CALC_TIME('Average fftw backward:                    ', &
            A2A_OP%ie_op%counter%mult_fftw_b/A2A_OP%ie_op%counter%mult_num)
        CALL PRINT_CALC_TIME('Average zgemv:                            ', &
            A2A_OP%ie_op%counter%mult_zgemv/A2A_OP%ie_op%counter%mult_num)
        CALL PRINT_CALC_TIME('Average mult:                             ',&
            A2A_OP%ie_op%counter%apply/A2A_OP%ie_op%counter%mult_num)
        CALL PRINT_CALC_TIME('Total mult/dp:                            ', &
            A2A_OP%ie_op%counter%apply/A2A_OP%ie_op%counter%dotprod)
        CALL PRINT_CALC_TIME('Average mult/dp:                          ',&
            & A2A_OP%ie_op%counter%apply/A2A_OP%ie_op%counter%dotprod&
            *A2A_OP%ie_op%counter%dotprod_num/A2A_OP%ie_op%counter%mult_num)
        CALL PRINT_CALC_NUMBER('Number of matrix-vector multiplications:',&
            A2A_OP%ie_op%counter%mult_num)
        CALL PRINT_CALC_NUMBER('Number of dotproducts:                  ', &
            A2A_OP%ie_op%counter%dotprod_num)

    ENDSUBROUTINE
#endif

    SUBROUTINE PREPARE_E_GUESS_SPH(A2A_OP, E0, E_guess_sph)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: E0(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(OUT):: E_guess_sph(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K, I_bkg
        COMPLEX(DP) :: asiga, sigb

        REAL(DP) :: S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta)
                        I_bkg=A2A_OP%IE_OP%Domain%Mr1+Ir-1
                        sigb=A2A_OP%IE_OP%Bkg%Layers(I_bkg)%c_sigma
                        asiga=C_TWO*A2A_OP%sq_sigb(Ir)/(A2A_OP%siga(Ir, Itheta, Iphi)+CONJG(sigb))
                        DO K=E_THETA, E_R
#ifndef not_use_cie
                            E_guess_sph(Ir, Itheta, K, Iphi)= E0(Ir, Itheta, K, Iphi)*S/asiga
#else
                            E_guess_sph(Ir, Itheta, K, Iphi)= E0(Ir, Itheta, K, Iphi)*S
#endif
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_SOLUTION_SPH(A2A_OP, E_sol_sph)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(INOUT) :: E_sol_sph(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K, I_bkg
        COMPLEX(DP) :: asiga, sigb
        REAL(DP) ::  S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        I_bkg=A2A_OP%IE_OP%Domain%Mr1+Ir-1
                        sigb=A2A_OP%IE_OP%Bkg%Layers(I_bkg)%c_sigma
                        S=A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta)
                        asiga=C_TWO*A2A_OP%sq_sigb(Ir)/(A2A_OP%siga(Ir, Itheta, Iphi)+CONJG(sigb))
                        DO K=E_THETA, E_R
#ifndef not_use_cie
                            E_sol_sph(Ir, Itheta, K, Iphi)= E_sol_sph(Ir, Itheta, K, Iphi)/S*asiga
#else
                            E_sol_sph(Ir, Itheta, K, Iphi)= E_sol_sph(Ir, Itheta, K, Iphi)/S
#endif
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE
    SUBROUTINE PRINT_STATS_SPH(A2A_OP, time1)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP
        REAL(DP), INTENT(IN) :: time1
        REAL(DP) :: time2
        time2=GetTime()

        CALL LOGGER('Solving has been finished')
        CALL PRINT_CALC_TIME('Total time:                               ', &
            time2-time1)

        CALL PRINTF_LOG("Number of matrix-vector multiplications:", A2A_OP%Mult_counter)
        CALL PRINTF_LOG("Time for FFT :", A2A_OP%FFT_TIMER%T)
        CALL PRINTF_LOG("Time for ZGEMV :", A2A_OP%ZGEMV_TIMER%T)
    ENDSUBROUTINE

    RECURSIVE SUBROUTINE APPLY_A2A_WRAPPER(A,v_in,v_out)
        CLASS(*), POINTER, INTENT(IN) :: A
        COMPLEX(DP), INTENT(IN)::v_in(:)
        COMPLEX(DP), INTENT(INOUT)::v_out(:)
        SELECT TYPE (A)
            TYPE IS (OPERATOR_D2D_MATCH)
                CALL APPLY_OPERATOR_A2A_SPH(A, v_in, v_out, APPLY_FULL_OPERATOR_PRECOND)
            TYPE IS (OPERATOR_D2D_MATCH_CART)
                CALL APPLY_A2A_CART_CIE (A, v_in, v_out)
            TYPE IS (DIAG_PRECOND_DATA)
                CALL APPLY_DIAG_PRECONDITIONER (A, v_in, v_out)
                CALL UPDATE_GUESS_BY_CIE(A%Main_OP, v_in, v_out)
            TYPE IS (PRECOND_DATA)
                IF (A%PRECOND_TP==PRECOND_LOW_CONTRAST) THEN
                    CALL APPLY_LOW_CONTRAST_PRECONDITIONER (A, v_in, v_out)
                ELSE
                    CALL APPLY_PRECONDITIONER (A, v_in, v_out)
                ENDIF
            CLASS DEFAULT 
                CALL LOGGER_ERROR("WRONG TYPE FOR OPERATOR A2A in "//__FILE__)
                CALL FINALIZE_GEMMIE()
                STOP 3
        ENDSELECT

    ENDSUBROUTINE
    

    SUBROUTINE DISTRIBUTED_DOT_PRODUCT_WRP(M, v, K, res, p)
        COMPLEX(DP),  INTENT(IN):: M(:,:)
        COMPLEX(DP),  INTENT(IN):: v(:)
        INTEGER    ,  INTENT(IN):: K
        COMPLEX(DP),  INTENT(INOUT):: res(:)
        CLASS(*)   , POINTER,  INTENT(IN)::p
            REAL(DP) :: time1, time2

        SELECT TYPE (p)
            TYPE IS (OPERATOR_D2D_MATCH)
                CALL DISTRIBUTED_MV_PRODUCT(M, v, K, res, p%IE_OP%mpi)
            TYPE IS (OPERATOR_D2D_MATCH_CART)
                time1=GetTime()

                CALL DISTRIBUTED_MV_PRODUCT(M, v, K, res, p%mpi)
                time2=GetTime()
                p%ie_op%counter%dotprod_num=p%ie_op%counter%dotprod_num+K
                p%ie_op%counter%dotprod=p%ie_op%counter%dotprod+time2-time1
            CLASS DEFAULT 
                CALL LOGGER_ERROR("WRONG TYPE FOR OPERATOR A2A")
                CALL FINALIZE_GEMMIE()
                STOP 3
        ENDSELECT

    ENDSUBROUTINE

!#define GS
    SUBROUTINE APPLY_PRECONDITIONER (P, v_in, v_out)
        TYPE (PRECOND_DATA), INTENT(INOUT) :: P
        COMPLEX(DP), TARGET, INTENT(IN)::v_in(:)
        COMPLEX(DP), TARGET, INTENT(INOUT)::v_out(:)
        COMPLEX(DP), POINTER :: v_in2(:), v_out2(:)
        COMPLEX(DP) :: tmp(0:0)
        INTEGER :: L
        TYPE(RESULT_INFO) :: info
        v_in2=>NULL()
        IF (SIZE(v_in)>0) THEN
            CALL ALLOCATE_GEMMIE_BUFFER(SIZE(v_in), v_in2)
            v_in2=C_ZERO!v_in
            CALL GMRES_SOLVE(P%solver, v_out, v_in2, v_in, info)
        ELSE
            CALL GMRES_SOLVE(P%solver, v_out, tmp, v_in, info)
        ENDIF
        IF (SIZE(v_in)==P%solver%Nloc) THEN
            CALL FREE_GEMMIE_BUFFER(v_in2)
            RETURN
        ENDIF
#ifndef GS
        CALL FREE_GEMMIE_BUFFER(v_in2)
        RETURN
#else
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(v_out), v_out2)
        L=P%solver%Nloc
        v_in2(1:L)=v_out(1:L)
        v_in2(L+1:)=C_ZERO
        CALL APPLY_A2A_WRAPPER(p%Main_OP, v_in2, v_out2)
        v_out(L+1:)=v_in(L+1:)-v_out2(L+1:)
        CALL FREE_GEMMIE_BUFFER(v_in2)
        CALL FREE_GEMMIE_BUFFER(v_out2)
#endif

    ENDSUBROUTINE
    
    SUBROUTINE APPLY_LOW_CONTRAST_PRECONDITIONER (P, v_in, v_out)
        TYPE (PRECOND_DATA), INTENT(INOUT) :: P
        COMPLEX(DP), TARGET, INTENT(IN)::v_in(:)
        COMPLEX(DP), TARGET, INTENT(INOUT)::v_out(:)
        COMPLEX(DP), POINTER :: v_in2(:)
        COMPLEX(DP) :: tmp(0:0)
        TYPE(RESULT_INFO) :: info
        v_in2=>NULL()
        PRINT*, 'AAA'
        SELECTTYPE (pp=>P%Main_OP)
            TYPE IS (OPERATOR_D2D_MATCH_CART)
                CALL SHRINK_SIGA_TO_LOW_CONTRAST(pp, 100.0_DP)
        ENDSELECT
        IF (SIZE(v_in)>0) THEN
            CALL ALLOCATE_GEMMIE_BUFFER(SIZE(v_in), v_in2)
            v_in2=C_ZERO!v_in
            CALL GMRES_SOLVE(P%solver, v_out, v_in2, v_in, info)
        ELSE
            CALL GMRES_SOLVE(P%solver, v_out, tmp, v_in, info)
        ENDIF
        CALL FREE_GEMMIE_BUFFER(v_in2)

        SELECTTYPE (pp=>P%Main_OP)
            TYPE IS (OPERATOR_D2D_MATCH_CART)
                CALL RESTORE_IE_OP_SIGA(pp)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE UPDATE_GUESS_BY_CIE(A2A_OP, v_in, v_out)
        CLASS(*), POINTER, INTENT(IN) :: A2A_OP
        COMPLEX(DP), TARGET, INTENT(IN)::v_in(:)
        COMPLEX(DP), TARGET, INTENT(INOUT)::v_out(:)
        COMPLEX(DP), POINTER :: p(:)
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(v_in), p)
        CALL APPLY_A2A_WRAPPER(A2A_OP, v_out, p)
        v_out=v_in+v_out-p
        CALL FREE_GEMMIE_BUFFER(p)
    ENDSUBROUTINE
    
    SUBROUTINE UPDATE_LOWER_PART (A2A_OP, Nloc, pE_bkg,  pE_guess)
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: Nloc
        COMPLEX(DP), TARGET, INTENT(IN):: pE_bkg(:)
        COMPLEX(DP), TARGET, INTENT(INOUT):: pE_guess(:)
        COMPLEX(DP), POINTER :: tmp(:,:), v_in(:), v_out(:)
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(pE_guess), 2 , tmp)
        v_in=>tmp(:,1)
        v_out=>tmp(:,2)
        v_in(1:Nloc)=pE_guess(1:Nloc)
        v_in(Nloc+1:)=C_ZERO

        CALL APPLY_A2A_CART_CIE (A2A_OP, v_in, v_out)

        pE_guess(Nloc+1:)=pE_bkg(Nloc+1:)-v_out(Nloc+1:)
        CALL FREE_GEMMIE_BUFFER(tmp)

    ENDSUBROUTINE
    
    SUBROUTINE UPDATE_RHS_FOR_UPPER_PART (A2A_OP, Nloc, pE_guess,  pE_rhs)
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: A2A_OP
        INTEGER, INTENT(IN) :: Nloc
        COMPLEX(DP), TARGET, INTENT(IN):: pE_guess(:)
        COMPLEX(DP), TARGET, INTENT(INOUT):: pE_rhs(:)
        COMPLEX(DP), POINTER :: tmp(:,:), v_in(:), v_out(:)
        CALL ALLOCATE_GEMMIE_BUFFER(SIZE(pE_guess), 2 , tmp)
        v_in=>tmp(:,1)
        v_out=>tmp(:,2)
        v_in(Nloc+1:)=pE_guess(Nloc+1:)
        v_in(1:Nloc)=C_ZERO

        CALL APPLY_A2A_CART_CIE (A2A_OP, v_in, v_out)

        pE_rhs(1:Nloc)=pE_rhs(1:Nloc)-v_out(1:Nloc)
        CALL FREE_GEMMIE_BUFFER(tmp)

    ENDSUBROUTINE

    SUBROUTINE UPDATE_TOLERANCE_WRP(A, tol_new, tol_old) 
        CLASS(*), POINTER, INTENT(IN) :: A
        REAL(DP), INTENT(IN) ::tol_new
        REAL(DP), INTENT(OUT) ::tol_old
        SELECT TYPE (A)
            TYPE IS (FGMRES_DATA_CMPLX)
                tol_old=A%params%tol
                IF (tol_new >R_ZERO)  A%params%tol=tol_new 
            TYPE IS (PRECOND_DATA)
                tol_old=A%solver%params%tol
                IF (tol_new >R_ZERO) A%solver%params%tol=tol_new
            CLASS DEFAULT 
                CALL LOGGER_ERROR("WRONG TYPE FOR OPERATOR A2A")
                CALL FINALIZE_GEMMIE()
                STOP 3
        ENDSELECT
    ENDSUBROUTINE
END MODULE  
