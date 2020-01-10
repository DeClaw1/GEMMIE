MODULE SLAE_SOLVER
    USE PRECISION_CONTROL_MODULE
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE CTL_TYPES
    USE LOGGER_MODULE
    USE OPERATORS_MODULE
    USE APPLY_OPERATOR_A2A_MODULE
    USE MPI_UTILITIES_MODULE 
    IMPLICIT NONE
    PRIVATE

!For integral equation kernel!

    PUBLIC:: Solve_IE
    
    CONTAINS

    SUBROUTINE Solve_IE(IE_OP, fgmres_ctl, E_bkg, E_sol, E0)
        TYPE(Operator_A2A),INTENT(INOUT) :: IE_OP
        TYPE (FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: E_bkg(:,:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: E_sol(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E0(:,:,:,:)
        COMPLEX(DP) ::  E_guess(IE_OP%Anomaly%Nr, IE_OP%GRID_LAT%Ntheta, 3, &
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP) ::  E_rhs(IE_OP%Anomaly%Nr, IE_OP%GRID_LAT%Ntheta, 3, &
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )

        CALL LOGGER('IE solving starts')

        CALL PREPARE_RHS(IE_OP, E_bkg, E_rhs)
        
        IF (ALLOCATED(E0)) THEN
            CALL PREPARE_E_GUESS(IE_OP, E0, E_GUESS)
        ELSE
            E_guess=E_sol
        ENDIF

        CALL RUN_FGMRES(ie_op, fgmres_ctl, E_rhs, E_guess, E_sol)

        CALL FINALIZE_SOLUTION(IE_OP, E_sol)
        
        CALL LOGGER('Solving has been finished')
    END SUBROUTINE

    SUBROUTINE RUN_FGMRES(ie_op,fgmres_ctl, E_rhs, E_guess, E_sol)
        TYPE(Operator_A2A), TARGET, INTENT(INOUT)::ie_op
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN)::E_guess(:,:,:,:)
        COMPLEX(DP), INTENT(IN) ::  E_rhs(:,:,:,:)

        COMPLEX(DP), INTENT(INOUT)::E_sol(:,:,:,:)

        TYPE(SEQ_FGMRES_DATA)::seq_solver
        PROCEDURE (MatrixVectorMult), POINTER:: Apply
        PROCEDURE (MANYDOTPRODUCTS), POINTER:: MANYDP
        PROCEDURE (InformAboutIteration), POINTER :: InformMe
        TYPE(GMRES_PARAMETERS)::params
        TYPE(RESULT_INFO)::info
        INTEGER :: MM(2)
        INTEGER :: Nloc
        INTEGER(C_INTPTR_T):: buff_size
        CLASS(*), POINTER :: pA
        CHARACTER(len=1024):: message
        CHARACTER(LEN=*), PARAMETER  :: info_fmt = "(A, I6, A, ES10.2E2)"
        
        Apply=>APPLY_A2A_WRAPPER
        MANYDP=>DISTRIBUTED_DOT_PRODUCT
        InformMe=>Information
        
        params%MaxIt=fgmres_ctl%fgmres_maxit
        params%Tol=fgmres_ctl%misfit
        params%RESTART_RESIDUAL=.FALSE.

        MM(1)=fgmres_ctl%fgmres_buf
        MM(2)=fgmres_ctl%gmres_buf

        Nloc=SIZE(E_sol)

        CALL INIT_SEQ_FGMRES(seq_solver,Nloc,MM,2,params, buff_size)
        WRITE (message,*) 'Solver needs',  buff_size*16.0/1024/1024/1024, 'Gb for workspace'
        CALL LOGGER(message)
        
        pA=>IE_OP
        CALL SET_OPERATORS(seq_solver,Apply,MANYDP,informMe, pA)
        CALL SET_DP_INSTANCE(seq_solver,pA)
        
        CALL SEQ_FGMRES_SOLVE(seq_solver, E_sol, E_guess, E_rhs, info)

        CALL DELETE_SEQ_FGMRES(seq_solver)

        SELECT CASE (info%stat) 
            CASE(CONVERGED)
                WRITE(message,info_fmt) 'GFGMRES converged in', info%Iterations, &
                    &' iterations with misfit:',info%be 
            CASE(NON_TRUE_CONVERGED) 
                WRITE(message,info_fmt) 'GFGMRES  more or less converged in', info%Iterations, &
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
    END SUBROUTINE


    SUBROUTINE PREPARE_RHS(IE_OP, E_in, E_out)
        TYPE(OPERATOR_A2A), INTENT(IN) :: IE_OP 
        COMPLEX(DP), INTENT(IN) :: E_in(IE_OP%Anomaly%Nr, IE_OP%GRID_LAT%Ntheta, 1:3, &
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(OUT):: E_out(IE_OP%Anomaly%Nr, IE_OP%GRID_LAT%Ntheta, 1:3, &
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        REAL(DP) :: S1, S
        DO Iphi=IE_OP%GRID_LAT%Nphi_loc(1), IE_OP%GRID_LAT%Nphi_loc(2)
            DO Itheta=1, IE_OP%GRID_LAT%Ntheta
                S1=SQRT(IE_OP%GRID_LAT%SC_Theta_d(1,1,Ir)*IE_OP%GRID_LAT%dphi)
                DO Ir=1, IE_OP%Anomaly%Nr
                    S=S1*IE_OP%sq_v_r(Ir)
                    DO K=E_THETA, E_R
                        E_out(Ir, Itheta, K, Iphi)= E_in(Ir, Itheta, K, Iphi)*S*IE_OP%sq_sigb(Ir) ! ??
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE PREPARE_E_GUESS(IE_OP, E0, E_GUESS)
        TYPE(OPERATOR_A2A), INTENT(IN) :: IE_OP 
        COMPLEX(DP), INTENT(IN) :: E0(IE_OP%Anomaly%Nr, IE_OP%GRID_LAT%Ntheta, 1:3, &
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        COMPLEX(DP), INTENT(OUT):: E_GUESS(IE_OP%Anomaly%Nr, IE_OP%GRID_LAT%Ntheta, 1:3, &
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) :: asiga, dsig, gsig
        REAL(DP) :: S1, S
        DO Iphi=IE_OP%GRID_LAT%Nphi_loc(1), IE_OP%GRID_LAT%Nphi_loc(2)
            DO Itheta=1, IE_OP%GRID_LAT%Ntheta
                S1=SQRT(IE_OP%GRID_LAT%SC_Theta_d(1,1,Itheta)*IE_OP%GRID_LAT%dphi)
                DO Ir=1, IE_OP%Anomaly%Nr
                    S=S1*IE_OP%sq_v_r(Ir)
                    asiga=C_TWO*IE_OP%sq_sigb(Ir)/(IE_OP%siga(Ir, Itheta, Iphi)+CONJG(IE_OP%sigb(Ir)))
                    DO K=E_THETA, E_R
                        E_guess(Ir, Itheta, K, Iphi)= E0(Ir, Itheta, K, Iphi)*S/asiga
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_SOLUTION(IE_OP, E_sol)
        TYPE(OPERATOR_A2A), INTENT(IN) :: IE_OP 
        COMPLEX(DP), INTENT(INOUT) :: E_sol(IE_OP%Anomaly%Nr, IE_OP%GRID_LAT%Ntheta, 1:3, &
            IE_OP%GRID_LAT%Nphi_loc(1):IE_OP%GRID_LAT%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) :: asiga, dsig, gsig
        REAL(DP) :: S1, S
        DO Iphi=IE_OP%GRID_LAT%Nphi_loc(1), IE_OP%GRID_LAT%Nphi_loc(2)
            DO Itheta=1, IE_OP%GRID_LAT%Ntheta
                S1=SQRT(IE_OP%GRID_LAT%SC_Theta_d(1,1,Itheta)*IE_OP%GRID_LAT%dphi)
                DO Ir=1, IE_OP%Anomaly%Nr
                    S=S1*IE_OP%sq_v_r(Ir)
                    asiga=C_TWO*IE_OP%sq_sigb(Ir)/(IE_OP%siga(Ir, Itheta, Iphi)+CONJG(IE_OP%sigb(Ir)))
                    DO K=E_THETA, E_R
                        E_sol(Ir, Itheta, K, Iphi)= E_sol(Ir, Itheta, K, Iphi)*asiga/S
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE Apply_A2A_wrapper(A,v_in,v_out)
        CLASS(*), INTENT(INOUT) :: A 
        COMPLEX(DP), INTENT(IN)::v_in(:)
        COMPLEX(DP), INTENT(INOUT)::v_out(:)
        SELECT TYPE (A)
            TYPE IS (OPERATOR_A2A)
                CALL Apply_Operator_A2A(A, v_in, v_out)
            CLASS DEFAULT 
                CALL LOGGER_ERROR("WRONG TYPE FOR OPERATOR A2A")
                CALL FINALIZE_GEMMIE()
                STOP 3
        ENDSELECT

    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_DOT_PRODUCT(M, v, K, res, p)
        COMPLEX(DP),  INTENT(IN):: M(:,:)
        COMPLEX(DP),  INTENT(IN):: v(:)
        INTEGER    ,  INTENT(IN):: K
        COMPLEX(DP),  INTENT(INOUT):: res(:)
        CLASS(*)   ,  INTENT(INOUT)::p
        INTEGER::N
        INTEGER, PARAMETER :: ONE=1
        N=SIZE(v)

        CALL ZGEMV('C', N, K, C_ONE, M, N, v, ONE, C_ZERO, res, ONE)

        SELECT TYPE (p)
            TYPE IS (OPERATOR_A2A)
                CALL GET_ARRAY_SUM(RES(1:K), p%mpi%comm)
            CLASS DEFAULT 
                CALL LOGGER_ERROR("WRONG TYPE FOR OPERATOR A2A")
                CALL FINALIZE_GEMMIE()
                STOP 3
        ENDSELECT

    ENDSUBROUTINE

        FUNCTION Information(info) RESULT(interp)
            TYPE(RESULT_INFO),INTENT(IN)::info
            INTEGER::interp
            CHARACTER(LEN=2048,KIND=C_CHAR)::message 
            WRITE (message,'(A, I7, A, ES10.3E3)') "FGMRES outer  iteration:", info%Iterations,&
                & " Arnoldy misfit: ", info%bea
            CALL Logger(message)
            interp=NOINTERUPT
        ENDFUNCTION

END MODULE  
