MODULE SLAE_SOLVER
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE CTL_TYPES
    USE LOGGER_MODULE
    USE A2A_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2A_MODULE
    USE MPI_UTILITIES_MODULE 
    IMPLICIT NONE
    PRIVATE

    !For integral equation kernel!

    PUBLIC:: Solve_IE
    PUBLIC :: TESTER
CONTAINS
    SUBROUTINE TESTER(A2A_OP, fgmres_ctl)
        USE IO_UTILITIES
        TYPE(OPERATOR_D2D_MATCH),INTENT(INOUT) :: A2A_OP
        TYPE (FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        COMPLEX(DP) ::  E_sol(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) ::  E_bkg(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), ALLOCATABLE :: E0(:,:,:,:)
        REAL(DP) :: tt(A2A_OP%IE_OP%Domain%Ntheta), qq(A2A_OP%IE_OP%Domain%Ntheta),d
        REAL(DP) :: pp(A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2))
        INTEGER :: I
        E_sol=C_ZERO
        E_bkg=C_ZERO

        tt=(A2A_OP%IE_OP%GRID_LAT%thetas(1:A2A_OP%IE_OP%Domain%Ntheta)+&
                A2A_OP%IE_OP%GRID_LAT%thetas(0:A2A_OP%IE_OP%Domain%Ntheta-1))/R_TWO

        DO I=A2A_OP%IE_OP%Domain%Nphi_loc(1), A2A_OP%IE_OP%Domain%Nphi_loc(2)
            pp(I)=A2A_OP%IE_OP%Domain%dphi*(I-0.5_DP)
        ENDDO
        
        DO I=1, A2A_OP%IE_OP%Domain%Ntheta
           d=A2A_OP%IE_OP%GRID_LAT%dtheta(I)
         qq(I)= ((sin(d)*sin(tt(I)))/sin(d/2.d+0))/2.d+0-&
                ((sin(d)-d)/(sin(d/2.d+0)*sin(tt(I))))/4.d+0
        ENDDO

        DO I=A2A_OP%IE_OP%Domain%Nphi_loc(1), A2A_OP%IE_OP%Domain%Nphi_loc(2)
            E_sol(1,:,1,I)=COS(tt)*COS(pp(I))
            E_sol(1,:,2,I)=-SIN(pp(I))
        ENDDO
        IF (A2A_OP%IE_OP%mpi%master) THEN
       !     E_sol(1, 90, 1, 1)=C_ONE
        ENDIF

        IF (A2A_OP%IE_OP%mpi%master) THEN
            CALL DUMP_ARRAY_COMPLEX(SHAPE(E_sol), E_sol, "E_input.bin")
        ENDIF

        CALL APPLY_OPERATOR_A2A(A2A_OP, E_sol, E_bkg, .TRUE.)
        E_bkg(:,:,3,:)=C_ZERO
        IF (A2A_OP%IE_OP%mpi%master) THEN
            CALL DUMP_ARRAY_COMPLEX(SHAPE(E_sol), E_bkg, "E_bkg.bin")
        ENDIF
        E_sol=C_ZERO
        CALL Solve_IE(A2A_OP, fgmres_ctl, E_bkg, E_sol, E0)
        IF (A2A_OP%IE_OP%mpi%master) THEN
            CALL DUMP_ARRAY_COMPLEX(SHAPE(E_bkg), E_sol, "E_sol.bin")
        ENDIF
    ENDSUBROUTINE


    SUBROUTINE Solve_IE(A2A_OP, fgmres_ctl, E_bkg, E_sol, E0)
        TYPE(OPERATOR_D2D_MATCH),INTENT(INOUT) :: A2A_OP
        TYPE (FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: E_bkg(:,:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: E_sol(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E0(:,:,:,:)
        COMPLEX(DP) ::  E_guess(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) ::  E_rhs(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )

        CALL LOGGER('IE solving starts')

        CALL PREPARE_RHS(A2A_OP, E_bkg, E_rhs)

        IF (ALLOCATED(E0)) THEN
            CALL PREPARE_E_GUESS(A2A_OP, E0, E_GUESS)
        ELSE
            E_guess=E_rhs
        ENDIF

        CALL RUN_FGMRES(A2A_OP, fgmres_ctl, E_rhs, E_guess, E_sol)

        CALL FINALIZE_SOLUTION(A2A_OP, E_sol)

        CALL LOGGER('Solving has been finished')
    END SUBROUTINE

    SUBROUTINE RUN_FGMRES(A2A_OP,fgmres_ctl, E_rhs, E_guess, E_sol)
        TYPE(Operator_D2D_MATCH), TARGET, INTENT(INOUT)::A2A_OP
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
        WRITE (message,*) 'Solver needs',  REAL(buff_size)*16e0_DP/1024/1024/1024, 'Gb for workspace'
        CALL LOGGER(message)

        pA=>A2A_OP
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


    SUBROUTINE PREPARE_RHS(A2A_OP, E_in, E_out)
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
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE PREPARE_E_GUESS(A2A_OP, E0, E_GUESS)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(IN) :: E0(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP), INTENT(OUT):: E_GUESS(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) :: asiga, sigb

        REAL(DP) :: S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        S=A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta)
                        sigb=A2A_OP%IE_OP%rad_op%Layers(Ir)%Spherical_Layer%c_sigma
                        asiga=C_TWO*A2A_OP%sq_sigb(Ir)/(A2A_OP%siga(Ir, Itheta, Iphi)+CONJG(sigb))
                        DO K=E_THETA, E_R
#ifndef not_use_cie
                            E_guess(Ir, Itheta, K, Iphi)= E0(Ir, Itheta, K, Iphi)*S/asiga
#else
                            E_guess(Ir, Itheta, K, Iphi)= E0(Ir, Itheta, K, Iphi)*S
#endif
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_SOLUTION(A2A_OP, E_sol)
        TYPE(OPERATOR_D2D_MATCH), INTENT(IN) :: A2A_OP 
        COMPLEX(DP), INTENT(INOUT) :: E_sol(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 1:3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        INTEGER :: Iphi, Ir, Itheta, K
        COMPLEX(DP) :: asiga, sigb
        REAL(DP) ::  S
        ASSOCIATE(Nphi_a=>A2A_OP%IE_OP%Domain%Nphi_loc, Ntheta=>A2A_OP%IE_OP%Domain%Ntheta,&
                Nr=>A2A_OP%IE_OP%Domain%Nr)!, sigb=>A2A_OP%IE_OP%BKG%Layers(:)%c_sigma)
            DO Iphi=Nphi_a(1), Nphi_a(2)
                DO Itheta=1, Ntheta
                    DO Ir=1, Nr
                        sigb=A2A_OP%IE_OP%rad_op%Layers(Ir)%Spherical_Layer%c_sigma
                        S=A2A_OP%sq_v_r(Ir)*A2A_OP%sq_v_lat(Itheta)
                        asiga=C_TWO*A2A_OP%sq_sigb(Ir)/(A2A_OP%siga(Ir, Itheta, Iphi)+CONJG(sigb))
                        DO K=E_THETA, E_R
#ifndef not_use_cie
                            E_sol(Ir, Itheta, K, Iphi)= E_sol(Ir, Itheta, K, Iphi)/S*asiga
#else
                            E_sol(Ir, Itheta, K, Iphi)= E_sol(Ir, Itheta, K, Iphi)/S
#endif
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE APPLY_A2A_WRAPPER(A,v_in,v_out)
        CLASS(*), INTENT(INOUT) :: A 
        COMPLEX(DP), INTENT(IN)::v_in(:)
        COMPLEX(DP), INTENT(INOUT)::v_out(:)
        SELECT TYPE (A)
        TYPE IS (OPERATOR_D2D_MATCH)
            CALL APPLY_OPERATOR_A2A(A, v_in, v_out)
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
        TYPE IS (OPERATOR_D2D_MATCH)
            CALL GET_ARRAY_SUM(RES(1:K), p%IE_OP%mpi%comm)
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
