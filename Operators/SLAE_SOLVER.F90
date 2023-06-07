MODULE SLAE_SOLVER
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    USE CTL_TYPES_MODULE
    USE LOGGER_MODULE
    USE A2A_OPERATOR_MODULE
    USE CARTESIAN_OPERATORS_MODULE
    USE APPLY_OPERATOR_A2A_MODULE
    USE MPI_UTILITIES_MODULE
    USE GLOBE_SOURCES
    USE CHECK_MEMORY 
    USE INFORMATION_MODULE
    IMPLICIT NONE
    PRIVATE

    !For integral equation kernel!

    PUBLIC:: Solve_IE
CONTAINS

    SUBROUTINE Solve_IE(A2A_OP, fgmres_ctl, E_bkg_sph, E_sol_sph, E0)
        TYPE(OPERATOR_D2D_MATCH),INTENT(INOUT) :: A2A_OP
        TYPE (FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: E_bkg_sph(:,:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: E_sol_sph(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E0(:,:,:,:)
        COMPLEX(DP) ::  E_guess_sph(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )
        COMPLEX(DP) ::  E_rhs_sph(A2A_OP%IE_OP%Domain%Nr, A2A_OP%IE_OP%Domain%Ntheta, 3, &
            A2A_OP%IE_OP%Domain%Nphi_loc(1):A2A_OP%IE_OP%Domain%Nphi_loc(2) )

        CALL LOGGER('IE solving starts')
        CALL SHOW_FGMRES_DATA(fgmres_ctl)

        A2A_OP%Mult_counter=0

        A2A_OP%FFT_TIMER%T=R_ZERO
        A2A_OP%ZGEMV_TIMER%T=R_ZERO

        CALL PREPARE_RHS(A2A_OP, E_bkg_sph, E_rhs_sph)

        IF (ALLOCATED(E0)) THEN
            CALL PREPARE_E_GUESS(A2A_OP, E0, E_guess_sph)
        ELSE
            E_guess_sph=C_ZERO!E_rhs
        ENDIF

        CALL RUN_FGMRES(A2A_OP, fgmres_ctl, E_rhs_sph, E_guess_sph, E_sol_sph)

        CALL FINALIZE_SOLUTION(A2A_OP, E_sol_sph)

        CALL LOGGER('Solving has been finished')
        CALL PRINTF_LOG("Number of matrix-vector multiplications:", A2A_OP%Mult_counter)
        CALL PRINTF_LOG("Time for FFT :", A2A_OP%FFT_TIMER%T)
        CALL PRINTF_LOG("Time for ZGEMV :", A2A_OP%ZGEMV_TIMER%T)
    END SUBROUTINE

    SUBROUTINE RUN_FGMRES(A2A_OP,fgmres_ctl, E_rhs_sph, E_guess_sph, E_sol_sph)
        TYPE(Operator_D2D_MATCH), TARGET, INTENT(INOUT)::A2A_OP
        TYPE (FGMRES_CTL_TYPE), INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN)::E_guess_sph(:,:,:,:)
        COMPLEX(DP), INTENT(IN) ::  E_rhs_sph(:,:,:,:)

        COMPLEX(DP), INTENT(INOUT)::E_sol_sph(:,:,:,:)

        TYPE(SEQ_FGMRES_DATA_CMPLX)::seq_solver
        PROCEDURE (Matrix_Vector_Mult_CMPLX), POINTER:: Apply
        PROCEDURE (MANY_DOT_PRODUCTS_CMPLX), POINTER:: MANYDP
        PROCEDURE (InformAboutIteration), POINTER :: InformMe
        TYPE(GMRES_PARAMETERS)::params
        TYPE(RESULT_INFO)::info
        INTEGER :: MM(2)
        INTEGER :: Nloc
        INTEGER(C_INTPTR_T):: buff_size
#ifndef WRAP_VOID_POINTER
        CLASS(*), POINTER :: pA
#else
        TYPE(VOID_WRAPPER) :: pA
#endif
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
        CALL SEQ_FGMRES_SOLVE_CMPLX(seq_solver, E_sol_sph, E_guess_sph, E_rhs_sph, info)
        CALL CHECK_MEM("SOLVED", A2A_OP%IE_OP%mpi)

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
        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE PREPARE_E_GUESS(A2A_OP, E0, E_guess_sph)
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

    SUBROUTINE FINALIZE_SOLUTION(A2A_OP, E_sol_sph)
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

    SUBROUTINE APPLY_A2A_WRAPPER(A,v_in,v_out)
#ifndef WRAP_VOID_POINTER
        CLASS(*), POINTER, INTENT(IN) :: A
#else
        TYPE(VOID_WRAPPER), INTENT(IN) :: A
#endif
        COMPLEX(DP), INTENT(IN)::v_in(:)
        COMPLEX(DP), INTENT(INOUT)::v_out(:)
#ifndef WRAP_VOID_POINTER
        SELECT TYPE (A)
        TYPE IS (OPERATOR_D2D_MATCH)
            CALL APPLY_OPERATOR_A2A_SPH(A, v_in, v_out, APPLY_FULL_OPERATOR_PRECOND)
        TYPE IS (OPERATOR_D2D_MATCH_CART)
         !   CALL APPLY_OPERATOR_A2A_CART(A, v_in, v_out, APPLY_FULL_OPERATOR_PRECOND)
#else
        CLASS(*), POINTER ::P
        P=>A%C
        SELECT TYPE (P)
        TYPE IS (OPERATOR_D2D_MATCH)
            CALL APPLY_OPERATOR_A2A_SPH(P, v_in, v_out, APPLY_FULL_OPERATOR_PRECOND)
        TYPE IS (OPERATOR_D2D_MATCH_CART)
        !    CALL APPLY_OPERATOR_A2A_CART(A, v_in, v_out, APPLY_FULL_OPERATOR_PRECOND)
#endif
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
#ifndef WRAP_VOID_POINTER
        CLASS(*)   , POINTER,  INTENT(IN)::p
#else
	    TYPE(VOID_WRAPPER), INTENT(IN) :: p
    	CLASS(*), POINTER ::pp
#endif
        INTEGER::N
        INTEGER, PARAMETER :: ONE=1
        N=SIZE(v)

        CALL ZGEMV('C', N, K, C_ONE, M, N, v, ONE, C_ZERO, res, ONE)

#ifndef WRAP_VOID_POINTER
        SELECT TYPE (p)
        TYPE IS (OPERATOR_D2D_MATCH)
            CALL GET_ARRAY_SUM(RES(1:K), p%IE_OP%mpi)
        TYPE IS (OPERATOR_D2D_MATCH_CART)
#else
        pp=>p%C
        SELECT TYPE (pp)
        TYPE IS (OPERATOR_D2D_MATCH)
            CALL GET_ARRAY_SUM(RES(1:K), pp%IE_OP%mpi)
        TYPE IS (OPERATOR_D2D_MATCH_CART)
#endif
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
