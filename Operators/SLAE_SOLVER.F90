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
    IMPLICIT NONE
    PRIVATE

    INTERFACE SOLVE_IE
        MODULE PROCEDURE SOLVE_IE_SPH
        MODULE PROCEDURE SOLVE_IE_CART
    ENDINTERFACE


    PUBLIC:: SOLVE_IE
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
        INTEGER :: L
        time1=GetTime()

        CALL LOGGER('IE solving starts')
        L=SIZE(E_bkg)
        CALL ALLOCATE_GEMMIE_BUFFER(L, 2, p2)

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
            E_guess=C_ZERO!E_rhs
        ENDIF
        pA=>A2A_OP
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
        CALL SEQ_FGMRES_SOLVE_CMPLX(seq_solver, E_sol_sph, E_guess_sph, E_rhs_sph, info)
        CALL CHECK_MEM("SOLVED", A2A_OP%IE_OP%mpi)

        CALL DELETE_SEQ_FGMRES(seq_solver)

        CALL PRINT_SOLVING_INFO(info)
    END SUBROUTINE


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
        INTEGER, INTENT(IN) :: Nloc
        COMPLEX(DP), INTENT(IN)::E_guess(*)
        COMPLEX(DP), INTENT(IN) ::  E_rhs(*)
        COMPLEX(DP), INTENT(INOUT)::E_sol(*)

        TYPE(SEQ_FGMRES_DATA_CMPLX)::seq_solver
        PROCEDURE (MATRIX_VECTOR_MULT_CMPLX), POINTER:: Apply
        PROCEDURE (MANY_DOT_PRODUCTS_CMPLX), POINTER:: MANYDP
        PROCEDURE (InformAboutIteration), POINTER :: InformMe
        TYPE(GMRES_PARAMETERS)::params
        TYPE(RESULT_INFO)::info
        INTEGER :: MM(2)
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

        IF (MM(2)==0) THEN
            CALL INIT_SEQ_FGMRES(seq_solver, Nloc, MM(1:1), 1, params, buff_size)
            CALL LOGGER("Classical GMRES will be used")
        ELSE
            CALL INIT_SEQ_FGMRES(seq_solver, Nloc, MM, 2, params, buff_size)
        ENDIF

        WRITE (message,*) 'Solver needs',  REAL(buff_size)*16e0_DP/1024/1024/1024, 'Gb for workspace'
        CALL LOGGER(message)

#ifndef WRAP_VOID_POINTER
        pA=>A2A_OP
#else
        pA%C=>A2A_OP
#endif
        CALL SET_OPERATORS(seq_solver, Apply, MANYDP, informMe, pA)
        IF (seq_solver%Depth > 1) THEN
            SELECT TYPE(A2A_OP)
                TYPE IS (OPERATOR_D2D_MATCH_CART) 
                    seq_solver%solvers(seq_solver%Depth)%A=>A2A_OP%PREC_OP
            ENDSELECT
        ENDIF

        CALL SET_DP_INSTANCE(seq_solver, pA)

        CALL CHECK_MEM("FGMRES is starting ..", mpi)
        CALL SEQ_FGMRES_SOLVE_CMPLX(seq_solver, E_sol, E_guess, E_rhs, info)
        CALL CHECK_MEM("SOLVED", mpi)

        CALL DELETE_SEQ_FGMRES(seq_solver)

        CALL PRINT_SOLVING_INFO(info)
    END SUBROUTINE


#ifndef NO_PGIEM2G 
    !J_BNDS(:,1)=[1, 1, 0,0,0,   1,  Domain%Ny_loc(1)]
    !J_BNDS(:,2)=[Domain%Nz, 3, Pz, Px, Py,  Domain%Nx,   Domain%Ny_loc(2)]
    
    SUBROUTINE SOLVE_IE_CART(A2A_OP, fgmres_ctl, E_bkg, E_sol, E0)
        TYPE(OPERATOR_D2D_MATCH_CART), TARGET,  INTENT(INOUT) :: A2A_OP
        TYPE (FGMRES_CTL_TYPE),INTENT(IN)::fgmres_ctl
        COMPLEX(DP), INTENT(IN) :: E_bkg(:,:,:,:,:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: E_sol(:,:,:,:,:,:,:)
        COMPLEX(DP), ALLOCATABLE, INTENT(IN) :: E0(:,:,:,:,:,:,:)
        COMPLEX(DP), POINTER :: p2(:, :)
        COMPLEX(DP), POINTER  ::  E_rhs(:, :, :, :, :, :, :)
        COMPLEX(DP), POINTER  ::  E_guess(:, :, :, :, :, :, :)
        CLASS(*), POINTER :: pA
        INTEGER :: L, ES(7)
        REAL(DP) :: time1
        time1=GetTime()
        CALL LOGGER('IE solving starts')

        L=SIZE(E_bkg)
        CALL ALLOCATE_GEMMIE_BUFFER(L, 2, p2)
        ES=SHAPE(E_bkg)

        E_rhs(1:ES(1), 1:ES(2), 1:ES(3), 1:ES(4),&
            1:ES(5), 1:ES(6), 1:ES(7))=>p2(:,1)
            
        E_guess(1:ES(1), 1:ES(2), 1:ES(3), 1:ES(4),&
            1:ES(5), 1:ES(6), 1:ES(7))=>p2(:, 2)


        CALL SHOW_FGMRES_DATA(fgmres_ctl)


        CALL PREPARE_RHS_CART(A2A_OP, E_bkg, E_sol)

        IF (ALLOCATED(E0)) THEN
            CALL PREPARE_E_GUESS_CART(A2A_OP, E0, E_guess)
        ELSE
            E_guess=C_ZERO!E_rhs
        ENDIF
    
        pA=>A2A_OP   
        CALL REPACK_GEMMIE_FIELD_TO_CART_SOLVER_FMT(A2A_OP, E_rhs)
        CALL REPACK_GEMMIE_FIELD_TO_CART_SOLVER_FMT(A2A_OP, E_guess)

        CALL RUN_FGMRES(pA, A2A_OP%mpi, fgmres_ctl, L, &
            E_rhs, E_guess, E_sol)

        CALL REPACK_CART_SOLVER_SOLVER_TO_GEMMIE_FMT(A2A_OP, E_sol)
        CALL FINALIZE_SOLUTION_CART(A2A_OP, E_sol)

        CALL FREE_GEMMIE_BUFFER(p2)
        CALL PRINT_STATS_CART(A2A_OP, time1)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_RHS_CART(A2A_OP, E_in, E_out)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(IN) ::  E_in(:, :, :,:, :,:,:)
        COMPLEX(DP), INTENT(OUT) :: E_out(:, :, :,:, :,:,:)
        INTEGER :: Ipz, Ipx, Ipy, Iz, Ix, Iy, Icmp
        REAL(DP) ::  S
        DO Iy=1, SIZE(E_in, 7)
            DO Ix=1, SIZE(E_in, 6)
                DO Ipy=0, A2A_OP%ie_op%col%Py
                    DO Ipx=0, A2A_OP%ie_op%col%Px
                        DO Ipz=0,  A2A_OP%ie_op%col%Pz
                            DO Icmp=1, 3
                                DO Iz=1, A2A_OP%ie_op%col%Nz
                                    S=A2A_OP%ie_op%col%sqdz(Iz)/A2A_OP%ie_op%col%pnorm(Ipz,Ipx,Ipy)
                                    E_out(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)= &
                                        E_in(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)&
                                        *S*A2A_OP%ie_op%sqsigb(Iz)
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE PREPARE_E_GUESS_CART(A2A_OP, E0, E_guess)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(IN) ::  E0(:, :, :,:, :,:,:)
        COMPLEX(DP), INTENT(OUT) :: E_guess(:, :, :,:, :,:,:)
        COMPLEX(DP) :: asiga
        INTEGER :: Ipz, Ipx, Ipy, Iz, Ix, Iy, Icmp
        REAL(DP) :: S
        DO Iy=1, SIZE(E0, 7)
            DO Ix=1, SIZE(E0, 6)
                DO Ipy=0, A2A_OP%ie_op%col%Py
                    DO Ipx=0, A2A_OP%ie_op%col%Px
                        DO Ipz=0,  A2A_OP%ie_op%col%Pz
                            DO Icmp=1, 3
                                DO Iz=1, A2A_OP%ie_op%col%Nz
                                    asiga=C_TWO*A2A_OP%ie_op%sqsigb(Iz)/&
                                        &(A2A_OP%ie_op%csiga(Ix,Iy,Iz)&
                                        +CONJG(A2A_OP%ie_op%csigb(Iz)))
                                    S=A2A_OP%ie_op%col%sqdz(Iz)/&
                                        &A2A_OP%ie_op%col%pnorm(Ipz,Ipx,Ipy)

                                    E_guess(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)=&
                                        &E0(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)/asiga*S
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE FINALIZE_SOLUTION_CART(A2A_OP, E_sol)
        TYPE(OPERATOR_D2D_MATCH_CART), INTENT(IN) :: A2A_OP
        COMPLEX(DP), INTENT(INOUT) :: E_sol(:, :, :,:, :,:,:)
        COMPLEX(DP) :: asiga
        INTEGER :: Ipz, Ipx, Ipy, Iz, Ix, Iy, Icmp
        REAL(DP) :: S
        DO Iy=1, SIZE(E_sol, 7)
            DO Ix=1, SIZE(E_sol, 6)
                DO Ipy=0, A2A_OP%ie_op%col%Py
                    DO Ipx=0, A2A_OP%ie_op%col%Px
                        DO Ipz=0,  A2A_OP%ie_op%col%Pz
                            DO Icmp=1, 3
                                DO Iz=1, A2A_OP%ie_op%col%Nz
                                    asiga=C_TWO*A2A_OP%ie_op%sqsigb(Iz)/&
                                        &(A2A_OP%ie_op%csiga(Ix,Iy,Iz)&
                                        +CONJG(A2A_OP%ie_op%csigb(Iz)))
                                    S=A2A_OP%ie_op%col%sqdz(Iz)/&
                                        &A2A_OP%ie_op%col%pnorm(Ipz,Ipx,Ipy)
                                    E_sol(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)=&
                                        &E_sol(Iz, Icmp, Ipz, Ipx, Ipy, Ix, Iy)*asiga/S
                                ENDDO
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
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
            CALL APPLY_A2A_CART_CIE (A, v_in, v_out)
#else
        CLASS(*), POINTER ::P
        P=>A%C
        SELECT TYPE (P)
        TYPE IS (OPERATOR_D2D_MATCH)
            CALL APPLY_OPERATOR_A2A_SPH(P, v_in, v_out, APPLY_FULL_OPERATOR_PRECOND)
        TYPE IS (OPERATOR_D2D_MATCH_CART)
            CALL APPLY_A2A_CART_CIE (A, v_in, v_out)
#endif
        CLASS DEFAULT 
            CALL LOGGER_ERROR("WRONG TYPE FOR OPERATOR A2A")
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
        INTEGER::N

        SELECT TYPE (p)
            TYPE IS (OPERATOR_D2D_MATCH)
                CALL DISTRIBUTED_MV_PRODUCT(M, v, K, res, p%IE_OP%mpi)
            TYPE IS (OPERATOR_D2D_MATCH_CART)
            CLASS DEFAULT 
                CALL LOGGER_ERROR("WRONG TYPE FOR OPERATOR A2A")
                CALL FINALIZE_GEMMIE()
                STOP 3
        ENDSELECT

        ENDSUBROUTINE


END MODULE  
