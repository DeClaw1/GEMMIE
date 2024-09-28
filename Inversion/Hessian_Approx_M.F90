MODULE HESSIAN_APPROX_M
    USE PRECISION_CONTROL_MODULE
    USE PROBLEMS_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE TIMER_MODULE
    USE CHECK_MEMORY
    USE DISTRIBUTED_LBFGS_MODULE
    USE IO_UTILITIES
    USE SMOOTHERS_MODULE
    USE MPI_UTILITIES_MODULE
    USE MODEL_DATA_MODULE
    USE INVERSE_SOLVER_IO_MODULE
    USE ARRAYS_UTILITIES
    USE LINEAR_ALGEBRA_MODULE
    USE STABILIZERS_MODULE
    USE CTL_TYPES_MODULE
    USE FGMRES_INTERFACES
    USE SEQ_FGMRES
    IMPLICIT NONE
    PRIVATE
    
    REAL(DP), PARAMETER :: IDENT2(2,2)=RESHAPE([&
        R_ONE, R_ZERO, R_ZERO, R_ONE], [2,2])
        
    INTEGER, PARAMETER :: Pg_max=2
    INTEGER, PARAMETER :: Pg_min=0
    INTEGER, PARAMETER :: NP=Pg_max-Pg_min+1
    REAL(DP), PARAMETER :: zero_step=1e-20_DP

    INTERFACE 
        SUBROUTINE CALC_TARGET_FUNC_TYPE(x, func_data, res )
            IMPORT DP
            REAL(DP), INTENT(IN) :: x(:)
            CLASS(*), POINTER :: func_data
            REAL(DP), INTENT(OUT) :: res
        ENDSUBROUTINE

        SUBROUTINE CALC_GRADIENT_TYPE(x, func_data, res)
            IMPORT DP
            REAL(DP), INTENT(IN) :: x(:)
            CLASS(*), POINTER :: func_data
            REAL(DP), INTENT(INOUT) :: res(:)
        ENDSUBROUTINE

        SUBROUTINE CORRECT_DIRECTION_TYPE(x, func_data, res, same)
            IMPORT DP
            REAL(DP), INTENT(IN) :: x(:)
            CLASS(*), POINTER :: func_data
            REAL(DP), INTENT(INOUT) :: res(:)
            LOGICAL, INTENT(OUT) :: same
        ENDSUBROUTINE

        FUNCTION CHECK_SMALL_FUNC_TYPE(f, func_data) RESULT(RES)
            IMPORT DP
            REAL(DP), INTENT(IN) :: f
            CLASS(*), INTENT(IN), POINTER :: func_data
            LOGICAL  :: res
        ENDFUNCTION

        SUBROUTINE UPDATE_FUNC_DATA_TYPE(func_data, x0, g0) 
            IMPORT  DP
            CLASS(*), INTENT(IN), POINTER :: func_data
            REAL(DP), INTENT(IN) :: x0(:), g0(:)
        ENDSUBROUTINE
        
        SUBROUTINE GET_LINE_SEARCH_DIRECTION_TYPE(x0, g, func_data, p_out, alpha, theta) 
            IMPORT  DP
            REAL(DP), INTENT(IN):: x0(:), g(:)
            CLASS(*), INTENT(IN), POINTER :: func_data
            REAL(DP), INTENT(INOUT) :: p_out(:), alpha, theta
        ENDSUBROUTINE
        
        SUBROUTINE STORE_FUNC_DATA_TO_DISK_TYPE(func_data) 
            IMPORT  DP
            CLASS(*), INTENT(IN), POINTER :: func_data
        ENDSUBROUTINE
        

        SUBROUTINE GET_MSG_FROM_FUNC(func_data, msg) 
            CLASS(*), INTENT(IN), POINTER :: func_data
            CHARACTER(len=*), INTENT(INOUT):: msg
        ENDSUBROUTINE
    ENDINTERFACE

    TYPE CALLBACKS_FOR_OPT
        PROCEDURE(CALC_DOT_PRODUCT_TYPE), POINTER, NOPASS :: calc_DP=>NULL()
        PROCEDURE(CALC_TARGET_FUNC_TYPE), POINTER, NOPASS :: func_ptr=>NULL()
        PROCEDURE(CALC_GRADIENT_TYPE),    POINTER, NOPASS :: grad_ptr=>NULL()
        PROCEDURE(CHECK_SMALL_FUNC_TYPE), POINTER, NOPASS :: chk_ptr=>NULL()
        PROCEDURE(UPDATE_FUNC_DATA_TYPE), POINTER, NOPASS :: upd_ptr=>NULL()
        PROCEDURE(GET_LINE_SEARCH_DIRECTION_TYPE), POINTER, NOPASS :: get_ls_dir=>NULL()
        PROCEDURE(GET_MSG_FROM_FUNC), POINTER, NOPASS :: msg_ptr=>NULL()
        PROCEDURE(STORE_FUNC_DATA_TO_DISK_TYPE), POINTER, NOPASS :: store=>NULL()
    ENDTYPE

    TYPE LS_PARAMS_TYPE
        REAL(DP) :: gtol=1e-10_DP
        REAL(DP) :: tau=1e-4_DP
        REAL(DP) :: tau_curv=0.9_DP
        REAL(DP) :: alpha_sc=-0.5_DP
        INTEGER  :: LS_max_it=50
        LOGICAL  :: wolfe_weak=.TRUE.
    ENDTYPE

    CHARACTER (len=*), PARAMETER :: LBFGS_msg= "LBFGS Iteration:"


    PUBLIC :: CALC_TARGET_FUNC_TYPE
    PUBLIC :: CALC_GRADIENT_TYPE
    PUBLIC :: CHECK_SMALL_FUNC_TYPE
    PUBLIC :: UPDATE_FUNC_DATA_TYPE
    PUBLIC :: CALC_DOT_PRODUCT_TYPE
    PUBLIC :: GET_LINE_SEARCH_DIRECTION_TYPE
    PUBLIC :: STORE_FUNC_DATA_TO_DISK_TYPE
    PUBLIC :: CALLBACKS_FOR_OPT

    PUBLIC :: LS_PARAMS_TYPE
    PUBLIC :: RUN_OPTIMIZER

    PUBLIC :: GET_LINE_SEARCH_DIRECTION
    PUBLIC :: UPDATE_INV_HESS
    PUBLIC :: CORRECT_LS_DIR_FOR_HS

    PUBLIC :: DISTORTION_MATRIX_TO_U_VEC
    PUBLIC :: U_VEC_TO_DISTORTION_MATRIX

    PUBLIC :: DISTRIBUTED_DOT_PRODUCT_WRP

    PUBLIC :: MULT_INV_HESSIAN_AS_DIAG
CONTAINS


    SUBROUTINE GET_LINE_SEARCH_DIRECTION(x0, grad, opt_inpt, p_ls, alpha, theta) 
        REAL(DP), INTENT(IN) :: x0(:),  grad(:)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(INOUT) :: p_ls(:), alpha, theta
        REAL(DP) :: grad_nrm
        LOGICAL :: same
        INTEGER :: k_tp

        alpha=R_ZERO
        IF (opt_inpt%N_it==0 .AND. opt_inpt%dlbfgs%K==0) THEN
            opt_inpt%dlbfgs%gk=grad

            CALL DISTRIBUTED_DOT_PRODUCT(grad, &
                grad, &
                grad_nrm, opt_inpt%inv_problem%mpi)
            grad_nrm=SQRT(grad_nrm)
            opt_inpt%dlbfgs%gk_nrm=grad_nrm
            alpha=R_ONE
        ENDIF

        opt_inpt%inv_problem%hess_approx%computed=.FALSE. 
        IF (opt_inpt%inv_problem%HESSIAN_TP/=HESSIAN_FACTR) THEN
            CALL CALC_SEARCH_DIRECTION(opt_inpt%dlbfgs, p_ls, .FALSE., grad)
            theta=opt_inpt%dlbfgs%theta
        ELSE
            k_tp=MODULO(opt_inpt%N_it, 2)+1
            IF (k_tp==1) THEN
                CALL SOLVE_EQ_FOR_HESS_FACTOR(opt_inpt, k_tp,  grad, opt_inpt%work_loc)
                CALL CALC_SEARCH_DIRECTION(opt_inpt%dlbfgs, p_ls, .FALSE., &
                    opt_inpt%work_loc)
            ELSE
                CALL CALC_SEARCH_DIRECTION(opt_inpt%dlbfgs, opt_inpt%work_loc, .FALSE., &
                    grad)
                CALL SOLVE_EQ_FOR_HESS_FACTOR(opt_inpt, k_tp, opt_inpt%work_loc, p_ls)
            ENDIF
            CALL CALC_THETA(opt_inpt, grad, p_ls, theta)

        ENDIF

        opt_inpt%N_it=opt_inpt%N_it+1
        IF (.NOT. ALLOCATED(opt_inpt%inv_problem%filter)) RETURN
        CALL CORRECT_LS_DIR_FOR_HS(opt_inpt%inv_problem, &
            x0, p_ls, same)

        CALL CALC_THETA(opt_inpt, grad, p_ls, theta)
    ENDSUBROUTINE
    
    SUBROUTINE SOLVE_EQ_FOR_HESS_FACTOR(opt_inpt, Itp, v_in,  v_out)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT), TARGET :: opt_inpt
        INTEGER, INTENT(IN) :: Itp
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        CLASS(*), POINTER :: pA
        PROCEDURE (MATRIX_VECTOR_MULT_REAL), POINTER :: pApply
        TYPE (FGMRES_CTL_TYPE) ::fgmres_ctl
        TYPE(RESULT_INFO) :: info
        PROCEDURE (MANY_DOT_PRODUCTS_REAL), POINTER :: calc_DP

        pA=>opt_inpt
        IF (Itp==1) THEN
            pApply=>MULT_HESS_FACTOR_1_WRP
        ELSE
            pApply=>MULT_HESS_FACTOR_2_WRP
        ENDIF
        calc_DP=>DISTRIBUTED_MV_PRODUCT_WRP
        fgmres_ctl%misfit=1.0E-12_DP
        fgmres_ctl%fgmres_maxit=10 
        fgmres_ctl%fgmres_buf=50 
        fgmres_ctl%gmres_buf=25
        CALL SOLVE_BY_FGMRES(pA, fgmres_ctl, v_in, &
            v_in, v_out, pApply, calc_DP, info)
    ENDSUBROUTINE 
    
    SUBROUTINE DISTRIBUTED_MV_PRODUCT_WRP(M, v, N, res, func_inst)
        REAL(DP), INTENT(IN):: M(:,:)
        REAL(DP), INTENT(IN):: v(:)
        INTEGER , INTENT(IN):: N
        REAL(DP),  INTENT(INOUT):: res(:)
        CLASS(*), POINTER, INTENT(IN) :: func_inst

        SELECTTYPE (func_inst)
            TYPE IS (OPT_FUNC_DATA)
                CALL DISTRIBUTED_MV_PRODUCT(M, v, N, res,&
                    func_inst%inv_problem%mpi)
        ENDSELECT

    ENDSUBROUTINE
    
    SUBROUTINE MULT_STAB_HESSIAN_TO_V(inv_problem, v_in, v_out)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        inv_problem%work_in(&
            inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))=v_in
        CALL GATHER_ARRAY(inv_problem%work_in, inv_problem%mpi)
        inv_problem%st_work%work_in=inv_problem%work_in(1:inv_problem%m_data%L)
        
        CALL MULT_STAB_HESSIAN_TO_VECTOR(inv_problem)

        CALL BROADCAST(inv_problem%st_work%work_out, inv_problem%mpi)  
        inv_problem%work_in(1:inv_problem%m_data%L)=&
            inv_problem%st_work%work_out*inv_problem%lambda
        inv_problem%work_in(inv_problem%m_data%L+1:)=R_ZERO
        v_out=inv_problem%work_in(&
            inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))
    ENDSUBROUTINE
    
    
    SUBROUTINE MULT_HESS_FACTOR_1_WRP(p, v_in, v_out)
        CLASS(*)   , POINTER,  INTENT(IN)::p
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)

        SELECT TYPE (p)
        TYPE IS (OPT_FUNC_DATA)
            CALL MULT_HESS_FACTOR_1(p, v_in, v_out)
        ENDSELECT

    ENDSUBROUTINE

    SUBROUTINE MULT_HESS_FACTOR_2_WRP(p, v_in, v_out)
        CLASS(*)   , POINTER,  INTENT(IN)::p
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)

        SELECT TYPE (p)
            TYPE IS (OPT_FUNC_DATA)
                CALL MULT_HESS_FACTOR_2(p, v_in, v_out)
        ENDSELECT
    ENDSUBROUTINE


    SUBROUTINE MULT_HESS_FACTOR_2(opt_inpt, v_in, v_out)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        CALL MULT_STAB_HESSIAN_TO_V(opt_inpt%inv_problem, v_in, opt_inpt%work_loc2)
        CALL CALC_SEARCH_DIRECTION(opt_inpt%dlbfgs, v_out, .FALSE., opt_inpt%work_loc2 )
        v_out=v_in-v_out
    ENDSUBROUTINE 
    
    SUBROUTINE MULT_HESS_FACTOR_1(opt_inpt, v_in, v_out)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        CALL CALC_SEARCH_DIRECTION(opt_inpt%dlbfgs, opt_inpt%work_loc2, .FALSE., v_in )
        CALL MULT_STAB_HESSIAN_TO_V(opt_inpt%inv_problem, opt_inpt%work_loc2, v_out)
        v_out=v_in-v_out
    ENDSUBROUTINE 

    SUBROUTINE UPDATE_INV_HESS(x0, g0,  opt_inpt) 
        REAL(DP), INTENT(IN) :: x0(:), g0(:)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        IF (opt_inpt%N_it==0 .AND. opt_inpt%dlbfgs%K==0) RETURN
        IF (opt_inpt%inv_problem%HESSIAN_TP==HESSIAN_FACTR) THEN
            CALL REPACK_XG(opt_inpt)
            CALL UPDATE_LBFGS_MEM(opt_inpt%dlbfgs, &
                x0, &
                opt_inpt%grad_loc, &
                opt_inpt%inv_problem%t_func)
        ELSE
            CALL UPDATE_LBFGS_MEM(opt_inpt%dlbfgs, &
                x0, &
                g0, &
                opt_inpt%inv_problem%t_func)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE REPACK_XG(opt_inpt)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        INTEGER :: Nm, I
        Nm=opt_inpt%inv_problem%m_data%L
        IF ( opt_inpt%inv_problem%fwd_problem%run_data%inv_input%use_dm ) THEN
            opt_inpt%inv_problem%x_work(1:Nm)=opt_inpt%inv_problem%m_data%m
            DO I=1, SIZE(opt_inpt%inv_problem%D_E,3) 
                CALL DISTORTION_MATRIX_TO_U_VEC(&
                    opt_inpt%inv_problem%D_E(:,:,I), &
                    opt_inpt%inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                    opt_inpt%inv_problem%x_work(Nm+4*I-3:Nm+4*I))
            ENDDO
            opt_inpt%x_loc=opt_inpt%inv_problem%x_work(&
                opt_inpt%inv_problem%Nm_loc(1):opt_inpt%inv_problem%Nm_loc(2))

            IF (opt_inpt%inv_problem%HESSIAN_TP/=HESSIAN_FACTR) THEN 
                opt_inpt%inv_problem%x_work(1:Nm)=opt_inpt%inv_problem%grad
            ELSE
                opt_inpt%inv_problem%x_work(1:Nm)=opt_inpt%inv_problem%mf_grad
            ENDIF

            opt_inpt%inv_problem%x_work(Nm+1:)=RESHAPE(opt_inpt%inv_problem%DD_E, &
                [SIZE(opt_inpt%inv_problem%DD_E)])
            opt_inpt%grad_loc=opt_inpt%inv_problem%x_work(&
                opt_inpt%inv_problem%Nm_loc(1):opt_inpt%inv_problem%Nm_loc(2))
        ELSE
            opt_inpt%x_loc=opt_inpt%inv_problem%m_data%m(&
                opt_inpt%inv_problem%Nm_loc(1):opt_inpt%inv_problem%Nm_loc(2))

            IF (opt_inpt%inv_problem%HESSIAN_TP/=HESSIAN_FACTR) THEN 
                opt_inpt%grad_loc=opt_inpt%inv_problem%grad(&
                    opt_inpt%inv_problem%Nm_loc(1):opt_inpt%inv_problem%Nm_loc(2))
            ELSE
                opt_inpt%grad_loc=opt_inpt%inv_problem%mf_grad(&
                    opt_inpt%inv_problem%Nm_loc(1):opt_inpt%inv_problem%Nm_loc(2))
            ENDIF
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE DISTORTION_MATRIX_TO_U_VEC(D_E, d_lms, u)
        REAL(DP), INTENT(IN) :: D_E(2,2)
        REAL(DP), INTENT(IN) :: d_lms
        REAL(DP), INTENT(OUT) :: u(4)
        INTEGER :: I, J, l 
        
        IF (d_lms>0) THEN
            l=1
            DO I=1,2
                DO J=1,2
                    u(l)=LR_TRANSFORM_FWD(D_E(J, I)-IDENT2(J,I), d_lms, -d_lms)
                    l=l+1
                ENDDO
            ENDDO
        ELSE
            u=RESHAPE(D_E-IDENT2,[4])
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE U_VEC_TO_DISTORTION_MATRIX(u, d_lms, D_E)
        REAL(DP), INTENT(IN) :: u(4)
        REAL(DP), INTENT(IN) :: d_lms
        REAL(DP), INTENT(OUT) :: D_E(2,2)
        INTEGER :: I, J, l 
        
        IF (d_lms>0) THEN
            l=1
            DO I=1,2
                DO J=1,2
                    D_E(J, I)=IDENT2(J, I)+LR_TRANSFORM_INV(u(l), d_lms, -d_lms)
                    l=l+1
                ENDDO
            ENDDO
        ELSE
           D_E=RESHAPE(u, [2,2])+IDENT2
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE DISTRIBUTED_DOT_PRODUCT_WRP(q, v, res, p)
        REAL(DP),  INTENT(IN):: q(:)
        REAL(DP),  INTENT(IN):: v(:)
        REAL(DP),  INTENT(OUT):: res
        CLASS(*)   , POINTER,  INTENT(IN)::p

        SELECT TYPE (p)
            TYPE IS (INVERSE_PROBLEM)
                res=R_ZERO
                CALL DISTRIBUTED_DOT_PRODUCT(q, v,  res, p%mpi)
            TYPE IS (OPT_FUNC_DATA)
                res=R_ZERO
                CALL DISTRIBUTED_DOT_PRODUCT(q, v,  res, p%inv_problem%mpi)
        ENDSELECT

    ENDSUBROUTINE

    
    SUBROUTINE CORRECT_LS_DIR_FOR_HS(inv_problem, x_loc, p_loc, same)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(IN) :: x_loc(:)
        REAL(DP), INTENT(INOUT) :: p_loc(:)
        LOGICAL, INTENT(OUT) :: same
        REAL(DP), ALLOCATABLE :: sig_tmp(:,:,:)
        INTEGER :: N_fix

        p_loc=p_loc+x_loc

        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                m_data0=>inv_problem%m_data0, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lims=>inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                x=>inv_problem%x_work, &
                filter=>inv_problem%filter)

            CALL GATHER_QUND_ARRAY_AT_MASTER(p_loc, &
                inv_problem%mpi, x)
            IF (mpi%master) THEN
                m_data%m=x(1:m_data%L)
            ENDIF

            CALL UPDATE_SIGA_BY_NODE_0(inv_problem)
            
            CALL PRINTF_LOG('Min sigma before smoothing: ', &
                inv_problem%m_data%sigma_min_max(1))
            CALL PRINTF_LOG('Max sigma before smoothing: ', &
                inv_problem%m_data%sigma_min_max(2))

            CALL GATHER_QUND_ARRAY_AT_MASTER(m_data%siga, &
                inv_problem%mpi, inv_problem%filter%log_sig_in)

            IF (mpi%master) THEN
                inv_problem%filter%log_sig_in=&
                    LOG(inv_problem%filter%log_sig_in)
                CALL ALLOCATE_SAME_SHAPE(inv_problem%filter%log_sig_in, sig_tmp)
                N_fix=HUGE(1)

                CALL RM_HOT_SPOTS_BY_USE_SIG_REF(filter, m_data0,  &
                    sig_tmp, N_fix)
                CALL PRINTF_LOG('N update: ', N_fix)
                CALL UPDATE_M_BY_Sigma(sig_tmp, m_data0, x(1:m_data%L))
                inv_problem%filter%log_sig_in=LOG(sig_tmp)
                IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
                    x(1:m_data%L)=x(1:m_data%L)/inv_problem%m_data%m_weights
                ENDIF
                m_data%m=x(1:m_data%L)
                same= N_fix == 0
            ENDIF

            CALL BROADCAST(x, mpi)
            CALL BROADCAST(same, mpi)
            p_loc=x(inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))
            p_loc=p_loc-x_loc
        ENDASSOCIATE
    ENDSUBROUTINE
    
    
    SUBROUTINE HESS_DIAG_AS_POL_OF_GRAD(inv_problem, s, y, s2)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(OUT) :: s2
        REAL(DP) :: q,  d2, sg_c
        INTEGER :: I, J, J2
        REAL(DP) :: M(Pg_min:Pg_max, Pg_min:Pg_max), u(Pg_min:Pg_max)
        REAL(DP) :: M0(Pg_min:Pg_max)
        INTEGER ::  P1

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc, &
                d0=>inv_problem%hess_approx%d_base, &
                inv_hess_diag=>inv_problem%hess_approx%inv_hess_diag &
                )
            CALL CALC_M_U_D_SIG_D_M(inv_problem, d0, s, y, M, u, s2, M0)
            IF (s2 <= zero_step) THEN
                inv_hess_diag=R_ONE
                RETURN
            ENDIF
            
            P1=MAX(Pg_min, 1)
            DO J=1, SIZE(s)
                q=R_ZERO
                J2=J-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, J2)
                sg_c=sg_c**2
                d2=d0(J)
                DO I=Pg_max, P1, -1
                    q=q+( (d2**I)/M0(I))*u(I)
                ENDDO
                q=q*sg_c
                IF (Pg_min==0) q=q+u(0)/M0(0)
                inv_hess_diag(J)=R_ONE/q
            ENDDO 
            CALL CALC_M_U(inv_problem, inv_hess_diag, s, y, M, u, M0)
            
            DO J=1, SIZE(s)
                q=R_ZERO
                d2=inv_hess_diag(J)
                DO I=Pg_max, P1, -1
                    q=q+( (d2**I)/M0(I))*u(I)
                ENDDO
                IF (Pg_min==0) q=q+u(0)/M0(0)
                inv_hess_diag(J)=q
            ENDDO 

        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE HESS_DIAG_AS_POL_OF_GRAD2(inv_problem, s, y, s2)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(OUT) :: s2
        REAL(DP) :: q,  d2, sg_c, sg2_c
        INTEGER :: I, J, J2
        REAL(DP) :: M(Pg_min:2*Pg_max, Pg_min:2*Pg_max), u(Pg_min:2*Pg_max)
        REAL(DP) :: M0(Pg_min:2*Pg_max)
        INTEGER ::  P1

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc, &
                d0=>inv_problem%hess_approx%d_base, &
                inv_hess_diag=>inv_problem%hess_approx%inv_hess_diag &
                )
            CALL CALC_M_U_D_SIG_D_M2(inv_problem, d0, s, y, M, u, s2, M0)
            IF (s2 <= zero_step) THEN
                inv_hess_diag=R_ONE
                RETURN
            ENDIF
            
            P1=MAX(Pg_min, 1)
            DO J=1, SIZE(s)
                q=R_ZERO
                J2=J-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, J2)
                sg_c=sg_c**2
                sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, J2)
                d2=d0(J)
                DO I=Pg_max, P1, -1
                    q=q+( (d2**I)/M0(I))*u(I)*sg_c
                    q=q+( (d2**I)/M0(I+Pg_max))*u(I+Pg_max)*sg2_c
                ENDDO
                
                IF (Pg_min==0) q=q+u(0)/M0(0)
                inv_hess_diag(J)=R_ONE/q
            ENDDO 
            CALL CALC_M_U(inv_problem, inv_hess_diag, s, y, M, u, M0)
            
            DO J=1, SIZE(s)
                q=R_ZERO
                d2=inv_hess_diag(J)
                DO I=Pg_max, P1, -1
                    q=q+( (d2**I)/M0(I))*u(I)
                ENDDO
                IF (Pg_min==0) q=q+u(0)/M0(0)
                inv_hess_diag(J)=q
            ENDDO 

        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE CALC_M_U_D_SIG_D_M(inv_problem, d0, s, y, M, u, s2, M0)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(IN) :: d0(:)
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(INOUT) :: M(Pg_min:Pg_max, Pg_min:Pg_max), u(Pg_min:Pg_max)
        REAL(DP), INTENT(OUT) :: s2
        REAL(DP), INTENT(OUT) ::  M0(Pg_min:Pg_max)
        REAL(DP) :: sg_c
        INTEGER :: I, J,  I2, P1, J2

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc &
                )

            M=R_ZERO
            u=R_ZERO
            P1=MAX(Pg_min, 1)
            s2=R_ZERO
            DO J=1, SIZE(s)
                J2=J-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, J2)
                sg_c=sg_c**2
                IF (Pg_min==0) THEN
                    u(0)=u(0)+y(J)*s(J)
                    M(0, 0)=M(0, 0)+s(J)**2
                ENDIF
                s2=s2+s(J)**2
                DO I=P1, Pg_max
                    u(I)=u(I)+y(J)*s(J)&
                        *d0(J)**I*sg_c
                    IF (Pg_min==0) THEN
                        M(0, I)=M(0, I)+s(J)**2*d0(J)**(I)*sg_c
                    ENDIF
                    DO I2=P1, I
                        M(I2, I)=M(I2, I)+s(J)**2*d0(J)**(I+I2)*sg_c**2
                    ENDDO
                ENDDO 
            ENDDO 
            CALL GET_SUM_AT_MASTER(M, mpi)
            CALL GET_SUM_AT_MASTER(u, mpi)
            CALL GET_SUM(s2, mpi)
            IF (s2 <= zero_step)  RETURN
            
            IF (mpi%master) THEN
                CALL SOLVE_SYMM(M, u, M0)

            ENDIF
            CALL BROADCAST(u, mpi)
            CALL BROADCAST(M0, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE CALC_M_U_D_SIG_D_M2(inv_problem, d0, s, y, M, u, s2, M0)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(IN) :: d0(:)
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(INOUT) :: M(Pg_min:2*Pg_max, Pg_min:2*Pg_max), u(Pg_min:2*Pg_max)
        REAL(DP), INTENT(OUT) :: s2
        REAL(DP), INTENT(OUT) ::  M0(Pg_min:2*Pg_max)
        REAL(DP) :: sg_c, sg2_c, a
        INTEGER ::  K, K2,  P1 
        INTEGER :: I, I2, J, J2

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc &
                )

            M=R_ZERO
            u=R_ZERO
            P1=MAX(Pg_min, 1)
            s2=R_ZERO
            DO K=1, SIZE(s)
                K2=K-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, K2)
                sg_c=sg_c**2
                sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, K2)
                IF (Pg_min==0) THEN
                    u(0)=u(0)+y(K)*s(K)
                    M(0, 0)=M(0, 0)+s(K)**2
                ENDIF
                s2=s2+s(K)**2
                DO I=P1, Pg_max
                    I2=I+Pg_max
                    u(I)=u(I)+y(K)*s(K)&
                        *d0(K)**I*sg_c
                    u(I2)=u(I2)+y(K)*s(K)&
                        *d0(K)**I*sg2_c

                    IF (Pg_min==0) THEN
                        M(0, I)=M(0, I)+s(K)**2*d0(K)**(I)*sg_c
                        M(0, I2)=M(0, I2)+s(K)**2*d0(K)**(I)*sg2_c
                    ENDIF
                    DO J=P1, Pg_max
                        J2=J+Pg_max
                        a=s(K)**2*d0(K)**(I+J)

                        M(J, I)=M(J, I)+a*sg_c**2
                        M(J2, I2)=M(J2, I2)+a*sg2_c**2

                        M(J, I2)=M(J, I2)+a*sg_c*sg2_c
                        M(J2, I)=M(J2, I)+a*sg_c*sg2_c
                    ENDDO
                ENDDO 
            ENDDO 
            CALL GET_SUM_AT_MASTER(M, mpi)
            CALL GET_SUM_AT_MASTER(u, mpi)
            CALL GET_SUM(s2, mpi)
            IF (s2 <= zero_step)  RETURN
            
            IF (mpi%master) THEN
                CALL SOLVE_SYMM(M, u, &
                    M0)
            ENDIF
            CALL BROADCAST(u, mpi)
            CALL BROADCAST(M0, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE
   
    SUBROUTINE SOLVE_SYMM(M, u, M0)
        REAL(DP), INTENT(INOUT) :: M(:, :), u(:), M0(:)
        INTEGER :: I, J, N
        INTEGER :: INFO
        N=SIZE(u)
        M0=R_ZERO
        DO I=1, N
            DO J=I+1, N
                M(J, I)=M(I, J)
            ENDDO
            M0(I)=M(I, I)
        ENDDO 
        M0=SQRT(M0)
        DO I=1, N
            DO J=1, N
                M(I, J)=M(I, J)/M0(I)/M0(J)
            ENDDO
            u(I)=u(I)/M0(I)
        ENDDO 
!#define use_svd

#ifndef use_svd
        CALL DPOSV('U', N, 1, M, &
            N, u, N, INFO)
        IF (INFO/=0) THEN
            CALL LOGGER_ERROR('In DPOSV '//__FILE__)
            CALL PRINTF_ERR('DPOSV failed with info: ', INFO)
            CALL PRINTF_ERR('', M0)
            STOP 3
        ENDIF
#else
        CALL PSEUDO_SOLVE_REAL_SLE(M,  u)
#endif

    ENDSUBROUTINE

    
    SUBROUTINE CALC_M_U(inv_problem, d0, s, y, M, u, M0)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(IN) :: d0(:)
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(INOUT) :: M(Pg_min:Pg_max, Pg_min:Pg_max), u(Pg_min:Pg_max)
        REAL(DP), INTENT(INOUT) :: M0(Pg_min:Pg_max)
        INTEGER :: I, J,  I2, P1, J2

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc &
                )

            M=R_ZERO
            u=R_ZERO
            P1=MAX(Pg_min, 1)
            DO J=1, SIZE(s)
                J2=J-1+Nm_loc(1)
                IF (Pg_min==0) THEN
                    u(0)=u(0)+y(J)*s(J)
                    M(0, 0)=M(0, 0)+y(J)**2
                ENDIF
                DO I=P1, Pg_max
                    u(I)=u(I)+y(J)*s(J)&
                        *d0(J)**I
                    IF (Pg_min==0) THEN
                        M(0, I)=M(0, I)+y(J)**2*d0(J)**(I)
                    ENDIF
                    DO I2=P1, I
                        M(I2, I)=M(I2, I)+y(J)**2*d0(J)**(I+I2)
                    ENDDO
                ENDDO 
            ENDDO
            CALL GET_SUM_AT_MASTER(M, mpi)
            CALL GET_SUM_AT_MASTER(u, mpi)
            IF (mpi%master) THEN
                CALL SOLVE_SYMM(M, u, M0)
            ENDIF
            CALL BROADCAST(u, mpi)
            CALL BROADCAST(M0, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE
    
    
    SUBROUTINE MULT_INV_HESSIAN_AS_DIAG(inv_problem, s, y, v_in, v_out)
        TYPE(INVERSE_PROBLEM) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        REAL(DP) :: s2, vv
        INTEGER :: I
        IF ( .NOT. inv_problem%hess_approx%computed) THEN
            CALL HESS_DIAG_AS_POL_OF_GRAD2(inv_problem, s, y, s2)
            inv_problem%hess_approx%computed=.TRUE. 
        ENDIF
        vv=R_ZERO
        DO I=1, SIZE(s)
            v_out(I)=inv_problem%hess_approx%inv_hess_diag(I)*v_in(I)
            vv=vv+v_out(I)*v_in(I)
        ENDDO
        IF (vv>R_ZERO) RETURN

        DO I=1, SIZE(s)
            vv=inv_problem%hess_approx%inv_hess_diag(I)
            IF (vv <= R_ZERO) THEN
                v_out(I)=R_ZERO!v_in(I)
            ENDIF
        ENDDO

    ENDSUBROUTINE
    
    SUBROUTINE PSEUDO_SOLVE_REAL_SLE(A,  B)
        REAL(DP), INTENT(INOUT) :: A(:, :)
        REAL(DP), INTENT(INOUT) :: B(:)
        REAL(DP) :: RCOND
        INTEGER  :: INFO
        INTEGER :: RANK, LWORK, I_TMP(2), LDB
        REAL(DP), ALLOCATABLE :: WORK(:)
        REAL(DP), ALLOCATABLE ::  S(:)
        REAL(DP) ::D_TMP(2)
        INTEGER, ALLOCATABLE :: IWORK(:)
        INTEGER :: Neq, Nu, N_rhs

        Neq=SIZE(A, 1)
        Nu=SIZE(A, 2)
        N_rhs=1
        RCOND=-1!1e-6_DP
        ALLOCATE(S(MIN(Neq, Nu)))

        D_TMP=R_ZERO
        I_TMP=-1
        LDB=MAX(Neq, Nu)
        CALL  DGELSD   ( Neq, Nu, N_rhs, A, Neq, B, LDB, S, RCOND, &
            RANK, D_TMP, -1, I_TMP, INFO)
        LWORK=CEILING((D_TMP(1)))
        ALLOCATE(IWORK(I_TMP(1)))
        ALLOCATE(WORK(LWORK))
        S=R_ZERO
        WORK=R_ZERO
        IWORK=0
        CALL  DGELSD (Neq, Nu, N_rhs, A, Neq, B, LDB, S, RCOND, &
            RANK, WORK, LWORK,  IWORK, INFO)
        IF (INFO/=0) THEN
            PRINT*, info
            PRINT*, "Something wrong in ", __FILE__, "at", __LINE__
            STOP 34
        ENDIF
        CALL PRINTF_LOG('H_diag S:', S)
    ENDSUBROUTINE


!--------------------------------------------------------------------------------------------------------------------------------------------------------!    
    SUBROUTINE RUN_OPTIMIZER(p_func,   ls_prms, cb,  x_res, conv, log_file)
        CLASS(*), POINTER, INTENT(IN) :: p_func
        TYPE(LS_PARAMS_TYPE), INTENT(IN):: ls_prms
        TYPE (CALLBACKS_FOR_OPT), INTENT(IN) :: cb
        REAL(DP), INTENT(INOUT):: x_res(:)
        LOGICAL, INTENT(OUT) :: conv
        CHARACTER(len=*), INTENT(IN), OPTIONAL :: log_file

        REAL(DP), ALLOCATABLE :: grad(:), x0(:)
        REAL(DP), ALLOCATABLE :: p_ls(:)
        REAL(DP) :: f
        REAL(DP) ::g_norm
        INTEGER :: U
        INTEGER :: K_opt, K_ln, K_fwd
        LOGICAL :: print_output
        CHARACTER(len=1024) :: msg
        REAL(DP) :: alpha, theta


        conv=.TRUE.
        print_output = PRESENT(log_file)
        ALLOCATE(grad(SIZE(x_res)))
        ALLOCATE(p_ls(SIZE(x_res)))
        ALLOCATE(x0(SIZE(x_res)))
        
        x0=x_res
        
        K_opt=0
        K_fwd=0
        K_ln=0
        alpha=R_ZERO
        CALL cb%func_ptr(x0, p_func, f)
        IF (cb%chk_ptr(f, p_func))   RETURN

        CALL cb%grad_ptr(x0, p_func, grad)
        CALL cb%CALC_DP(grad, grad,  g_norm, p_func)
        g_norm=SQRT(g_norm)

        IF (g_norm <ls_prms%gtol) RETURN
        
        IF (print_output)  U=OPEN_FOR_WRITE(log_file)
        
        IF (ASSOCIATED(cb%msg_ptr)) THEN
            CALL cb%msg_ptr(p_func, msg)
        ELSE 
            msg=''
        ENDIF

        CALL OPT_LOGGER(U, K_opt, K_fwd, K_ln,  f, g_norm, R_ZERO, alpha, msg)

        IF (ASSOCIATED(cb%upd_ptr)) CALL cb%upd_ptr(p_func, x0, grad)
        IF (ASSOCIATED(cb%store)) CALL cb%store(p_func)

        OPT_LOOP: DO 

            conv=.TRUE.
            CALL cb%get_ls_dir(x0, grad, p_func, p_ls, alpha, theta)
            alpha=ABS(ls_prms%alpha_sc)*ABS(R_ONE-ls_prms%tau)*alpha
            CALL WEAK_WOLFE_LS_GEN(ls_prms, x0, p_ls, cb, p_func,  &
                x_res, f, grad, K_ln, alpha)
            IF (K_ln <0 ) THEN
                conv=.FALSE.
                EXIT OPT_LOOP
            ELSEIF (cb%chk_ptr(f, p_func)) THEN
                conv=.TRUE.
                CALL OPT_LOGGER(U, K_opt+1, K_fwd+K_ln, K_ln,  f, -R_ONE, &
                    theta, alpha, 'SMALL MISFIT')
                EXIT OPT_LOOP
            ENDIF
            CALL cb%CALC_DP(grad, grad, g_norm, p_func)
            g_norm=SQRT(g_norm)

            K_opt=K_opt+1
            K_fwd=K_fwd+K_ln

            IF (ASSOCIATED(cb%msg_ptr)) THEN
                CALL cb%msg_ptr(p_func, msg)
            ELSE 
                msg=''
            ENDIF
            CALL OPT_LOGGER(U, K_opt, K_fwd, K_ln,  f, g_norm, theta, alpha, msg)

            IF (ASSOCIATED(cb%upd_ptr)) CALL cb%upd_ptr(p_func, x_res, grad)
            

            IF (cb%chk_ptr(f, p_func)) EXIT OPT_LOOP
        

            IF (g_norm <ls_prms%gtol)  EXIT OPT_LOOP
            conv=.FALSE.

            IF ( cb%chk_ptr(f, p_func)) EXIT OPT_LOOP

            IF (ASSOCIATED(cb%store)) CALL cb%store(p_func)
            x0=x_res
        ENDDO OPT_LOOP

        IF (print_output) CLOSE(U)
    ENDSUBROUTINE


    SUBROUTINE OPT_LOGGER(U, K, K2,  Kl,  f, gnorm, theta, alpha, msg0)
        INTEGER, INTENT(IN) :: U
        INTEGER , INTENT(IN) :: K, K2, Kl
        REAL(DP), INTENT(IN) :: f, gnorm, theta, alpha
        CHARACTER(len=*) :: msg0
        CHARACTER(len=512) :: msg
        CHARACTER (len=*), PARAMETER :: FMT_LBFGS2='(A, I5, I5, I5, A, G15.8,  G15.8, G15.8, G15.8, A,  A)'
        WRITE (msg, FMT_LBFGS2)   LBFGS_msg,  K, K2,   Kl, '|',  alpha, theta,  gnorm, f, '|',  TRIM(msg0)
        CALL LOGGER(msg, U)
    ENDSUBROUTINE

    SUBROUTINE OPT_LS_FAIL(U, K_max, Kl)
        INTEGER, INTENT(IN) :: U
        INTEGER , INTENT(IN) :: K_max, Kl
        INTEGER :: Ndir
        CHARACTER(len=512) :: msg
        Ndir=ABS(Kl/K_max)
        WRITE (msg, '(A, I5.5, A)' ) 'Line search for ', Ndir,  ' directions failed' 
        CALL LOGGER(msg, U)
        WRITE (msg, '(A, I5)' ) 'Max number of steps per line search: ', K_max 
        CALL LOGGER(msg, U)
    ENDSUBROUTINE
    
    SUBROUTINE WEAK_WOLFE_LS_GEN(ls_prms, x, p, cb, func_data,  &
              x_res, f0, g, K_ln, alpha)
        TYPE(LS_PARAMS_TYPE), INTENT(IN) :: ls_prms
        REAL(DP), INTENT(IN) :: x(:), p(:)
        TYPE (CALLBACKS_FOR_OPT), INTENT(IN) :: cb
        CLASS(*), POINTER, INTENT(IN) :: func_data
        REAL(DP), INTENT(INOUT) :: f0
        REAL(DP), INTENT(OUT) :: x_res(:)
        REAL(DP), INTENT(INOUT) ::  g(:)
        INTEGER, INTENT(OUT) :: K_ln
        REAL(DP), INTENT(INOUT) :: alpha
        REAL(DP) :: pg, f,  pg2, p_nrm
        REAL(DP) :: df_lim
        REAL(DP) :: t_min, t_max, tau2
        LOGICAL :: not_wolfe2, not_wolfe1


        CALL cb%CALC_DP(p, p, p_nrm, func_data)
        p_nrm=SQRT(p_nrm)
        CALL cb%CALC_DP(p, g, pg, func_data)

        IF (alpha>R_ZERO) THEN        
            alpha=alpha*ABS(f0/pg)
        ELSE
            alpha=R_ONE
        ENDIF

        t_min=R_ZERO
        t_max=HUGE(R_ONE) 
        

        K_ln=0
        not_wolfe2=.TRUE.
        WOLFE_LOOP: DO WHILE ( not_wolfe2 )
            not_wolfe1=.TRUE. 
            ARMIJO_LOOP: DO WHILE (not_wolfe1) 

                IF (K_ln>ls_prms%LS_max_it) THEN
                    K_ln=-K_ln
                    RETURN
                ENDIF

                x_res=x+alpha*p
                df_lim=ls_prms%tau*alpha*pg

                CALL cb%func_ptr(x_res, func_data, f)
                K_ln=K_ln+1
                IF (cb%chk_ptr(f, func_data)) THEN
                    f0=f
                    RETURN
                ENDIF
                IF (f <= f0+ df_lim ) THEN
                    not_wolfe1=.FALSE.
                ELSE
                    t_max=alpha
                    alpha=(t_max+t_min)/R_TWO
                    CALL PRINTF_LOG("FIRST WOLFE  CONDITION IS NOT SATISIFIED. New step size:", alpha)
                ENDIF
            ENDDO ARMIJO_LOOP 

            CALL cb%grad_ptr(x_res, func_data, g)
            CALL cb%CALC_DP(p, g, pg2, func_data)
           
            tau2=pg2/pg
            not_wolfe2=tau2 > R_ONE
            IF (ABS(tau2) < R_ONE) THEN
                CALL PRINTF_LOG("STRONG SECOND WOLFE  CONDITION WITH TAU ", ABS(tau2))
            ELSEIF(tau2 < R_ONE) THEN
                CALL PRINTF_LOG("WEAK SECOND WOLFE  CONDITION WITH TAU ", tau2)
            ELSE
                t_min=alpha 
                IF (t_max<HUGE(R_ONE)-1) THEN
                    alpha=(t_min+t_max)/R_TWO
                ELSE
                    alpha=R_TWO*t_min
                ENDIF
                CALL PRINTF_LOG("SECOND WOLFE  CONDITION IS NOT SATISIFIED. New step size:", alpha)
            ENDIF
        ENDDO WOLFE_LOOP
        f0=f
    ENDSUBROUTINE
    
    SUBROUTINE CALC_THETA(opt_inpt, grad, p_ls, theta)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(IN) :: grad(:), p_ls(:)
        REAL(DP), INTENT(OUT) :: theta
        REAL(DP) :: g2, p2, pg


        CALL opt_inpt%dlbfgs%CALC_DP(p_ls, p_ls, p2,&
            opt_inpt%dlbfgs%A)

        CALL opt_inpt%dlbfgs%CALC_DP(grad, grad, g2,&
            opt_inpt%dlbfgs%A)

        CALL opt_inpt%dlbfgs%CALC_DP(p_ls, grad, pg,&
            opt_inpt%dlbfgs%A)

        theta=-pg/SQRT(p2*g2)
        theta=MIN(theta, R_ONE)
        theta=MAX(theta, -R_ONE)
        theta=ACOS(theta)/PI*180.0_DP
    ENDSUBROUTINE
ENDMODULE
