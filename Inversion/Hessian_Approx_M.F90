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
        
    INTEGER, PARAMETER :: N_coeffs=4
    REAL(DP), PARAMETER :: zero_step=1e-20_DP

    INTERFACE 
        SUBROUTINE CALC_TARGET_FUNC_TYPE(x, func_data, res )
            IMPORT DP
            REAL(DP), INTENT(IN) :: x(:)
            CLASS(*), POINTER, INTENT(IN) :: func_data
            REAL(DP), INTENT(OUT) :: res
        ENDSUBROUTINE

        SUBROUTINE CALC_GRADIENT_TYPE(x, func_data, res)
            IMPORT DP
            REAL(DP), INTENT(IN) :: x(:)
            CLASS(*), POINTER, INTENT(IN) :: func_data
            REAL(DP), INTENT(INOUT) :: res(:)
        ENDSUBROUTINE

        SUBROUTINE CORRECT_DIRECTION_TYPE(x, func_data, res, same)
            IMPORT DP
            REAL(DP), INTENT(IN) :: x(:)
            CLASS(*), POINTER, INTENT(IN) :: func_data
            REAL(DP), INTENT(INOUT) :: res(:)
            LOGICAL, INTENT(OUT) :: same
        ENDSUBROUTINE
        
        SUBROUTINE PROJECT_X_TO_X_SPACE_TYPE(x, func_data)
            IMPORT DP
            REAL(DP), INTENT(INOUT) :: x(:)
            CLASS(*), INTENT(IN), POINTER :: func_data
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
        PROCEDURE(PROJECT_X_TO_X_SPACE_TYPE), POINTER, NOPASS :: corr_x=>NULL()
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
    PUBLIC :: PROJECT_X_TO_X_SPACE_TYPE
    PUBLIC :: STORE_FUNC_DATA_TO_DISK_TYPE
    PUBLIC :: CALLBACKS_FOR_OPT

    PUBLIC :: LS_PARAMS_TYPE
    PUBLIC :: RUN_OPTIMIZER

    PUBLIC :: GET_LINE_SEARCH_DIRECTION
    PUBLIC :: UPDATE_INV_HESS
    PUBLIC :: CORRECT_LS_DIR_FOR_HS
    PUBLIC :: CORRECT_X_FOR_HS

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

        CALL FIX_RANGE(p_ls)
        opt_inpt%N_it=opt_inpt%N_it+1
        IF (.NOT. ALLOCATED(opt_inpt%inv_problem%filter)) RETURN
!        CALL CORRECT_LS_DIR_FOR_HS(opt_inpt%inv_problem, &
!            x0, p_ls, same)

!        CALL CALC_THETA(opt_inpt, grad, p_ls, theta)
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

                CALL APPLY_SMOOTHER(filter, m_data0,  &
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
    
    SUBROUTINE CORRECT_X_FOR_HS(inv_problem, x_loc)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(INOUT) :: x_loc(:)
        REAL(DP), ALLOCATABLE :: sig_tmp(:,:,:)
        INTEGER :: N_fix


        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                m_data0=>inv_problem%m_data0, &
                L_mem=>inv_problem%fwd_problem%run_data%inv_input%LBFGS_MEM, &
                inv_params=>inv_problem%fwd_problem%run_data%inv_input,&
                use_dm=>inv_problem%fwd_problem%run_data%inv_input%search_DM, &
                d_lims=>inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                x=>inv_problem%x_work, &
                filter=>inv_problem%filter)

            CALL GATHER_QUND_ARRAY_AT_MASTER(x_loc, &
                inv_problem%mpi, x)
            IF (mpi%master) THEN
                m_data%m=x(1:m_data%L)
            ENDIF

            CALL UPDATE_SIGA_BY_NODE_0(inv_problem)

            CALL GATHER_QUND_ARRAY_AT_MASTER(m_data%siga, &
                inv_problem%mpi, inv_problem%filter%log_sig_in)

            IF (mpi%master) THEN
                inv_problem%filter%log_sig_in=&
                    LOG(inv_problem%filter%log_sig_in)
                CALL ALLOCATE_SAME_SHAPE(inv_problem%filter%log_sig_in, sig_tmp)
                N_fix=HUGE(1)

                CALL APPLY_SMOOTHER(filter, m_data0,  &
                    sig_tmp, N_fix)
                CALL PRINTF_LOG('N update: ', N_fix)
                CALL UPDATE_M_BY_Sigma(sig_tmp, m_data0, x(1:m_data%L))
                inv_problem%filter%log_sig_in=LOG(sig_tmp)
                IF (ALLOCATED(inv_problem%m_data%m_weights)) THEN
                    x(1:m_data%L)=x(1:m_data%L)/inv_problem%m_data%m_weights
                ENDIF
                m_data%m=x(1:m_data%L)
            ENDIF

            CALL BROADCAST(x, mpi)
            x_loc=x(inv_problem%Nm_loc(1):inv_problem%Nm_loc(2))
        ENDASSOCIATE
    ENDSUBROUTINE
    
    
    SUBROUTINE HESS_DIAG_AS_POL_OF_GRAD(inv_problem, s, y, s2)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(OUT) :: s2
        REAL(DP) :: q,  d2, sg_c, sg2_c, mv(2)
        REAL(DP) :: x(N_coeffs)
        INTEGER ::  J, J2
        REAL(DP) :: u(N_coeffs)
        INTEGER :: P_min, P_max, Jp
        REAL(DP), PARAMETER :: MIN_SC=1e-10_DP
        P_min=0
        P_max=1
        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc, &
                d0=>inv_problem%hess_approx%d_base, &
                inv_hess_diag=>inv_problem%hess_approx%inv_hess_diag &
                )
            CALL CALC_U_FOR_B(inv_problem, d0, s, y, u, s2)
            IF (s2 <= zero_step) THEN
                inv_hess_diag=R_ONE
                RETURN
            ENDIF
            
            mv(1)=HUGE(R_ONE)
            mv(2)=-HUGE(R_ONE)
            DO J=1, SIZE(s)
                q=R_ZERO
                J2=J-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, J2)
                sg_c=sg_c**2
                sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, J2)
                x(1)=d0(J)*sg_c
                x(2)=d0(J)**2*sg_c
                x(3)=d0(J)*sg2_c
                IF (N_coeffs>3) x(N_coeffs)=R_ONE
                q=SUM(x*u)
                inv_hess_diag(J)=q
                mv(1)=MIN(mv(1), inv_hess_diag(J))
                mv(2)=MAX(mv(2), inv_hess_diag(J))
            ENDDO
            CALL GET_MAX(mv(2), mpi%comm)
            DO J=1, SIZE(s)
                q=MAX(inv_hess_diag(J), mv(2)*MIN_SC)
                inv_hess_diag(J)=q**(-R_ONE/P_max)
            ENDDO


            DO Jp=P_min, P_max
                CALL CALC_U_FOR_H(inv_problem, inv_hess_diag, s, y, Jp, P_max,  u)
                mv(1)=HUGE(R_ONE)
                mv(2)=-HUGE(R_ONE)
                DO J=1, SIZE(s)
                    q=R_ZERO
                    d2=inv_hess_diag(J)
                    DO J2=Jp, P_max 
                        q=q+d2**J2*u(J2-Jp+1)
                    ENDDO
                    mv(1)=MIN(mv(1), q)
                    mv(2)=MAX(mv(2), q)
                ENDDO
                CALL GET_MIN(mv(1), mpi%comm)
                IF (mv(1) > R_ZERO) THEN
                    CALL GET_MAX(mv(2), mpi%comm)
                    DO J=1, SIZE(s)
                        q=R_ZERO
                        d2=inv_hess_diag(J)
                        DO J2=Jp, P_max 
                            q=q+d2**J2*u(J2-Jp+1)
                        ENDDO
                        inv_hess_diag(J)=q
                    ENDDO
                    CALL PRINTF_LOG('H0 diagonal min/max:', mv)
                    EXIT 
                ENDIF
            ENDDO


        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE HESS_DIAG_AS_POL_OF_GRAD_NT(inv_problem, s, y, s2)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(OUT) :: s2
        REAL(DP) :: q,  d2, sg_c, sg2_c, mv(2)
        REAL(DP) :: x(N_coeffs), u0
        INTEGER ::  J, J2
        REAL(DP) :: u(N_coeffs)
        INTEGER :: P_min, P_max
        REAL(DP), PARAMETER :: MIN_SC=1e-10_DP
        P_min=0
        P_max=1
        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc, &
                d0=>inv_problem%hess_approx%d_base, &
                inv_hess_diag=>inv_problem%hess_approx%inv_hess_diag &
                )
            CALL CALC_U_FOR_B(inv_problem, d0, s, y, u, s2)
            IF (s2 <= zero_step) THEN
                inv_hess_diag=R_ONE
                RETURN
            ENDIF
            
            mv(1)=HUGE(R_ONE)
            mv(2)=-HUGE(R_ONE)
            DO J=1, SIZE(s)
                q=R_ZERO
                J2=J-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, J2)
                sg_c=sg_c**2
                sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, J2)
                x(1)=d0(J)*sg_c
                x(2)=d0(J)**2*sg_c
                x(3)=d0(J)*sg2_c
                IF (N_coeffs>3) x(N_coeffs)=R_ONE
                q=SUM(x*u)
                inv_hess_diag(J)=q
                mv(1)=MIN(mv(1), inv_hess_diag(J))
                mv(2)=MAX(mv(2), inv_hess_diag(J))
            ENDDO
            CALL GET_MAX(mv(2), mpi%comm)
            DO J=1, SIZE(s)
                q=MAX(inv_hess_diag(J), mv(2)*MIN_SC)
                inv_hess_diag(J)=q**(-R_ONE/P_max)
            ENDDO

#ifdef newt1
            CALL FIND_H_DIAG_BY_NEWTON_OPT(inv_problem, inv_hess_diag, s, y, P_min, P_max,  u, u0)
            mv(1)=HUGE(R_ONE)
            mv(2)=-HUGE(R_ONE)
            DO J=1, SIZE(s)
                q=R_ZERO
                d2=inv_hess_diag(J)
                DO J2=P_min, P_max 
                    q=q+d2**J2*u(J2-P_min+1)
                ENDDO
                mv(1)=MIN(mv(1), q)
                mv(2)=MAX(mv(2), q)
            ENDDO
            CALL GET_MIN(mv(1), mpi%comm)
            CALL GET_MAX(mv(2), mpi%comm)

            CALL PRINTF_LOG('H0 diagonal min/max:', mv)

            IF (mv(1) > R_ZERO) THEN
                CALL GET_MAX(mv(2), mpi%comm)
                DO J=1, SIZE(s)
                    q=R_ZERO
                    d2=inv_hess_diag(J)
                    DO J2=P_min, P_max 
                        q=q+d2**J2*u(J2-P_min+1)
                    ENDDO
                    inv_hess_diag(J)=R_ONE/q
                ENDDO
            ELSE
                inv_hess_diag=R_ONE/u0
            ENDIF
#else
            CALL FIND_H_DIAG_BY_NEWTON_OPT3(&
                inv_problem, d0 , s, y,  u, u0, &
                inv_hess_diag)
#endif
        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE CALC_U_FOR_B(inv_problem, d0, s, y, u, s2)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(IN) :: d0(:)
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(INOUT) :: u(:)
        REAL(DP), INTENT(OUT) :: s2
        INTEGER, PARAMETER :: N=N_coeffs
        REAL(DP) :: sg_c, sg2_c,  x(N), M(N, N)
        INTEGER ::  K, K2
        INTEGER :: I, J, INFO

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc &
                )

            M=R_ZERO
            u=R_ZERO
            s2=R_ZERO
            DO K=1, SIZE(s)
                K2=K-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, K2)
                sg_c=sg_c**2
                sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, K2)

                x(1)=d0(K)*s(K)*sg_c
                x(2)=d0(K)**2*s(K)*sg_c
                x(3)=d0(K)*s(K)*sg2_c
                IF (N>3) x(N)=s(K)
                
                s2=s2+s(K)**2
                DO I=1, N
                    DO J=1,  I
                        M(I, J)=M(I, J)+x(I)*x(J)
                        M(J, I)=M(I, J)
                    ENDDO
                    u(I)=u(I)+y(k)*x(I)
                ENDDO 
            ENDDO 
            CALL GET_SUM(s2, mpi)
            IF (s2 <= zero_step)  RETURN
            CALL GET_SUM_AT_MASTER(M, mpi)
            CALL GET_SUM_AT_MASTER(u, mpi)
            
            IF (mpi%master) THEN
                CALL DPOSV('U', N, 1, M, N, u, N, INFO)
                IF (INFO/=0) THEN
                    CALL LOGGER_ERROR('In DPOSV '//__FILE__)
                    CALL PRINTF_ERR('DPOSV failed at line: ', __LINE__)
                    CALL PRINTF_ERR('DPOSV failed with info: ', INFO)
                    STOP 3
                ENDIF
                CALL PRINTF_LOG('u for B: ', u(1:N))
            ENDIF
            CALL BROADCAST(u, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE CALC_U_FOR_H(inv_problem, d0, s, y, P0, Pmax, u)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(IN) :: d0(:)
        REAL(DP), INTENT(IN) :: s(:), y(:)
        INTEGER, INTENT(IN) :: P0, Pmax
        REAL(DP), INTENT(INOUT) :: u(P0:Pmax)
        REAL(DP) ::  M(P0:Pmax, P0:Pmax), d
        INTEGER ::  K
        INTEGER :: I, J, INFO, N

        N=Pmax-P0+1
        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc &
                )

            M=R_ZERO
            u=R_ZERO
            DO K=1, SIZE(s)
                d=d0(K)
                DO I=P0, Pmax
                    DO J=P0, I
                        M(I, J)=M(I, J)+d**(I+J)*y(k)**2
                        M(J, I)=M(I, J)
                    ENDDO
                    u(I)=u(I)+y(k)*s(k)*d**I
                ENDDO 
            ENDDO 
            CALL GET_SUM_AT_MASTER(M, mpi)
            CALL GET_SUM_AT_MASTER(u, mpi)
            
            IF (mpi%master) THEN
                CALL DPOSV('U', N, 1, M, N, u, N, INFO)
                IF (INFO/=0) THEN
                    CALL LOGGER_ERROR('In DPOSV '//__FILE__)
                    CALL PRINTF_ERR('DPOSV failed at line: ', __LINE__)
                    CALL PRINTF_ERR('DPOSV failed with info: ', INFO)
                    STOP 3
                ENDIF
                CALL PRINTF_LOG('u for H: ', u(P0:Pmax))
            ENDIF
            CALL BROADCAST(u, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE
   
    
    SUBROUTINE MULT_INV_HESSIAN_AS_DIAG(inv_problem, s, y, v_in, v_out)
        TYPE(INVERSE_PROBLEM) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        REAL(DP) :: s2
        INTEGER :: I
        IF ( .NOT. inv_problem%hess_approx%computed) THEN
!            CALL HESS_DIAG_AS_POL_OF_GRAD_NT(inv_problem, s, y, s2)


           CALL FIND_H_DIAG3(inv_problem, s, y)

            inv_problem%hess_approx%computed=.TRUE. 
        ENDIF
        DO I=1, SIZE(s)
            v_out(I)=inv_problem%hess_approx%inv_hess_diag(I)*v_in(I)
        ENDDO

    ENDSUBROUTINE
    
    SUBROUTINE FIND_H_DIAG_BY_NEWTON_OPT(inv_problem, d0, s, y, P0, Pmax, u, u0)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(IN) :: d0(:)
        REAL(DP), INTENT(IN) :: s(:), y(:)
        INTEGER, INTENT(IN) :: P0, Pmax
        REAL(DP), INTENT(INOUT) :: u(P0:Pmax)
        REAL(DP), INTENT(OUT) :: u0
        REAL(DP) :: B(P0:Pmax, P0:Pmax), B0(P0:Pmax, P0:Pmax)
        REAL(DP) :: g(P0:Pmax), x(P0:Pmax), q, f, f2, f0
        REAL(DP) :: a, g_nrm, sy, y2, d
        INTEGER ::  K
        INTEGER :: I, J, N, Iter
        INTEGER :: INFO_P, INFO_G, IPIV(P0:Pmax)
        REAL(DP), PARAMETER  :: g_th=1e-5_DP

        N=Pmax-P0+1
        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc &
                )

            sy=SUM(s*y)
            y2=SUM(y**2)
            CALL GET_SUM(sy, mpi)
            CALL GET_SUM(y2, mpi)
            u0=y2/sy
            
            u=R_ZERO
            u(P0)=u0
            DO Iter=0, 100
                B=R_ZERO
                g=R_ZERO
                f=R_ZERO
                f2=R_ZERO
                DO K=1, SIZE(s)
                    d=d0(K)
                    x(P0)=d**P0
                    q=x(P0)*u(P0)
                    DO I=P0+1, Pmax
                        x(I)=x(I-1)*d
                        q=q+x(I)*u(I)
                    ENDDO
                    f0=s(K)-y(K)/q 
                    f2=f2+f0**2
                    a=R_TWO*f0/q/q*y(K)
                    DO I=P0, Pmax
                        g(I)=g(I)+a*x(I)
                    ENDDO
                    DO I=P0, Pmax
                        DO J=P0, Pmax
                            a=R_TWO*y(K)**2*q**(-4)*x(I)*x(J)
                            a=a-4.0_DP*f0*q**(-3)*y(K)*x(I)*x(J)
                            B(I, J)=B(I, J)+a
                        ENDDO
                    ENDDO 
                ENDDO 

                CALL GET_SUM_AT_MASTER(B, mpi)
                CALL GET_SUM_AT_MASTER(g, mpi)
                g_nrm=SQRT(SUM(g**2))
                CALL BROADCAST(g_nrm, mpi)
                CALL GET_SUM(f2, mpi)
                
                CALL PRINTF_LOG('NT_OPT g norm', g_nrm)
                CALL PRINTF_LOG('NT_OPT f2', f2)
                

                CALL PRINTF_LOG('NT_OPT g', g)
                INFO_G=0
                INFO_P=0
                IF (mpi%master) THEN
                    g=-g
                    B0=B
                    x=g
                    CALL DPOSV('U', N, 1, B, N, g, N, INFO_P)
                    IF (INFO_P/=0) THEN
                        CALL LOGGER_ERROR('Hessian is not positive-definite !')
        !                B=B0
        !                g=x
        !                CALL DGESV(N, 1, B, N, IPIV, g, N, INFO_G)
                        g=0.25*x*f2/g_nrm/g_nrm
                    ENDIF
                ENDIF
                CALL BROADCAST(INFO_P, mpi)
!                CALL BROADCAST(INFO_G, mpi)
!                IF (INFO_G/=0) THEN
 !                   u=R_ZERO
  !                  u(P0)=u0
   !                 RETURN
    !            ENDIF
                CALL PRINTF_LOG('NT_OPT p for H: ', g(P0:Pmax))
                CALL BROADCAST(g, mpi)
                u=u+g
                CALL PRINTF_LOG('NT_OPT u for H: ', u(P0:Pmax))
                IF (g_nrm/f2 <g_th .AND. INFO_P==0) EXIT
            ENDDO
            IF (g_nrm/f2 >=g_th) THEN
                u=R_ZERO
                u(P0)=u0
            ENDIF
            CALL BROADCAST(u, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE FIND_H_DIAG_BY_NEWTON_OPT2(inv_problem, d0, s, y, u, u0, d_out)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(IN) :: d0(:)
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(INOUT) :: u(0 : 3)
        REAL(DP), INTENT(OUT) :: u0
        REAL(DP), INTENT(INOUT) ::  d_out(:)
        REAL(DP) :: B(0: 3, 0: 3), B0(0: 3, 0 : 3)
        REAL(DP) :: g(0: 3), x(0: 3), q, f, f2, f0
        REAL(DP) :: a, g_nrm, sy, y2, d, f20
        INTEGER ::  K
        INTEGER :: I, J, N, Iter
        INTEGER :: INFO_P, INFO_G 
        REAL(DP), PARAMETER  :: g_th=1e-5_DP
        REAL(DP) :: sg_c, sg2_c
        INTEGER :: K2

        N=4
        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc &
                )

            sy=SUM(s*y)
            y2=SUM(y**2)
            CALL GET_SUM(sy, mpi)
            CALL GET_SUM(y2, mpi)
            u0=y2/sy

            f20=SUM( (s-y/u0)**2)
            CALL GET_SUM(f20, mpi)
            
            u=R_ONE
            !u(0)=u0
            DO Iter=0, 100
                B=R_ZERO
                g=R_ZERO
                f=R_ZERO
                f2=R_ZERO
                DO K=1, SIZE(s)
                    d=d0(K)
                    K2=K-1+Nm_loc(1)

                    sg_c=Diff_Sigma_By_M(inv_problem%m_data, K2)
                    sg_c=sg_c**2
                    sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, K2)
                    
                    x(0)=R_ONE
                    x(1)=d*sg_c
                    x(2)=d**2*sg_c
                    x(3)=d*sg2_c

                    q=R_ZERO
                    DO I=0, 3
                        q=q+x(I)*u(I)
                    ENDDO
                    d_out(K)=R_ONE/q

                    f0=s(K)-y(K)/q 
                    f2=f2+f0**2
                    a=R_TWO*f0/q/q*y(K)
                    DO I=0, 3
                        g(I)=g(I)+a*x(I)
                    ENDDO
                    DO I=0, 3
                        DO J=0, 3
                            a=R_TWO*y(K)**2*q**(-4)*x(I)*x(J)
                            a=a-4.0_DP*f0*q**(-3)*y(K)*x(I)*x(J)
                            B(I, J)=B(I, J)+a
                        ENDDO
                    ENDDO 
                ENDDO 

                CALL GET_SUM_AT_MASTER(B, mpi)
                CALL GET_SUM_AT_MASTER(g, mpi)
                g_nrm=SQRT(SUM(g**2))
                CALL BROADCAST(g_nrm, mpi)
                CALL GET_SUM(f2, mpi)
                
                CALL PRINTF_LOG('NT_OPT g norm', g_nrm)
                CALL PRINTF_LOG('NT_OPT f2', [f2, f20])
                

                CALL PRINTF_LOG('NT_OPT g', g)
                INFO_G=0
                INFO_P=0
                IF (mpi%master) THEN
                    g=-g
                    B0=B
                    x=g
                    CALL DPOSV('U', N, 1, B, N, g, N, INFO_P)
                    IF (INFO_P/=0) THEN
                        CALL LOGGER_ERROR('Hessian is not positive-definite !')
        !                B=B0
        !                g=x
        !                CALL DGESV(N, 1, B, N, IPIV, g, N, INFO_G)
                        g=0.25*x*f2/g_nrm/g_nrm
                    ENDIF
                ENDIF
                CALL BROADCAST(INFO_P, mpi)
!                CALL BROADCAST(INFO_G, mpi)
!                IF (INFO_G/=0) THEN
 !                   u=R_ZERO
  !                  u(P0)=u0
   !                 RETURN
    !            ENDIF
                CALL PRINTF_LOG('NT_OPT p for H: ', g)
                CALL BROADCAST(g, mpi)
                u=u+g
                CALL PRINTF_LOG('NT_OPT u for H: ', u)
                IF (g_nrm/f2 <g_th .AND. INFO_P==0) EXIT
            ENDDO
            IF (g_nrm/f2 >=g_th .OR. f2 > f20) THEN
                u=R_ZERO
                u(0)=u0
                d_out=R_ONE/u0
            ENDIF
            CALL BROADCAST(u, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE
   
    SUBROUTINE FIND_H_DIAG_BY_NEWTON_OPT3(inv_problem, d0, s, y, u, u0, d_out)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(IN) :: d0(:)
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(INOUT) :: u(0 : 3)
        REAL(DP), INTENT(OUT) :: u0
        REAL(DP), INTENT(INOUT) ::  d_out(:)
        REAL(DP) :: B(0: 2, 0: 2), B0(0: 2, 0 : 2)
        REAL(DP) :: g(0: 2), x(0: 3), q, f, f2, f0
        REAL(DP) :: a, g_nrm, sy, y2, d, f20
        INTEGER ::  K
        INTEGER :: I, J, N, Iter
        INTEGER :: INFO_P, INFO_G 
        REAL(DP), PARAMETER  :: g_th=1e-7_DP
        REAL(DP) :: sg_c, sg2_c, mv(2), tau3(4)
        INTEGER :: K2

        CALL FIND_TAU2(inv_problem, s, y, tau3)

        N=3
        N=1
        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc &
                )

            sy=SUM(s*y)
            y2=SUM(y**2)
            CALL GET_SUM(sy, mpi)
            CALL GET_SUM(y2, mpi)
            u0=y2/sy

            f20=SUM( (s-y/u0)**2)
            CALL GET_SUM(f20, mpi)
           
            u=R_ZERO
            !u(3)=R_ONE 
            IF (tau3(3)+tau3(4)> R_ZERO) THEN
                u(0)=tau3(3)
            ELSE
                u(0)=tau3(3)-tau3(4)
            ENDIF

            DO Iter=0, 100
                B=R_ZERO
                g=R_ZERO
                f=R_ZERO
                f2=R_ZERO
                mv(1)=HUGE(R_ONE)
                mv(2)=-HUGE(R_ONE)
                DO K=1, SIZE(s)
                    d=d0(K)
                    K2=K-1+Nm_loc(1)

                    sg_c=Diff_Sigma_By_M(inv_problem%m_data, K2)
                    sg_c=sg_c**2
                    sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, K2)
                    
                    x(0)=R_ONE!sg_c
                    x(1)=d**2*sg_c
                    x(2)=d!*sg_c
                    x(3)=d*sg2_c

                    q=x(3)
                    DO I=0, N-1
                        q=q+x(I)*u(I)
                    ENDDO
                    d_out(K)=R_ONE/q
                    mv(1)=MIN(mv(1), d_out(K))
                    mv(2)=MAX(mv(2), d_out(K))

                    f0=s(K)-y(K)/q 
                    f2=f2+f0**2
                    a=R_TWO*f0/q/q*y(K)
                    DO I=0, N-1
                        g(I)=g(I)+a*x(I)
                    ENDDO
                    DO I=0, N-1
                        DO J=0, N-1
                            a=R_TWO*y(K)**2*q**(-4)*x(I)*x(J)
                            a=a-4.0_DP*f0*q**(-3)*y(K)*x(I)*x(J)
                            B(I, J)=B(I, J)+a
                        ENDDO
                    ENDDO 
                ENDDO 
                CALL GET_MIN(mv(1), mpi%comm)
                CALL GET_MAX(mv(2), mpi%comm)
!                CALL PRINTF_LOG('diag min/max', mv(1)/mv(2))

                CALL GET_SUM_AT_MASTER(B, mpi)
                CALL GET_SUM_AT_MASTER(g, mpi)
                g_nrm=SQRT(SUM(g**2))
                CALL BROADCAST(g_nrm, mpi)
                CALL GET_SUM(f2, mpi)
                
!                CALL PRINTF_LOG('NT_OPT g norm', g_nrm)
!                CALL PRINTF_LOG('NT_OPT f2', [f2, f20])
                

            !    CALL PRINTF_LOG('NT_OPT g', g)
                INFO_G=0
                INFO_P=0
                IF (mpi%master) THEN
                    g=-g
                    B0=B
                    x(0:2)=g
                    CALL DPOSV('U', N, 1, B, N, g, N, INFO_P)
                    IF (INFO_P/=0) THEN
                        CALL LOGGER_ERROR('Hessian is not positive-definite !')
        !                B=B0
        !                g=x
        !                CALL DGESV(N, 1, B, N, IPIV, g, N, INFO_G)
                        g=0.25*x(0:2)*f2/g_nrm/g_nrm
                    ENDIF
                ENDIF
                CALL BROADCAST(INFO_P, mpi)
!                CALL BROADCAST(INFO_G, mpi)
!                IF (INFO_G/=0) THEN
 !                   u=R_ZERO
  !                  u(P0)=u0
   !                 RETURN
    !            ENDIF
         !       CALL PRINTF_LOG('NT_OPT p for H: ', g)
                CALL BROADCAST(g, mpi)
                u(0:N-1)=u(0:N-1)+g(0:N-1)
          !      CALL PRINTF_LOG('NT_OPT u for H: ', u)
                IF (g_nrm/f2 <g_th .AND. INFO_P==0) EXIT
            ENDDO
            CALL PRINTF_LOG('diag min/max', mv(1)/mv(2))
            CALL PRINTF_LOG('NT_OPT u for H: ', u(0:N-1))
            !IF (g_nrm/f2 >=g_th .OR. f2 > f20) THEN
            IF (g_nrm/f2 >=g_th .OR. mv(1) <R_ZERO ) THEN
                u=R_ZERO
                u(0)=u0
                d_out=R_ONE/u0
            ENDIF
            CALL BROADCAST(u, mpi)
        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE FIND_H_DIAG2(inv_problem, s, y)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP) :: sg_c, sg2_c, s2
        REAL(DP) :: sd2, z2, sdz, z, sd 
        INTEGER ::  K, K2
        REAL(DP) :: tau, mv(2), tau3(3)

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc, &
                d0=>inv_problem%hess_approx%d_base, &
                d_out=>inv_problem%hess_approx%inv_hess_diag &
                )

            s2=R_ZERO
            sd2=R_ZERO
            z2=R_ZERO
            sdz=R_ZERO
            DO K=1, SIZE(s)
                K2=K-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, K2)
                sg_c=sg_c**2
                sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, K2)
                z=y(K)-sg2_c*d0(K)*s(K)
                sd=s(K)!*sg_c
                z2=z2+z**2
                sd2=sd2+sd**2
                sdz=sdz+sd*z
                s2=s2+s(K)**2
            ENDDO
            IF (s2 <= zero_step) THEN
                d_out=R_ONE
                RETURN
            ENDIF
            CALL GET_SUM(z2, mpi)
            CALL GET_SUM(sd2, mpi)
            CALL GET_SUM(sdz, mpi)
            tau=z2/sdz
            tau3(1)=sdz/sd2
            tau3(1)=sdz/sd2
            tau3(2)=SQRT(z2/sd2)
            tau3(3)=z2/sdz
            CALL PRINTF_LOG('diag tau3', tau3)
            mv(1)=HUGE(R_ONE)
            mv(2)=-HUGE(R_ONE)
            DO K=1, SIZE(s)
                K2=K-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, K2)
                sg_c=sg_c**2
                sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, K2)
                !d_out(K)=R_ONE/(tau*sg_c+sg2_c*d0(K))
                d_out(K)=R_ONE/(tau+sg2_c*d0(K))
                mv(1)=MIN(mv(1), d_out(K))
                mv(2)=MAX(mv(2), d_out(K))
            ENDDO
            CALL GET_MIN(mv(1), mpi%comm)
            CALL GET_MAX(mv(2), mpi%comm)
            CALL PRINTF_LOG('diag min/max', mv)
        ENDASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE FIND_H_DIAG3(inv_problem, s, y)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP) :: B(0: 2, 0: 2)
        REAL(DP) :: g(0: 2), x(0: 2), q, f, f2, f0
        REAL(DP) :: u(0: 2)
        REAL(DP) :: a, g_nrm, sy, y2, d
        INTEGER ::  K
        INTEGER :: I, J, N, Iter
        INTEGER :: INFO_P
        REAL(DP), PARAMETER  :: g_th=1e-6_DP
        REAL(DP) :: sg_c, sg2_c, mv(2), tau3(4)
        INTEGER :: K2

        CALL FIND_TAU2(inv_problem, s, y, tau3)

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc, &
                d0=>inv_problem%hess_approx%d_base, &
                d_out=>inv_problem%hess_approx%inv_hess_diag &
                )
            IF (tau3(2)<zero_step) THEN
                d_out=R_ONE
                RETURN
            ENDIF

           
            LOOP_N: DO N=3, 1, -1
                u=R_ZERO
                IF (tau3(3)+tau3(4)> R_ZERO) THEN
                    u(0)=tau3(3)
                ELSE
                    u(0)=tau3(2)+ABS(tau3(4))
                ENDIF
                DO Iter=0, 100
                    B=R_ZERO
                    g=R_ZERO
                    f=R_ZERO
                    f2=R_ZERO
                    mv(1)=HUGE(R_ONE)
                    mv(2)=-HUGE(R_ONE)
                    DO K=1, SIZE(s)
                        d=d0(K)
                        K2=K-1+Nm_loc(1)

                        sg_c=Diff_Sigma_By_M(inv_problem%m_data, K2)
                        sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, K2)

                        x(0)=R_ONE
                        x(1)=d**2*sg_c**2
                        x(2)=d*sg_c

                        q=d*sg2_c

                        DO I=0, N-1
                            q=q+x(I)*u(I)
                        ENDDO
                        d_out(K)=R_ONE/q
                        mv(1)=MIN(mv(1), d_out(K))
                        mv(2)=MAX(mv(2), d_out(K))

                        f0=s(K)-y(K)/q 
                        f2=f2+f0**2
                        a=R_TWO*f0/q/q*y(K)
                        DO I=0, N-1
                            g(I)=g(I)+a*x(I)
                        ENDDO
                        DO I=0, N-1
                            DO J=0, N-1
                                a=R_TWO*y(K)**2*q**(-4)*x(I)*x(J)
                                a=a-4.0_DP*f0*q**(-3)*y(K)*x(I)*x(J)
                                B(I, J)=B(I, J)+a
                            ENDDO
                        ENDDO 
                    ENDDO 
                    CALL GET_MIN(mv(1), mpi%comm)
                    CALL GET_MAX(mv(2), mpi%comm)

                    CALL GET_SUM_AT_MASTER(B, mpi)
                    CALL GET_SUM_AT_MASTER(g, mpi)
                    g_nrm=SQRT(SUM(g**2))
                    CALL BROADCAST(g_nrm, mpi)
                    CALL GET_SUM(f2, mpi)

                    INFO_P=0
                    IF (mpi%master) THEN
                        g=-g
                        x=g
                        CALL DPOSV('U', N, 1, B, N, g, N, INFO_P)
                        IF (INFO_P/=0) THEN
                            CALL LOGGER_ERROR('Hessian is not positive-definite !')
                            g=0.25*x*f2/g_nrm/g_nrm
                        ENDIF
                    ENDIF
                    CALL BROADCAST(INFO_P, mpi)
                    IF ( g_nrm <g_th .AND. INFO_P==0 .AND. mv(1) > R_ZERO ) EXIT LOOP_N
                    CALL BROADCAST(g, mpi)
                    u=u+g
                ENDDO
            ENDDO  LOOP_N
            CALL PRINTF_LOG('diag min/max', mv(1)/mv(2))
            CALL PRINTF_LOG('NT_OPT u for H: ', u(0:2))
            IF (g_nrm >=g_th .OR. mv(1) <R_ZERO .OR. INFO_P /=0 ) THEN
                sy=SUM(s*y)
                y2=SUM(y**2)
                CALL GET_SUM(sy, mpi)
                CALL GET_SUM(y2, mpi)
                d_out=sy/y2
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FIND_TAU2(inv_problem, s, y, tau3)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(OUT) :: tau3(4)
        REAL(DP) :: sg_c, sg2_c, s2
        REAL(DP) :: sd2, z2, sdz, z, sd, mg 
        INTEGER ::  K, K2

        ASSOCIATE(mpi=>inv_problem%mpi, &
                Nm_loc=>inv_problem%Nm_loc, &
                d0=>inv_problem%hess_approx%d_base &
                )

            s2=R_ZERO
            sd2=R_ZERO
            z2=R_ZERO
            sdz=R_ZERO
            mg=R_ZERO
            DO K=1, SIZE(s)
                K2=K-1+Nm_loc(1)
                sg_c=Diff_Sigma_By_M(inv_problem%m_data, K2)
                sg_c=sg_c**2
                sg2_c=Diff2_Sigma_By_M2(inv_problem%m_data, K2)
                z=y(K)-sg2_c*d0(K)*s(K)
                mg=MIN(mg, sg2_c*d0(K))
                sd=s(K)!*sg_c
                z2=z2+z**2
                sd2=sd2+sd**2
                sdz=sdz+sd*z
                s2=s2+s(K)**2
            ENDDO
            IF (s2 <= zero_step) THEN
                tau3=R_ZERO
                RETURN
            ENDIF
            CALL GET_SUM(z2, mpi)
            CALL GET_SUM(sd2, mpi)
            CALL GET_SUM(sdz, mpi)
            tau3(1)=sdz/sd2
            tau3(2)=SQRT(z2/sd2)
            tau3(3)=z2/sdz
            tau3(4)=mg
            CALL PRINTF_LOG('diag tau3', tau3)
        ENDASSOCIATE
    ENDSUBROUTINE

    ELEMENTAL SUBROUTINE FIX_RANGE(x)
        REAL(DP), INTENT(INOUT) :: x
        REAL (DP), PARAMETER  :: UBND=HUGE(R_ONE)/10.0_DP
        REAL (DP), PARAMETER  :: LBND=-UBND
        x=MIN(x, UBND)
        x=MAX(x, LBND)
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

        CALL FIX_RANGE(x_res)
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

                IF (K_ln> ls_prms%LS_max_it) THEN
                    IF ( ASSOCIATED(cb%corr_x)) THEN
                        EXIT ARMIJO_LOOP
                    ELSEIF (K_ln>ls_prms%LS_max_it) THEN
                        K_ln=-K_ln
                        RETURN
                    ENDIF
                ENDIF

                x_res=x+alpha*p
                IF ( ASSOCIATED(cb%corr_x)) CALL cb%corr_x(x_res, func_data)
                CALL FIX_RANGE(x_res)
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
            IF ( ASSOCIATED(cb%corr_x) .AND. K_ln > ls_prms%LS_max_it) EXIT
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
