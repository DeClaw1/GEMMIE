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
    USE ALIGNED_MEMORY_MANAGER
    USE SPLINES_M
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
            REAL(DP), INTENT(IN) :: x0(:)
            REAL(DP), INTENT(INOUT) ::  g0(:)
        ENDSUBROUTINE
        
        SUBROUTINE GET_LINE_SEARCH_DIRECTION_TYPE(x0, g, func_data, p_out, alpha, theta) 
            IMPORT  DP
            REAL(DP), INTENT(IN):: x0(:)
            REAL(DP), INTENT(INOUT)::  g(:)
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
        LOGICAL  :: first_wolfe_check=.TRUE.
        LOGICAL  :: second_wolfe_check=.TRUE.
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

    PUBLIC :: DISTORTION_MATRIX_TO_U_VEC
    PUBLIC :: U_VEC_TO_DISTORTION_MATRIX

    PUBLIC :: DISTRIBUTED_DOT_PRODUCT_WRP

    PUBLIC :: MULT_INV_HESSIAN_AS_DIAG
    PUBLIC :: FIND_TAU_FOR_MOD_OL
CONTAINS


    SUBROUTINE GET_LINE_SEARCH_DIRECTION(x0, grad, opt_inpt, p_ls, alpha, theta, f) 
        REAL(DP), INTENT(IN) :: x0(:)
        REAL(DP), INTENT(INOUT) ::  grad(:)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(INOUT) :: p_ls(:), alpha, theta, f
        REAL(DP) :: grad_nrm, lms_opt
        INTEGER :: k_tp

        alpha=R_ZERO
        CALL LINE_SEARCH_DIR_INIT(grad, opt_inpt,  alpha) 
        
        opt_inpt%inv_problem%hess_approx%computed=.FALSE. 
        IF (opt_inpt%inv_problem%HESSIAN_TP/=HESSIAN_FACTR) THEN
            CALL CALC_SEARCH_DIRECTION(opt_inpt%dlbfgs, p_ls, .FALSE., grad)
            theta=opt_inpt%dlbfgs%theta
        ELSEIF(opt_inpt%lambda_opt) THEN
            CALL FIND_L_CURVE_BASED_LAMBDA_AND_LS_DIR(opt_inpt, lms_opt, p_ls, grad)
            opt_inpt%inv_problem%lambda=lms_opt
            
            CALL CALC_THETA(opt_inpt, grad, p_ls, theta)
            f=opt_inpt%inv_problem%resp_misfit2+&
                lms_opt*opt_inpt%inv_problem%stab_val
            opt_inpt%inv_problem%t_func=f
        ELSE
            k_tp=MODULO(opt_inpt%N_it, 2)+1
            IF (k_tp==1) THEN
                CALL SOLVE_EQ_FOR_HESS_FACTOR(opt_inpt, k_tp, grad, opt_inpt%work_loc)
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
    ENDSUBROUTINE
    
    SUBROUTINE LINE_SEARCH_DIR_INIT(grad, opt_inpt,  alpha) 
        REAL(DP), INTENT(IN) ::  grad(:)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(INOUT) ::  alpha
        REAL(DP) :: grad_nrm

        IF (opt_inpt%N_it==0 .AND. opt_inpt%dlbfgs%K==0) THEN
            IF (opt_inpt%inv_problem%HESSIAN_TP==HESSIAN_FACTR) THEN
                CALL REPACK_XG(opt_inpt)
                opt_inpt%dlbfgs%gk=opt_inpt%grad_loc
                CALL DISTRIBUTED_DOT_PRODUCT(&
                    opt_inpt%grad_loc, &
                    opt_inpt%grad_loc, &
                    grad_nrm, opt_inpt%inv_problem%mpi)
                grad_nrm=SQRT(grad_nrm)
                opt_inpt%dlbfgs%gk_nrm=grad_nrm
                alpha=R_ZERO
            ELSE
                opt_inpt%dlbfgs%gk=grad

                CALL DISTRIBUTED_DOT_PRODUCT(grad, &
                    grad, &
                    grad_nrm, opt_inpt%inv_problem%mpi)
                grad_nrm=SQRT(grad_nrm)
                opt_inpt%dlbfgs%gk_nrm=grad_nrm
                alpha=R_ONE
            ENDIF
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE FIND_L_CURVE_BASED_LAMBDA_AND_LS_DIR(opt_inpt, lms_opt, p_ls, grad)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(OUT) :: lms_opt
        REAL(DP), INTENT(INOUT) :: p_ls(:), grad(:)
        REAL(DP) :: lms_cur, lms_slp, mf_est, stab_est,tf_est


        CALL REDISTRIBUTE_GRADS(opt_inpt)
        IF (opt_inpt%inv_inpt%alg_type == L_CURVATURE) THEN
            CALL FIND_LAMBDA_AND_LS_DIR_BY_CURVATURE(opt_inpt, lms_opt, p_ls, grad)
        ELSEIF (opt_inpt%inv_inpt%alg_type == L_SLOPE) THEN
            CALL FIND_LAMBDA_AND_LS_DIR_BY_SLOPE(opt_inpt, lms_opt, p_ls, grad)
        ELSEIF (opt_inpt%inv_inpt%alg_type == L_SC) THEN
            CALL FIND_LAMBDA_AND_LS_DIR_BY_CURVATURE(opt_inpt, lms_cur, p_ls, grad)
            CALL FIND_LAMBDA_AND_LS_DIR_BY_SLOPE(opt_inpt, lms_slp, p_ls, grad)
            lms_opt=SQRT(lms_cur*lms_slp)
            CALL CALC_APPROX_MISFIT_LIN_PROBLEM(opt_inpt, lms_opt, &
                mf_est, stab_est, p_ls, grad)

            tf_est=mf_est+lms_opt*stab_est
            CALL PRINTF_LOG ("For 'optimal' lambda: ", [lms_opt,  &
                mf_est, stab_est, tf_est, lms_cur, lms_slp ])

        ELSE
            CALL PRINTF_ERR('Unsupported type of algorithm for lambda optimal', &
                opt_inpt%inv_inpt%alg_type)
            STOP 33
        ENDIF
        CALL FREE_GEMMIE_BUFFER(opt_inpt%mf_grad_loc)
        CALL FREE_GEMMIE_BUFFER(opt_inpt%stab_grad_loc)
    ENDSUBROUTINE

    SUBROUTINE FIND_LAMBDA_AND_LS_DIR_BY_CURVATURE(opt_inpt, lms_opt, p_ls, grad)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(OUT) :: lms_opt
        REAL(DP), INTENT(INOUT) :: p_ls(:), grad(:)
        REAL(DP) :: lms(opt_inpt%inv_problem%N_lambda+1)
        REAL(DP) :: k_curv(opt_inpt%inv_problem%N_lambda+1)
        REAL(DP) :: mf_est, stab_est, tf_est, kk_max
        INTEGER, PARAMETER :: K_DEPTHS=3
        INTEGER :: L, Nlm, N_lms, J
        N_lms=opt_inpt%inv_problem%N_lambda
        L=N_lms+1

        CALL PREPARE_LMS_SET_BY_RNG(&
            opt_inpt%inv_problem%lambda_rng(1), &
            opt_inpt%inv_problem%lambda_rng(2), &
            lms)


        CALL CALC_CURVATURES_FOR_LMS(opt_inpt, lms,  k_curv, Nlm)

        
        IF (Nlm > 2) THEN 
            DO J=1, K_DEPTHS-1
                CALL PREPARE_LMS_SET_BY_K_CURV(k_curv, Nlm, lms)
                CALL CALC_CURVATURES_FOR_LMS(opt_inpt, lms,  k_curv, Nlm)
            ENDDO
            lms(1:Nlm)=LOG(lms(1:Nlm))
            CALL CALC_CURVATURE_SPLINES(lms(1:Nlm), k_curv(1:Nlm), kk_max, lms_opt )
        ELSE
            lms_opt=lms(Nlm)
            kk_max=k_curv(Nlm)
        ENDIF

        IF (kk_max <R_ZERO .AND. opt_inpt%inv_problem%lambda_def>R_ZERO) THEN
            lms_opt=opt_inpt%inv_problem%lambda_def
            CALL LOGGER_WRN('Fallback to preset lambda !!')
        ENDIF
        
        CALL CALC_APPROX_MISFIT_LIN_PROBLEM(opt_inpt, lms_opt, &
            mf_est, stab_est, p_ls, grad)
        
        tf_est=mf_est+lms_opt*stab_est
        CALL PRINTF_LOG ("Max Curvature: ", [lms_opt, kk_max, &
           mf_est, stab_est, tf_est ])

    ENDSUBROUTINE
    
    SUBROUTINE FIND_LAMBDA_AND_LS_DIR_BY_SLOPE(opt_inpt, lms_opt, p_ls, grad)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(OUT) :: lms_opt
        REAL(DP), INTENT(INOUT) :: p_ls(:), grad(:)
        REAL(DP) :: lms(opt_inpt%inv_problem%N_lambda+1)
        REAL(DP) :: k(opt_inpt%inv_problem%N_lambda+1)
        REAL(DP) :: mf_est, stab_est, tf_est, kk_opt
        INTEGER, PARAMETER :: K_DEPTHS=3
        INTEGER :: L, Nlm, N_lms, J
        N_lms=opt_inpt%inv_problem%N_lambda
        L=N_lms+1

        CALL PREPARE_LMS_SET_BY_RNG(&
            opt_inpt%inv_problem%lambda_rng(1), &
            opt_inpt%inv_problem%lambda_rng(2), &
            lms)


        CALL CALC_L_CURVE_SLOPE_FOR_LMS(opt_inpt, lms,  k, Nlm)

        
        IF (Nlm > 2) THEN 
            DO J=1, K_DEPTHS-1
                k=-ABS(k-R_ONE)
                CALL PREPARE_LMS_SET_BY_K_CURV(k, Nlm, lms)
                CALL CALC_L_CURVE_SLOPE_FOR_LMS(opt_inpt, lms,  k, Nlm)
            ENDDO
            lms(1:Nlm)=LOG(lms(1:Nlm))
            CALL CALC_SLOPE_SPLINES(lms(1:Nlm), k(1:Nlm), kk_opt, lms_opt )
        ELSE
            lms_opt=lms(Nlm)
            kk_opt=k(Nlm)
        ENDIF
        
        CALL CALC_APPROX_MISFIT_LIN_PROBLEM(opt_inpt, lms_opt, &
            mf_est, stab_est, p_ls, grad)
        
        tf_est=mf_est+lms_opt*stab_est
        CALL PRINTF_LOG ("Slope: ", [lms_opt, kk_opt, &
           mf_est, stab_est, tf_est, lms_opt*stab_est ])

    ENDSUBROUTINE
   
    SUBROUTINE PREPARE_LMS_SET_BY_K_CURV(k_curv, Nlm, lms)
        REAL(DP), INTENT(IN) :: k_curv(:)
        INTEGER, INTENT(IN) :: Nlm
        REAL(DP), INTENT(INOUT) :: lms(:)
        REAL(DP)  :: lms_min, lms_max
        INTEGER :: L, I, I1, I2
        L=SIZE(lms)
        I=MAXLOC(k_curv(1:Nlm), 1)
        I1=MAX(I-1, 1)
        I2=MIN(I+1, Nlm)
        lms_min=lms(I1)
        lms_max=lms(I2)
        CALL PREPARE_LMS_SET_BY_RNG(lms_min, lms_max, lms)

    ENDSUBROUTINE
    
    SUBROUTINE PREPARE_LMS_SET_BY_RNG(lms_min, lms_max, lms)
        REAL(DP), INTENT(IN) :: lms_min, lms_max
        REAL(DP), INTENT(INOUT) :: lms(:)
        REAL(DP) :: log_lms_step, llms_rng(2)
        INTEGER :: L, I
        L=SIZE(lms)
        llms_rng(1)=LOG(lms_min)
        llms_rng(2)=LOG(lms_max)
        log_lms_step= (llms_rng(2)-llms_rng(1))/(L-1)
        DO I=1, L
            lms(I)=EXP(llms_rng(1)+(I-1)*log_lms_step)
        ENDDO
    ENDSUBROUTINE
     
    SUBROUTINE CALC_CURVATURE_SPLINES(lms, k_curv, kk_max, lms_opt )
        REAL(DP), INTENT(IN) :: lms(:),  k_curv(SIZE(lms), 1)
        REAL(DP), INTENT(INOUT) :: kk_max, lms_opt
        REAL(DP) :: C(SIZE(lms)-1, 0:3, 1)
        INTEGER, PARAMETER :: N_lm=100
        INTEGER :: N, I0
        REAL(DP) :: lm0, dlm, kk
        N=SIZE(lms)
        CALL GET_SPLINE_COEFFS(lms, k_curv, N-1, C)
        dlm=(lms(2)-lms(1))/N_lm
        lm0=lms(1)

        I0=MAXLOC(k_curv(:, 1), 1)
        kk_max=k_curv(I0, 1)
        lms_opt=lms(I0)

        DO WHILE (lm0 <= lms(N))
            I0 = BINARY_SEARCH(lm0, lms)
            kk=POLY_3(lm0, lms(I0:I0+1), C(I0,:, 1))
            IF (kk > kk_max) THEN
                kk_max=kk
                lms_opt=lm0
            ENDIF
            lm0=lm0+dlm
        ENDDO
        lms_opt=EXP(lms_opt)
    ENDSUBROUTINE
    
    SUBROUTINE CALC_SLOPE_SPLINES(lms, k, kk_opt, lms_opt )
        REAL(DP), INTENT(IN) :: lms(:),  k(SIZE(lms), 1)
        REAL(DP), INTENT(INOUT) :: kk_opt, lms_opt
        REAL(DP) :: C(SIZE(lms)-1, 0:3, 1)
        INTEGER, PARAMETER :: N_lm=100
        INTEGER :: N, I0
        REAL(DP) :: lm0, dlm, kk, kk1, kk_opt1
        N=SIZE(lms)
        CALL GET_SPLINE_COEFFS(lms, k, N-1, C)
        dlm=(lms(2)-lms(1))/N_lm
        lm0=lms(1)

        I0=MAXLOC(k(:, 1), 1)
        kk_opt=k(I0, 1)
        kk_opt1=HUGE(R_ONE)
        lms_opt=lms(I0)

        DO WHILE (lm0 <= lms(N))
            I0 = BINARY_SEARCH(lm0, lms)
            kk=POLY_3(lm0, lms(I0:I0+1), C(I0,:, 1))
            kk1=ABS(kk-R_ONE)
            IF (kk1 < kk_opt1) THEN
                kk_opt=kk
                kk_opt1=kk1
                lms_opt=lm0
            ENDIF
            lm0=lm0+dlm
        ENDDO
        lms_opt=EXP(lms_opt)
    ENDSUBROUTINE


    SUBROUTINE CALC_APPROX_MISFIT_LIN_PROBLEM(opt_inpt, lambda,  mf, stab, p, g0)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(IN) :: lambda
        REAL(DP), INTENT(INOUT) :: mf, stab
        REAL(DP), INTENT(INOUT), OPTIONAL  :: p(:), g0(:)
        REAL(DP), POINTER ::  q(:)
        REAL(DP) :: pBp, pStabp, pg  
        INTEGER(C_INTPTR_T) :: L
        L=SIZE(opt_inpt%grad_loc)

        CALL ALLOCATE_GEMMIE_BUFFER(L, q)

        g0=opt_inpt%mf_grad_loc+lambda*opt_inpt%stab_grad_loc

        CALL GET_P_FOR_LIN_PROBLEM(opt_inpt, lambda, g0,  p, q)
        p=-p
        q=-q


        CALL DISTRIBUTED_DOT_PRODUCT(p, q, pBp, opt_inpt%inv_problem%mpi)
        CALL DISTRIBUTED_DOT_PRODUCT(p, opt_inpt%mf_grad_loc, pg, opt_inpt%inv_problem%mpi)

        mf=opt_inpt%inv_problem%resp_misfit2+ pg+pBp/R_TWO

        CALL MULT_STAB_HESSIAN_TO_V(opt_inpt%inv_problem, p, q, R_ONE)
        CALL DISTRIBUTED_DOT_PRODUCT(p, q, pStabp, opt_inpt%inv_problem%mpi)
        CALL DISTRIBUTED_DOT_PRODUCT(p, opt_inpt%stab_grad_loc, pg, opt_inpt%inv_problem%mpi)
        stab=opt_inpt%inv_problem%stab_val+ pg + pStabp/R_TWO

        CALL FREE_GEMMIE_BUFFER(q)
    ENDSUBROUTINE
    
    SUBROUTINE CALC_CURVATURES_FOR_LMS(opt_inpt, lms,  k_curv, N_lm)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(IN) :: lms(:)
        REAL(DP), INTENT(INOUT) :: k_curv(:)
        INTEGER, INTENT(OUT) :: N_lm
        REAL(DP), POINTER ::  g(:), B_stab_p0(:)
        REAL(DP), POINTER ::  p0(:), p1(:), work(:)
        REAL(DP) :: pBp, pStabp, pg, mf2, stab(0:1) 
        REAL(DP) :: d, l, k_max  
        INTEGER :: N, I
        CHARACTER(LEN=*),PARAMETER  :: L_CURVE_FMT='(A14, 5ES17.8E3)'
        CHARACTER(len=(14+5*17)) :: curve_log
        N=SIZE(opt_inpt%grad_loc)

        CALL ALLOCATE_GEMMIE_BUFFER(N, work)
        CALL ALLOCATE_GEMMIE_BUFFER(N, g)
        CALL ALLOCATE_GEMMIE_BUFFER(N, B_stab_p0)
        
        CALL ALLOCATE_GEMMIE_BUFFER(N, p0)
        CALL ALLOCATE_GEMMIE_BUFFER(N, p1)

        k_max=-HUGE(R_ONE)
        N_lm=SIZE(lms)
        WRITE(curve_log, '(A14, 5A17)') 'L-curve info:', 'lambda', 'misfit2', &
            'stabilizer', 'curvature' , ' dstab/dlambda'
        CALL LOGGER(curve_log)
        LOOP_LMS: DO I=1, SIZE(lms)
            g=-opt_inpt%mf_grad_loc-lms(I)*opt_inpt%stab_grad_loc

            CALL GET_P_FOR_LIN_PROBLEM(opt_inpt, lms(I), g,  p0, work)
            CALL DISTRIBUTED_DOT_PRODUCT(p0, work, pBp, opt_inpt%inv_problem%mpi)
            CALL DISTRIBUTED_DOT_PRODUCT(p0, opt_inpt%mf_grad_loc, pg, opt_inpt%inv_problem%mpi)
            mf2=opt_inpt%inv_problem%resp_misfit2+ pg+pBp/R_TWO

            CALL MULT_STAB_HESSIAN_TO_V(opt_inpt%inv_problem, p0, B_stab_p0, R_ONE)

            CALL DISTRIBUTED_DOT_PRODUCT(p0, B_stab_p0, pStabp, opt_inpt%inv_problem%mpi)
            CALL DISTRIBUTED_DOT_PRODUCT(p0, opt_inpt%stab_grad_loc, pg, opt_inpt%inv_problem%mpi)
            stab(0)=opt_inpt%inv_problem%stab_val+ pg + pStabp/R_TWO

            g=-opt_inpt%stab_grad_loc-B_stab_p0
            CALL GET_P_FOR_LIN_PROBLEM(opt_inpt, lms(I), g,  p1, work)
            CALL DISTRIBUTED_DOT_PRODUCT(p1, opt_inpt%stab_grad_loc, pg, opt_inpt%inv_problem%mpi)
            stab(1)=pg
            CALL DISTRIBUTED_DOT_PRODUCT(p1, B_stab_p0, pg, opt_inpt%inv_problem%mpi)
            stab(1)=stab(1)+pg

            d=stab(0)*mf2*(lms(I)*stab(1)*mf2&
                +stab(0)*mf2+lms(I)**2*stab(0)*stab(1))
            l=SQRT(lms(I)**2*stab(0)**2+mf2**2)
            k_curv(I)=R_TWO*d/l**3/ABS(stab(1))

            WRITE(curve_log, L_CURVE_FMT) 'L-curve info:', lms(I), mf2, stab(0), k_curv(I), stab(1)
            CALL LOGGER(curve_log)
            IF (k_curv(I) <R_ZERO .OR. k_curv(I) < k_max/opt_inpt%inv_inpt%k_curv_stop) THEN
                N_lm=I
                EXIT LOOP_LMS
            ENDIF
            k_max=MAX(k_max, k_curv(I))
        ENDDO LOOP_LMS

        CALL FREE_GEMMIE_BUFFER(p1)
        CALL FREE_GEMMIE_BUFFER(p0)
        CALL FREE_GEMMIE_BUFFER(B_stab_p0)
        CALL FREE_GEMMIE_BUFFER(g)
        CALL FREE_GEMMIE_BUFFER(work)
    ENDSUBROUTINE
    
    SUBROUTINE CALC_L_CURVE_SLOPE_FOR_LMS(opt_inpt, lms,  k, N_lm)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(IN) :: lms(:)
        REAL(DP), INTENT(INOUT) :: k(:)
        INTEGER, INTENT(OUT) :: N_lm
        REAL(DP), POINTER ::  g(:), B_stab_p0(:)
        REAL(DP), POINTER ::  p0(:), p1(:), work(:)
        REAL(DP) :: pBp, pStabp, pg, mf2, stab, kk_min, kk1
        INTEGER :: N, I
        CHARACTER(LEN=*),PARAMETER  :: K_FMT='(A14, 4ES17.8E3)'
        CHARACTER(len=(14+5*17)) :: curve_log
        N=SIZE(opt_inpt%grad_loc)

        CALL ALLOCATE_GEMMIE_BUFFER(N, work)
        CALL ALLOCATE_GEMMIE_BUFFER(N, g)
        CALL ALLOCATE_GEMMIE_BUFFER(N, B_stab_p0)
        
        CALL ALLOCATE_GEMMIE_BUFFER(N, p0)
        CALL ALLOCATE_GEMMIE_BUFFER(N, p1)

        N_lm=SIZE(lms)
        kk_min=HUGE(R_ONE)
        WRITE(curve_log, '(A14, 5A17)') 'K info:', 'lambda', 'misfit2', 'stabilizer', 'k'
        CALL LOGGER(curve_log)
        LOOP_LMS: DO I=1, SIZE(lms)
            g=-opt_inpt%mf_grad_loc-lms(I)*opt_inpt%stab_grad_loc

            CALL GET_P_FOR_LIN_PROBLEM(opt_inpt, lms(I), g,  p0, work)
            CALL DISTRIBUTED_DOT_PRODUCT(p0, work, pBp, opt_inpt%inv_problem%mpi)
            CALL DISTRIBUTED_DOT_PRODUCT(p0, opt_inpt%mf_grad_loc, pg, opt_inpt%inv_problem%mpi)
            mf2=opt_inpt%inv_problem%resp_misfit2+ pg+pBp/R_TWO

            CALL MULT_STAB_HESSIAN_TO_V(opt_inpt%inv_problem, p0, B_stab_p0, R_ONE)

            CALL DISTRIBUTED_DOT_PRODUCT(p0, B_stab_p0, pStabp, opt_inpt%inv_problem%mpi)
            CALL DISTRIBUTED_DOT_PRODUCT(p0, opt_inpt%stab_grad_loc, pg, opt_inpt%inv_problem%mpi)
            stab=opt_inpt%inv_problem%stab_val+ pg + pStabp/R_TWO

            k(I)=mf2/(lms(I)*stab)
            kk1=ABS(k(I)-R_ONE)
            WRITE(curve_log, K_FMT) 'K info:', lms(I), mf2, stab, k(I)
            CALL LOGGER(curve_log)
            IF ( kk1 > kk_min*opt_inpt%inv_inpt%k_curv_stop) THEN
                N_lm=I
                EXIT LOOP_LMS
            ENDIF
            kk_min=MIN(kk_min, kk1)
        ENDDO LOOP_LMS

        CALL FREE_GEMMIE_BUFFER(p1)
        CALL FREE_GEMMIE_BUFFER(p0)
        CALL FREE_GEMMIE_BUFFER(B_stab_p0)
        CALL FREE_GEMMIE_BUFFER(g)
        CALL FREE_GEMMIE_BUFFER(work)
    ENDSUBROUTINE
    
    SUBROUTINE GET_P_FOR_LIN_PROBLEM(opt_inpt, lambda, f,  x, work)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(IN) :: lambda
        REAL(DP), INTENT(IN) :: f(:)
        REAL(DP), INTENT(INOUT) :: x(:), work(:)
        opt_inpt%lambda_c=lambda
        CALL SOLVE_EQ_FOR_HESS_FACTOR(opt_inpt, -1, f,  work)
        CALL CALC_SEARCH_DIRECTION(opt_inpt%dlbfgs, x, .FALSE., work)
        x=-x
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
        ELSEIF (Itp==2) THEN
            pApply=>MULT_HESS_FACTOR_2_WRP
        ELSEIF (Itp==-1) THEN
            pApply=>MULT_HESS_FACTOR_LMS_WRP
        ELSE
            CALL PRINTF_ERR('Incorrect value for Itp:', Itp)
            CALL PRINTF_ERR('File: '//__FILE__//' line: ', __LINE__)
            STOP 33
        ENDIF
        calc_DP=>DISTRIBUTED_MV_PRODUCT_WRP
        fgmres_ctl%misfit=1.0E-12_DP
        fgmres_ctl%fgmres_maxit=10 
        fgmres_ctl%fgmres_buf=200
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
            TYPE IS (INVERSE_PROBLEM)
                CALL DISTRIBUTED_MV_PRODUCT(M, v, N, res,&
                    func_inst%stab_data%mpi)
        ENDSELECT

    ENDSUBROUTINE
    
    SUBROUTINE MULT_STAB_HESSIAN_TO_V(inv_problem, v_in, v_out, lambda)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        REAL(DP), INTENT(IN), OPTIONAL :: lambda
        
        CALL GATHER_QUND_ARRAY_AT_MASTER(v_in, inv_problem%mpi, &
            inv_problem%work_in)

        IF (inv_problem%mpi%master .OR. ASSOCIATED(inv_problem%stab_data%mpi)) THEN
            CALL MULT_STAB_HESSIAN_TO_VECTOR(&
                inv_problem%stab_data, &
                inv_problem%fwd_problem%run_data%CART_Anomaly, &
                inv_problem%m_data, &
                inv_problem%work_in(1:inv_problem%m_data%L), &
                inv_problem%work_out(1:inv_problem%m_data%L) &
                )

            IF (PRESENT(lambda)) THEN
                inv_problem%work_out(1:inv_problem%m_data%L)=&
                    inv_problem%work_out(1:inv_problem%m_data%L)*lambda
            ELSE
                inv_problem%work_out(1:inv_problem%m_data%L)=&
                    inv_problem%work_out(1:inv_problem%m_data%L)*inv_problem%lambda
            ENDIF

            inv_problem%work_out(inv_problem%m_data%L+1:)=R_ZERO
        ENDIF
        CALL SCATTER_QUND_ARRAY_FROM_MASTER(&
            inv_problem%work_out, &
            inv_problem%mpi, &
            v_out)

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
    
    SUBROUTINE MULT_HESS_FACTOR_LMS_WRP(p, v_in, v_out)
        CLASS(*)   , POINTER,  INTENT(IN)::p
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)

        SELECT TYPE (p)
            TYPE IS (OPT_FUNC_DATA)
                CALL MULT_HESS_FACTOR_1(p, v_in, v_out, p%lambda_c)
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
    
    SUBROUTINE MULT_HESS_FACTOR_1(opt_inpt, v_in, v_out, lms)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(IN) :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        REAL(DP), INTENT(IN), OPTIONAL  :: lms

        CALL CALC_SEARCH_DIRECTION(opt_inpt%dlbfgs, opt_inpt%work_loc2, .FALSE., v_in )
        IF (PRESENT(lms)) THEN
            CALL MULT_STAB_HESSIAN_TO_V(opt_inpt%inv_problem, opt_inpt%work_loc2, v_out, lms)
        ELSE
            CALL MULT_STAB_HESSIAN_TO_V(opt_inpt%inv_problem, opt_inpt%work_loc2, v_out)
        ENDIF
        v_out=v_in-v_out
    ENDSUBROUTINE


    SUBROUTINE UPDATE_INV_HESS(x0, g0,  opt_inpt) 
        REAL(DP), INTENT(IN) :: x0(:), g0(:)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        INTEGER :: K1
        IF (opt_inpt%N_it==0 .AND. opt_inpt%dlbfgs%K==0) RETURN
        K1=opt_inpt%dlbfgs%K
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
        IF (K1<opt_inpt%dlbfgs%K) THEN
            CALL PRINTF_LOG('Inverse Hessian was updated. Current rank:', opt_inpt%dlbfgs%K)
        ELSE
            CALL PRINTF_LOG('Inverse Hessian was NOT updated. Current rank:', opt_inpt%dlbfgs%K)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE REPACK_XG(opt_inpt)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        INTEGER :: Nm, I
        LOGICAL :: use_dm
        Nm=opt_inpt%inv_problem%m_data%L
        use_dm=opt_inpt%inv_problem%fwd_problem%run_data%inv_input%use_dm

        IF (opt_inpt%inv_problem%mpi%master) THEN
            opt_inpt%inv_problem%x_work(1:Nm)=opt_inpt%inv_problem%m_data%m
            IF (use_dm) THEN
                DO I=1, SIZE(opt_inpt%inv_problem%D_E,3) 
                    CALL DISTORTION_MATRIX_TO_U_VEC(&
                        opt_inpt%inv_problem%D_E(:,:,I), &
                        opt_inpt%inv_problem%fwd_problem%run_data%inv_input%d_lims, &
                        opt_inpt%inv_problem%x_work(Nm+4*I-3:Nm+4*I))
                ENDDO
            ENDIF
        ENDIF

        CALL SCATTER_QUND_ARRAY_FROM_MASTER(opt_inpt%inv_problem%x_work, &
            opt_inpt%inv_problem%mpi, opt_inpt%x_loc)

        IF (opt_inpt%inv_problem%mpi%master) THEN
            IF (opt_inpt%inv_problem%HESSIAN_TP/=HESSIAN_FACTR) THEN 
                opt_inpt%inv_problem%x_work(1:Nm)=opt_inpt%inv_problem%grad
            ELSE
                opt_inpt%inv_problem%x_work(1:Nm)=opt_inpt%inv_problem%mf_grad
            ENDIF
            IF ( use_dm  ) THEN
                opt_inpt%inv_problem%x_work(Nm+1:)=RESHAPE(opt_inpt%inv_problem%DD_E, &
                    [SIZE(opt_inpt%inv_problem%DD_E)])
            ENDIF
        ENDIF
        CALL SCATTER_QUND_ARRAY_FROM_MASTER(opt_inpt%inv_problem%x_work, &
            opt_inpt%inv_problem%mpi, opt_inpt%grad_loc)
    ENDSUBROUTINE
    
    SUBROUTINE REDISTRIBUTE_GRADS(opt_inpt)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        INTEGER :: Nm, I
        LOGICAL :: use_dm
        INTEGER(C_INTPTR_T) :: L
        Nm=opt_inpt%inv_problem%m_data%L
        use_dm=opt_inpt%inv_problem%fwd_problem%run_data%inv_input%use_dm
        L=SIZE(opt_inpt%x_loc)
        CALL ALLOCATE_GEMMIE_BUFFER(L, opt_inpt%mf_grad_loc)
        CALL ALLOCATE_GEMMIE_BUFFER(L, opt_inpt%stab_grad_loc)
        IF (opt_inpt%inv_problem%mpi%master) THEN
            opt_inpt%inv_problem%x_work(1:Nm)=opt_inpt%inv_problem%mf_grad
            IF ( use_dm  ) THEN
                opt_inpt%inv_problem%x_work(Nm+1:)=RESHAPE(opt_inpt%inv_problem%DD_E, &
                    [SIZE(opt_inpt%inv_problem%DD_E)])
            ENDIF
        ENDIF
        CALL SCATTER_QUND_ARRAY_FROM_MASTER(opt_inpt%inv_problem%x_work, &
            opt_inpt%inv_problem%mpi,opt_inpt%mf_grad_loc)

        IF (opt_inpt%inv_problem%mpi%master) THEN
            opt_inpt%inv_problem%x_work(1:Nm)=opt_inpt%inv_problem%stab_grad
            IF ( use_dm  ) THEN
                opt_inpt%inv_problem%x_work(Nm+1:)=R_ZERO
            ENDIF
        ENDIF
        CALL SCATTER_QUND_ARRAY_FROM_MASTER(opt_inpt%inv_problem%x_work, &
            opt_inpt%inv_problem%mpi, opt_inpt%stab_grad_loc)
    ENDSUBROUTINE
    
    SUBROUTINE MODIFY_GRAD_BY_LAMBDA(opt_inpt, lambda)
        TYPE(OPT_FUNC_DATA), INTENT(INOUT) :: opt_inpt
        REAL(DP), INTENT(IN) :: lambda
        INTEGER :: Nm, I
        LOGICAL :: use_dm
        INTEGER(C_INTPTR_T) :: L
        Nm=opt_inpt%inv_problem%m_data%L
        use_dm=opt_inpt%inv_problem%fwd_problem%run_data%inv_input%use_dm
        L=SIZE(opt_inpt%x_loc)
        CALL ALLOCATE_GEMMIE_BUFFER(L, opt_inpt%full_grad_loc)
        IF (opt_inpt%inv_problem%mpi%master) THEN
            opt_inpt%inv_problem%x_work(1:Nm)=opt_inpt%inv_problem%mf_grad&
                +lambda*opt_inpt%inv_problem%stab_grad
            IF ( use_dm  ) THEN
                opt_inpt%inv_problem%x_work(Nm+1:)=RESHAPE(opt_inpt%inv_problem%DD_E, &
                    [SIZE(opt_inpt%inv_problem%DD_E)])
            ENDIF
        ENDIF
        CALL SCATTER_QUND_ARRAY_FROM_MASTER(opt_inpt%inv_problem%x_work, &
            opt_inpt%inv_problem%mpi,opt_inpt%full_grad_loc)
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
    
    
    SUBROUTINE MULT_INV_HESSIAN_AS_DIAG(inv_problem, s, y, v_in, v_out)
        TYPE(INVERSE_PROBLEM) :: inv_problem    
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        INTEGER :: I
        IF ( .NOT. inv_problem%hess_approx%computed) THEN
            CALL GATHER_QUND_ARRAY_AT_MASTER(s, inv_problem%mpi, &
                inv_problem%work_in)
            CALL GATHER_QUND_ARRAY_AT_MASTER(y, inv_problem%mpi, &
                inv_problem%x_work)

            IF (inv_problem%mpi%master) THEN
                CALL OL_SC_FACTOR_FOR_DM(inv_problem)
                CALL FIND_H_DIAG3(inv_problem)
            ENDIF

            CALL SCATTER_QUND_ARRAY_FROM_MASTER(&
                inv_problem%work_out, &
                inv_problem%mpi, &
                inv_problem%hess_approx%inv_hess_diag)

            inv_problem%hess_approx%computed=.TRUE. 
        ENDIF
        DO I=1, SIZE(s)
            v_out(I)=inv_problem%hess_approx%inv_hess_diag(I)*v_in(I)
        ENDDO

    ENDSUBROUTINE
    
    SUBROUTINE OL_SC_FACTOR_FOR_DM(inv_problem)
        TYPE(INVERSE_PROBLEM) :: inv_problem    
        REAL(DP) ::  y2, sy
        INTEGER :: L1, L2


        ASSOCIATE(mpi=>inv_problem%mpi, &
                m_data=>inv_problem%m_data, &
                s=>inv_problem%work_in, &
                y=>inv_problem%x_work &
                )

                L1=SIZE(inv_problem%work_in)
                L2=inv_problem%m_data%L
                
                IF (L1==L2) RETURN

                sy=DOT_PRODUCT(s(L2+1:), y(L2+1:))
                y2=DOT_PRODUCT(y(L2+1:), y(L2+1:))
                inv_problem%work_out(L2+1:)=sy/y2
        ENDASSOCIATE
    ENDSUBROUTINE
    
    
    
    SUBROUTINE FIND_H_DIAG3(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem    
        REAL(DP) :: B(0: 2, 0: 2)
        REAL(DP) :: g(0: 2), x(0: 2), q, f, f2, f0
        REAL(DP) :: u(0: 2)
        REAL(DP) :: a, g_nrm, sy, y2
        INTEGER ::  K
        INTEGER :: I, J, N, Iter
        INTEGER :: INFO_P
        REAL(DP), PARAMETER  :: g_th=1e-6_DP
        REAL(DP) ::  mv(2), tau3(4)

        CALL FIND_TAU2(inv_problem, tau3)

        ASSOCIATE(&
                s=>inv_problem%work_in, &
                y=>inv_problem%x_work, &
                d_out=>inv_problem%work_out, &
                g1=>inv_problem%hess_approx%g, &
                g2=>inv_problem%hess_approx%g2 &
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
                    DO K=1, inv_problem%m_data%L

                        x(0)=R_ONE
                        x(1)=g1(K)**2
                        x(2)=g1(K)

                        q=g2(K)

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
                    g_nrm=SQRT(SUM(g**2))

                    INFO_P=0
                    g=-g
                    x=g
                    CALL DPOSV('U', N, 1, B, N, g, N, INFO_P)
                    IF (INFO_P/=0) THEN
                        CALL LOGGER_ERROR('Hessian is not positive-definite !')
                        g=0.25_DP*x*f2/g_nrm/g_nrm
                    ENDIF
                    IF ( g_nrm <g_th .AND. INFO_P==0 .AND. mv(1) > R_ZERO ) EXIT LOOP_N
                    u=u+g
                ENDDO
            ENDDO  LOOP_N
            CALL PRINTF_LOG('Diag min/max', mv(1)/mv(2))
            CALL PRINTF_LOG('Newton OPT u for H: ', u(0:2))
            IF (g_nrm >=g_th .OR. mv(1) <R_ZERO .OR. INFO_P /=0 ) THEN
                sy=SUM(s*y)
                y2=SUM(y**2)
                d_out(1:inv_problem%m_data%L)=sy/y2
            ENDIF
        ENDASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE FIND_TAU2(inv_problem, tau3)
        TYPE(INVERSE_PROBLEM), INTENT(IN) :: inv_problem    
        REAL(DP), INTENT(OUT) :: tau3(4)
        REAL(DP) ::  s2
        REAL(DP) :: sd2, z2, sdz, z, sd, mg 
        INTEGER ::  K, L

        ASSOCIATE( &
                s=>inv_problem%work_in, &
                y=>inv_problem%x_work, &
                g2=>inv_problem%hess_approx%g2 &
                )
            L=inv_problem%m_data%L
            s2=R_ZERO
            sd2=R_ZERO
            z2=R_ZERO
            sdz=R_ZERO
            mg=R_ZERO
            DO K=1, L
                z=y(K)-g2(K)*s(K)
                mg=MIN(mg, g2(K))
                sd=s(K)
                z2=z2+z**2
                sd2=sd2+sd**2
                sdz=sdz+sd*z
                s2=s2+s(K)**2
            ENDDO
            IF (s2 <= zero_step) THEN
                tau3=R_ZERO
                RETURN
            ENDIF
            tau3(1)=sdz/sd2
            tau3(2)=SQRT(z2/sd2)
            tau3(3)=z2/sdz
            tau3(4)=mg
            CALL PRINTF_LOG('Diag tau step 1', tau3)
        ENDASSOCIATE
    ENDSUBROUTINE


    ELEMENTAL SUBROUTINE FIX_RANGE(x)
        REAL(DP), INTENT(INOUT) :: x
        REAL (DP), PARAMETER  :: UBND=HUGE(R_ONE)/10.0_DP
        REAL (DP), PARAMETER  :: LBND=-UBND
        x=MIN(x, UBND)
        x=MAX(x, LBND)
    ENDSUBROUTINE
    
    
    SUBROUTINE FIND_TAU_FOR_MOD_OL(inv_problem, s, y)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem
        REAL(DP), INTENT(IN) :: s(:), y(:)
        REAL(DP), POINTER ::  u(:), du(:), d2u(:), su(:)
        REAL(DP), POINTER ::  u2(:), du2(:), d2u2(:)
        REAL(DP) :: x, f, df, d2f, d, f0, d0    
        INTEGER(C_INTPTR_T) :: L
        INTEGER ::  Iter, I
        REAL(DP), PARAMETER  :: g_th=1e-8_DP
        REAL(DP), PARAMETER  :: tau_min=1e-5_DP
        REAL(DP) :: tau_init, x0, f3(3), alpha, tau, tau0, alpha2
        REAL(DP), PARAMETER :: d_max=LOG(1.5_DP)
        LOGICAL :: conv

        tau=MAXVAL(inv_problem%tau_hess(1:3))
        IF (tau <= tau_min) THEN
            inv_problem%tau_hess(4)=tau_min
            CALL LOGGER_WRN('Very small tau is used')
            RETURN
        ENDIF
        L=SIZE(s)
        
        CALL ALLOCATE_GEMMIE_BUFFER(L, u)
        CALL ALLOCATE_GEMMIE_BUFFER(L, su)
        CALL ALLOCATE_GEMMIE_BUFFER(L, du)
        CALL ALLOCATE_GEMMIE_BUFFER(L, d2u)

        CALL ALLOCATE_GEMMIE_BUFFER(L, u2)
        CALL ALLOCATE_GEMMIE_BUFFER(L, du2)
        CALL ALLOCATE_GEMMIE_BUFFER(L, d2u2)
        f3=HUGE(R_ONE)
        DO I=2, 3
            IF (inv_problem%tau_hess(I) > tau_min) THEN
                CALL MULT_INVERSE_HESS_FOR_SHIFT_STAB(inv_problem%tau_hess(I), &
                    inv_problem, y, u, conv)
                su=s-u
                f3(I)=DOT_PRODUCT(su, su)
            ENDIF
        ENDDO
        CALL GET_ARRAY_SUM(f3, inv_problem%mpi)

        I=MINLOC(f3, 1)
        tau_init=inv_problem%tau_hess(I)
        f0=NEAREST(f3(I), R_ONE)
        x=LOG(tau_init)
        x0=x
        tau=tau_init
        tau0=tau
        alpha=R_ONE
        u2=R_ZERO
        du2=R_ZERO
        d2u2=R_ZERO
        DO Iter=0, 200
            u=u2
            CALL MULT_INVERSE_HESS_FOR_SHIFT_STAB(tau, inv_problem, y, u, conv)
            su=s-u
            f=DOT_PRODUCT(su, su)
            CALL GET_SUM(f, inv_problem%mpi)
            
            IF (f <=f0 .OR. Iter==0 .AND. conv ) THEN
                u2=u
                du=du2
                CALL MULT_INVERSE_HESS_FOR_SHIFT_STAB(tau, inv_problem, u, du, conv)
                du2=du

                du=-du

                d2u=d2u2
                CALL MULT_INVERSE_HESS_FOR_SHIFT_STAB(tau, inv_problem, du, d2u, conv)
                d2u2=d2u

                d2u=-R_TWO*d2u

                df=-R_TWO*DOT_PRODUCT(du, su)
                df=df*tau

                d2f=-R_TWO*DOT_PRODUCT(d2u, su)&
                    +R_TWO*DOT_PRODUCT(du, du)

                d2f=d2f*tau**2+df*tau

                CALL GET_SUM(df, inv_problem%mpi)
                CALL GET_SUM(d2f, inv_problem%mpi)


                IF (d2f >R_ZERO) THEN
                    d=-df/d2f
                ELSE
                    d=-0.1_DP* f/df
                ENDIF

                d=MAX(-d_max, d)
                d=MIN(d_max, d)

                CALL PRINTF_LOG('[f df d2f tau f0, alpha]:', [f, df, d2f, tau, f0, alpha])
                IF ( ABS(d*alpha) <g_th*ABS(x0) .AND. d2f > R_ZERO ) THEN
                    tau0=tau
                    EXIT
                ELSE
                    tau0=tau
                    x0=x
                    f0=f*(R_ONE+1e-6_DP)
                    d0=d
                    alpha=R_ONE
                ENDIF
            ELSE  
                CALL PRINTF_LOG('[f tau f0 alpha]:', [f, tau, f0, alpha])
                IF ( .NOT. conv ) THEN
                    alpha=0.2_DP/ABS(d0)
                ELSE
                    alpha2=NEXT_ALPHA(alpha*d0, f0, df, f)/d0
                    IF ( ABS(alpha2) > ABS(alpha)) THEN
                        alpha=alpha/R_TWO
                    ELSE
                        alpha=alpha2
                    ENDIF
                ENDIF
            ENDIF
            IF ( ABS(alpha*d0) < EPSILON(x0)) THEN
                tau0=EXP(x0)
                EXIT
            ENDIF
            x=x0+d0*alpha
            tau=EXP(x)
        ENDDO
        inv_problem%tau_hess(4)=tau0
        CALL PRINTF_LOG('tau f end:', f0)
        CALL FREE_GEMMIE_BUFFER(u)
        CALL FREE_GEMMIE_BUFFER(su)
        CALL FREE_GEMMIE_BUFFER(du)
        CALL FREE_GEMMIE_BUFFER(d2u)
        
        CALL FREE_GEMMIE_BUFFER(u2)
        CALL FREE_GEMMIE_BUFFER(du2)
        CALL FREE_GEMMIE_BUFFER(d2u2)
    ENDSUBROUTINE
    
    SUBROUTINE MULT_INVERSE_HESS_FOR_SHIFT_STAB(tau, inv_problem, v_in, v_out, conv)
        REAL(DP), INTENT(IN) :: tau
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem    
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)
        LOGICAL, INTENT(OUT) :: conv
        CLASS(*), POINTER :: pA
        PROCEDURE (MATRIX_VECTOR_MULT_REAL), POINTER :: pApply
        PROCEDURE (CALC_DOT_PRODUCT_TYPE), POINTER :: calc_DP
        PROCEDURE (MANY_DOT_PRODUCTS_REAL), POINTER :: calc_DP2
        REAL(DP) :: mf
        REAL(DP), PARAMETER :: tol=1e-12
        REAL(DP), PARAMETER :: tol2=1e-9

        inv_problem%I_hess=4
        inv_problem%tau_hess(inv_problem%I_hess)=tau
        pA=>inv_problem
        pApply=>MULT_HESS_FOR_SHIFT_STAB_WRP

        calc_DP=>DISTRIBUTED_DOT_PRODUCT_WRP
        calc_DP2=>DISTRIBUTED_MV_PRODUCT_WRP

        CALL SOLVE_BY_CG(pA, tol,  v_in, &
            v_out, pApply, calc_DP, mf)

        conv= mf < tol2
    ENDSUBROUTINE
    
    SUBROUTINE MULT_HESS_FOR_SHIFT_STAB_WRP(p, v_in, v_out)
        CLASS(*)   , POINTER,  INTENT(IN)::p
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)

        SELECT TYPE (p)
            TYPE IS (INVERSE_PROBLEM)
                CALL MULT_HESS_FOR_SHIFT_STAB(p, v_in, v_out)
        ENDSELECT

    ENDSUBROUTINE
    
    SUBROUTINE MULT_HESS_FOR_SHIFT_STAB(inv_problem, v_in, v_out)
        TYPE(INVERSE_PROBLEM) :: inv_problem    
        REAL(DP), INTENT(IN)  :: v_in(:)
        REAL(DP), INTENT(INOUT) :: v_out(:)

        REAL(DP) :: tau
        INTEGER :: L1, L2

        tau=inv_problem%tau_hess(inv_problem%I_hess)
        
        CALL GATHER_QUND_ARRAY_AT_MASTER(v_in, inv_problem%mpi, inv_problem%work_in)

        inv_problem%work_out=R_ZERO
        
        CALL MULT_STAB_HESSIAN_TO_VECTOR(inv_problem%stab_data, &
            inv_problem%fwd_problem%run_data%CART_Anomaly, &
            inv_problem%m_data, &
            inv_problem%work_in(1:inv_problem%m_data%L), &
            inv_problem%work_out(1:inv_problem%m_data%L) &
            )
        inv_problem%work_out(1:inv_problem%m_data%L)= &
            inv_problem%work_out(1:inv_problem%m_data%L) &
            *inv_problem%lambda

        L1=SIZE(inv_problem%work_in)
        L2=inv_problem%m_data%L
        inv_problem%work_in(1:L2)=inv_problem%work_in(1:L2)*tau
        IF (L1 > L2) THEN
            IF (inv_problem%HESSIAN_DM_INIT==INIT_HESS_DM_OL_SEP) THEN
                inv_problem%work_in(L2+1:)=inv_problem%work_in(L2+1:)*inv_problem%tau_dm
            ELSE
                inv_problem%work_in(L2+1:)=inv_problem%work_in(L2+1:)*tau
            ENDIF
        ENDIF
        
        inv_problem%work_out=inv_problem%work_out+inv_problem%work_in
        CALL SCATTER_QUND_ARRAY_FROM_MASTER(inv_problem%work_out, &
            inv_problem%mpi, v_out)
    ENDSUBROUTINE

    SUBROUTINE LOCAL_DOT_PRODUCT_REAL(q, v, res, p)
        REAL(DP),  INTENT(IN):: q(:)
        REAL(DP),  INTENT(IN):: v(:)
        REAL(DP),  INTENT(OUT):: res
        CLASS(*), POINTER, INTENT(IN) :: p
        REAL(DP) :: tmp(1)
        INTEGER::N
        INTEGER, PARAMETER :: ONE=1
        N=SIZE(v)
        res=R_ZERO
        IF (N > 0 ) THEN
            CALL DGEMV('T', N, ONE, R_ONE, q, N, v, ONE, R_ZERO,tmp, ONE)
            res=tmp(1)
        ENDIF
    ENDSUBROUTINE
    

!---------------------------------------------------------------------------------------------------------------------------!    
    SUBROUTINE RUN_OPTIMIZER(p_func,   ls_prms, cb,  x_res, conv, log_file)
        CLASS(*), POINTER, INTENT(IN) :: p_func
        TYPE(LS_PARAMS_TYPE), INTENT(IN):: ls_prms
        TYPE (CALLBACKS_FOR_OPT), INTENT(IN) :: cb
        REAL(DP), INTENT(INOUT):: x_res(:)
        LOGICAL, INTENT(OUT) :: conv
        CHARACTER(len=*), INTENT(IN), OPTIONAL :: log_file
        TYPE (OPT_FUNC_DATA), POINTER :: p_opt_func
        REAL(DP), ALLOCATABLE :: grad(:), x0(:)
        REAL(DP), ALLOCATABLE :: p_ls(:)
        REAL(DP) :: f
        REAL(DP) ::g_norm
        INTEGER :: U
        INTEGER :: K_opt, K_ln, K_fwd
        LOGICAL :: print_output
        CHARACTER(len=1024) :: msg
        REAL(DP) :: alpha, theta
        
        SELECTTYPE(p=>p_func)
            TYPE IS (OPT_FUNC_DATA)
                p_opt_func=>p
        ENDSELECT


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
        !    CALL cb%get_ls_dir(x0, grad, p_func, p_ls, alpha, theta)
            CALL GET_LINE_SEARCH_DIRECTION(x0, grad, p_opt_func, &
                p_ls, alpha, theta, f)

            alpha=ABS(ls_prms%alpha_sc)*ABS(R_ONE-ls_prms%tau)*alpha
            CALL WEAK_WOLFE_LS_GEN(ls_prms, x0, p_ls, cb, p_func,  &
                x_res, f, grad, K_ln, alpha)
            IF (K_ln <0 ) THEN
                conv=.FALSE.
                EXIT OPT_LOOP
            ELSEIF (cb%chk_ptr(f, p_func)) THEN
                conv=.TRUE.
                IF (ASSOCIATED(cb%msg_ptr)) THEN
                    CALL cb%msg_ptr(p_func, msg)
                ELSE 
                    msg='SMALL MISFIT'
                ENDIF
                CALL OPT_LOGGER(U, K_opt+1, K_fwd+K_ln, K_ln,  f, -R_ONE, &
                    theta, alpha, msg )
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
        REAL(DP), INTENT(IN) :: x(:)
        REAL(DP), INTENT(INOUT) ::  p(:)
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
        LOGICAL :: quasi_nwtn
        INTEGER :: max_it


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

        quasi_nwtn=.TRUE.
        max_it=ls_prms%LS_max_it

        K_ln=0
        not_wolfe2=.TRUE.
        WOLFE_LOOP: DO WHILE ( not_wolfe2 )
            not_wolfe1=.TRUE. 
            ARMIJO_LOOP: DO WHILE (not_wolfe1) 
                IF (K_ln>max_it) THEN
                    IF (quasi_nwtn) THEN
                        quasi_nwtn=.FALSE.
                        max_it=2*max_it
                        p=-g
                        CALL cb%CALC_DP(p, g, pg, func_data)
                        alpha=f0/pg*0.25_DP
                        CALL cb%CALC_DP(p, p, p_nrm, func_data)
                        p_nrm=SQRT(p_nrm)
                        CALL PRINTF_LOG("FALL BACK TO LINE SEARCH ALONG GRADIENT. Alpha:",  alpha)
                    ELSE
                        K_ln=-K_ln
                        RETURN
                    ENDIF
                ENDIF

                x_res=x+alpha*p
                CALL FIX_RANGE(x_res)
                df_lim=ls_prms%tau*alpha*pg

                CALL cb%func_ptr(x_res, func_data, f)
                K_ln=K_ln+1
                IF (cb%chk_ptr(f, func_data)) THEN
                    f0=f
                    RETURN
                ENDIF
                IF (f <= f0+ df_lim  ) THEN
                    not_wolfe1=.FALSE.
                ELSE
                IF ( .NOT. ls_prms%first_wolfe_check ) THEN
                    CALL PRINTF_LOG("FIRST WOLFE  CONDITION IS NOT SATISIFIED:", [f0, f])
                    CALL LOGGER("GEMMIE IGNORES IT")
                    EXIT ARMIJO_LOOP
                ENDIF
                    t_max=alpha
!                    alpha=(t_max+t_min)/R_TWO
                    alpha=NEXT_ALPHA(alpha, f0, pg, f)      
                    CALL PRINTF_LOG("FIRST WOLFE  CONDITION IS NOT SATISIFIED. New step size:", alpha)
                ENDIF
            ENDDO ARMIJO_LOOP 

            CALL cb%grad_ptr(x_res, func_data, g)
            CALL cb%CALC_DP(p, g, pg2, func_data)
           
            tau2=pg2/pg
            not_wolfe2=tau2 > R_ONE
            IF (ABS(tau2) <= NEAREST(R_ONE, R_ONE)) THEN
                CALL PRINTF_LOG("STRONG SECOND WOLFE  CONDITION WITH TAU ", ABS(tau2))
            ELSEIF(tau2 < R_ONE) THEN
                CALL PRINTF_LOG("WEAK SECOND WOLFE  CONDITION WITH TAU ", tau2)
            ELSE
                IF ( .NOT. ls_prms%second_wolfe_check ) THEN
                    CALL PRINTF_LOG("SECOND WOLFE  CONDITION IS NOT SATISIFIED:", tau2)
                    CALL LOGGER("GEMMIE IGNORES IT")
                    EXIT WOLFE_LOOP
                ENDIF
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
   
    FUNCTION NEXT_ALPHA(alpha, f0, pg0, f) RESULT(RES)
        REAL(DP), INTENT(IN) :: alpha, f0, pg0, f
        REAL(DP) :: RES
        RES=-alpha**2*pg0
        RES=RES/(f-f0-alpha*pg0)/R_TWO
    ENDFUNCTION 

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
