MODULE HESSIAN_APPROX_M
    USE PRECISION_CONTROL_MODULE
    USE PROBLEMS_MODULE
    USE GEMMIE_CONSTANTS
    USE LOGGER_MODULE
    USE TIMER_MODULE
    USE CHECK_MEMORY
    USE DISTRIBUTED_LBFGS_MODULE
    USE IO_UTILITIES
    IMPLICIT NONE
    PRIVATE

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

        SUBROUTINE UPDATE_FUNC_DATA_TYPE(func_data, new_data) 
            CLASS(*), INTENT(IN), POINTER :: func_data
            CLASS(*), INTENT(IN):: new_data
        ENDSUBROUTINE

        SUBROUTINE GET_MSG_FROM_FUNC(func_data, msg) 
            CLASS(*), INTENT(IN), POINTER :: func_data
            CHARACTER(len=*), INTENT(INOUT):: msg
        ENDSUBROUTINE
    ENDINTERFACE

    TYPE CALLBACKS_FOR_OPT
        PROCEDURE(CALC_TARGET_FUNC_TYPE), POINTER, NOPASS :: func_ptr=>NULL()
        PROCEDURE(CALC_GRADIENT_TYPE),    POINTER, NOPASS :: grad_ptr=>NULL()
        PROCEDURE(CORRECT_DIRECTION_TYPE),    POINTER, NOPASS :: s_dir_corr_ptr=>NULL()
        PROCEDURE(CHECK_SMALL_FUNC_TYPE), POINTER, NOPASS :: chk_ptr=>NULL()
        PROCEDURE(UPDATE_FUNC_DATA_TYPE), POINTER, NOPASS :: upd_ptr=>NULL()
        PROCEDURE(GET_MSG_FROM_FUNC), POINTER, NOPASS :: msg_ptr=>NULL()
    ENDTYPE



    INTEGER, PUBLIC, PARAMETER :: LN_UNDEFINED=-1
    INTEGER, PUBLIC,  PARAMETER :: LN_ARMIJO=2
    INTEGER, PUBLIC,  PARAMETER :: LN_WOLFE=3



    TYPE LS_PARAMS_TYPE
        REAL(DP) :: gtol=1e-10_DP
        REAL(DP) :: tau=1e-4_DP
        REAL(DP) :: tau_curv=0.9_DP
        REAL(DP) :: alpha_sc=-0.5_DP
        INTEGER  :: LS_max_it=50
        LOGICAL  :: wolfe_weak=.TRUE.
    ENDTYPE

    CHARACTER (len=*), PARAMETER :: FMT_NAIVE_LS='(F12.3, A, A, I5, G15.8, G15.8, A, G15.8)'
    CHARACTER (len=*), PARAMETER :: FMT_GRAD2=   '(F12.3, A, A,  I5, G15.8, G15.8)'
    CHARACTER (len=*), PARAMETER :: LS_msg="  LS It:"
    CHARACTER (len=*), PARAMETER :: M_msg= "Main It:"
    CHARACTER (len=*), PARAMETER :: A_msg= "BB alpha:"
    CHARACTER (len=*), PARAMETER :: LBFGS_msg= "LBFGS Iteration:"

    INTEGER, PARAMETER ::LBFGS_FWD_RUN =1
    INTEGER, PARAMETER ::LBFGS_ZERO_IT =-1
    INTEGER, PARAMETER ::LBFGS_NEW_X =2
    INTEGER, PARAMETER ::LBFGS_ERROR =3
    INTEGER, PARAMETER ::LBFGS_CONVERGED =4
    INTEGER, PARAMETER ::LBFGS_STOP =5

    PUBLIC :: CALC_TARGET_FUNC_TYPE
    PUBLIC :: CALC_GRADIENT_TYPE
    PUBLIC :: CHECK_SMALL_FUNC_TYPE
    PUBLIC :: UPDATE_FUNC_DATA_TYPE
    PUBLIC :: CALLBACKS_FOR_OPT

    PUBLIC :: LS_PARAMS_TYPE
    PUBLIC :: APPLY_LBFGS
CONTAINS

    SUBROUTINE APPLY_LBFGS(inv_problem, dlbfgs, p_save, ls_prms, cb,  x_res, conv, log_file)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem 
        TYPE(LBFGS_DATA_TYPE), INTENT(INOUT) :: dlbfgs
        PROCEDURE(STORE_LBFGS_TO_DISK_SUB), POINTER, INTENT(IN) :: p_save
        TYPE(LS_PARAMS_TYPE), INTENT(IN):: ls_prms
        TYPE (CALLBACKS_FOR_OPT), INTENT(IN) :: cb
        REAL(DP), INTENT(INOUT):: x_res(:)
        LOGICAL, INTENT(OUT) :: conv
        CHARACTER(len=*), INTENT(IN), OPTIONAL :: log_file

        CLASS(*), POINTER :: p_inv_problem
        REAL(DP), ALLOCATABLE :: g(:)
        REAL(DP), ALLOCATABLE :: p(:)
        REAL(DP) :: f
        REAL(DP) ::g_norm, x_norm
        INTEGER :: U
        INTEGER :: K, K_ln, K2
        LOGICAL :: print_output
        CHARACTER(len=1024) :: msg
        REAL(DP) :: alpha

        REAL(DP), PARAMETER :: TH_SAME=1.0E-10_DP

        conv=.TRUE.
        print_output = PRESENT(log_file)
        IF (print_output)  U=OPEN_FOR_WRITE(log_file)
        ALLOCATE(g(SIZE(x_res)))
        ALLOCATE(p(SIZE(x_res)))
        p_inv_problem=>inv_problem
        IF (dlbfgs%K>0) THEN
            p=dlbfgs%xk-x_res
            CALL dlbfgs%CALC_DP(dlbfgs%xk, dlbfgs%xk, x_norm, dlbfgs%A)
            x_norm=SQRT(x_norm)
            CALL dlbfgs%CALC_DP(p, p, g_norm, dlbfgs%A)
            g_norm=SQRT(g_norm)
            g_norm=g_norm/x_norm
            IF (g_norm > TH_SAME) THEN
                CALL FIRST_STEP(U, ls_prms, dlbfgs, cb, p_inv_problem,  p, &
                    x_res, f, g, K, K2, K_ln, conv)
            ELSE
                CALL PRINTF_LOG('SAME:', g_norm)
                K=dlbfgs%K+1
                K2=0
                f=dlbfgs%f
            ENDIF
        ELSE
            CALL FIRST_STEP(U, ls_prms, dlbfgs, cb, p_inv_problem,  p, x_res, f, g, K, K2, K_ln, conv)
            IF (conv) THEN
                IF (print_output) CLOSE(U)
                RETURN
            ELSEIF (K_ln <0) THEN
                CALL LOGGER('Line search failed for  antigradient direction', U)
                CALL LBFGS2_LS_FAIL(U, ls_prms%LS_max_it, K_ln)
                IF (print_output) CLOSE(U)
                RETURN
            ENDIF
            IF (ASSOCIATED(p_save)) THEN
                CALL p_save(dlbfgs)
            ENDIF
        ENDIF

        DO  
            CALL PLAY_WITH_SEARCH_DIRECTIONS(U, ls_prms, dlbfgs, cb, func_data, &
                p, x_res, f, g, K_ln, alpha)

            IF (K_ln <0) THEN
                CALL LBFGS2_LS_FAIL(U, ls_prms%LS_max_it, K_ln)
                IF (print_output) CLOSE(U)
                conv=.FALSE.
                RETURN
            ENDIF
            dlbfgs%alpha0=R_ONE
            K2=K2+K_ln
            K=K+1

            IF (ASSOCIATED(cb%msg_ptr)) THEN
                CALL cb%msg_ptr(func_data, msg)
            ELSE 
                msg=''
            ENDIF

            IF ( cb%chk_ptr(f, func_data)) EXIT

            CALL UPDATE_LBFGS_MEM(dlbfgs, x_res, g, f)
            CALL LBFGS2_LOGGER(U, K, K2, K_ln,  f, dlbfgs%gk_nrm, dlbfgs%theta, alpha, msg)
            IF (dlbfgs%gk_nrm <=ls_prms%gtol) EXIT

            IF (ASSOCIATED(p_save)) THEN
                CALL p_save(dlbfgs)
            ENDIF
            IF (ASSOCIATED(cb%upd_ptr)) THEN
                CALL cb%upd_ptr(func_data, .TRUE.)
            ENDIF
        ENDDO

        IF (print_output) CLOSE(U)
    ENDSUBROUTINE

    SUBROUTINE PLAY_WITH_SEARCH_DIRECTIONS(U, ls_prms, dlbfgs, cb, func_data,  p, x_res, f, g, K_ln, alpha)
        INTEGER, INTENT(IN) :: U
        TYPE(LS_PARAMS_TYPE), INTENT(IN) :: ls_prms
        TYPE(LBFGS_DATA_TYPE), INTENT(INOUT) :: dlbfgs
        TYPE (CALLBACKS_FOR_OPT), INTENT(IN) :: cb
        CLASS(*), POINTER, INTENT(IN) :: func_data
        REAL(DP), INTENT(INOUT) :: p(:)
        REAL(DP), INTENT(INOUT) :: f
        REAL(DP), INTENT(INOUT) :: x_res(:), g(:)
        REAL(DP), INTENT(INOUT) :: alpha
        INTEGER, INTENT(OUT) :: K_ln
        INTEGER :: I_dir, K_ln0

        K_ln=0
        DO I_dir=1, 3
            SELECT CASE (I_dir)
                CASE(1)
                    CALL CALC_SEARCH_DIRECTION(dlbfgs, p, .FALSE.)
                CASE(2)
                    IF (.NOT. ASSOCIATED(dlbfgs%Mult_H) ) CYCLE
                    CALL CALC_SEARCH_DIRECTION(dlbfgs, p, .TRUE.)
                CASE(3)
                    p=-dlbfgs%gk
            ENDSELECT
            CALL WEAK_WOLFE_LS_LBFGS(ls_prms, dlbfgs, cb, &
                func_data,  x_res, f, g, K_ln0, alpha )
            K_ln=K_ln+ABS(K_ln0)
            IF (K_ln0 >0) THEN
                RETURN
            ELSE
                SELECT CASE (I_dir)
                    CASE(1)
                        CALL LOGGER('Line search failed for "SMART" initial Hessian', U)
                    CASE(2)
                        CALL LOGGER('Line search failed for "CLASICAL" initial Hessian', U)
                    CASE(3)
                        CALL LOGGER('Line search failed for  antigradient direction', U)
                ENDSELECT
            ENDIF
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE FIRST_STEP(U, ls_prms, dlbfgs, cb, func_data,  p, x_res, f, g,&
            K1, K2, K_ln, conv)
        INTEGER, INTENT(IN) :: U
        TYPE(LS_PARAMS_TYPE), INTENT(IN) :: ls_prms
        TYPE(LBFGS_DATA_TYPE), INTENT(INOUT) :: dlbfgs
        TYPE (CALLBACKS_FOR_OPT), INTENT(IN) :: cb
        CLASS(*), POINTER, INTENT(IN) :: func_data
        REAL(DP), INTENT(INOUT) :: p(:)
        REAL(DP), INTENT(INOUT) :: f
        REAL(DP), INTENT(INOUT) :: x_res(:), g(:)
        INTEGER, INTENT(OUT) :: K1, K2, K_ln
        LOGICAL, INTENT(OUT) :: conv
        REAL(DP) :: g_norm, alpha
        CHARACTER(len=1024) :: msg
        conv=.TRUE.
        K_ln=0
        K1=dlbfgs%K+1
        K2=1
        CALL cb%func_ptr(x_res, func_data, f)
        
        IF (cb%chk_ptr(f, func_data))   RETURN

        CALL cb%grad_ptr(x_res, func_data, g)
        CALL dlbfgs%CALC_DP(g, g,  g_norm, dlbfgs%A)
        g_norm=SQRT(g_norm)

        IF (ASSOCIATED(cb%msg_ptr)) THEN
            CALL cb%msg_ptr(func_data, msg)
        ELSE 
            msg=''
        ENDIF
        IF (g_norm <ls_prms%gtol) RETURN
        alpha=R_ZERO
        CALL LBFGS2_LOGGER(U, K1, K2, 0,  f, g_norm, R_ZERO, alpha, msg)
        IF (ASSOCIATED(cb%upd_ptr)) THEN
            CALL cb%upd_ptr(func_data, .TRUE.)
        ENDIF

        IF (K1==1) THEN
            dlbfgs%gk=g
            dlbfgs%xk=x_res
            dlbfgs%gk_nrm=g_norm
            CALL CALC_SEARCH_DIRECTION(dlbfgs, p, .FALSE.)
            CALL WEAK_WOLFE_LS_LBFGS(ls_prms, dlbfgs, cb, &
                func_data,  x_res, f, g, K_ln, alpha )
        ELSE
            CALL UPDATE_LBFGS_MEM(dlbfgs, x_res, g, f)
            CALL PLAY_WITH_SEARCH_DIRECTIONS(U, ls_prms, dlbfgs, cb, &
                func_data,  p, x_res, f, g, K_ln, alpha)
        ENDIF

        IF (K_ln <0 ) THEN
            conv=.FALSE.
            RETURN
        ELSEIF (cb%chk_ptr(f, func_data)) THEN
            RETURN
        ENDIF

        CALL UPDATE_LBFGS_MEM(dlbfgs, x_res, g, f)
        IF (dlbfgs%gk_nrm <ls_prms%gtol)  RETURN
        conv=.FALSE.

        IF (ASSOCIATED(cb%upd_ptr)) THEN
            CALL cb%upd_ptr(func_data, .TRUE.)
        ENDIF

        IF (ASSOCIATED(cb%msg_ptr)) THEN
            CALL cb%msg_ptr(func_data, msg)
        ELSE 
            msg=''
        ENDIF
        K1=K1+1 
        K2=K2+K_ln
        CALL LBFGS2_LOGGER(U, K1, K2, K_ln,  f, dlbfgs%gk_nrm, dlbfgs%theta ,alpha, msg)
    ENDSUBROUTINE

    SUBROUTINE LBFGS2_LOGGER(U, K, K2,  Kl,  f, gnorm, theta, alpha, msg0)
        INTEGER, INTENT(IN) :: U
        INTEGER , INTENT(IN) :: K, K2, Kl
        REAL(DP), INTENT(IN) :: f, gnorm, theta, alpha
        CHARACTER(len=*) :: msg0
        CHARACTER(len=512) :: msg
        CHARACTER (len=*), PARAMETER :: FMT_LBFGS2='(A, I5, I5, I5, A, G15.8,  G15.8, G15.8, G15.8, A,  A)'
        WRITE (msg, FMT_LBFGS2)   LBFGS_msg,  K, K2,   Kl, '|',  alpha, theta,  gnorm, f, '|',  TRIM(msg0)
        CALL LOGGER(msg, U)
    ENDSUBROUTINE

    SUBROUTINE LBFGS2_LS_FAIL(U, K_max, Kl)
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

    SUBROUTINE WEAK_WOLFE_LS_LBFGS(ls_prms, dlbfgs, cb, func_data,  &
              x_res, f0, g, K_ln, alpha)
        TYPE(LS_PARAMS_TYPE), INTENT(IN) :: ls_prms
        TYPE(LBFGS_DATA_TYPE), INTENT(INOUT) :: dlbfgs
        TYPE (CALLBACKS_FOR_OPT), INTENT(IN) :: cb
        CLASS(*), POINTER, INTENT(IN) :: func_data
        REAL(DP), INTENT(INOUT) :: f0
        REAL(DP), INTENT(OUT) :: x_res(:)
        REAL(DP), INTENT(OUT) ::  g(:)
        INTEGER, INTENT(OUT) :: K_ln
        REAL(DP), INTENT(OUT) :: alpha
        REAL(DP) :: pg, f,  pg2, p_nrm
        REAL(DP) :: df_lim
        REAL(DP) :: t_min, t_max, tau2
        LOGICAL :: not_wolfe2, not_wolfe1

        CALL CORRECT_LS_DIRECTION(ls_prms, dlbfgs, cb, func_data,  &
            f0, alpha, g)

        p_nrm=dlbfgs%p_nrm
        pg=dlbfgs%pg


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

                x_res=dlbfgs%xk+alpha*dlbfgs%p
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
            CALL dlbfgs%CALC_DP(dlbfgs%p, g, pg2, dlbfgs%A)
           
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

    SUBROUTINE CORRECT_LS_DIRECTION(ls_prms, dlbfgs, cb, func_data,  &
              f0, alpha, work)
        TYPE(LS_PARAMS_TYPE), INTENT(IN) :: ls_prms
        TYPE(LBFGS_DATA_TYPE), INTENT(INOUT) :: dlbfgs
        TYPE (CALLBACKS_FOR_OPT), INTENT(IN) :: cb
        CLASS(*), POINTER, INTENT(IN) :: func_data
        REAL(DP), INTENT(IN) :: f0
        REAL(DP), INTENT(OUT) :: alpha
        REAL(DP), INTENT(INOUT) :: work(:)
        REAL(DP) :: pg, p_nrm
        REAL(DP) :: alpha0
        LOGICAL ::  same
        REAL(DP), PARAMETER :: ALPHA_SM=1e-2_DP
        REAL(DP), PARAMETER :: SMOOTH_SM=0.9_DP

        REAL(DP) :: qg, qp, w

        p_nrm=dlbfgs%p_nrm
        pg=dlbfgs%pg


        IF (ls_prms%alpha_sc>R_ZERO) THEN
            alpha=ls_prms%alpha_sc*ABS((R_ONE-ls_prms%tau)*ABS(f0)/pg)
        ELSEIF (dlbfgs%K==0) THEN
            alpha=ABS(ls_prms%alpha_sc)*ABS((R_ONE-ls_prms%tau)*ABS(f0)/pg)
        ELSE
            alpha=dlbfgs%alpha0 
        ENDIF

#ifdef naive
        IF (ASSOCIATED(cb%s_dir_corr_ptr)) THEN
            same=.FALSE.
            alpha0=alpha
            DO WHILE ( .NOT. same .AND. alpha > ALPHA_SM)
                work=dlbfgs%p*alpha
                CALL cb%s_dir_corr_ptr(dlbfgs%xk, func_data, work, same)
                alpha=alpha*SMOOTH_SM
            ENDDO
            IF (.NOT. same ) THEN
                work=dlbfgs%p
                CALL cb%s_dir_corr_ptr(dlbfgs%xk, func_data, work, same)
                CALL dlbfgs%CALC_DP(dlbfgs%p, work, pg2, dlbfgs%A)
                alpha=pg2/p_nrm/p_nrm
                alpha=MIN(alpha0, alpha)
                alpha=MAX(alpha, ALPHA_SM)
            ELSE
                alpha=alpha/SMOOTH_SM
                CALL LOGGER('Naive LS success')
            ENDIF
        ENDIF
#else
        IF (ASSOCIATED(cb%s_dir_corr_ptr)) THEN
            same=.FALSE.
            alpha0=alpha
            DO
                work=dlbfgs%p*alpha

                CALL cb%s_dir_corr_ptr(dlbfgs%xk, func_data, work, same)

                CALL dlbfgs%CALC_DP(dlbfgs%p, work, qp, dlbfgs%A)
                CALL dlbfgs%CALC_DP(dlbfgs%gk, work, qg, dlbfgs%A)

                w=qp/p_nrm/p_nrm
                IF (qg < R_ZERO .AND. w > ALPHA_SM ) THEN
                    CALL CALC_DP_PG(dlbfgs,  work)
                    dlbfgs%p=work
                    p_nrm=dlbfgs%p_nrm
                    pg=dlbfgs%pg
                    alpha=qp/p_nrm/p_nrm
                    alpha=MIN(alpha, R_ONE)
                    CALL PRINTF_LOG ('LS # Modified direction', w)
                    EXIT
                ELSEIF (alpha < ALPHA_SM) THEN
                    work=dlbfgs%p
                    CALL cb%s_dir_corr_ptr(dlbfgs%xk, func_data, work, same)
                    CALL dlbfgs%CALC_DP(dlbfgs%p, work, qp, dlbfgs%A)
                    alpha=qp/p_nrm/p_nrm
                    alpha=MIN(alpha0, alpha)
                    alpha=MAX(alpha, ALPHA_SM)
                    CALL PRINTF_LOG ('LS # Fall back to original direction', w)
                    EXIT
                ENDIF
                alpha=alpha*SMOOTH_SM
            ENDDO
        ENDIF
#endif

    ENDSUBROUTINE
                    
    
    SUBROUTINE FIND_SEARCH_DIRECTION_HESS_SPLIT(inv_problem, dlbfgs, p)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT), TARGET :: inv_problem
        TYPE(LBFGS_DATA_TYPE), INTENT(INOUT) :: dlbfgs
        REAL(DP), INTENT(INOUT) :: p(:)
    ENDSUBROUTINE
ENDMODULE
