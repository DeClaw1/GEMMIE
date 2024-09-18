MODULE PROBLEMS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE

    USE MPI_UTILITIES_MODULE
    USE CHECK_MEMORY
    USE CONTAINERS_MODULE

    USE RESPONSES_MODULE
    USE MODEL_DATA_MODULE
    USE SMOOTHERS_MODULE
    USE DISTRIBUTED_LBFGS_MODULE
    IMPLICIT NONE

    PRIVATE
    TYPE :: STABILIZER_WORK_ARRAYS
        REAL(DP), ALLOCATABLE :: grad_c(:)
        REAL(DP), ALLOCATABLE :: d1log_sig(:)
        REAL(DP), ALLOCATABLE :: d2log_sig(:)
        REAL(DP), ALLOCATABLE :: work_in(:)
        REAL(DP), ALLOCATABLE :: work_out(:)
        REAL(DP), ALLOCATABLE :: work_dist(:)
        REAL(DP), ALLOCATABLE :: opt_values(:)
    ENDTYPE
    
    INTEGER, PUBLIC, PARAMETER :: HESSIAN_OL=1
    INTEGER, PUBLIC, PARAMETER :: HESSIAN_M_STAB=2
    INTEGER, PUBLIC, PARAMETER :: HESSIAN_FACTR=5

    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_DM_OL_AS_M=0
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_DM_OL_SEP=1
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_DM_SMART=2
    
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_M_OL=0
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_M_STAB=1
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_M_SMART=2

    TYPE :: HESSIAN_WORK_ARRAYS
        COMPLEX(DP), ALLOCATABLE :: E_tmp_cart( :, :, :, :, :, :, :)
        COMPLEX(DP), ALLOCATABLE :: E_tmp_cart2( :, :, :, :, :, :, :)
        REAL(DP), ALLOCATABLE :: xi(:)
        REAL(DP), ALLOCATABLE :: v_in(:)
        REAL(DP), ALLOCATABLE :: v_out(:)
        REAL(DP), ALLOCATABLE  :: add_diag(:)
    ENDTYPE

    TYPE FORWARD_PROBLEM
        TYPE (RUN_INPUT) :: run_data
        TYPE (FIELDS_TREE)  :: res_fields
        
        TYPE (MPI_STATE_TYPE) :: mpi
        TYPE (OPERATORS_TREE) :: OP_tree
        TYPE (NIE_RUN_DATA_TREE), POINTER :: NIE_runs(:)=>NULL()
    ENDTYPE

    TYPE INVERSE_PROBLEM
        TYPE(MPI_STATE_TYPE) :: mpi
        TYPE (MODEL_DOMAIN_TYPE) :: m_data
        REAL(DP) :: V_domain=R_ZERO

        TYPE (FORWARD_PROBLEM) :: fwd_problem
        TYPE (STATION_TYPE), ALLOCATABLE :: stations(:)
        INTEGER, ALLOCATABLE :: Base_stations(:) 
        INTEGER, ALLOCATABLE :: Base_stations_proc(:) 
        REAL(DP) :: resp_misfit2
        REAL(DP) :: max_wdiff
        INTEGER  :: Nrf=R_ONE

        TYPE (FIELDS_TREE)  :: adjoint_fields
        REAL(DP), ALLOCATABLE :: grad(:)
        REAL(DP), ALLOCATABLE :: mf_grad(:)
        REAL(DP), ALLOCATABLE :: D_E(:,:,:)
        REAL(DP), ALLOCATABLE :: DD_E(:,:,:)

        REAL(DP) :: lambda=R_ZERO
        REAL(DP) :: stab_val=R_ZERO
        REAL(DP)  :: stab_params(2, STAB_M_DIFF_NORM:STAB_LAP_INIT_NORM)=R_ONE
        REAL(DP), ALLOCATABLE :: stab_grad(:)
        REAL(DP), ALLOCATABLE :: m0(:)

        REAL(DP) :: t_func=R_ZERO
        REAL(DP) :: f_prev=HUGE(R_ONE)
        LOGICAL :: use_computed_grad=.FALSE.
        LOGICAL :: store_grad=.FALSE.
        LOGICAL :: prev_sol_as_guess=.FALSE.
        INTEGER :: w_by_grad=-1
        REAL(DP), ALLOCATABLE :: grad_per_cell(:,:,:)
        INTEGER :: K_func=0
        INTEGER :: K_grad=0
        !--------------------------------------------------------------------!
        INTEGER :: Nm_loc(2)
        REAL(DP), ALLOCATABLE :: x_work(:)
        TYPE (STABILIZER_WORK_ARRAYS) :: st_work
        !--------------------------------------------------------------------!
        INTEGER :: HESSIAN_M_INIT=INIT_HESS_M_OL
        INTEGER :: HESSIAN_DM_INIT=INIT_HESS_DM_OL_AS_M
        INTEGER :: HESSIAN_TP=HESSIAN_OL

        REAL(DP) :: tau_hess(3)=R_ZERO
        INTEGER :: I_hess=2
!        TYPE (HESSIAN_WORK_ARRAYS) :: hess
        REAL(DP) :: tau_dm=R_ZERO
        REAL(DP), ALLOCATABLE :: work_in(:), work_out(:)
        !--------------------------------------------------------------------!
        TYPE(SMOOTHER_DATA), ALLOCATABLE :: filter
        TYPE(MODEL_DOMAIN_TYPE), ALLOCATABLE :: m_data0
    ENDTYPE
    
    TYPE OPT_FUNC_DATA
        TYPE(INVERSE_PROBLEM), POINTER :: inv_problem
        TYPE(INVERSION_INPUT), POINTER :: inv_inpt
        TYPE(LBFGS_DATA_TYPE) :: dlbfgs
        REAL(DP), ALLOCATABLE :: x_loc(:)
        REAL(DP), ALLOCATABLE :: grad_loc(:)
        REAL(DP), ALLOCATABLE :: work_loc(:)
        REAL(DP), ALLOCATABLE :: work_loc2(:)
        INTEGER :: N_it=0
    ENDTYPE

    PUBLIC :: FORWARD_PROBLEM, INVERSE_PROBLEM
    PUBLIC :: STABILIZER_WORK_ARRAYS
    PUBLIC :: OPT_FUNC_DATA
ENDMODULE
