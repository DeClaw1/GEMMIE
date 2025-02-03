MODULE PROBLEMS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE CTL_TYPES_MODULE

    USE MPI_UTILITIES_MODULE
    USE CHECK_MEMORY
    USE CONTAINERS_MODULE

    USE RESPONSES_MODULE
    USE MODEL_DATA_MODULE
    USE STABILIZERS_MODULE
    USE SMOOTHERS_MODULE
    USE DISTRIBUTED_LBFGS_MODULE
    IMPLICIT NONE

    PRIVATE
    
    INTEGER, PUBLIC, PARAMETER :: HESSIAN_OL=1
    INTEGER, PUBLIC, PARAMETER :: HESSIAN_M_STAB=2
    INTEGER, PUBLIC, PARAMETER :: HESSIAN_FACTR=5

    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_DM_OL_AS_M=0
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_DM_OL_SEP=1
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_DM_SMART=5
    
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_M_OL=0
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_M_STAB=1
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_M_STAB_ITER=2
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_M_PGRAD=3
    INTEGER, PUBLIC, PARAMETER :: INIT_HESS_M_SMART=5

    TYPE :: HESSIAN_APPROX_ARRAYS
        REAL(DP), ALLOCATABLE  :: inv_hess_diag(:)
        REAL(DP), ALLOCATABLE  :: g(:), g2(:)
        LOGICAL :: computed=.FALSE.
    ENDTYPE

    TYPE FORWARD_PROBLEM
        TYPE (RUN_INPUT) :: run_data
        TYPE (FIELDS_TREE)  :: res_fields
        
        TYPE (MPI_STATE_TYPE) :: mpi
        TYPE (OPERATORS_TREE) :: OP_tree
        TYPE (NIE_RUN_DATA_TREE), POINTER :: NIE_runs(:)=>NULL()
    ENDTYPE

    TYPE INVERSE_PROBLEM
        TYPE(MPI_STATE_TYPE) :: mpi, mpi0
        TYPE (MODEL_PARAMETRIZATION_TYPE) :: m_data
        TYPE (MODEL_PARAMETRIZATION_DIST) :: m_dist
        TYPE (STABILIZER_DATA_TYPE) :: stab_data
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

        REAL(DP) :: lambda=-R_ONE
        REAL(DP) :: lambda_def=-R_ONE
        REAL(DP) :: lambda_rng(2)=-R_ONE
        INTEGER  :: N_lambda=1
        REAL(DP) :: stab_val=R_ZERO
        REAL(DP), ALLOCATABLE :: stab_grad(:)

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
        !--------------------------------------------------------------------!
        INTEGER :: HESSIAN_M_INIT=INIT_HESS_M_OL
        INTEGER :: HESSIAN_DM_INIT=INIT_HESS_DM_OL_AS_M
        INTEGER :: HESSIAN_TP=HESSIAN_OL

        REAL(DP) :: tau_hess(4)=R_ZERO
        INTEGER :: I_hess=2
        TYPE (HESSIAN_APPROX_ARRAYS) :: hess_approx
        REAL(DP) :: tau_dm=R_ZERO
        REAL(DP), ALLOCATABLE :: work_in(:), work_out(:)
        !--------------------------------------------------------------------!
    ENDTYPE
    
    TYPE OPT_FUNC_DATA
        TYPE(INVERSE_PROBLEM), POINTER :: inv_problem
        TYPE(INVERSION_INPUT), POINTER :: inv_inpt
        TYPE(LBFGS_DATA_TYPE) :: dlbfgs
        REAL(DP) :: lambda_c=R_ZERO
        LOGICAL :: lambda_opt=.FALSE.
        REAL(DP), ALLOCATABLE :: x_loc(:)
        REAL(DP), ALLOCATABLE :: grad_loc(:)
        REAL(DP), ALLOCATABLE :: work_loc(:)
        REAL(DP), ALLOCATABLE :: work_loc2(:)
        REAL(DP), POINTER :: mf_grad_loc(:)
        REAL(DP), POINTER :: stab_grad_loc(:)
        REAL(DP), POINTER :: full_grad_loc(:)
        INTEGER :: N_it=0
    ENDTYPE
    
    INTERFACE CALCULATE_STABILIZER
        MODULE PROCEDURE CALCULATE_STABILIZER_IP 
    ENDINTERFACE

    PUBLIC :: FORWARD_PROBLEM, INVERSE_PROBLEM
    PUBLIC :: OPT_FUNC_DATA
    PUBLIC :: CALCULATE_STABILIZER
    CONTAINS

    SUBROUTINE CALCULATE_STABILIZER_IP(inv_problem)
        TYPE(INVERSE_PROBLEM), INTENT(INOUT) :: inv_problem


        IF ( inv_problem%mpi%master .OR. ASSOCIATED(inv_problem%stab_data%mpi) ) THEN

            CALL PREPARE_STAB_INPUT(inv_problem%m_data, inv_problem%stab_data)
            IF (inv_problem%fwd_problem%run_data%solver%SPHERICAL) THEN
            ELSE
                CALL CALCULATE_STABILIZER(&
                    inv_problem%m_data,&
                    inv_problem%stab_data, &
                    inv_problem%fwd_problem%run_data%CART_Anomaly, &
                    inv_problem%stab_val, &
                    inv_problem% stab_grad)
            ENDIF
        ENDIF
        CALL BROADCAST(inv_problem%stab_val, inv_problem%mpi)
    ENDSUBROUTINE
ENDMODULE
