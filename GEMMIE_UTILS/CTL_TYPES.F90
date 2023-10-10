MODULE  CTL_TYPES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE RADIAL_DATA_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE MODIFIED_FUNCTIONS_MODULE
    USE FSON
    IMPLICIT NONE
    
    PRIVATE

    INTEGER, PARAMETER :: SRC_NAME_LEN=30

    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: SHS_SOURCE_NAME="SHS"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: RHS_SOURCE_NAME="RHS"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: OUTSIDE_ANOMALY_SOURCE_NAME= "Distributed currents"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: INSIDE_ANOMALY_SOURCE_NAME=  "Currents in anomaly"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: TIPPERS_SOURCE_NAME=  "Source for tippers"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: VERTICAL_LINE_SOURCE_NAME=   "Radial line"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: LINE_ALONG_PHI_SOURCE_NAME=  "Line along phi"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: LINE_ALONG_THETA_SOURCE_NAME="Line along theta"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: MT_PX_SOURCE_NAME="MT X"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: MT_PY_SOURCE_NAME="MT Y"
    CHARACTER(len=SRC_NAME_LEN), PUBLIC, PARAMETER :: SOURCE_TYPES(10)=[&
        SHS_SOURCE_NAME,  RHS_SOURCE_NAME,  OUTSIDE_ANOMALY_SOURCE_NAME,&
        INSIDE_ANOMALY_SOURCE_NAME, TIPPERS_SOURCE_NAME, &
        VERTICAL_LINE_SOURCE_NAME, LINE_ALONG_PHI_SOURCE_NAME, &
        LINE_ALONG_THETA_SOURCE_NAME, &
        MT_PX_SOURCE_NAME, MT_PY_SOURCE_NAME]

   
    
    INTEGER, PUBLIC,  PARAMETER :: SHS_SOURCE=1
    INTEGER, PUBLIC,  PARAMETER :: RHS_SOURCE=2
    INTEGER, PUBLIC,  PARAMETER :: SECS_SOURCE=3
    INTEGER, PUBLIC,  PARAMETER :: OUTSIDE_ANOMALY_SOURCE=4
    INTEGER, PUBLIC,  PARAMETER :: INSIDE_ANOMALY_SOURCE=5
    INTEGER,  PARAMETER :: MAX_SPH_SRC=6
    INTEGER, PUBLIC,  PARAMETER :: TIPPERS_SOURCE=-5
!--------------------------- NOT IMPLEMENTED YET ---------------------------------------------------!
    INTEGER, PUBLIC,  PARAMETER :: VERTICAL_LINE_SOURCE=MAX_SPH_SRC+1
    INTEGER, PUBLIC,  PARAMETER :: LINE_ALONG_PHI_SOURCE=MAX_SPH_SRC+2
    INTEGER, PUBLIC,  PARAMETER :: LINE_ALONG_THETA_SOURCE=MAX_SPH_SRC+3

!---------------------------------------------------------------------------------------------------!

    INTEGER, PUBLIC,  PARAMETER :: MT_PX_SOURCE=-9
    INTEGER, PUBLIC,  PARAMETER :: MT_PY_SOURCE=-10
!-----------------------------------------------------------------------------------------------------!
    INTEGER, PUBLIC, PARAMETER :: TXT_FORMAT=0  !NOT IMPLEMENTED
    INTEGER, PUBLIC, PARAMETER :: GEMMIE_BIN_FORMAT=1
    INTEGER, PUBLIC, PARAMETER :: HDF5_FORMAT=2
    INTEGER, PUBLIC, PARAMETER :: NETCDF_FORMAT=3 !NOT IMPLEMENTED
    TYPE FGMRES_CTL_TYPE
        REAL(DP)::misfit=1.0E-6_DP
        INTEGER::fgmres_maxit=300
        INTEGER::gmres_buf=50
        INTEGER::fgmres_buf=50
    END TYPE

    TYPE :: COMPUTATIONAL_PARAMETERS_TYPE
        INTEGER :: Nterms_IE=N_terms_IE_DEFAULT
        INTEGER :: Nterms_RC=N_terms_IE_DEFAULT
        INTEGER :: Ng_IE_phi=N_gauss_IE_DEFAULT
        INTEGER :: Ng_RC_phi=N_gauss_RC_DEFAULT

        INTEGER :: Ng_IE_theta=N_gauss_IE_DEFAULT
        INTEGER :: Ng_RC_theta=N_gauss_RC_DEFAULT

        INTEGER :: STEP_POW=STEP_POW_DEFAULT
        REAL(DP):: Q_THRESHOLD=Q_THRESHOLD_DEFAULT
        LOGICAL :: use_opt_cond=.FALSE.
        LOGICAL :: use_only_lat=.FALSE.
        LOGICAL :: only_scalars=.FALSE.
    ENDTYPE
    TYPE :: S2S_NIE_DATA_TYPE

        TYPE (SPH_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: SPH_Main_Domain
        TYPE (CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: Cart_Main_Domain

        !----- LOC PLUS DOMAIN LOCATION---------!
        REAL(DP) :: R_plus_bnd(2)=-R_ONE
        REAL(DP) :: Theta_plus_bnd(2)=-R_ONE
        REAL(DP) :: Phi_plus_bnd(2)=-R_ONE

        !---- Rim size in number of cells ---!
        INTEGER :: Nphi_rim(2)=2
        INTEGER :: Ntheta_rim(2)=2
        INTEGER :: Nr_rim(2)=2

        !------ LOC PLUS AT COARSE GRID-----------!

        INTEGER :: Nphi_loc_plus_dom(2)=-1
        INTEGER :: Ntheta_loc_plus_dom(2)=-1
        INTEGER :: Nr_loc_plus_dom(2)=-1

        !------ LOC AT COARSE GRID-----------!

        INTEGER :: Nphi_loc_dom(2)=-1
        INTEGER :: Ntheta_loc_dom(2)=-1
        INTEGER :: Nr_loc_dom(2)=-1

        !------------- FOR DISTRIBUTED STORAGE -------------!

        INTEGER :: Nphi_loc(2)=-1
        
        CHARACTER(len=:), ALLOCATABLE :: NIE_input_file

        INTEGER :: P_INTERP=3
    ENDTYPE


    TYPE OUTPUT_PRMS_TYPE
        LOGICAL :: SAVE_SOLUTION=.FALSE.
        LOGICAL :: SAVE_EM_FIELDS=.FALSE.
        LOGICAL :: SAVE_TOTAL_FIELDS=.FALSE.
        LOGICAL :: SAVE_E_FIELDS=.TRUE.
        LOGICAL :: SAVE_H_FIELDS=.TRUE.
        LOGICAL :: SAVE_E_CMP(3)=.TRUE.
        LOGICAL :: SAVE_H_CMP(3)=.TRUE.
        CHARACTER(len=:), ALLOCATABLE :: post_process
    ENDTYPE

    TYPE SOLVER_CTL_TYPE
        CHARACTER(len=:), ALLOCATABLE :: PROBLEM
        INTEGER :: PROBLEM_TYPE=PROBLEM_UNDEF
        LOGICAL :: SOLVE_EQUATION=.TRUE.
        LOGICAL :: COMPUTE_EM_FIELD=.TRUE.
        TYPE( OUTPUT_PRMS_TYPE ):: out_prms

        LOGICAL :: ALLOW_REUSE_TENSORS=.TRUE.

        LOGICAL :: USE_PREVIOUS_SOL_AS_GUESS=.FALSE.
        CHARACTER(len=:), ALLOCATABLE :: OUTPUT_DIR
        CHARACTER(len=:), ALLOCATABLE :: INPUT_DIR

        LOGICAL :: SPHERICAL=.TRUE.
        INTEGER :: IO_format=HDF5_FORMAT

        LOGICAL :: ONLY_CALC_TENSORS=.FALSE.
    ENDTYPE

    TYPE SH_TRIPLET
        INTEGER :: N, M
        COMPLEX(DP) :: E
    ENDTYPE

    TYPE :: DISTRIBUTED_CURRENTS
        TYPE (SPH_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: SPH_Source_Domain
        TYPE (CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: Cart_Source_Domain
        CHARACTER(len=:), ALLOCATABLE :: fname
        COMPLEX(DP), ALLOCATABLE :: J_ext_sph(:,:,:,:)
        COMPLEX(DP), ALLOCATABLE :: J_ext_cart(:,:,:,:,:,:,:)
        ! J_ext_sph may contains electrical currents or electrical field depends on source type
    !    LOGICAL  :: CURRENT_BY_EQ=.FALSE.
        REAL(DP) :: pole_theta=-R_ONE
        REAL(DP) :: pole_phi=-R_ONE
    ENDTYPE

    TYPE SOURCE_DATA_TYPE
        REAL(DP) :: freq=-R_ONE
        INTEGER :: src_type=-1
        CHARACTER(len=:), ALLOCATABLE :: src_type_name
        CHARACTER(len=:), ALLOCATABLE :: Source_Data
        COMPLEX(DP), ALLOCATABLE :: shs_coeffs(:,:)
        TYPE (DISTRIBUTED_CURRENTS), ALLOCATABLE :: Currents_Data

        CHARACTER(len=:), ALLOCATABLE :: output_suffix
        CHARACTER(len=:), ALLOCATABLE :: guess_path

        LOGICAL :: dump_tensors=.FALSE.
        LOGICAL :: dump_scalars=.FALSE.
        LOGICAL :: dump_series=.FALSE.
        LOGICAL :: load_a2a_tensors=.FALSE.
        LOGICAL :: tensors_before_fft=.TRUE.
        CHARACTER(len=:), ALLOCATABLE :: tensors_tag
        CHARACTER(len=:), ALLOCATABLE :: tensors_path
    ENDTYPE

    TYPE :: SPH_Receivers_TYPE
        REAL(DP), ALLOCATABLE :: r (:)
        REAL(DP), ALLOCATABLE :: depths (:)
        REAL(DP), ALLOCATABLE :: thetas (:)
        REAL(DP), ALLOCATABLE :: phis (:)
        INTEGER :: Nphi_loc(2)
        LOGICAL :: thetas_by_source=.FALSE.
        LOGICAL :: site_wise=.FALSE.
    ENDTYPE

    TYPE :: FILTER_OPTS
        INTEGER :: Nxy=-1, Nz=-1
        REAL(DP) :: c=R_ZERO
    ENDTYPE


    TYPE :: INVERSION_INPUT
        CHARACTER(len=:), ALLOCATABLE :: obs_responses
        CHARACTER(len=:), ALLOCATABLE :: mask_file
        CHARACTER(len=:), ALLOCATABLE :: initial_model_file
        CHARACTER(len=:), ALLOCATABLE :: final_model_file
        CHARACTER(len=:), ALLOCATABLE :: final_responses
        CHARACTER (len=:), ALLOCATABLE :: solver_type

        CHARACTER (len=:), ALLOCATABLE :: lbfgs_state_in
        CHARACTER (len=:), ALLOCATABLE :: lbfgs_state_out

        CHARACTER (len=:), ALLOCATABLE :: ie_sol_in
        CHARACTER (len=:), ALLOCATABLE :: ie_sol_out

        LOGICAL :: Normalize_by_Nrf=.TRUE.
        LOGICAL :: search_DM=.FALSE.
        LOGICAL :: use_DM=.FALSE.
        LOGICAL :: opt_DM_at_start=.FALSE.
        LOGICAL :: store_fields=.TRUE.
        LOGICAL :: store_grad=.FALSE.
        LOGICAL :: opt_DM_only=.FALSE.
        LOGICAL :: interp_recv=.FALSE.
        LOGICAL :: store_kernels=.TRUE.

        INTEGER :: w_by_grad=-1
        REAL(DP) :: w_by_depths=R_ZERO
        REAL(DP) :: stab_w_by_depths=R_ZERO
        REAL(DP) :: lambda_rng=R_ONE
        REAL(DP), ALLOCATABLE :: solver_prms(:)
        INTEGER :: Stab_kind=STAB_GRAD_NORM
        REAL(DP), ALLOCATABLE :: stab_params(:)
        REAL(DP) :: lambda=1.0_DP
        REAL(DP) :: grad_threshold=1E-12_DP
        REAL(DP) :: misfit_tot_th=0.5_DP
        REAL(DP) :: misfit_max_th=1.0_DP
        REAL(DP) :: stagnation_threshold=1E-12_DP
        INTEGER :: LBFGS_MEM=20
        LOGICAL :: use_sigma_bnd=.TRUE.
        REAL(DP) :: min_sig=1e-6_DP
        REAL(DP) :: max_sig=1e1_DP
        REAL(DP) :: d_lims=-R_ONE
        INTEGER  :: sigma2m=M_AS_LOG_SIGMA

        LOGICAL :: wolfe_strong=.FALSE.
        INTEGER :: hess_type=0

        INTEGER :: Test=0
        TYPE(FILTER_OPTS) :: flt_opts 
    ENDTYPE


    TYPE :: RUN_INPUT
        CHARACTER(len=:), ALLOCATABLE :: input_file
        TYPE(FSON_VALUE), POINTER :: input_data=>NULL()
        TYPE ( SOLVER_CTL_TYPE ) :: solver
        TYPE (INVERSION_INPUT), ALLOCATABLE :: inv_input
        TYPE ( SOURCE_DATA_TYPE ), ALLOCATABLE :: Sources(:)
        INTEGER, ALLOCATABLE :: SRC_OP_HASH(:)
        INTEGER, ALLOCATABLE :: ANOMALY_OP_HASH(:)
        TYPE(S2S_NIE_DATA_TYPE), ALLOCATABLE :: NIE_DATA(:)

        TYPE (BACKGROUND_TYPE) :: bkg
        TYPE (BACKGROUND_TYPE) :: work_bkg
        REAL (DP), ALLOCATABLE :: siga(:,:,:)
        REAL (DP), ALLOCATABLE :: eps(:,:,:)
        TYPE (FGMRES_CTL_TYPE ) :: fgmres_data
        !---------------------------- SPHERICAL ---------------------------!
        TYPE ( COMPUTATIONAL_PARAMETERS_TYPE ) :: cpt
        TYPE (SPH_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: SPH_Anomaly
        TYPE (SPH_Receivers_TYPE), ALLOCATABLE :: sph_recvs
        !---------------------------- CARTESIAN ---------------------------!
        TYPE (CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: CART_Anomaly
        TYPE (CART_RECEIVERS_TYPE), ALLOCATABLE ::  Cart_recvs
        !-------------------------- MISC ---------------------------------!
        LOGICAL :: Adjoint_problem=.FALSE.
        LOGICAL :: STORE_TO_DISK=.TRUE.
        LOGICAL :: USE_PRESTORED_NORMAL_FIELDS=.FALSE.
    ENDTYPE


    TYPE :: NIE_RUN_DATA_TREE
        TYPE (RUN_INPUT) :: run_data
        TYPE (NIE_RUN_DATA_TREE), POINTER :: NIE_runs(:)=>NULL() 
    ENDTYPE



    PUBLIC :: NIE_RUN_DATA_TREE
    PUBLIC :: FGMRES_CTL_TYPE, SOLVER_CTL_TYPE, COMPUTATIONAL_PARAMETERS_TYPE
    PUBLIC :: SOURCE_DATA_TYPE, RUN_INPUT, SPH_Receivers_TYPE
    PUBLIC :: INVERSION_INPUT
    PUBLIC :: S2S_NIE_DATA_TYPE
    PUBLIC :: GET_OP_HASH
    PUBLIC :: CLEAN_RUN_DATA
    PUBLIC :: SRC_NOT_DEPENDS_ON_GRID
    PUBLIC :: EQ_REALS
    CONTAINS

    FUNCTION GET_OP_HASH(run_data, I_src, A_or_S) RESULT(OP_HASH)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        LOGICAL, OPTIONAL, INTENT(IN) :: A_or_S
        INTEGER :: OP_HASH
        OP_HASH=run_data%ANOMALY_OP_HASH(I_src)
        IF (run_data%Adjoint_problem) RETURN
        IF (PRESENT(A_or_S)) THEN
            IF (A_or_S  .EQV. SOURCE_IS_NOT_ANOMALY) THEN 
                OP_HASH=run_data%SRC_OP_HASH(I_src)
            ENDIF
        ENDIF
    ENDFUNCTION

    

    ELEMENTAL FUNCTION SRC_NOT_DEPENDS_ON_GRID(src_type) RESULT(RES)
        INTEGER, INTENT(IN) :: src_type
        LOGICAL :: RES
        RES=.TRUE.
        IF (src_type==RHS_SOURCE) THEN
            RES=.FALSE.
            RETURN
        ENDIF
        IF (src_type==OUTSIDE_ANOMALY_SOURCE) THEN
            RES=.FALSE.
            RETURN
        ENDIF
        IF (src_type==INSIDE_ANOMALY_SOURCE) THEN
            RES=.FALSE.
            RETURN
        ENDIF
    ENDFUNCTION

    SUBROUTINE CLEAN_RUN_DATA(run_data)
        TYPE(RUN_INPUT), INTENT(INOUT) :: run_data
        IF (ALLOCATED(run_data%input_file)) DEALLOCATE(run_data%input_file)
        IF (ASSOCIATED(run_data%input_data)) THEN
            CALL FSON_DESTROY(run_data%input_data)
            run_data%input_data=>NULL()
        ENDIF
        IF (ALLOCATED(run_data%Sources)) DEALLOCATE(run_data%Sources)
        IF (ALLOCATED(run_data%SRC_OP_HASH)) DEALLOCATE(run_data%SRC_OP_HASH)
        IF (ALLOCATED(run_data%ANOMALY_OP_HASH)) DEALLOCATE(run_data%ANOMALY_OP_HASH)
        IF (ALLOCATED(run_data%NIE_DATA)) DEALLOCATE(run_data%NIE_DATA)
        IF (ALLOCATED(run_data%siga)) DEALLOCATE(run_data%siga)
        IF (ALLOCATED(run_data%SPH_Anomaly)) DEALLOCATE(run_data%SPH_Anomaly)
        IF (ALLOCATED(run_data%SPH_recvs)) DEALLOCATE(run_data%SPH_recvs)
        CALL CLEAN_BACKGROUND(run_data%bkg)
        IF (ALLOCATED(run_data%CART_Anomaly)) DEALLOCATE(run_data%CART_Anomaly)
        IF (ALLOCATED(run_data%Cart_recvs)) DEALLOCATE(run_data%Cart_recvs)
    ENDSUBROUTINE

END MODULE  
