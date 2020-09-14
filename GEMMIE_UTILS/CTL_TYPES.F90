MODULE  CTL_TYPES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE FSON
    IMPLICIT NONE
    
    PRIVATE

    CHARACTER(len=*), PUBLIC, PARAMETER :: SHS_SOURCE="SHS"
    CHARACTER(len=*), PUBLIC, PARAMETER :: RHS_SOURCE="RHS"
    CHARACTER(len=*), PUBLIC, PARAMETER :: DOA_SOURCE="Distributed currents"
    CHARACTER(len=*), PUBLIC, PARAMETER :: SIA_SOURCE="Currents in anomaly"
    

    TYPE FGMRES_CTL_TYPE
        REAL(DP)::misfit
        INTEGER::fgmres_maxit
        INTEGER::gmres_buf
        INTEGER::fgmres_buf
    END TYPE

    TYPE :: COMPUTATIONAL_PARAMETERS_TYPE
        INTEGER :: Nterms_IE
        INTEGER :: Nterms_RC
        INTEGER :: Ng_IE_phi
        INTEGER :: Ng_RC_phi
        INTEGER :: Ng_IE_theta
        INTEGER :: Ng_RC_theta

        INTEGER :: STEP_POW=64
        REAL(DP):: Q_THRESHOLD=1e-5_DP
        LOGICAL :: use_opt_cond=.FALSE.
        LOGICAL :: use_only_lat=.FALSE.
    ENDTYPE

    TYPE SOLVER_CTL_TYPE
        CHARACTER(len=:), ALLOCATABLE :: PROBLEM
        INTEGER :: PROBLEM_TYPE
        LOGICAL :: SOLVE_EQUATION
        LOGICAL :: COMPUTE_EM_FIELD
        LOGICAL :: SAVE_SOLUTION
        LOGICAL :: SAVE_EM_FIELDS=.TRUE.

        CHARACTER(len=:), ALLOCATABLE :: OUTPUT_DIR
        CHARACTER(len=:), ALLOCATABLE :: INPUT_DIR

        LOGICAL :: binary_output=.TRUE.

    ENDTYPE

    TYPE SH_TRIPLET
        INTEGER :: N, M
        COMPLEX(DP) :: E
    ENDTYPE

    TYPE :: DISTRIBUTED_CURRENTS
        TYPE (DOMAIN_SHAPE_TYPE) :: Source_Domain
        COMPLEX(DP), ALLOCATABLE :: J_ext(:,:,:,:)
    ENDTYPE

    TYPE SOURCE_DATA_TYPE
        REAL(DP) :: freq=-R_ONE
        CHARACTER(len=:), ALLOCATABLE :: src_type
        CHARACTER(len=:), ALLOCATABLE :: fname
        COMPLEX(DP), ALLOCATABLE :: shs_coeffs(:,:)
        TYPE(DISTRIBUTED_CURRENTS), ALLOCATABLE :: J_data

        CHARACTER(len=:), ALLOCATABLE :: output_suffix
        CHARACTER(len=:), ALLOCATABLE :: guess_path

        LOGICAL :: dump_tensors=.FALSE.
        LOGICAL :: load_a2a_tensors=.FALSE.
        LOGICAL :: tensors_before_fft=.TRUE.
        CHARACTER(len=:), ALLOCATABLE :: tensors_tag
        CHARACTER(len=:), ALLOCATABLE :: tensors_path
    ENDTYPE

    TYPE :: RECIEVERS_DATA
        REAL(DP), ALLOCATABLE :: r (:)
        REAL(DP), ALLOCATABLE :: depths (:)
        REAL(DP), ALLOCATABLE :: thetas (:)
    ENDTYPE

    TYPE :: RUN_INPUT
        CHARACTER(len=:), ALLOCATABLE :: input_file
        TYPE(FSON_VALUE), POINTER :: input_data=>NULL()
        TYPE ( SOLVER_CTL_TYPE ) :: solver
        TYPE ( COMPUTATIONAL_PARAMETERS_TYPE ) :: cpt
        TYPE ( SOURCE_DATA_TYPE ), ALLOCATABLE :: Sources(:)

        TYPE (BACKGROUND_TYPE) :: bkg
        TYPE (DOMAIN_SHAPE_TYPE) :: Anomaly
        TYPE (BACKGROUND_TYPE) :: work_bkg
        REAL (DP), ALLOCATABLE :: siga(:,:,:)
        TYPE (RECIEVERS_DATA) :: recvs
        TYPE (FGMRES_CTL_TYPE ) :: fgmres_data
    ENDTYPE


    PUBLIC :: FGMRES_CTL_TYPE, SOLVER_CTL_TYPE, COMPUTATIONAL_PARAMETERS_TYPE
    PUBLIC :: SOURCE_DATA_TYPE, RUN_INPUT, RECIEVERS_DATA

END MODULE  
