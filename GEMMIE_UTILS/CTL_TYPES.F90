MODULE  CTL_TYPES_MODULE
    USE PRECISION_CONTROL_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE MODIFIED_FUNCTIONS_MODULE
    USE NIE_UTILITIES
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
    INTEGER, PUBLIC,  PARAMETER :: OUTSIDE_ANOMALY_SOURCE=3
    INTEGER, PUBLIC,  PARAMETER :: INSIDE_ANOMALY_SOURCE=4
    INTEGER, PUBLIC,  PARAMETER :: TIPPERS_SOURCE=-5
!--------------------------- NOT IMPLEMENTED YET ---------------------------------------------------!
    INTEGER, PUBLIC,  PARAMETER :: VERTICAL_LINE_SOURCE=6
    INTEGER, PUBLIC,  PARAMETER :: LINE_ALONG_PHI_SOURCE=7
    INTEGER, PUBLIC,  PARAMETER :: LINE_ALONG_THETA_SOURCE=8
!---------------------------------------------------------------------------------------------------!

    INTEGER, PUBLIC,  PARAMETER :: MT_PX_SOURCE=-9
    INTEGER, PUBLIC,  PARAMETER :: MT_PY_SOURCE=-10

    TYPE FGMRES_CTL_TYPE
        REAL(DP)::misfit
        INTEGER::fgmres_maxit
        INTEGER::gmres_buf
        INTEGER::fgmres_buf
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

    TYPE SOLVER_CTL_TYPE
        CHARACTER(len=:), ALLOCATABLE :: PROBLEM
        INTEGER :: PROBLEM_TYPE=PROBLEM_UNDEF
        LOGICAL :: SOLVE_EQUATION=.TRUE.
        LOGICAL :: COMPUTE_EM_FIELD=.TRUE.
        LOGICAL :: SAVE_SOLUTION=.FALSE.
        LOGICAL :: SAVE_EM_FIELDS=.TRUE.
        LOGICAL :: ALLOW_REUSE_TENSORS=.TRUE.

        CHARACTER(len=:), ALLOCATABLE :: OUTPUT_DIR
        CHARACTER(len=:), ALLOCATABLE :: INPUT_DIR

        LOGICAL :: SPHERICAL=.TRUE.
        LOGICAL :: binary_output=.TRUE.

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
        COMPLEX(DP), ALLOCATABLE :: J_ext(:,:,:,:)
        ! J_ext may contains electrical currents or electrical field depends on source type
        LOGICAL  :: CURRENT_BY_EQ=.FALSE.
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

    TYPE :: SPH_RECIEVERS_TYPE
        REAL(DP), ALLOCATABLE :: r (:)
        REAL(DP), ALLOCATABLE :: depths (:)
        REAL(DP), ALLOCATABLE :: thetas (:)
        REAL(DP), ALLOCATABLE :: phis (:)
        INTEGER :: Nphi_loc(2)
        LOGICAL :: thetas_by_source=.FALSE.
    ENDTYPE


    TYPE :: RUN_INPUT
        CHARACTER(len=:), ALLOCATABLE :: input_file
        TYPE(FSON_VALUE), POINTER :: input_data=>NULL()
        TYPE ( SOLVER_CTL_TYPE ) :: solver
        TYPE ( SOURCE_DATA_TYPE ), ALLOCATABLE :: Sources(:)
        INTEGER, ALLOCATABLE :: SRC_OP_HASH(:)
        INTEGER, ALLOCATABLE :: ANOMALY_OP_HASH(:)
        TYPE(S2S_NIE_DATA_TYPE), ALLOCATABLE :: NIE_DATA(:)

        TYPE (BACKGROUND_TYPE) :: bkg
        TYPE (BACKGROUND_TYPE) :: work_bkg
        REAL (DP), ALLOCATABLE :: siga(:,:,:)
        TYPE (FGMRES_CTL_TYPE ) :: fgmres_data
        !---------------------------- SPHERICAL ---------------------------!
        TYPE ( COMPUTATIONAL_PARAMETERS_TYPE ) :: cpt
        TYPE (SPH_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: SPH_Anomaly
        TYPE (SPH_RECIEVERS_TYPE), ALLOCATABLE :: sph_recvs
        !---------------------------- CARTESIAN ---------------------------!
        TYPE (CART_DOMAIN_SHAPE_TYPE), ALLOCATABLE :: CART_Anomaly
        TYPE (CART_RECIEVERS_TYPE), ALLOCATABLE ::  Cart_recvs
    ENDTYPE


    PUBLIC :: FGMRES_CTL_TYPE, SOLVER_CTL_TYPE, COMPUTATIONAL_PARAMETERS_TYPE
    PUBLIC :: SOURCE_DATA_TYPE, RUN_INPUT, SPH_RECIEVERS_TYPE
    PUBLIC :: S2S_NIE_DATA_TYPE
    PUBLIC :: GET_OP_HASH

    PUBLIC :: OBTAIN_PHI_RECV, GET_OBS_COORDS_SPH
    CONTAINS

    FUNCTION GET_OP_HASH(run_data, I_src, A_or_S) RESULT(OP_HASH)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        LOGICAL, OPTIONAL, INTENT(IN) :: A_or_S
        INTEGER :: OP_HASH
        OP_HASH=run_data%ANOMALY_OP_HASH(I_src)
        IF (PRESENT(A_or_S)) THEN
            IF (A_or_S  .EQV. SOURCE_IS_NOT_ANOMALY) THEN 
                OP_HASH=run_data%SRC_OP_HASH(I_src)
            ENDIF
        ENDIF
    ENDFUNCTION

    SUBROUTINE OBTAIN_PHI_RECV(run_data, phi_recv)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(INOUT) , ALLOCATABLE :: phi_recv(:)

        INTEGER:: I_phi,  Nphi_loc(2)
        IF (ALLOCATED(phi_recv)) DEALLOCATE(phi_recv)

        IF (run_data%solver%PROBLEM==PROBLEM_SPHERICAL_3D) THEN 
            ALLOCATE(phi_recv(run_data%SPH_Anomaly%Nphi_loc(1): run_data%SPH_Anomaly%Nphi_loc(2)))
            DO I_phi=run_data%SPH_Anomaly%Nphi_loc(1), run_data%SPH_Anomaly%Nphi_loc(2)
                phi_recv(I_phi)=(I_phi-0.5_DP)*run_data%SPH_Anomaly%dphi+&
                    run_data%SPH_Anomaly%phi0
            ENDDO
        ELSEIF (ALLOCATED(run_data%sph_recvs%phis)) THEN
            Nphi_loc=run_data%sph_recvs%Nphi_loc
            ALLOCATE(phi_recv(Nphi_loc(1):Nphi_loc(2)))
            phi_recv=run_data%sph_recvs%phis(Nphi_loc(1):Nphi_loc(2))
        ENDIF

    ENDSUBROUTINE

    SUBROUTINE GET_OBS_COORDS_SPH(run_data,I, thetas, phis, depths)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I
        REAL(DP), INTENT(INOUT) , ALLOCATABLE :: thetas(:), phis(:), depths(:)
        REAL(DP),  ALLOCATABLE :: phi_recv(:), thetas_recv(:)
        INTEGER :: Nt, Nr, Np_loc, It, Ip, Ir, N, J
        IF (ALLOCATED(thetas)) DEALLOCATE(thetas)
        IF (ALLOCATED(phis)) DEALLOCATE(phis)
        IF (ALLOCATED(depths)) DEALLOCATE(depths)

        IF (ALLOCATED(run_data%sph_recvs%phis)) THEN
            Np_loc=run_data%sph_recvs%Nphi_loc(2)-run_data%sph_recvs%Nphi_loc(1)+1
            ALLOCATE(phi_recv(Np_loc))
            phi_recv=run_data%sph_recvs%phis
        ELSE
            CALL OBTAIN_PHI_RECV(run_data, phi_recv)
            Np_loc=SIZE(phi_recv)
        ENDIF

        IF (ALLOCATED(run_data%sph_recvs%thetas)) THEN
            Nt=SIZE(run_data%sph_recvs%thetas)
            ALLOCATE(thetas_recv(Nt))
            thetas_recv=run_data%sph_recvs%thetas
        ELSEIF (run_data%sph_recvs%thetas_by_source) THEN
            Nt=run_data%Sources(I)%Currents_Data%SPH_Source_Domain%Ntheta
            ALLOCATE(thetas_recv(Nt))
            thetas_recv=GET_INTERVALS_CENTRES(run_data%Sources(I)%Currents_Data%SPH_Source_Domain%thetas)
        ELSE
            Nt=run_data%SPH_Anomaly%Ntheta
            ALLOCATE(thetas_recv(Nt))
            thetas_recv=GET_INTERVALS_CENTRES(run_data%SPH_Anomaly%thetas)
        ENDIF

        phi_recv=RAD2DEG(phi_recv)
        thetas_recv=RAD2DEG(thetas_recv)

        Nr=SIZE(run_data%sph_recvs%depths)
        N=Nt*Np_loc*Nr
        ALLOCATE(thetas(N), phis(N), depths(N))
        J=1
        DO Ip=LBOUND(phi_recv,1), UBOUND(phi_recv,1)
            DO It=1, Nt
                DO Ir=1, Nr
                    thetas(J)=thetas_recv(It)
                    phis(J)=phi_recv(Ip)
                    depths(J)=run_data%sph_recvs%depths(Ir)
                    J=J+1
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    FUNCTION GET_INTERVALS_CENTRES(A) RESULT(RES)
        REAL(DP), INTENT(IN) :: A(0:)
        REAL(DP)             :: RES(1:SIZE(A)-1)
        RES=(A(0:SIZE(A)-2)+A(1:SIZE(A)-1))/R_TWO
    ENDFUNCTION
END MODULE  
