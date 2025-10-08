MODULE  GLOBE_SOURCES
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE SPHERICAL_HARMONICS
    USE ANGULAR_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE LAYERED_MEDIA_MODULE
    USE MPI_UTILITIES_MODULE
    USE SPHERICAL_BESSEL_SINGLE_INTEGRATION_MODULE
    USE RADIAL_INTEGRATION_CTLS
    USE CTL_TYPES_MODULE
    USE S2A_OPERATOR_MODULE
    USE S2O_OPERATOR_MODULE
    USE INTEGRAL_OPERATORS_MODULE
    USE CHECK_MEMORY
    USE TABLE_FUNCTIONS
    USE Lateral_Integration_Utilities
    USE MODIFIED_FUNCTIONS_MODULE
    USE GLOBE_1D_MODULE
    USE SECS_MODULE
    USE SHS_SOURCE_MODULE
    USE SPH_MT_MODULE
    USE CARTESIAN_DATA_TYPES
    USE CARTESIAN_OPERATORS_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    USE ALIGNED_MEMORY_MANAGER

    IMPLICIT NONE
    PRIVATE

    INTERFACE CALCULATE_RHS_FOR_IE_SHS_SRC
        MODULE PROCEDURE CALCULATE_RHS_FOR_IE_BY_SH_COEFFS
        MODULE PROCEDURE CALCULATE_RHS_FOR_IE_SHS_SRC_CART
    ENDINTERFACE
    INTERFACE CALCULATE_RHS_FOR_IE_SECS_SRC
        MODULE PROCEDURE CALCULATE_RHS_FOR_IE_SECS_SRC_SPH
        MODULE PROCEDURE CALCULATE_RHS_FOR_IE_SECS_SRC_CART
    ENDINTERFACE
    
    INTERFACE CALCULATE_RHS_FOR_IE_SPH_MT_SRC
        MODULE PROCEDURE CALCULATE_RHS_FOR_IE_SPH_MT_SRC_SPH
        MODULE PROCEDURE CALCULATE_RHS_FOR_IE_SPH_MT_SRC_CART
    ENDINTERFACE
    
    INTERFACE CALCULATE_EM_FIELDS_FOR_SHS_1D
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SHS_1D_GRID
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SHS_1D_SITE_WISE
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SHS_1D_SITE_WISE_1
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SHS_1D_CART
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SHS_1D_CART_5
    ENDINTERFACE 

    INTERFACE CALCULATE_EM_FIELDS_FOR_SECS_1D
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SECS_1D_GRID
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SECS_1D_SITE_WISE
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SECS_1D_SITE_WISE_1
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SECS_1D_CART
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SECS_1D_CART_5
    ENDINTERFACE 

    INTERFACE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_GRID
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_SITE_WISE
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_SITE_WISE_1
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_CART
        MODULE PROCEDURE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_CART_5
    ENDINTERFACE 
    

    PUBLIC :: EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D
    PUBLIC :: EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D_SITE_WISE
    PUBLIC :: CALCULATE_RHS_FOR_IE_BY_SH_COEFFS

    PUBLIC :: CALCULATE_EM_FIELDS_FOR_SECS_1D
    PUBLIC :: CALCULATE_RHS_FOR_IE_SECS_SRC
    
    PUBLIC :: CALCULATE_EM_FIELDS_FOR_SHS_1D
    PUBLIC :: CALCULATE_RHS_FOR_IE_SHS_SRC
    
    PUBLIC :: SCALARS_FOR_TIPPERS_S2A
    PUBLIC :: SCALARS_FOR_TIPPERS_S2O
    PUBLIC :: CALCULATE_RHS_FOR_IE_TIPPERS_SRC
    PUBLIC :: CALCULATE_EM_FIELDS_FOR_SPH_TIPPERS_SRC

    PUBLIC :: CALCULATE_EM_FIELDS_FOR_SPH_MT_1D
    PUBLIC :: CALCULATE_RHS_FOR_IE_SPH_MT_SRC

    PUBLIC :: GET_MODEL_RADIUS
CONTAINS

    SUBROUTINE EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(bkg,  Nr, external_coeffs, theta_s, phi_s, E, H) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        INTEGER, INTENT(IN) ::   Nr
        COMPLEX(DP), INTENT(IN) :: external_coeffs(:, :)
        REAL(DP) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: E( SIZE(theta_s), E_THETA:E_R, SIZE(phi_s) )
        COMPLEX(DP), INTENT(OUT) :: H( SIZE(theta_s), H_THETA:H_R, SIZE(phi_s) )

        COMPLEX(DP), ALLOCATABLE :: tot_coeffs(:,:,: )
        INTEGER:: N
        N=SIZE(external_coeffs, 2)
        ALLOCATE(tot_coeffs(-N: N, 1:N, 1:3 ))
        CALL GET_TOTAL_EM_COEFFS(bkg, N, N,  Nr, external_coeffs, tot_coeffs )
        IF (SIZE(E)>SIZE(theta_s)*N**2) THEN
            CALL GET_FIELDS_BY_COEFFICIENTS(N,theta_s, phi_s, tot_coeffs, E, H)
        ELSE
            CALL GET_FIELDS_BY_COEFFICIENTS_MEM_OPT(N, N, theta_s, phi_s, tot_coeffs, E, H) 
        ENDIF

        H=H*bkg%MainSphereRadius 
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SECS_1D_GRID(bkg, r,  SECS_src, theta_s, phi_s, E, H) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        REAL(DP), INTENT(IN) :: r
        TYPE(SECS_SOURCE_TYPE), TARGET, INTENT(IN) :: SECS_src
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: E( SIZE(theta_s), E_THETA:E_R, SIZE(phi_s) )
        COMPLEX(DP), INTENT(OUT) :: H( SIZE(theta_s), H_THETA:H_R, SIZE(phi_s) )
        TYPE(SECS_1D_DATA_SCALARS), TARGET :: SECS_1D_SC
        TYPE(SECS_1D_DATA), TARGET :: SECS_1D_SW
        CLASS(*), POINTER :: pSECS
        INTEGER ::   I_t, I_p, Nrecv
        REAL(DP) ::  d1(1)
        
        d1(1)=GET_MODEL_RADIUS(bkg)-r

        Nrecv=SIZE(E)
        IF (USE_SCALARS_FOR_SECS(SECS_src, Nrecv)) THEN
            CALL PREPARE_SECS_SCALARS_EH(d1, bkg, SECS_src, SECS_1D_SC)
            pSECS=>SECS_1D_SC
        ELSE
            CALL PREPARE_SECS_1D_DATA_EH(d1, bkg, SECS_src, SECS_1D_SW)
            pSECS=>SECS_1D_SW
        ENDIF

        DO I_p=1, SIZE(phi_s)
            DO I_t=1, SIZE(theta_s)
                CALL CALCULATE_E_FIELD_SECS_WRP(theta_s(I_t), &
                    phi_s(I_p), r, pSECS, E(I_t, :,  I_p))
                CALL CALCULATE_H_FIELD_SECS_WRP(theta_s(I_t), &
                    phi_s(I_p), r, pSECS, H(I_t, :,  I_p))
            ENDDO
        ENDDO
        H=H*bkg%MainSphereRadius !??? 
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SECS_1D_SITE_WISE_1( r, bkg, SECS_src, theta_s, phi_s, E, H) 
        REAL(DP), INTENT(IN) :: r
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SECS_SOURCE_TYPE), TARGET, INTENT(IN) :: SECS_src
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: E( :,: )
        COMPLEX(DP), INTENT(OUT) :: H( :,: )
        REAL(DP) :: d(1)
        d=GET_MODEL_RADIUS(bkg)-r
        CALL CALCULATE_EM_FIELDS_FOR_SECS_1D_SITE_WISE(SIZE(phi_s), d, bkg, SECS_src, &
            theta_s, phi_s, E, H) 
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SECS_1D_SITE_WISE(Ns, d, bkg, SECS_src, theta_s, phi_s, E, H) 
        INTEGER, INTENT(IN) :: Ns
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SECS_SOURCE_TYPE), TARGET, INTENT(IN) :: SECS_src
        REAL(DP), INTENT(IN) :: theta_s(Ns, SIZE(d)), phi_s(Ns, SIZE(d))
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R, 1:SIZE(phi_s), SIZE(d) )
        COMPLEX(DP), INTENT(OUT) :: H( H_THETA:H_R, 1:SIZE(phi_s), SIZE(d) )
        TYPE(SECS_1D_DATA_SCALARS), TARGET :: SECS_1D_SC
        TYPE(SECS_1D_DATA), TARGET :: SECS_1D_SW
        CLASS(*), POINTER :: pSECS
        INTEGER ::   I_d, I_s, Nrecv
        REAL(DP)  :: r, r0

        Nrecv=SIZE(phi_s)
        IF (USE_SCALARS_FOR_SECS(SECS_src, Nrecv)) THEN
            CALL PREPARE_SECS_SCALARS_EH(d, bkg, SECS_src, SECS_1D_SC)
            pSECS=>SECS_1D_SC
        ELSE
            CALL PREPARE_SECS_1D_DATA_EH(d, bkg, SECS_src, SECS_1D_SW)
            pSECS=>SECS_1D_SW
        ENDIF

        r0=GET_MODEL_RADIUS(bkg)
        DO I_d=1, SIZE(d)
            r=r0-d(I_d)
            DO I_s=1, SIZE(theta_s)
                CALL CALCULATE_E_FIELD_SECS_WRP(theta_s(I_s, I_d), &
                    phi_s(I_s, I_d), r, pSECS, E(:, I_s, I_d))
                CALL CALCULATE_H_FIELD_SECS_WRP(theta_s(I_s, I_d), &
                    phi_s(I_s, I_d), r, pSECS, H(:, I_s, I_d))
            ENDDO
        ENDDO

        H=H*bkg%MainSphereRadius !??? 
    ENDSUBROUTINE
    
    SUBROUTINE PREPARE_SHS_1D_DATA_EH(d, bkg, ext_coeffs, SHS_1D) 
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        COMPLEX(DP), TARGET, INTENT(IN) :: ext_coeffs(:, :)
        COMPLEX(DP), ALLOCATABLE :: qt_coeffs(:,:,:,:)
        TYPE(SHS_1D_DATA), INTENT(OUT) :: SHS_1D
        INTEGER ::   N, M
        N=SIZE(ext_coeffs, 2)
        M=SIZE(d)
        SHS_1D%r_m=GET_MODEL_RADIUS(bkg)
        ALLOCATE(SHS_1D%z(M))
        SHS_1D%z=d
        ALLOCATE(qt_coeffs(0:0, 1:N, 1:3, M))
        CALL GET_Q_TOTAL_COEFFS_AT_MANY_DEPTHS(bkg, N, 0, SHS_1D%z, qt_coeffs)
        CALL PREPARE_COEFFS_FOR_E_BY_SHS(N, M, qt_coeffs, ext_coeffs, SHS_1D)
        CALL PREPARE_COEFFS_FOR_H_BY_SHS(N, M, qt_coeffs, ext_coeffs, SHS_1D)
        DEALLOCATE(qt_coeffs)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_SECS_1D_DATA_EH(d, bkg, SECS_src, SECS_1D) 
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SECS_SOURCE_TYPE), TARGET, INTENT(IN) :: SECS_src
        COMPLEX(DP), ALLOCATABLE :: qt_coeffs(:,:,:,:)
        TYPE(SECS_1D_DATA), INTENT(OUT) :: SECS_1D
        INTEGER ::   N, M
        N=SECS_src%N
        M=SIZE(d)
        SECS_1D%r_m=GET_MODEL_RADIUS(bkg)
        ALLOCATE(SECS_1D%z(M))
        SECS_1D%z=d
        ALLOCATE(qt_coeffs(0:0, 1:N, 1:3, M))
        CALL GET_Q_TOTAL_COEFFS_AT_MANY_DEPTHS(bkg, N, 0, SECS_1D%z, qt_coeffs)
        SECS_1D%SECS_src=>SECS_src
        CALL QT_TO_SECS_TOT_COEFFS_FOR_E(N, M, qt_coeffs, SECS_1D)
        CALL QT_TO_SECS_TOT_COEFFS_FOR_H(N, M, qt_coeffs, SECS_1D)
        DEALLOCATE(qt_coeffs)
    ENDSUBROUTINE
    
    SUBROUTINE PREPARE_SECS_SCALARS_EH(d, bkg, SECS_src, SECS_1D) 
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SECS_SOURCE_TYPE), TARGET, INTENT(IN) :: SECS_src
        COMPLEX(DP), ALLOCATABLE :: qt_coeffs(:,:,:,:)
        TYPE(SECS_1D_DATA_SCALARS), INTENT(OUT) :: SECS_1D
        INTEGER ::   N, M
        N=SECS_src%N
        M=SIZE(d)
        SECS_1D%r_m=GET_MODEL_RADIUS(bkg)
        ALLOCATE(SECS_1D%z(M))
        SECS_1D%z=d
        ALLOCATE(qt_coeffs(0:0, 1:N, 1:3, M))
        CALL GET_Q_TOTAL_COEFFS_AT_MANY_DEPTHS(bkg, N, 0, SECS_1D%z, qt_coeffs)
        SECS_1D%SECS_src=>SECS_src
        CALL QT_TO_SECS_SCALARS_FOR_E(N, M, qt_coeffs, SECS_1D)
        CALL QT_TO_SECS_SCALARS_FOR_H( N, M, qt_coeffs, SECS_1D)
        DEALLOCATE(qt_coeffs)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SECS_1D_CART_5(PROJ, bkg, SECS_src, x, y, d, E, H) 
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SECS_SOURCE_TYPE), TARGET, INTENT(IN) :: SECS_src
        REAL(DP), INTENT(IN) :: x(:,:,:,:), y(:,:,:,:)
        COMPLEX(DP), INTENT(OUT) :: E(:,:,:,:,: )
        COMPLEX(DP), INTENT(OUT) :: H(:,:,:,:,: )
        INTEGER :: Ns
        Ns=SIZE(x)/SIZE(d)
        CALL CALCULATE_EM_FIELDS_FOR_SECS_1D_CART(PROJ, Ns, bkg, SECS_src, x, y, d, E, H) 
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SECS_1D_CART(PROJ, Ns, bkg, SECS_src, x, y, d, E, H) 
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        INTEGER, INTENT(IN) :: Ns
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SECS_SOURCE_TYPE), TARGET, INTENT(IN) :: SECS_src
        REAL(DP), INTENT(IN) :: x(Ns, SIZE(d)), y(Ns, SIZE(d))
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R, Ns, SIZE(d) )
        COMPLEX(DP), INTENT(OUT) :: H( H_THETA:H_R, Ns, SIZE(d) )
        TYPE(SECS_1D_DATA_SCALARS), TARGET :: SECS_1D_SC
        TYPE(SECS_1D_DATA), TARGET :: SECS_1D_SW
        CLASS(*), POINTER :: p
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_SECS_E
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_SECS_H
        INTEGER ::    I_d, I_s

        IF (USE_SCALARS_FOR_SECS(SECS_src, Ns)) THEN
            CALL PREPARE_SECS_SCALARS_EH(d, bkg, SECS_src, SECS_1D_SC)
            p=>SECS_1D_SC
        ELSE
            CALL PREPARE_SECS_1D_DATA_EH(d, bkg, SECS_src, SECS_1D_SW)
            p=>SECS_1D_SW
        ENDIF
        p_calc_SECS_E=>CALCULATE_E_FIELD_SECS_WRP
        p_calc_SECS_H=>CALCULATE_H_FIELD_SECS_WRP

        DO I_d=1, SIZE(d)
            DO I_s=1, Ns
                CALL CALCULATE_FIELD_FOR_SITE_CART(PROJ, &
                    x(I_s, I_d), y(I_s, I_d), d(I_d), &
                    p_calc_SECS_E, p, E(:, I_s, I_d))
                CALL CALCULATE_FIELD_FOR_SITE_CART(PROJ, &
                    x(I_s, I_d), y(I_s, I_d), d(I_d), &
                    p_calc_SECS_H, p, H(:, I_s, I_d))
            ENDDO
        ENDDO
        H=H*bkg%MainSphereRadius !??? 
    ENDSUBROUTINE

    FUNCTION USE_SCALARS_FOR_SECS(SECS_src, Nrecv)  RESULT(RES)
        TYPE(SECS_SOURCE_TYPE),  INTENT(IN) :: SECS_src
        INTEGER, INTENT(IN), OPTIONAL :: Nrecv
        LOGICAL :: RES
        INTEGER, PARAMETER :: SC_TH=200
        RES= SIZE(SECS_src%Sf) > SC_TH
        RES= RES .OR. SECS_src%use_sc
        IF (PRESENT(Nrecv)) RES= RES .OR. Nrecv*SIZE(SECS_src%Sf) >SC_TH
    ENDFUNCTION

    SUBROUTINE EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D_SITE_WISE(bkg,  Nr, external_coeffs, theta_s, phi_s, E, H) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        INTEGER, INTENT(IN) ::   Nr
        COMPLEX(DP), INTENT(IN) :: external_coeffs(:, :)
        REAL(DP) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: E(  E_THETA:E_R, SIZE(theta_s))
        COMPLEX(DP), INTENT(OUT) :: H(  H_THETA:H_R, SIZE(theta_s))

        COMPLEX(DP), ALLOCATABLE :: tot_coeffs(:,:,: )
        INTEGER:: N
        N=SIZE(external_coeffs,2)
        ALLOCATE(tot_coeffs(-N: N, 1:N, 1:3 ))
        CALL GET_TOTAL_EM_COEFFS(bkg, N, N,  Nr, external_coeffs, tot_coeffs )
        CALL GET_FIELDS_BY_COEFFICIENTS_SITE_WISE(N, N, theta_s, phi_s, tot_coeffs, E, H)
        H=H*bkg%MainSphereRadius 
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SHS_1D_GRID(bkg, r,  external_coeffs, theta_s, phi_s, E, H) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        REAL(DP), INTENT(IN) :: r
        COMPLEX(DP), TARGET, INTENT(IN) :: external_coeffs(:, :)
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: E( SIZE(theta_s), E_THETA:E_R, SIZE(phi_s) )
        COMPLEX(DP), INTENT(OUT) :: H( SIZE(theta_s), H_THETA:H_R, SIZE(phi_s) )
        INTEGER :: L_obs

        L_obs=GET_OBS_LAYER_INDEX(r, bkg%r)+1
        CALL EM_FIELDS_FOR_SPHERICAL_HARMONICS_1D(bkg,  L_obs, &
            external_coeffs, theta_s, phi_s, E, H) 

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SHS_1D_SITE_WISE_1( r, bkg, ext_coeffs, &
            theta_s, phi_s, E, H) 
        REAL(DP), INTENT(IN) :: r
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        COMPLEX(DP), TARGET, INTENT(IN) :: ext_coeffs(:, :)
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: E( :, : )
        COMPLEX(DP), INTENT(OUT) :: H( :, : )

        REAL(DP) :: d(1)
        d=GET_MODEL_RADIUS(bkg)-r
        CALL CALCULATE_EM_FIELDS_FOR_SHS_1D_SITE_WISE(SIZE(phi_s), d, bkg, ext_coeffs, &
            theta_s, phi_s, E, H) 
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SHS_1D_SITE_WISE(Ns, d, bkg, ext_coeffs, theta_s, phi_s, E, H) 
        INTEGER, INTENT(IN) :: Ns
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        COMPLEX(DP), TARGET, INTENT(IN) :: ext_coeffs(:, :)
        REAL(DP), INTENT(IN) :: theta_s(Ns, SIZE(d)), phi_s(Ns, SIZE(d))
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R, 1:SIZE(phi_s), SIZE(d) )
        COMPLEX(DP), INTENT(OUT) :: H( H_THETA:H_R, 1:SIZE(phi_s), SIZE(d) )
        TYPE(SHS_1D_DATA), TARGET :: SHS_1D
        CLASS(*), POINTER :: pSHS
        INTEGER ::   I_d, I_s, Nrecv
        REAL(DP)  :: r, r0

        Nrecv=SIZE(phi_s)
        CALL PREPARE_SHS_1D_DATA_EH(d, bkg, ext_coeffs, SHS_1D)
        pSHS=>SHS_1D

        r0=GET_MODEL_RADIUS(bkg)
        DO I_d=1, SIZE(d)
            r=r0-d(I_d)
            DO I_s=1, SIZE(theta_s)
                CALL CALCULATE_E_FIELD_BY_SHS_WRP(theta_s(I_s, I_d), &
                    phi_s(I_s, I_d), r, pSHS, E(:, I_s, I_d))
                CALL CALCULATE_H_FIELD_BY_SHS_WRP(theta_s(I_s, I_d), &
                    phi_s(I_s, I_d), r, pSHS, H(:, I_s, I_d))
            ENDDO
        ENDDO

        H=H*bkg%MainSphereRadius !??? 
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SHS_1D_CART_5(PROJ, bkg, ext_coeffs, x, y, d, E, H) 
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        COMPLEX(DP),  INTENT(IN) :: ext_coeffs(:, :)
        REAL(DP), INTENT(IN) :: x(:,:,:,:), y(:,:,:,:)
        COMPLEX(DP), INTENT(OUT) :: E(:,:,:,:,: )
        COMPLEX(DP), INTENT(OUT) :: H(:,:,:,:,: )
        INTEGER :: Ns
        Ns=SIZE(x)/SIZE(d)
        CALL CALCULATE_EM_FIELDS_FOR_SHS_1D_CART(PROJ, Ns, bkg, ext_coeffs, x, y, d, E, H) 
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SHS_1D_CART(PROJ, Ns, bkg, ext_coeffs, x, y, d, E, H) 
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        INTEGER, INTENT(IN) :: Ns
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        COMPLEX(DP), TARGET,  INTENT(IN) :: ext_coeffs(:, :)
        REAL(DP), INTENT(IN) :: x(Ns, SIZE(d)), y(Ns, SIZE(d))
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R, Ns, SIZE(d) )
        COMPLEX(DP), INTENT(OUT) :: H( H_THETA:H_R, Ns, SIZE(d) )
        TYPE(SHS_1D_DATA), TARGET :: SHS_1D
        CLASS(*), POINTER :: p
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_SHS_E
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_SHS_H
        INTEGER ::    I_d, I_s

        CALL PREPARE_SHS_1D_DATA_EH(d, bkg, ext_coeffs, SHS_1D)
        p=>SHS_1D
        
        p_calc_SHS_E=>CALCULATE_E_FIELD_BY_SHS_WRP
        p_calc_SHS_H=>CALCULATE_H_FIELD_BY_SHS_WRP

        DO I_d=1, SIZE(d)
            DO I_s=1, Ns
                CALL CALCULATE_FIELD_FOR_SITE_CART(PROJ, &
                    x(I_s, I_d), y(I_s, I_d), d(I_d), &
                    p_calc_SHS_E, p, E(:, I_s, I_d))
                CALL CALCULATE_FIELD_FOR_SITE_CART(PROJ, &
                    x(I_s, I_d), y(I_s, I_d), d(I_d), &
                    p_calc_SHS_H, p, H(:, I_s, I_d))
            ENDDO
        ENDDO
        H=H*bkg%MainSphereRadius !??? 
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_RHS_FOR_IE_BY_SH_COEFFS(bkg, Anomaly,   external_coeffs,  E_bkg_sph)
        USE GAUSS_INTEGRATION_MODULE
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        COMPLEX(DP), INTENT(IN) :: external_coeffs(:, :)
        COMPLEX(DP), INTENT(OUT) :: E_bkg_sph(Anomaly%Nr, Anomaly%Ntheta,&
            &E_THETA:E_R,Anomaly%Nphi_loc(1):Anomaly%Nphi_loc(2))

        COMPLEX(DP), ALLOCATABLE :: tot_coeffs(:,:,:)
        INTEGER ::   N
        N=SIZE(external_coeffs,2)
        ALLOCATE(tot_coeffs(Anomaly%Nr, -N: N, 1:N ))
        CALL GET_RADIAL_AVERAGED_E_COEFFS(bkg, Anomaly, N, N,  external_coeffs, tot_coeffs)
        CALL GET_SHS_E_FIELD_LAT_INTEGRALS(Anomaly%Nr,  N, Anomaly%dphi, Anomaly%phi0, &
            Anomaly%Nphi_loc, Anomaly%thetas,tot_coeffs, E_bkg_sph)

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_RHS_FOR_IE_SECS_SRC_SPH(bkg, Anomaly, SECS_src,  E_out)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(SECS_SOURCE_TYPE), INTENT(IN) :: SECS_src
        COMPLEX(DP), INTENT(OUT) :: E_out(Anomaly%Nr, Anomaly%Ntheta,&
            &E_THETA:E_R,Anomaly%Nphi_loc(1):Anomaly%Nphi_loc(2))

        COMPLEX(DP), ALLOCATABLE :: qt_coeffs(:,:,:)
        INTEGER ::   N
        N=SECS_src%N
        ALLOCATE(qt_coeffs(Anomaly%Nr, 0:0, 1:N ))
        CALL GET_RADIAL_AVERAGED_QT_LT_FOR_E(bkg, Anomaly, N, 0, qt_coeffs)
        CALL GET_SECS_E_FIELD_LAT_INTEGRALS_SPH_SC(Anomaly%Nr,  N, Anomaly%dphi, Anomaly%phi0, &
            Anomaly%Nphi_loc, Anomaly%thetas, qt_coeffs, SECS_src, E_out)

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_SITE_WISE_1( r, bkg, SPH_MT, theta_s, phi_s, E, H) 
        REAL(DP), INTENT(IN) :: r
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(INOUT) :: SPH_MT
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: E( :,: )
        COMPLEX(DP), INTENT(OUT) :: H( :,: )
        REAL(DP) :: d(1)
        d=GET_MODEL_RADIUS(bkg)-r
        CALL CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_SITE_WISE(SIZE(phi_s), d, bkg, SPH_MT,&
             theta_s, phi_s, E, H)
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_SITE_WISE(Ns, d, bkg, SPH_MT, theta_s, phi_s, E, H) 
        INTEGER, INTENT(IN) :: Ns
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(INOUT) :: SPH_MT
        REAL(DP), INTENT(IN) :: theta_s(Ns, SIZE(d)), phi_s(Ns, SIZE(d))
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R, 1:SIZE(phi_s), SIZE(d) )
        COMPLEX(DP), INTENT(OUT) :: H( H_THETA:H_R, 1:SIZE(phi_s), SIZE(d) )
        INTEGER ::   I_d, I_s, Nrecv
        REAL(DP)  :: r, r0

        Nrecv=SIZE(phi_s)
        CALL PREPARE_SPH_MT_SCALARS(d, bkg, .FALSE., SPH_MT)
        r0=SPH_MT%r_m
        DO I_d=1, SIZE(d)
            r=r0-d(I_d)
            DO I_s=1, SIZE(theta_s)
                CALL CALCULATE_EH_FIELD_FOR_SPH_MT_SRC(theta_s(I_s, I_d), &
                    phi_s(I_s, I_d), r, SPH_MT, E(:, I_s, I_d), H(:, I_s, I_d))
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_GRID(bkg, r, SPH_MT,   theta_s, phi_s, E, H) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        REAL(DP), INTENT(IN) :: r
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(INOUT) :: SPH_MT
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: E( SIZE(theta_s), E_THETA:E_R, SIZE(phi_s) )
        COMPLEX(DP), INTENT(OUT) :: H( SIZE(theta_s), H_THETA:H_R, SIZE(phi_s) )
        INTEGER ::   I_t, I_p, Nrecv
        REAL(DP) ::  d1(1)
        
        d1(1)=GET_MODEL_RADIUS(bkg)-r

        Nrecv=SIZE(E)

        CALL PREPARE_SPH_MT_SCALARS(d1, bkg,  .FALSE., SPH_MT)
        DO I_p=1, SIZE(phi_s)
            DO I_t=1, SIZE(theta_s)
                CALL CALCULATE_EH_FIELD_FOR_SPH_MT_SRC(theta_s(I_t), &
                    phi_s(I_p), r, SPH_MT, E(I_t, :, I_p), H(I_t,:, I_p))
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_CART_5(PROJ, bkg, SPH_MT, x, y, d, E, H) 
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(INOUT) :: SPH_MT
        REAL(DP), INTENT(IN) :: x(:,:,:,:), y(:,:,:,:)
        COMPLEX(DP), INTENT(OUT) :: E(:,:,:,:,: )
        COMPLEX(DP), INTENT(OUT) :: H(:,:,:,:,: )
        INTEGER :: Ns
        Ns=SIZE(x)/SIZE(d)
        CALL CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_CART(PROJ, Ns, bkg, SPH_MT, x, y, d, E, H) 
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SPH_MT_1D_CART(PROJ, Ns, bkg, SPH_MT, x, y, d, E, H) 
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        INTEGER, INTENT(IN) :: Ns
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_MT_1D_DATA_SCALARS), TARGET, INTENT(INOUT) :: SPH_MT
        REAL(DP), INTENT(IN) :: d(:)
        REAL(DP), INTENT(IN) :: x(Ns, SIZE(d)), y(Ns, SIZE(d))
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R, Ns, SIZE(d) )
        COMPLEX(DP), INTENT(OUT) :: H( H_THETA:H_R, Ns, SIZE(d) )
        CLASS(*), POINTER :: p
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_SPH_MT_E
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_SPH_MT_H
        INTEGER ::    I_d, I_s

        CALL PREPARE_SPH_MT_SCALARS(d, bkg,  .FALSE., SPH_MT)

        p_calc_SPH_MT_E=>CALCULATE_E_FIELD_SPH_MT_WRP
        p_calc_SPH_MT_H=>CALCULATE_H_FIELD_SPH_MT_WRP
        p=>SPH_MT
        DO I_d=1, SIZE(d)
            DO I_s=1, Ns
                CALL CALCULATE_FIELD_FOR_SITE_CART(PROJ, &
                    x(I_s, I_d), y(I_s, I_d), d(I_d), &
                    p_calc_SPH_MT_E, p, E(:, I_s, I_d))
                CALL CALCULATE_FIELD_FOR_SITE_CART(PROJ, &
                    x(I_s, I_d), y(I_s, I_d), d(I_d), &
                    p_calc_SPH_MT_H, p, H(:, I_s, I_d))
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_RHS_FOR_IE_SPH_MT_SRC_SPH(bkg, Anomaly, SPH_MT,  E_out)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(INOUT) :: SPH_MT
        COMPLEX(DP), INTENT(OUT) :: E_out(Anomaly%Nr, Anomaly%Ntheta,&
            &E_THETA:E_R,Anomaly%Nphi_loc(1):Anomaly%Nphi_loc(2))
        COMPLEX(DP), POINTER  :: qt_coeffs(:,:,:,:)
        COMPLEX(DP), POINTER :: p_tmp(:)
        INTEGER ::N2(2), L
        TYPE(BACKGROUND_TYPE)    :: bkg2
        REAL(DP) ::w1, w2
        N2=GET_SUB_ARRAY_INDEXES(SPH_MT%N, SPH_MT%mpi)
        CALL PREPARE_SPH_MT_LAYERS_WT(bkg,  SPH_MT, w1, w2)
        L=Anomaly%Nr*(N2(2)-N2(1)+1)*2*2
        CALL ALLOCATE_GEMMIE_BUFFER(L, p_tmp) 
        qt_coeffs(1:Anomaly%Nr, N2(1):N2(2), 1:2, 1:2)=>p_tmp
        CALL ADD_EXTERNAL_LAYER_TO_BACKGROUND(bkg, SPH_MT%h1, SPH_MT%sig_air, bkg2)
        CALL GET_RADIAL_AVERAGED_QT_LP_RL_FOR_E(bkg2, Anomaly, SPH_MT%N, &
            SPH_MT%mpi, qt_coeffs(:,:,:,1))
        
        CALL ADD_EXTERNAL_LAYER_TO_BACKGROUND(bkg, SPH_MT%h2, SPH_MT%sig_air, bkg2)
        CALL GET_RADIAL_AVERAGED_QT_LP_RL_FOR_E(bkg2, Anomaly, SPH_MT%N, &
            SPH_MT%mpi, qt_coeffs(:,:,:,2))
        qt_coeffs(:,:,:,1)=qt_coeffs(:,:,:,1)*w1+qt_coeffs(:,:,:,1)*w2

        CALL CALCULATE_MT_SPH_E_FIELD_LAT_INTEGRALS(Anomaly%Nr, SPH_MT%N, &
           Anomaly%dphi, Anomaly%phi0, Anomaly%Nphi_loc, Anomaly%thetas, &
          qt_coeffs(:,:,:,1), SPH_MT, E_out)
      CALL FREE_GEMMIE_BUFFER(p_tmp)
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_RHS_FOR_IE_SECS_SRC_CART(bkg, Anomaly, PROJ, SECS_src,  E_out)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        TYPE(SECS_SOURCE_TYPE), TARGET, INTENT(IN) :: SECS_src
        COMPLEX(DP), INTENT(OUT) :: E_out(:,:,:,:,:,:,:)

        COMPLEX(DP), ALLOCATABLE :: qt_z(:,:,:,:)
        REAL(DP), ALLOCATABLE ::  W(:)
        TYPE(SECS_1D_DATA), TARGET :: SECS_1D_SW
        TYPE(SECS_1D_DATA_SCALARS), TARGET :: SECS_1D_SC
        CLASS(*), POINTER :: p
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_SECS
        INTEGER ::   N, M, Nrecv
        INTEGER :: Ng(3)
        N=SECS_src%N

        Ng(1)=MAX(Anomaly%Pz+2, 2)
        Ng(2)=MAX(Anomaly%Px+2, 2)
        Ng(3)=MAX(Anomaly%Py+2, 2)
        Nrecv=Ng(2)*Ng(3)*Anomaly%Nx*Anomaly%Ny
        IF (USE_SCALARS_FOR_SECS(SECS_src, Nrecv)) THEN
            SECS_1D_SC%SECS_src=>SECS_src
            SECS_1D_SC%r_m=GET_MODEL_RADIUS(bkg)
            CALL GET_QT_AT_GAUSS_NODES(bkg, Ng(1), Anomaly%z, N, 0, qt_z, &
                SECS_1D_SC%z, W)
            M=SIZE(SECS_1D_SC%z)
            CALL QT_TO_SECS_SCALARS_FOR_E(N, M, qt_z, SECS_1D_SC)
            p=>SECS_1D_SC
        ELSE
            SECS_1D_SW%SECS_src=>SECS_src
            SECS_1D_SW%r_m=GET_MODEL_RADIUS(bkg)
            CALL GET_QT_AT_GAUSS_NODES(bkg, Ng(1), Anomaly%z, N, 0, qt_z, &
                SECS_1D_SW%z, W)
            M=SIZE(SECS_1D_SW%z)
            CALL QT_TO_SECS_TOT_COEFFS_FOR_E(N, M, qt_z, SECS_1D_SW)
            p=>SECS_1D_SW
        ENDIF
        DEALLOCATE(qt_z)
        p_calc_SECS=>CALCULATE_E_FIELD_SECS_WRP
        CALL CALCULATE_EM_FIELD_POL_EXPANSION(Anomaly, PROJ, &
            p_calc_SECS, p, Ng, E_out)
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_RHS_FOR_IE_SHS_SRC_CART(bkg, Anomaly, PROJ, &
            external_coeffs,  E_out)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        COMPLEX(DP), INTENT(IN) :: external_coeffs(:,:)
        COMPLEX(DP), INTENT(OUT) :: E_out(:,:,:,:,:,:,:)

        COMPLEX(DP), ALLOCATABLE :: qt_z(:,:,:,:)
        REAL(DP), ALLOCATABLE ::  W(:)
        TYPE(SHS_1D_DATA), TARGET :: SHS_1D
        CLASS(*), POINTER :: p
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_SHS
        INTEGER ::   N, M, Nrecv
        INTEGER :: Ng(3)
        N=SIZE(external_coeffs, 2)
        Ng(1)=MAX(Anomaly%Pz+2, 2)
        Ng(2)=MAX(Anomaly%Px+2, 2)
        Ng(3)=MAX(Anomaly%Py+2, 2)
        Nrecv=Ng(2)*Ng(3)*Anomaly%Nx*Anomaly%Ny
        SHS_1D%r_m=GET_MODEL_RADIUS(bkg)
        CALL GET_QT_AT_GAUSS_NODES(bkg, Ng(1), Anomaly%z, N, 0, qt_z, &
            SHS_1D%z, W)
        M=SIZE(SHS_1D%z)

        CALL PREPARE_COEFFS_FOR_E_BY_SHS(N, M, qt_z,&
            external_coeffs, SHS_1D)
        p=>SHS_1D
        DEALLOCATE(qt_z)
        p_calc_SHS=>CALCULATE_E_FIELD_BY_SHS_WRP
        CALL CALCULATE_EM_FIELD_POL_EXPANSION(Anomaly, PROJ, &
            p_calc_SHS, p, Ng, E_out)
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_RHS_FOR_IE_SPH_MT_SRC_CART(bkg, Anomaly, PROJ,&
            SPH_MT,  E_out)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        TYPE(PROJ_SUB), INTENT(IN) :: PROJ
        TYPE(SPH_MT_1D_DATA_SCALARS), TARGET, INTENT(INOUT) :: SPH_MT
        COMPLEX(DP), INTENT(OUT) :: E_out(:,:,:,:,:,:,:)

        COMPLEX(DP), POINTER  :: pq(:)
        COMPLEX(DP), POINTER :: qt_z(:,:,:,:)
        REAL(DP), ALLOCATABLE ::  W(:)
        REAL(DP), POINTER :: pz(:)
        CLASS(*), POINTER :: p
        PROCEDURE(CALCULATE_EM_FIELD_SPH_SUB), POINTER :: p_calc_SPH_MT
        INTEGER ::    Nrecv
        INTEGER :: Ng(3)
        TYPE(BACKGROUND_TYPE) :: bkg2
        INTEGER :: N2(2), L
        REAL(DP) :: w1, w2

        CALL PREPARE_SPH_MT_LAYERS_WT(bkg,  SPH_MT, w1, w2) 


        N2=GET_SUB_ARRAY_INDEXES(SPH_MT%N, SPH_MT%mpi)
        Ng(1)=MAX(Anomaly%Pz+2, 2)
        Ng(2)=MAX(Anomaly%Px+2, 2)
        Ng(3)=MAX(Anomaly%Py+2, 2)
        Nrecv=Ng(2)*Ng(3)*Anomaly%Nx*Anomaly%Ny
        SPH_MT%r_m=GET_MODEL_RADIUS(bkg)
        L=(N2(2)-N2(1)+1)*(RC_H_RL-RC_E_LP+1)*Ng(1)*Anomaly%Nz*2
        CALL ALLOCATE_GEMMIE_BUFFER(L, pq)
        qt_z(  RC_E_LP:RC_H_RL, 1:Ng(1)*Anomaly%Nz, N2(1):N2(2), 1:2)=>pq
        
        CALL ALLOCATE_GEMMIE_BUFFER(Anomaly%Nz+1, pz)

        CALL ADD_EXTERNAL_LAYER_TO_BACKGROUND(bkg, SPH_MT%h1,&
            SPH_MT%sig_air, bkg2)
        pz=Anomaly%z+SPH_MT%h1
        CALL GET_QT_AT_GAUSS_NODES_ALL_CMP(bkg2, Ng(1), &
            pz, SPH_MT%N, SPH_MT%mpi, qt_z(:,:,:,1), SPH_MT%z, W)
        
        CALL ADD_EXTERNAL_LAYER_TO_BACKGROUND(bkg, SPH_MT%h2,&
            SPH_MT%sig_air, bkg2)
        pz=Anomaly%z+SPH_MT%h2

        CALL GET_QT_AT_GAUSS_NODES_ALL_CMP(bkg2, Ng(1), &
            pz, SPH_MT%N, SPH_MT%mpi, qt_z(:,:,:,2), SPH_MT%z, W)

        qt_z(:,:,:,1)=qt_z(:,:,:,1)*w1+qt_z(:,:,:,2)*w2

        CALL FREE_GEMMIE_BUFFER(pz)
        SPH_MT%z=SPH_MT%z-SPH_MT%h2
        CALL GET_SCALARS_FOR_SPH_MT_SRC(qt_z(:,:,:,1), SPH_MT, .TRUE.)
        CALL FREE_GEMMIE_BUFFER(pq)
        p=>SPH_MT
        p_calc_SPH_MT=>CALCULATE_E_FIELD_SPH_MT_WRP
        CALL CALCULATE_EM_FIELD_POL_EXPANSION(Anomaly, PROJ, &
            p_calc_SPH_MT, p, Ng, E_out)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_SPH_MT_SCALARS(d, bkg,  only_E, SPH_MT) 
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        LOGICAL, INTENT(IN) :: only_E
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(INOUT) :: SPH_MT
        COMPLEX(DP), POINTER  :: qt_coeffs(:,:,:,:)
        COMPLEX(DP), POINTER  :: p(:)
        TYPE(BACKGROUND_TYPE) :: bkg2
        INTEGER :: N2(2), L
        REAL(DP) :: w1, w2

        CALL PREPARE_SPH_MT_LAYERS_WT(bkg,  SPH_MT, w1, w2) 
        SPH_MT%r_m=GET_MODEL_RADIUS(bkg)
        IF (ALLOCATED(SPH_MT%z)) DEALLOCATE(SPH_MT%z)
        ALLOCATE(SPH_MT%z(SIZE(d)))


        N2=GET_SUB_ARRAY_INDEXES(SPH_MT%N, SPH_MT%mpi)
        L=(N2(2)-N2(1)+1)*(RC_H_RL-RC_E_LP+1)*SIZE(d)*2
        CALL ALLOCATE_GEMMIE_BUFFER(L, p)
        qt_coeffs(RC_E_LP:RC_H_RL, 1:SIZE(d), N2(1):N2(2),1:2)=>p

        CALL ADD_EXTERNAL_LAYER_TO_BACKGROUND(bkg, SPH_MT%h1, SPH_MT%sig_air, bkg2)
        SPH_MT%z=d+SPH_MT%h1
        CALL GET_ALL_FIELD_COEFFS_AT_MANY_DEPTHS(bkg2, &
            bkg%w/PI/R_TWO, SPH_MT%N, SPH_MT%z, SPH_MT%mpi, qt_coeffs(:,:,:,1))

        CALL ADD_EXTERNAL_LAYER_TO_BACKGROUND(bkg, SPH_MT%h2, SPH_MT%sig_air, bkg2)
        SPH_MT%z=d+SPH_MT%h2
        CALL GET_ALL_FIELD_COEFFS_AT_MANY_DEPTHS(bkg2, &
            bkg%w/PI/R_TWO, SPH_MT%N, SPH_MT%z, SPH_MT%mpi, qt_coeffs(:,:,:,2))

        qt_coeffs(:,:,:,1)=qt_coeffs(:,:,:,1)*w1+qt_coeffs(:,:,:,2)*w2

        SPH_MT%z=d
        CALL GET_SCALARS_FOR_SPH_MT_SRC(qt_coeffs(:,:,:, 1), SPH_MT, only_E)
        CALL FREE_GEMMIE_BUFFER(p)
    ENDSUBROUTINE

    SUBROUTINE PREPARE_SPH_MT_LAYERS_WT(bkg,  SPH_MT, w1, w2) 
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(INOUT) :: SPH_MT
        REAL(DP), INTENT(OUT) :: w1, w2
        COMPLEX(DP), POINTER  :: qt_coeffs(:,:,:)
        COMPLEX(DP), POINTER  :: p(:)
        TYPE(BACKGROUND_TYPE) :: bkg2
        INTEGER :: N2(2)
        INTEGER(C_INTPTR_T)::  L
        COMPLEX(DP) ::E1(E_THETA:E_R), H1(H_THETA:H_R)
        COMPLEX(DP) ::E2(E_THETA:E_R), H2(H_THETA:H_R)
        REAL(DP) :: d(1), theta0

        N2=GET_SUB_ARRAY_INDEXES(SPH_MT%N, SPH_MT%mpi)
        CALL ADD_EXTERNAL_LAYER_TO_BACKGROUND(bkg, SPH_MT%h1, SPH_MT%sig_air, bkg2)
        L=(N2(2)-N2(1)+1)*(RC_H_RL-RC_E_LP+1)
        CALL ALLOCATE_GEMMIE_BUFFER(L, p)
        qt_coeffs(  RC_E_LP:RC_H_RL, 1:1, N2(1):N2(2))=>p
        d=SPH_MT%h1
        CALL GET_ALL_FIELD_COEFFS_AT_MANY_DEPTHS(bkg2, &
            R_ZERO, SPH_MT%N, d, SPH_MT%mpi, qt_coeffs)

        theta0=PI/R_TWO
        CALL CALCULATE_EH_AT_THETA(qt_coeffs, theta0, SPH_MT, E1, H1)
        
        d=SPH_MT%h2
        CALL ADD_EXTERNAL_LAYER_TO_BACKGROUND(bkg, SPH_MT%h2, SPH_MT%sig_air, bkg2)
        CALL GET_ALL_FIELD_COEFFS_AT_MANY_DEPTHS(bkg2, &
            R_ZERO, SPH_MT%N, d, SPH_MT%mpi, qt_coeffs)

        CALL CALCULATE_EH_AT_THETA(qt_coeffs, theta0, SPH_MT, E2, H2)

        w2=REAL(E1(E_THETA)/(E1(E_THETA)*H2(H_PHI)-H1(H_PHI)*E2(E_THETA)), DP)
        w1=-w2*REAL(E2(E_THETA)/E1(E_THETA), DP)
        w1=w1*nT_to_Am
        w2=w2*nT_to_Am
        CALL FREE_GEMMIE_BUFFER(p)
    ENDSUBROUTINE


    
    SUBROUTINE PREPARE_SPH_MT_SCALARS_OLD(d, bkg,  only_E, SPH_MT) 
        REAL(DP), INTENT(IN) :: d(:)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        LOGICAL, INTENT(IN) :: only_E
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(INOUT) :: SPH_MT
        COMPLEX(DP), ALLOCATABLE :: qt_coeffs(:,:,:)
        INTEGER :: N2(2)
        SPH_MT%r_m=GET_MODEL_RADIUS(bkg)
        IF (ALLOCATED(SPH_MT%z)) DEALLOCATE(SPH_MT%z)
        ALLOCATE(SPH_MT%z(SIZE(d)))
        SPH_MT%z=d
        N2=GET_SUB_ARRAY_INDEXES(SPH_MT%N, SPH_MT%mpi)
        ALLOCATE(qt_coeffs(  RC_E_LP:RC_H_RL, SIZE(d), N2(1):N2(2)))
        CALL GET_ALL_FIELD_COEFFS_AT_MANY_DEPTHS(bkg, &
           bkg%w/PI/R_TWO, SPH_MT%N, d, SPH_MT%mpi, qt_coeffs)
        CALL GET_SCALARS_FOR_SPH_MT_SRC(qt_coeffs, SPH_MT, only_E)
    ENDSUBROUTINE

    FUNCTION GET_MODEL_RADIUS(bkg) RESULT(r)
        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        REAL(DP) :: r
        IF (bkg%normalized) THEN
            r=bkg%MainSphereRadius
        ELSE
            r=bkg%r(UBOUND(bkg%r,1))
        ENDIF
    ENDFUNCTION

    SUBROUTINE GET_FIELDS_BY_COEFFICIENTS(N,theta_s, phi_s, coeffs, E, H) 
        INTEGER, INTENT(IN) :: N
        REAL(DP), INTENT(IN) :: theta_s(:)
        REAL(DP), INTENT(IN) :: phi_s(:)
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:N, 1:N, 1:3 )
        COMPLEX(DP), INTENT(OUT) :: E(SIZE(theta_s), E_THETA:E_R, SIZE(phi_s)  )
        COMPLEX(DP), OPTIONAL, INTENT(OUT) :: H(SIZE(theta_s), H_THETA:H_R, SIZE(phi_s)  )
        REAL(DP), ALLOCATABLE :: PM(:, :, :)
        REAL(DP), ALLOCATABLE :: PD(:, :, :)
        REAL(DP) :: COS_THETAS(SIZE(theta_s)), SIN_THETAS(SIZE(theta_s))
        COMPLEX(DP) :: EXP_PHI(1:N)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi

        ALLOCATE(PM(SIZE(theta_s),0:N, 0:N))
        ALLOCATE(PD(SIZE(theta_s), 0:N, 0:N))
        COS_THETAS=COS(theta_s)
        SIN_THETAS=SIN(theta_s)
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(SIZE(theta_s),&
            N, COS_THETAS, SIN_THETAS,  PM, PD)
        E=C_ZERO
        IF (PRESENT(H)) H=C_ZERO
        DO I_phi=1, SIZE(phi_s)
            DO I_m=1, N
                EXP_PHI(I_m)=EXP(C_IONE*I_m*phi_s(I_phi))
            ENDDO
            DO I_theta=1, SIZE(theta_s)
                DO I_n=1,N

                    E(I_theta, E_PHI, I_phi)=&
                        E(I_theta, E_PHI, I_phi)+coeffs(0,I_n,1)*PD(I_theta, 0,I_n)

                    DO I_m=1, I_n

                        E(I_theta, E_THETA, I_phi)=E(I_theta, E_THETA, I_phi)&
                            -C_IONE*I_m*coeffs(I_m,I_n,1)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                            +C_IONE*I_m*coeffs(-I_m,I_n,1)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                        E(I_theta, E_PHI, I_phi)=E(I_theta, E_PHI, I_phi)&
                            +coeffs(I_m,I_n,1)*PD(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                            +coeffs(-I_m,I_n,1)*PD(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                    ENDDO
                ENDDO
            ENDDO
            IF (PRESENT(H)) THEN
                DO I_theta=1, SIZE(theta_s)
                    DO I_n=1,N


                        H(I_theta, H_THETA, I_phi)=&
                            H(I_theta, H_THETA, I_phi)-coeffs(0,I_n,2)*PD(I_theta, 0,I_n)

                        H(I_theta, H_R, I_phi)=&
                            H(I_theta, H_R, I_phi)-coeffs(0,I_n,3)*PM(I_theta, 0,I_n)
                        DO I_m=1, I_n


                            H(I_theta, H_THETA, I_phi)=H(I_theta, H_THETA, I_phi)&
                                -coeffs(I_m,I_n,2)*PD(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                                -coeffs(-I_m,I_n,2)*PD(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                            H(I_theta, H_PHI, I_phi)=H(I_theta, H_PHI, I_phi)&
                                -C_IONE*I_m*coeffs(I_m,I_n,2)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                                +C_IONE*I_m*coeffs(-I_m,I_n,2)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                            H(I_theta, H_R, I_phi)= H(I_theta, H_R, I_phi)&
                                -coeffs(I_m,I_n,3)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                                -coeffs(-I_m,I_n,3)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                        ENDDO
                    ENDDO
                ENDDO
            ENDIF
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_FIELDS_BY_COEFFICIENTS_MEM_OPT(N, N_m, theta_s, phi_s, coeffs, E, H) 
        INTEGER, INTENT(IN) :: N, N_m
        REAL(DP), INTENT(IN) :: theta_s(:)
        REAL(DP), INTENT(IN) :: phi_s(:)
        COMPLEX(DP), INTENT(IN) :: coeffs(-N_m:N_m, 1:N, 1:3 )
        COMPLEX(DP), INTENT(OUT) :: E(SIZE(theta_s), E_THETA:E_R, SIZE(phi_s)  )
        COMPLEX(DP), OPTIONAL, INTENT(OUT) :: H(SIZE(theta_s), H_THETA:H_R, SIZE(phi_s)  )
        REAL(DP), ALLOCATABLE :: PM(:, :)
        REAL(DP), ALLOCATABLE :: PD(:, :)
        REAL(DP) :: COS_THETAS(SIZE(theta_s)), SIN_THETAS(SIZE(theta_s))
        COMPLEX(DP), ALLOCATABLE :: EXP_PHI(:)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi

        COS_THETAS=COS(theta_s)
        SIN_THETAS=SIN(theta_s)
        ALLOCATE(PM(0:N, 0:N), PD(0:N, 0:N))
        ALLOCATE(EXP_PHI(1:N_m))
        E=C_ZERO
        IF (PRESENT(H)) H=C_ZERO
        DO I_phi=1, SIZE(phi_s)
            DO I_m=1, N_m
                EXP_PHI(I_m)=EXP(C_IONE*I_m*phi_s(I_phi))
            ENDDO
            DO I_theta=1, SIZE(theta_s)
                CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(&
                    N, COS_THETAS(I_theta), SIN_THETAS(I_theta),  PM, PD)
                DO I_n=1, N

                    E(I_theta, E_PHI, I_phi)=&
                        E(I_theta, E_PHI, I_phi)+coeffs(0,I_n,1)*PD(0,I_n)
                    IF (PRESENT(H)) THEN

                        H(I_theta, H_THETA, I_phi)=&
                            H(I_theta, H_THETA, I_phi)-coeffs(0,I_n,2)*PD(0, I_n)

                        H(I_theta, H_R, I_phi)=&
                            H(I_theta, H_R, I_phi)-coeffs(0,I_n,3)*PM(0, I_n)
                    ENDIF

                    DO I_m=1, MIN(I_n, N_m)

                        E(I_theta, E_THETA, I_phi)=E(I_theta, E_THETA, I_phi)&
                            -C_IONE*I_m*coeffs(I_m, I_n, 1)*PM(I_m, I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                            +C_IONE*I_m*coeffs(-I_m ,I_n, 1)*PM(I_m, I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                        E(I_theta, E_PHI, I_phi)=E(I_theta, E_PHI, I_phi)&
                            +coeffs(I_m, I_n, 1)*PD(I_m, I_n)*EXP_PHI(I_m)&
                            +coeffs(-I_m ,I_n, 1)*PD(I_m, I_n)*CONJG(EXP_PHI(I_m))

                        IF (PRESENT(H)) THEN

                            H(I_theta, H_THETA, I_phi)=H(I_theta, H_THETA, I_phi)&
                                -coeffs(I_m,I_n,2)*PD(I_m, I_n)*EXP_PHI(I_m)&
                                -coeffs(-I_m,I_n,2)*PD(I_m, I_n)*CONJG(EXP_PHI(I_m))

                            H(I_theta, H_PHI, I_phi)=H(I_theta, H_PHI, I_phi)&
                                -C_IONE*I_m*coeffs(I_m,I_n,2)*PM(I_m, I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                                +C_IONE*I_m*coeffs(-I_m,I_n,2)*PM(I_m, I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                            H(I_theta, H_R, I_phi)= H(I_theta, H_R, I_phi)&
                                -coeffs(I_m,I_n,3)*PM(I_m, I_n)*EXP_PHI(I_m)&
                                -coeffs(-I_m,I_n,3)*PM(I_m, I_n)*CONJG(EXP_PHI(I_m))

                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_FIELDS_BY_COEFFICIENTS_SITE_WISE(N, N_m, theta_s, phi_s, coeffs, E, H) 
        INTEGER, INTENT(IN) :: N, N_m
        REAL(DP), INTENT(IN) :: theta_s(:)
        REAL(DP), INTENT(IN) :: phi_s(:)
        COMPLEX(DP), INTENT(IN) :: coeffs(-N_m:N_m, 1:N, 1:3 )
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R, SIZE(theta_s))
        COMPLEX(DP), INTENT(OUT) :: H( H_THETA:H_R, SIZE(theta_s))
        REAL(DP) :: PM(SIZE(theta_s),0:N, 0:N)
        REAL(DP) :: PD(SIZE(theta_s), 0:N, 0:N)
        REAL(DP) :: COS_THETAS(SIZE(theta_s)), SIN_THETAS(SIZE(theta_s))
        COMPLEX(DP) :: EXP_PHI(1:N_m)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi

        COS_THETAS=COS(theta_s)
        SIN_THETAS=SIN(theta_s)
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(SIZE(theta_s),&
            N, COS_THETAS, SIN_THETAS,  PM, PD)
        E=C_ZERO
        H=C_ZERO
        !$OMP PARALLEL DEFAULT(SHARED), PRIVATE(I_phi, I_theta, I_m, I_n, &
        !$OMP & EXP_PHI)
        !$OMP DO SCHEDULE (DYNAMIC)
        DO I_phi=1, SIZE(phi_s)
            DO I_m=1, N_m
                EXP_PHI(I_m)=EXP(C_IONE*I_m*phi_s(I_phi))
            ENDDO
            I_theta=I_phi
            DO I_n=1, N

                E(E_PHI, I_theta )=&
                    E(E_PHI, I_theta )+coeffs(0,I_n,1)*PD(I_theta, 0,I_n)

                H(H_THETA, I_theta)=&
                    H( H_THETA, I_theta )-coeffs(0,I_n,2)*PD(I_theta, 0,I_n)

                H( H_R, I_theta)=&
                    H(H_R, I_theta)-coeffs(0,I_n,3)*PM(I_theta, 0,I_n)

                DO I_m=1, MIN(I_n, N_m)

                    E(E_THETA, I_theta)=E( E_THETA, I_theta)&
                        -C_IONE*I_m*coeffs(I_m,I_n,1)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                        +C_IONE*I_m*coeffs(-I_m,I_n,1)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                    E(E_PHI, I_theta)=E(E_PHI, I_theta)&
                        +coeffs(I_m,I_n,1)*PD(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                        +coeffs(-I_m,I_n,1)*PD(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                    H(H_THETA, I_theta)=H(H_THETA, I_theta)&
                        -coeffs(I_m,I_n,2)*PD(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                        -coeffs(-I_m,I_n,2)*PD(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                    H(H_PHI, I_theta)=H(H_PHI, I_theta)&
                        -C_IONE*I_m*coeffs(I_m,I_n,2)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)/SIN_THETAS(I_theta)&
                        +C_IONE*I_m*coeffs(-I_m,I_n,2)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))/SIN_THETAS(I_theta)

                    H(H_R, I_theta)= H(H_R, I_theta)&
                        -coeffs(I_m,I_n,3)*PM(I_theta, I_m,I_n)*EXP_PHI(I_m)&
                        -coeffs(-I_m,I_n,3)*PM(I_theta, I_m,I_n)*CONJG(EXP_PHI(I_m))

                ENDDO
            ENDDO
        ENDDO
        !$OMP ENDDO
        !$OMP ENDPARALLEL
    ENDSUBROUTINE


    SUBROUTINE GET_SHS_E_FIELD_LAT_INTEGRALS(Nr,  N, dphi, start_phi,  Nphi, theta_s, coeffs, E)
        USE GAUSS_INTEGRATION_MODULE 
        INTEGER, INTENT(IN) :: Nr, N
        REAL(DP), INTENT(IN) :: theta_s(0:)
        REAL(DP), INTENT(IN) :: dphi, start_phi
        INTEGER, INTENT(IN) :: Nphi(2)
        COMPLEX(DP), INTENT(IN) :: coeffs(Nr, -N:N, 1:N)
        COMPLEX(DP), INTENT(OUT) :: E(Nr, SIZE(theta_s)-1 , E_THETA:E_R, Nphi(1):Nphi(2)  )

        INTEGER, PARAMETER :: Ng=16
        REAL(DP), ALLOCATABLE :: PM(:, :, :)
        REAL(DP), ALLOCATABLE :: PD(:, :, :)
        REAL(DP) :: COS_THETAS(Ng), SIN_THETAS(Ng)
        REAL(DP) :: W(Ng), x(Ng)
        REAL(DP), ALLOCATABLE :: PM_INT(:, :)
        REAL(DP), ALLOCATABLE :: PD_INT(:, :)
        COMPLEX(DP) :: EXP_PHI(1:N, Nphi(1):Nphi(2))
        REAL(DP) :: dphi2, phi0
        REAL(DP) :: Stheta
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, J_n

        ALLOCATE(PM(Ng, 0:N, 0:N))
        ALLOCATE(PD(Ng, 0:N, 0:N))
        ALLOCATE(PM_INT(0:N, 0:N))
        ALLOCATE(PD_INT(0:N, 0:N))
        E=C_ZERO
        dphi2=dphi/R_TWO
        DO I_phi=Nphi(1), Nphi(2)
            phi0=dphi*(I_phi-0.5_DP)+start_phi
            DO I_m=1, N
                EXP_PHI(I_m, I_phi)=R_TWO*SIN(dphi2*I_m)*&
                    EXP(C_IONE*I_m*phi0)/I_m/dphi
            ENDDO

        ENDDO

        DO I_theta=1, SIZE(theta_s)-1
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(I_theta-1),&
                theta_s(I_theta), x, W)
            COS_THETAS=COS(x)
            SIN_THETAS=SIN(x)

            Stheta=R_TWO*SIN((theta_s(I_theta)-theta_s(I_theta-1))/R_TWO)*&
                SIN((theta_s(I_theta)+theta_s(I_theta-1))/R_TWO)

            CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(Ng,&
                N, COS_THETAS, SIN_THETAS,  PM, PD)
            DO I_n=0, N
                DO J_n=0, N
                    PM_INT(J_n, I_n)=SUM(PM(:,J_n, I_n)*W)/Stheta
                    PD_INT(J_n, I_n)=SUM(PD(:,J_n, I_n)*W*SIN_THETAS)/Stheta
                ENDDO
            ENDDO


            DO I_phi= Nphi(1), Nphi(2)
                DO I_n=1,N
                    E(:, I_theta, E_PHI, I_phi)=&
                        E(:, I_theta, E_PHI, I_phi)+coeffs(:,0,I_n)*PD_INT(0, I_n)

                    DO I_m=1, I_n

                        E(:, I_theta, E_THETA, I_phi)=E(:, I_theta, E_THETA, I_phi)&
                            -C_IONE*I_m*coeffs(:,I_m, I_n)*PM_INT(I_m, I_n)*EXP_PHI(I_m, I_phi)&
                            +C_IONE*I_m*coeffs(:,-I_m, I_n)*PM_INT(I_m, I_n)*CONJG(EXP_PHI(I_m, I_phi))

                        E(:, I_theta,E_PHI,  I_phi)=E(:, I_theta, E_PHI, I_phi)&
                            +coeffs(:, I_m, I_n)*PD_INT(I_m, I_n)*EXP_PHI(I_m, I_phi)&
                            +coeffs(:, -I_m, I_n)*PD_INT(I_m, I_n)*CONJG(EXP_PHI(I_m, I_phi))

                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE
    


    SUBROUTINE CALCULATE_RHS_FOR_IE_TIPPERS_SRC(run_data, I_src, SCALARS, E_bkg_sph)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE (GREEN_SCALARS_TABLE_TYPE), INTENT(IN) :: SCALARS
        COMPLEX(DP), INTENT(OUT) :: E_bkg_sph(:,:,:, &
            run_data%SPH_Anomaly%Nphi_loc(1):)

        REAL(DP) :: theta_p, phi_p
        COMPLEX(DP)::v(1, SIZE(E_bkg_sph,1))
        COMPLEX(DP) :: E_t(SIZE(E_bkg_sph,1))
        COMPLEX(DP) :: E_p(SIZE(E_bkg_sph,1))

        INTEGER, PARAMETER :: Ng=8
        REAL(DP) :: thetas(Ng), phis(Ng), Wt(Ng), Wp(Ng), W0, W1
        INTEGER :: Itheta, Iphi
        INTEGER :: Jphi, Jtheta
        INTEGER :: II(1)
        REAL(DP) :: sin_alpha2, sin_alpha(1), cos_alpha2
        REAL(DP) :: sin_beta, cos_beta
        REAL(DP) :: dtheta, stheta, func_corr

        theta_p=DEG2RAD(run_data%Sources(I_src)%Currents_Data%pole_theta)
        phi_p=DEG2RAD(run_data%Sources(I_src)%Currents_Data%pole_phi)

        ASSOCIATE(Nphi_loc=>run_data%SPH_Anomaly%Nphi_loc, Ntheta=>run_data%SPH_Anomaly%Ntheta, &
                theta_r=>run_data%SPH_Anomaly%thetas, phi_r=>run_data%SPH_Anomaly%phis, &
                dphi=>run_data%SPH_Anomaly%dphi)
            E_bkg_sph=C_ZERO
            DO Iphi=Nphi_loc(1), Nphi_loc(2)
                CALL GET_GAUSS_WEIGHTS_NODES(phi_r(Iphi-1),&
                    phi_r(Iphi), phis, Wp)
                DO Itheta=1, run_data%SPH_Anomaly%Ntheta
                    CALL GET_GAUSS_WEIGHTS_NODES(theta_r(Itheta-1),&
                        theta_r(Itheta), thetas, Wt)
                    Wt=Wt*SIN(thetas)
                    dtheta=(theta_r(Itheta)-theta_r(Itheta-1))/R_TWO
                    stheta=(theta_r(Itheta)+theta_r(Itheta-1))/R_TWO
                    W0=dphi*R_TWO*SIN(dtheta)*SIN(stheta)
                    DO Jphi=1, Ng
                        DO Jtheta=1,Ng
                            W1=Wt(Jtheta)*Wp(Jphi)/W0

                            CALL GET_SIN2_COS2(theta_p, thetas(Jtheta),&
                                phi_p, phis(Jphi), sin_alpha2, cos_alpha2)

                            func_corr=SIGN(R_ONE, cos_alpha2-sin_alpha2)
                            sin_alpha=SQRT(MIN(sin_alpha2, cos_alpha2))

                            II=GET_INTERVAL(sin_alpha, SCALARS%TABLE)
                            v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SCALARS%TF(1))


                            CALL GET_ROTATION_ANGLE_SCALED(theta_p, phi_p, thetas(Jtheta),&
                                phis(Jphi), sin_beta, cos_beta)

                            E_t=v(1,:)*cos_beta*W1
                            E_p=v(1,:)*sin_beta*W1

                            E_bkg_sph(:, Itheta, E_THETA, Iphi)= &
                                E_bkg_sph(:, Itheta, E_THETA, Iphi)+E_t

                            E_bkg_sph(:, Itheta, E_PHI, Iphi)= &
                                E_bkg_sph(:, Itheta, E_PHI, Iphi)+E_p

                            v=CALCULATE_FUNC_BY_TABLE(II, sin_alpha, SCALARS%TF(2))
                            E_bkg_sph(:, Itheta, E_R, Iphi)= &
                                E_bkg_sph(:, Itheta, E_R, Iphi)+v(1,:)*func_corr*W1
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        END ASSOCIATE
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SPH_TIPPERS_SRC(run_data, I_src, SCALARS, theta_recv, phi_recv, E, H)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE (GREEN_SCALARS_TABLE_TYPE), INTENT(IN) :: SCALARS
        REAL(DP), INTENT(IN) :: theta_recv(:)
        REAL(DP), INTENT(IN) :: phi_recv(:)
        COMPLEX(DP), INTENT(OUT) :: E(:, :, :)
        COMPLEX(DP), INTENT(OUT) :: H(:, :, :)
        REAL(DP) :: theta_p, phi_p
        INTEGER :: Itheta, Iphi

        theta_p=DEG2RAD(run_data%Sources(I_src)%Currents_Data%pole_theta)
        phi_p=DEG2RAD(run_data%Sources(I_src)%Currents_Data%pole_phi)

        IF (run_data%sph_recvs%site_wise) THEN
            DO Iphi=1, SIZE(phi_recv)
                CALL CALCULATE_EM_FIELDS_FOR_SPH_TIPPERS_SRC_SITE( SCALARS, &
                    theta_p, phi_p, &
                    theta_recv(Iphi), phi_recv(Iphi), E(:, Iphi, 1), H(:, Iphi, 1))
            ENDDO
        ELSE
            DO Iphi=1, SIZE(phi_recv)
                DO Itheta=1, SIZE(theta_recv)
                    CALL CALCULATE_EM_FIELDS_FOR_SPH_TIPPERS_SRC_SITE(SCALARS, &
                        theta_p, phi_p, &
                        theta_recv(Itheta), phi_recv(Iphi), E(Itheta,:, Iphi), H(Itheta,:, Iphi))
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EM_FIELDS_FOR_SPH_TIPPERS_SRC_SITE( SCALARS, &
            theta_p, phi_p, &
            theta_recv, phi_recv, E, H)
        TYPE (GREEN_SCALARS_TABLE_TYPE), INTENT(IN) :: SCALARS
        REAL(DP), INTENT(IN) :: theta_p, phi_p
        REAL(DP), INTENT(IN) :: theta_recv, phi_recv
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R  )
        COMPLEX(DP), INTENT(OUT) :: H( H_THETA:H_R  )

        COMPLEX(DP)::v(1, 1)

        INTEGER :: II(1)
        REAL(DP) :: sin_alpha2, sin_alpha(1), cos_alpha2
        REAL(DP) :: sin_beta, cos_beta
        REAL(DP) ::  func_corr

        E=C_ZERO
        H=C_ZERO
        CALL GET_SIN2_COS2(theta_p, theta_recv,&
            phi_p, phi_recv, sin_alpha2, cos_alpha2)

        func_corr=SIGN(R_ONE, cos_alpha2-sin_alpha2)
        sin_alpha=SQRT(MIN(sin_alpha2, cos_alpha2))

        CALL GET_ROTATION_ANGLE_SCALED(theta_p, phi_p, theta_recv,&
            phi_recv, sin_beta, cos_beta)

        II=GET_INTERVAL(sin_alpha, SCALARS%TABLE)
        II(1)=MAX(II(1),0)

        v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SCALARS%TF(1))

        E(E_THETA )=v(1,1)*cos_beta
        E(E_PHI)=v(1,1)*sin_beta

        v=CALCULATE_FUNC_BY_TABLE(II, sin_alpha, SCALARS%TF(2))
        E(E_R)=v(1,1)*func_corr

        v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SCALARS%TF(3))

        H(H_THETA)=v(1,1)*sin_beta
        H(H_PHI)=-v(1,1)*cos_beta
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_E_FIELDS_FOR_SPH_TIPPERS_SRC_SITE( SCALARS, &
            theta_p, phi_p, &
            theta_recv, phi_recv, E)
        TYPE (GREEN_SCALARS_TABLE_TYPE), INTENT(IN) :: SCALARS
        REAL(DP), INTENT(IN) :: theta_p, phi_p
        REAL(DP), INTENT(IN) :: theta_recv, phi_recv
        COMPLEX(DP), INTENT(OUT) :: E( E_THETA:E_R  )

        COMPLEX(DP)::v(1, 1)

        INTEGER :: II(1)
        REAL(DP) :: sin_alpha2, sin_alpha(1), cos_alpha2
        REAL(DP) :: sin_beta, cos_beta
        REAL(DP) ::  func_corr

        E=C_ZERO
        CALL GET_SIN2_COS2(theta_p, theta_recv,&
            phi_p, phi_recv, sin_alpha2, cos_alpha2)

        func_corr=SIGN(R_ONE, cos_alpha2-sin_alpha2)
        sin_alpha=SQRT(MIN(sin_alpha2, cos_alpha2))

        CALL GET_ROTATION_ANGLE_SCALED(theta_p, phi_p, theta_recv,&
            phi_recv, sin_beta, cos_beta)

        II=GET_INTERVAL(sin_alpha, SCALARS%TABLE)
        II(1)=MAX(II(1),0)

        v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SCALARS%TF(1))

        E(E_THETA )=v(1,1)*cos_beta
        E(E_PHI)=v(1,1)*sin_beta

        v=CALCULATE_FUNC_BY_TABLE(II, sin_alpha, SCALARS%TF(2))
        E(E_R)=v(1,1)*func_corr

    ENDSUBROUTINE



    SUBROUTINE SCALARS_FOR_TIPPERS_S2A(run_data, I_src,  mpi, SCALARS)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (GREEN_SCALARS_TABLE_TYPE), INTENT(OUT) :: SCALARS

        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: TMP_domain
        TYPE (OPERATOR_D2D) :: S2A_OP
        REAL(DP) :: s
        CALL MERGE_TWO_DOMAINS(run_data%SPH_Anomaly, &
            run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain,&
            run_data%work_bkg, TMP_domain)

        ASSOCIATE(IE_OP=>S2A_OP%IE_OP)

            S2A_OP%Src=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain
            S2A_OP%Recv=run_data%SPH_Anomaly

            IE_OP%mpi=mpi
            IE_OP%Domain=TMP_domain

            IE_OP%Bkg=run_data%work_bkg

            CALL ADD_TO_BKG(IE_OP%Domain, IE_OP%Bkg)
            CALL SET_BKG_INDEXES(IE_OP%BKG, IE_OP%Domain)

            IE_OP%Nterms=run_data%cpt%Nterms_RC

            S2A_OP%IE_OP%TENSOR_TYPE=COLLOC_KERNEL

            CALL SET_BKG_INDEXES(S2A_OP%IE_OP%bkg, S2A_OP%Src)
            CALL SET_BKG_INDEXES(S2A_OP%IE_OP%bkg, S2A_OP%Recv)

            S2A_OP%IE_OP%TN_rr=9*S2A_OP%Src%Nr*S2A_OP%Recv%Nr

            s=GET_MIN_S(S2A_OP%IE_OP)    

            CALL CREATE_SYMM_TABLE_STRUCTURE(s, run_data%cpt%STEP_POW, &
                SCALARS%TABLE, mpi)
        END ASSOCIATE
        CALL CALCULATE_SCALARS_FOR_TIPPERS_S2A(run_data, I_src, S2A_OP, SCALARS)


    ENDSUBROUTINE

    SUBROUTINE CALCULATE_SCALARS_FOR_TIPPERS_S2A(run_data, I_source, S2A_OP, SCALARS)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2D), INTENT(INOUT) :: S2A_OP
        TYPE (GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT) :: SCALARS

        INTEGER:: I 
        REAL(DP), ALLOCATABLE :: C_MULTS(:)
        TYPE(TENSOR_COMPONENT_SERIES) :: TIPPERS_SERIES(2)


        CALL CALCULATE_SERIES_S2A(run_data, I_source, S2A_OP)  

        ASSOCIATE(IE_OP=>S2A_OP%IE_OP, SERIES=>S2A_OP%IE_OP%SERIES, &
                mpi=>S2A_OP%IE_OP%mpi, GR_TABLE=>S2A_OP%IE_OP%GR_TABLE)


            CALL ALLOCATE_SERIES2(SERIES(1)%Nterms, SERIES(1)%Nrr,&
                SERIES(1)%N_loc, TIPPERS_SERIES(1))

            CALL ALLOCATE_SERIES2(SERIES(1)%Nterms, SERIES(1)%Nrr,&
                SERIES(1)%N_loc, TIPPERS_SERIES(2))

            ALLOCATE(C_MULTS(0:IE_OP%Nterms))

            CALL TIPPERS_SERIES_CORRECTORS(C_MULTS)
            DO I=SERIES(1)%N_loc(1), SERIES(1)%N_loc(2)
                TIPPERS_SERIES(1)%S(I,:)=SERIES(RC_E_LP)%S(I,:)*C_MULTS(I)
                TIPPERS_SERIES(2)%S(I,:)=SERIES(RC_E_RL)%S(I,:)*C_MULTS(I)
            ENDDO

            DEALLOCATE(C_MULTS)

            CALL SERIES_TO_TABLE_FUNC_BY_PARTS(TIPPERS_SERIES, SCALARS, mpi)

            CALL CHECK_MEM("SCALARS FOR SOURCE FOR TIPPERS HAS BEEN  OBTAINED", S2A_OP%IE_OP%MPI)

            CALL DEALLOCATE_SERIES(TIPPERS_SERIES)
            DEALLOCATE(TIPPERS_SERIES(2)%A_CORR)
            DEALLOCATE(TIPPERS_SERIES(1)%A_CORR)

            CALL DEALLOCATE_SERIES(S2A_OP)
            IF (run_data%Sources(I_source)%dump_scalars) CALL DUMP_S2A_SCALARS(SCALARS, mpi)

#ifdef dump_scalar
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SCALARS"
#endif

        END ASSOCIATE
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_SCALARS_FOR_TIPPERS_S2O(run_data, I_source, S2O_OP, SCALARS)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_source
        TYPE (OPERATOR_D2O), INTENT(INOUT) :: S2O_OP
        TYPE (GREEN_SCALARS_TABLE_TYPE), INTENT(INOUT) :: SCALARS

        INTEGER:: I 
        REAL(DP), ALLOCATABLE :: C_MULTS(:)
        TYPE(TENSOR_COMPONENT_SERIES) :: TIPPERS_SERIES(3)


        CALL CALCULATE_SERIES_S2O(run_data, I_source, S2O_OP)  

        ASSOCIATE(IE_OP=>S2O_OP%IE_OP, SERIES=>S2O_OP%IE_OP%SERIES, &
                mpi=>S2O_OP%IE_OP%mpi, GR_TABLE=>S2O_OP%IE_OP%GR_TABLE)

            DO I=1,3
                CALL ALLOCATE_SERIES2(SERIES(1)%Nterms, SERIES(1)%Nrr,&
                    SERIES(1)%N_loc, TIPPERS_SERIES(I))
            ENDDO
            ALLOCATE(C_MULTS(0:IE_OP%Nterms))
        
            CALL TIPPERS_SERIES_CORRECTORS(C_MULTS)
            DO I=SERIES(1)%N_loc(1), SERIES(1)%N_loc(2)
                TIPPERS_SERIES(1)%S(I,:)=SERIES(RC_E_LP)%S(I,:)*C_MULTS(I)
                TIPPERS_SERIES(2)%S(I,:)=SERIES(RC_E_RL)%S(I,:)*C_MULTS(I)
                TIPPERS_SERIES(3)%S(I,:)=SERIES(RC_H_LP)%S(I,:)*C_MULTS(I)&
                    *IE_OP%bkg%MainSphereRadius
            ENDDO

            DEALLOCATE(C_MULTS)

            CALL SERIES_TO_TABLE_FUNC_BY_PARTS(TIPPERS_SERIES, SCALARS, mpi)

            CALL DEALLOCATE_SERIES(TIPPERS_SERIES)

            CALL DEALLOCATE_SERIES(S2O_OP)

            CALL CHECK_MEM("SCALARS FOR SOURCE FOR TIPPERS HAS BEEN  OBTAINED", S2O_OP%IE_OP%MPI)

            IF (run_data%Sources(I_source)%dump_scalars) CALL DUMP_S2O_SCALARS(GR_TABLE, mpi)

#ifdef dump_scalar
            CALL FINALIZE_GEMMIE()
            STOP "DUMP SCALARS"
#endif

        END ASSOCIATE
    ENDSUBROUTINE


    SUBROUTINE SCALARS_FOR_TIPPERS_S2O(run_data, I_src, I_obs_r,  mpi, SCALARS)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        INTEGER, INTENT(IN) :: I_src, I_obs_r
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        TYPE (GREEN_SCALARS_TABLE_TYPE), INTENT(OUT) :: SCALARS

        TYPE(SPH_DOMAIN_SHAPE_TYPE) :: TMP_domain
        TYPE (OPERATOR_D2O) :: S2O_OP
        REAL(DP) :: s
        REAL(DP) :: anom_bnd(2)
        INTEGER :: Mr
        S2O_OP%r_obs=run_data%sph_recvs%r(I_obs_r)

        CALL ADD_LAYER_TO_DOMAIN(S2O_OP%r_obs,&
            run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain,&
            run_data%work_bkg, tmp_domain)

        anom_bnd(1)=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain%r(0)
        Mr=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain%Nr
        anom_bnd(2)=run_data%Sources(I_src)%Currents_Data%SPH_Source_Domain%r(Mr)
        ASSOCIATE(IE_OP=>S2O_OP%IE_OP)

            IE_OP%mpi=mpi
            IE_OP%Domain=tmp_domain
            IE_OP%Bkg=run_data%work_bkg

            CALL ADD_TO_BKG(IE_OP%Domain, IE_OP%Bkg)
            CALL SET_BKG_INDEXES(IE_OP%BKG, IE_OP%Domain)
            IE_OP%Nterms=run_data%cpt%Nterms_RC

            S2O_OP%IE_OP%TENSOR_TYPE=COLLOC_KERNEL
        END ASSOCIATE

        s=1e-2_DP    

        CALL CREATE_SYMM_TABLE_STRUCTURE( s, run_data%cpt%STEP_POW,  SCALARS%TABLE, mpi)


        S2O_OP%L_obs=GET_OBS_LAYER_INDEX(S2O_OP%r_obs, S2O_OP%IE_OP%bkg%r)
        S2O_OP%L_src=GET_BACKGROUND_LAYER_INDEX(anom_bnd, S2O_OP%IE_OP%bkg%r)
        IF (S2O_OP%r_obs<=S2O_OP%IE_OP%Domain%r(1)) THEN
            S2O_OP%L_obs_r_op=1
        ELSE
            S2O_OP%L_obs_r_op=GET_OBS_LAYER_INDEX(S2O_OP%r_obs, S2O_OP%IE_OP%Domain%r)
        ENDIF

        S2O_OP%Nr_src=S2O_OP%L_src(2)-S2O_OP%L_src(1)+1

        S2O_OP%IE_OP%TENSOR_TYPE=RC_EH_KERNEL
        S2O_OP%IE_OP%TN_rr=17*S2O_OP%Nr_src

        CALL CALCULATE_SCALARS_FOR_TIPPERS_S2O(run_data, I_src, S2O_OP, SCALARS)

    ENDSUBROUTINE


    SUBROUTINE TIPPERS_SERIES_CORRECTORS(A)
        REAL(DP), INTENT(INOUT) :: A(0:)
        REAL(DP), ALLOCATABLE :: B(:)
        INTEGER :: I, N
        N=UBOUND(A,1)
        ALLOCATE(B(0:N))
        A(0)=R_ZERO
        A(1)=PI**2
        B(0)=-R_TWO*PI**2
        B(1)=R_ZERO
        DO I=2, N
            A(I)=-( (R_TWO*I-R_ONE)*B(I-1)+ (I-R_TWO)*A(I-2))/(I+R_ONE)
            B(I)=-( (R_TWO*I-R_ONE)*A(I-1)+(I-R_ONE)*B(I-2))/I
        ENDDO
    ENDSUBROUTINE


ENDMODULE  GLOBE_SOURCES
