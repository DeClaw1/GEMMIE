MODULE TESTING_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE ANGULAR_UTILITIES_MODULE
    USE CTL_TYPES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE NIE_UTILITIES
    USE LOAD_INPUT_MODULE
    USE SAVE_LOAD_DATA_ARRAYS_MODULE

    USE LOGGER_MODULE
    USE A2A_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2A_MODULE

    USE S2O_OPERATOR_MODULE
    USE APPLY_OPERATOR_A2O_MODULE

    USE S2A_OPERATOR_MODULE
    USE APPLY_OPERATOR_S2A_MODULE

    USE CARTESIAN_DATA_TYPES
    USE CARTESIAN_OPERATORS_MODULE

    USE MPI_UTILITIES_MODULE
    USE GLOBE_SOURCES
    USE SLAE_SOLVER 
    USE INTEGRAL_OPERATORS_MODULE
    USE LAYERED_MEDIA_MODULE
    USE CHECK_MEMORY
    USE INFORMATION_MODULE
    USE Distributed_IO_Module
    USE HDF5_IO
    USE RECEIVERS_UTILS_MODULE
    USE CONTAINERS_MODULE
    USE TABLE_FUNCTIONS
    USE ARRAYS_UTILITIES
    USE SECS_MODULE
    USE SECS_IO_MODULE
    USE PROBLEMS_MODULE
    USE GLOBE_1D_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    IMPLICIT NONE
    PRIVATE

    PUBLIC :: RUN_TEST
CONTAINS



    SUBROUTINE RUN_TEST(run_data, mpi)
        TYPE(RUN_INPUT) , INTENT(IN) :: run_data
        TYPE(MPI_STATE_TYPE), INTENT(IN):: mpi
        CALL TEST_SECS(run_data, R_ONE)

    ENDSUBROUTINE

    SUBROUTINE TEST_INTEGRATION(bkg, Anomaly, N, Nm)

        TYPE(BACKGROUND_TYPE),   INTENT(IN) :: bkg
        TYPE(SPH_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Anomaly
        INTEGER, INTENT(IN) :: N, Nm
        COMPLEX(DP) :: qt_av(Anomaly%Nr, -Nm : Nm, 1:N)
        COMPLEX(DP) :: qt_num(-Nm : Nm, 1:N, Anomaly%Nr)
        INTEGER :: Np, Iz 
        REAL(DP) :: z(0:Anomaly%Nr)
        
        CALL GET_RADIAL_AVERAGED_QT_LT_FOR_E(bkg, Anomaly, N, Nm, qt_av) 
        Np=0
        z=bkg%r(UBOUND(bkg%r,1))-Anomaly%r
        z=z(Anomaly%Nr:0:-1)
        CALL GET_POLYNOMIAL_EXPANSION_ALONG_Z_FOR_QTE(bkg, Np, z, N, Nm, qt_num)
        DO Iz=1, Anomaly%Nr
            PRINT*, Iz, qt_av(Iz, 0, N), qt_num(0, N, Anomaly%Nr-Iz+1),  ABS(qt_num(0, N, Anomaly%Nr-Iz+1)/qt_av(Iz, 0, N)-1)
        ENDDO
    ENDSUBROUTINE 
    SUBROUTINE TEST_SECS(run_data, freq)
        TYPE(RUN_INPUT), INTENT(IN) :: run_data
        REAL(DP), INTENT(IN):: freq
        TYPE(SECS_SOURCE_TYPE) :: SECS_src

        !COMPLEX(DP),  ALLOCATABLE :: E_n(:,:,:), H_n(:,:,:)
        COMPLEX(DP)   :: E_n(1,3,1), H_n(1,3,1)


        REAL(DP) :: phi_s(1), theta_s(1)
        REAL(DP) :: x(1,1), y(1,1), d(1)
        COMPLEX(DP),  ALLOCATABLE :: E_n_c(:,:,:,:,:), H_n_c(:,:,:,:,:)
        TYPE(BACKGROUND_TYPE) :: bkg
        TYPE(PROJ_DATA_TYPE) :: pr_data

        INTEGER  ::  I_obs
        REAL(DP) :: r_obs
        TYPE(PROJ_SUB ) :: PROJ
        COMPLEX(DP), ALLOCATABLE :: E_out(:,:,:,:,:,:,:)
        
        bkg=run_data%bkg_sph
        CALL SET_FREQUENCY(freq, bkg)
        ALLOCATE(SECS_src%Sf(1))
        SECS_src%Sf(1)=R_ONE
        SECS_src%h_p=90e3
        SECS_src%r_s=bkg%r(UBOUND(bkg%r,1))
        SECS_src%N=5000
        ALLOCATE(SECS_src%theta_p(1), SECS_src%phi_p(1))
        r_obs=SECS_src%r_s-1000

        SECS_src%theta_p(1)=DEG2RAD(10.0_DP)
        SECS_src%phi_p(1)=R_ZERO
        theta_s(1)=DEG2RAD(170.0_DP)
        phi_s(1)=DEG2RAD(50)
        SECS_src%use_sc=.TRUE.
        CALL CALCULATE_EM_FIELDS_FOR_SECS_1D(bkg,  r_obs, SECS_src, & 
            theta_s, phi_s, E_n, H_n)
        PRINT*, E_n
        PRINT*, H_n
        SECS_src%use_sc=.FALSE.
        CALL CALCULATE_EM_FIELDS_FOR_SECS_1D(bkg,  r_obs, SECS_src, & 
            theta_s, phi_s, E_n, H_n)
        PRINT*, E_n
        PRINT*, H_n
        RETURN
        CALL LOAD_PROJ_DATA(run_data%input_data, pr_data)
        CALL READ_PROJECTION_DATA(pr_data, PROJ)
        PRINT*, 'AA'
        !CALL GET_OBS_COORDS_CART_LAT_ONLY(run_data, x, y)
        d=1000
        x=1000
        y=1000
        E_n=HUGE(R_ONE)
        H_n=HUGE(R_ONE)
        CALL CALCULATE_EM_FIELDS_FOR_SECS_1D(PROJ, 1, bkg, SECS_src, x, y, d, E_n, H_n)
        PRINT*, E_n
        PRINT*, H_n
        RETURN
        CALL ALLOCATE_FIELD_FOR_DOMAIN(run_data%CART_Anomaly, E_out)
        CALL CALCULATE_RHS_FOR_IE_SECS_SRC(bkg, run_data%Cart_Anomaly, PROJ, SECS_src,  &
            E_out)
        PRINT*, SHAPE(E_out)
        PRINT*, 'E_x', E_out(:,1,:,:,:,:,:)
        PRINT*, 'E_y',E_out(:,2,:,:,:,:,:)
        PRINT*, 'E_z',E_out(:,3,:,:,:,:,:)
    ENDSUBROUTINE

END MODULE  
