MODULE  SPH_MT_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE ANGULAR_UTILITIES_MODULE
    USE RADIAL_DATA_TYPES_MODULE
    USE LAYERED_MEDIA_MODULE
    USE MPI_UTILITIES_MODULE
    USE RADIAL_INTEGRATION_CTLS
    USE CTL_TYPES_MODULE
    USE CHECK_MEMORY
    USE TABLE_FUNCTIONS
    USE Lateral_Integration_Utilities
    USE GLOBE_1D_MODULE
    USE CARTESIAN_DATA_TYPES
    USE CARTESIAN_OPERATORS_MODULE
    USE FIELDS_PROJECTIONS_MODULE
    USE ALIGNED_MEMORY_MANAGER

    IMPLICIT NONE
    PRIVATE

    REAL(DP), PARAMETER :: s_table=1.e-2_DP
    INTEGER , PARAMETER :: s_pow_table=STEP_POW_DEFAULT
    INTEGER , PARAMETER :: SPH_MT_N_TERMS=1000000

    REAL(DP), PARAMETER :: NICE_SCALE=Am_to_nT/PI4

    TYPE SPH_MT_1D_DATA_SCALARS
        INTEGER :: N=SPH_MT_N_TERMS
        REAL(DP) :: h1=10e3_DP
        REAL(DP) :: h2=50e3_DP
        REAL(DP) :: sig_air=AIR_CONDUCTIVITY
        REAL(DP) :: r_m
        REAL(DP), ALLOCATABLE :: z(:)
        TYPE(GREEN_SCALARS_TABLE_TYPE) ::  sc_e_lat
        TYPE(GREEN_SCALARS_TABLE_TYPE) ::  sc_e_r
        TYPE(GREEN_SCALARS_TABLE_TYPE) ::  sc_h_lat
        REAL(DP) :: theta_p, phi_p
        TYPE(MPI_STATE_TYPE) :: mpi
    ENDTYPE
    PUBLIC :: SPH_MT_1D_DATA_SCALARS
    PUBLIC :: GET_SCALARS_FOR_SPH_MT_SRC
    PUBLIC :: CALCULATE_E_FIELD_SPH_MT_WRP
    PUBLIC :: CALCULATE_H_FIELD_SPH_MT_WRP
    PUBLIC :: CALCULATE_E_FIELD_FOR_SPH_MT_SRC
    PUBLIC :: CALCULATE_H_FIELD_FOR_SPH_MT_SRC
    PUBLIC :: CALCULATE_EH_FIELD_FOR_SPH_MT_SRC
    PUBLIC :: CALCULATE_MT_SPH_E_FIELD_LAT_INTEGRALS    

    PUBLIC ::CALCULATE_EH_AT_THETA 
CONTAINS

    
    SUBROUTINE GET_SCALARS_FOR_SPH_MT_SRC(qt_coeffs, SPH_MT_SRC, only_E)
        COMPLEX(DP), INTENT(IN) :: qt_coeffs(RC_E_LP:, 1:,  1:)
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(INOUT) :: SPH_MT_SRC
        LOGICAL, INTENT(IN) :: only_E

        INTEGER ::  I, Jz, Nd, N2(2), J
        REAL(DP), POINTER :: p(:)
        REAL(DP), POINTER :: C_MULTS(:)
        TYPE(TENSOR_COMPONENT_SERIES), ALLOCATABLE :: SERIES(:)


        Nd=SIZE(qt_coeffs, 2) 

        CALL CREATE_SYMM_TABLE_STRUCTURE( s_table, s_pow_table, SPH_MT_SRC%sc_e_lat%TABLE)
        CALL CREATE_SYMM_TABLE_STRUCTURE( s_table, s_pow_table, SPH_MT_SRC%sc_e_r%TABLE)
        IF (.NOT. only_E) THEN
            CALL CREATE_SYMM_TABLE_STRUCTURE( s_table, s_pow_table, SPH_MT_SRC%sc_h_lat%TABLE)
        ENDIF

        N2=GET_SUB_ARRAY_INDEXES(SPH_MT_SRC%N, SPH_MT_SRC%mpi)
        ALLOCATE(SERIES(Nd))
        DO I=1, Nd
            CALL ALLOCATE_SERIES2(SPH_MT_SRC%N, 1,  N2, SERIES(I))
        ENDDO
        CALL ALLOCATE_GEMMIE_BUFFER(SPH_MT_SRC%N+1, p)
        C_MULTS(0:SPH_MT_SRC%N)=>p
        
        CALL TIPPERS_SERIES_CORRECTORS(C_MULTS)
        DO Jz=1, Nd
            DO I=1, SIZE(qt_coeffs,3)
                J=N2(1)+I-1
                SERIES(Jz)%S(J, 1)=qt_coeffs(RC_E_LP, Jz, I)*C_MULTS(J)*NICE_SCALE
            ENDDO
        ENDDO
        CALL SERIES_TO_TABLE_FUNC_BY_PARTS(SERIES, SPH_MT_SRC%sc_e_lat, SPH_MT_SRC%mpi, 1)
        
        DO Jz=1, Nd
            DO I=1, SIZE(qt_coeffs,3)
                J=N2(1)+I-1
                SERIES(Jz)%S(J, 1)=qt_coeffs(RC_E_RL, Jz, I)*C_MULTS(J)*NICE_SCALE
            ENDDO
        ENDDO
        CALL SERIES_TO_TABLE_FUNC_BY_PARTS(SERIES, SPH_MT_SRC%sc_e_r, SPH_MT_SRC%mpi, 1)
        
        IF (.NOT. only_E) THEN
            DO Jz=1, Nd
                DO I=1, SIZE(qt_coeffs,3)
                    J=N2(1)+I-1
                    SERIES(Jz)%S(J, 1)=qt_coeffs(RC_H_LP, Jz, I)*C_MULTS(J)*NICE_SCALE
                ENDDO
            ENDDO
            CALL SERIES_TO_TABLE_FUNC_BY_PARTS(SERIES, SPH_MT_SRC%sc_h_lat, SPH_MT_SRC%mpi, 1)
        ENDIF

        CALL DEALLOCATE_SERIES(SERIES)
        DEALLOCATE(SERIES)
        CALL FREE_GEMMIE_BUFFER(p)
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_EH_AT_THETA(qt_coeffs, theta, SPH_MT_SRC, E, H)
        COMPLEX(DP), INTENT(IN) :: qt_coeffs(RC_E_LP:, 1:,  1:)
        REAL(DP), INTENT(IN) :: theta
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(IN) :: SPH_MT_SRC
        COMPLEX(DP), INTENT(OUT) :: E(E_THETA:E_R), H(H_THETA:H_R)

        INTEGER ::  I,  N2(2) , J
        REAL(DP), POINTER :: p(:)
        REAL(DP), POINTER :: C_MULTS(:)
        COMPLEX(DP), POINTER :: a(:)


        N2=GET_SUB_ARRAY_INDEXES(SPH_MT_SRC%N, SPH_MT_SRC%mpi)
        CALL ALLOCATE_GEMMIE_BUFFER(SPH_MT_SRC%N+1, p)
        C_MULTS(0:SPH_MT_SRC%N)=>p
        ALLOCATE(C_MULTS(0:SPH_MT_SRC%N))
        CALL ALLOCATE_GEMMIE_BUFFER(SPH_MT_SRC%N, a)
        
        CALL TIPPERS_SERIES_CORRECTORS(C_MULTS)
        a=C_ZERO
        DO I=N2(1), N2(2)
            J=I-N2(1)+1
            a(I)=qt_coeffs(RC_E_LP, 1,  J)*C_MULTS(I)*NICE_SCALE
        ENDDO
        CALL GATHER_ARRAY(a, SPH_MT_SRC%mpi)
        CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE(a, R_ZERO, R_ZERO, &
            theta, R_ZERO,  E(E_THETA), E(E_PHI))

        E(E_THETA)=-E(E_THETA)
        E(E_PHI)=-E(E_PHI)
        DO I=N2(1), N2(2)
            J=I-N2(1)+1
            a(I)=qt_coeffs(RC_E_RL, 1,  J)*C_MULTS(I)*NICE_SCALE
        ENDDO
        CALL GATHER_ARRAY(a, SPH_MT_SRC%mpi)
        CALL CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE(a, R_ZERO, R_ZERO, &
            theta, R_ZERO,  E(E_R))
        
        DO I=N2(1), N2(2)
            J=I-N2(1)+1
            a(I)=qt_coeffs(RC_H_LP, 1,  J)*C_MULTS(I)*NICE_SCALE
        ENDDO
        CALL GATHER_ARRAY(a, SPH_MT_SRC%mpi)
        CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE(a, R_ZERO, R_ZERO, &
            theta, R_ZERO,  H(H_PHI), H(H_THETA))
        H(H_R)=C_ZERO
        CALL FREE_GEMMIE_BUFFER(p)
        CALL FREE_GEMMIE_BUFFER(a)
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_E_FIELD_SPH_MT_WRP(theta, phi, r, p, E)
        REAL(DP), INTENT(IN) :: theta, phi, r
        CLASS(*), POINTER, INTENT(IN) :: p
        COMPLEX(DP), INTENT(INOUT) :: E(3)
        SELECTTYPE(p)
            TYPE IS (SPH_MT_1D_DATA_SCALARS)
                CALL CALCULATE_E_FIELD_FOR_SPH_MT_SRC(theta, phi, r, &
                    p,  E)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_H_FIELD_SPH_MT_WRP(theta, phi, r, p, H)
        REAL(DP), INTENT(IN) :: theta, phi, r
        CLASS(*), POINTER, INTENT(IN) :: p
        COMPLEX(DP), INTENT(INOUT) :: H(3)
        SELECTTYPE(p)
            TYPE IS (SPH_MT_1D_DATA_SCALARS)
                CALL CALCULATE_H_FIELD_FOR_SPH_MT_SRC(theta, phi, r, &
                    p,  H)
        ENDSELECT
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_E_FIELD_FOR_SPH_MT_SRC(theta, phi, r, &
            SPH_MT_SRC,  E)
        REAL(DP), INTENT(IN) :: theta, phi, r
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(IN) :: SPH_MT_SRC
        COMPLEX(DP), INTENT(OUT) :: E(E_THETA:E_R)
        COMPLEX(DP)::v(1, 1)
        INTEGER :: II(1), Iz
        REAL(DP) ::  sin_alpha(1)
        REAL(DP) :: sin_beta, cos_beta
        REAL(DP) ::  func_corr
        REAL(DP) :: z0

        z0=SPH_MT_SRC%r_m-r
        Iz=MINLOC(ABS(SPH_MT_SRC%z-z0),1)

        E=C_ZERO
        CALL GET_INTERVAL_AND_ANGLES(theta, phi,  SPH_MT_SRC, II, &
            sin_alpha, sin_beta, cos_beta, func_corr )
        v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SPH_MT_SRC%sc_e_lat%TF(Iz))

        E(E_THETA )=v(1,1)*cos_beta
        E(E_PHI)=v(1,1)*sin_beta

        v=CALCULATE_FUNC_BY_TABLE(II, sin_alpha, SPH_MT_SRC%sc_e_r%TF(Iz))
        E(E_R)=v(1,1)*func_corr

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_H_FIELD_FOR_SPH_MT_SRC(theta, phi, r, &
            SPH_MT_SRC,  H)
        REAL(DP), INTENT(IN) :: theta, phi, r
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(IN) :: SPH_MT_SRC
        COMPLEX(DP), INTENT(OUT) :: H(H_THETA:H_R)
        
        COMPLEX(DP)::v(1, 1)
        INTEGER :: II(1), Iz
        REAL(DP) ::  sin_alpha(1)
        REAL(DP) :: sin_beta, cos_beta
        REAL(DP) ::  func_corr
        REAL(DP) :: z0

        z0=SPH_MT_SRC%r_m-r
        Iz=MINLOC(ABS(SPH_MT_SRC%z-z0),1)

        H=C_ZERO
        CALL GET_INTERVAL_AND_ANGLES(theta, phi,  SPH_MT_SRC, II, &
            sin_alpha, sin_beta, cos_beta, func_corr )

        v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SPH_MT_SRC%sc_h_lat%TF(Iz))
        H(H_THETA)=v(1,1)*sin_beta
        H(H_PHI)=-v(1,1)*cos_beta
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_EH_FIELD_FOR_SPH_MT_SRC(theta, phi, r, &
            SPH_MT_SRC,  E, H)
        REAL(DP), INTENT(IN) :: theta, phi, r
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(IN) :: SPH_MT_SRC
        COMPLEX(DP), INTENT(OUT) :: E(E_THETA:E_R), H(H_THETA:H_R)
        COMPLEX(DP)::v(1, 1)
        INTEGER :: II(1), Iz
        REAL(DP) ::  sin_alpha(1)
        REAL(DP) :: sin_beta, cos_beta
        REAL(DP) ::  func_corr
        REAL(DP) :: z0

        z0=SPH_MT_SRC%r_m-r
        Iz=MINLOC(ABS(SPH_MT_SRC%z-z0),1)

        E=C_ZERO
        H=C_ZERO
        
        CALL GET_INTERVAL_AND_ANGLES(theta, phi,  SPH_MT_SRC, II, &
            sin_alpha, sin_beta, cos_beta, func_corr )

        v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SPH_MT_SRC%sc_e_lat%TF(Iz))

        E(E_THETA )=v(1,1)*cos_beta
        E(E_PHI)=v(1,1)*sin_beta

        v=CALCULATE_FUNC_BY_TABLE(II, sin_alpha, SPH_MT_SRC%sc_e_r%TF(Iz))
        E(E_R)=v(1,1)*func_corr

        v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SPH_MT_SRC%sc_h_lat%TF(Iz))
        H(H_THETA)=v(1,1)*sin_beta
        H(H_PHI)=-v(1,1)*cos_beta
    ENDSUBROUTINE
    
    SUBROUTINE GET_INTERVAL_AND_ANGLES(theta, phi,  MT_SRC, II, sin_alpha, sin_beta, cos_beta, func_corr )
        REAL(DP), INTENT(IN) :: theta, phi
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(IN) :: MT_SRC
        INTEGER, INTENT(OUT) :: II(1)
        REAL(DP), INTENT(OUT) :: sin_alpha(1)
        REAL(DP), INTENT(OUT) :: sin_beta, cos_beta
        REAL(DP), INTENT(OUT) ::  func_corr
        REAL(DP) :: sin_alpha2, cos_alpha2
        CALL GET_SIN2_COS2(MT_SRC%theta_p, theta,&
            MT_SRC%phi_p, phi, sin_alpha2, cos_alpha2)

        func_corr=SIGN(R_ONE, cos_alpha2-sin_alpha2)
        sin_alpha=SQRT(MIN(sin_alpha2, cos_alpha2))

        CALL GET_ROTATION_ANGLE_SCALED(MT_SRC%theta_p, MT_SRC%phi_p,&
            theta,  phi, sin_beta, cos_beta)

        II=GET_INTERVAL(sin_alpha, MT_SRC%sc_e_lat%TABLE)
        II(1)=MAX(II(1),0)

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

    SUBROUTINE CALCULATE_MT_SPH_E_FIELD_LAT_INTEGRALS(Nr, N, dphi, start_phi,  Nphi, theta_s, coeffs, &
           SPH_MT_SRC, E)
        INTEGER, INTENT(IN) :: Nr, N
        COMPLEX(DP), INTENT(IN) :: coeffs(Nr, 1:N, 2)
        REAL(DP), INTENT(IN) :: theta_s(0:)
        REAL(DP), INTENT(IN) :: dphi, start_phi
        INTEGER, INTENT(IN) :: Nphi(2)
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(IN) :: SPH_MT_SRC
        COMPLEX(DP), INTENT(INOUT) :: E(Nr, SIZE(theta_s)-1 , E_THETA:E_R, Nphi(1):Nphi(2)  )
        TYPE(TENSOR_COMPONENT_SERIES) :: SERIES(2)
        TYPE(GREEN_SCALARS_TABLE_TYPE) ::  E_SC
        REAL(DP), POINTER :: p(:)
        REAL(DP), POINTER :: C_MULTS(:)
        COMPLEX(DP) :: E0(Nr, 3)
        INTEGER, PARAMETER :: Ng=4
        REAL(DP), ALLOCATABLE  :: W_theta(:,:), theta_g(:,:)
        REAL(DP) :: W_phi(Ng), phi_g(Ng)
        REAL(DP) ::  phi0, s_theta
        INTEGER :: I_theta, I_phi
        INTEGER :: J_theta, J_phi
        INTEGER :: I, N2(2), J
        
        N2=GET_SUB_ARRAY_INDEXES(SPH_MT_SRC%N, SPH_MT_SRC%mpi)
        CALL ALLOCATE_SERIES2(N, Nr, N2, SERIES(1))
        CALL ALLOCATE_SERIES2(N, Nr, N2, SERIES(2))
        E=C_ZERO

        CALL ALLOCATE_GEMMIE_BUFFER(SPH_MT_SRC%N+1, p)
        C_MULTS(0:SPH_MT_SRC%N)=>p
        CALL TIPPERS_SERIES_CORRECTORS(C_MULTS)

        DO I=1, SIZE(coeffs,2)
            J=I+N2(1)-1
            SERIES(1)%S(J, :)=coeffs(:, I, 1)*C_MULTS(J)*NICE_SCALE
            SERIES(2)%S(J, :)=coeffs(:, I, 2)*C_MULTS(J)*NICE_SCALE
        ENDDO
        
        CALL CREATE_SYMM_TABLE_STRUCTURE( s_table, s_pow_table, E_SC%TABLE)
        E_SC%TENSOR_TYPE=COLLOC_KERNEL
        CALL SERIES_TO_TABLE_FUNC_BY_PARTS(SERIES, E_SC, SPH_MT_SRC%mpi)

        CALL DEALLOCATE_SERIES(SERIES)
        CALL FREE_GEMMIE_BUFFER(p)
        E=C_ZERO
        
        
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, dphi,&
            phi_g, W_phi)
        W_phi=W_phi/dphi
        ALLOCATE(W_theta(Ng, SIZE(theta_s)-1), theta_g(Ng, SIZE(theta_s)-1))
        DO I_theta=1, SIZE(theta_s)-1
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(I_theta-1),&
                theta_s(I_theta), theta_g(:, I_theta), W_theta(:, I_theta))

            s_theta=R_TWO*SIN((theta_s(I_theta)-theta_s(I_theta-1))/R_TWO)&
                *SIN((theta_s(I_theta)+theta_s(I_theta-1))/R_TWO)
            DO J_theta=1, Ng
                W_theta(J_theta, I_theta)=W_theta(J_theta, I_theta)&
                    *SIN(theta_g(J_theta, I_theta))/s_theta
            ENDDO

        ENDDO

        !$OMP PARALLEL  PRIVATE(I_phi, I_theta, J_phi, J_theta, phi0, E0) 
        !$OMP DO SCHEDULE (DYNAMIC) COLLAPSE(2)
        DO I_phi=Nphi(1), Nphi(2)
            DO I_theta=1, SIZE(theta_s)-1
                DO J_phi=1, Ng
                    phi0=dphi*(I_phi-1)+start_phi+phi_g(J_phi)
                    DO J_theta=1, Ng
                        
                        CALL CALCULATE_E_FIELD_FOR_SPH_MT_SRC_MANY(&
                            theta_g(J_theta, I_theta), phi0, &
                            SPH_MT_SRC, E_SC, E0)


                        E(:, I_theta, E_THETA, I_phi)=&
                            E(:, I_theta, E_THETA, I_phi)&
                            +E0(:,  E_THETA)&
                            *W_theta(J_theta, I_theta)*W_phi(J_phi)

                        E(:, I_theta, E_PHI, I_phi)=&
                            E(:, I_theta, E_PHI, I_phi)&
                            +E0(:,  E_PHI)&
                            *W_theta(J_theta, I_theta)*W_phi(J_phi)
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
        !$OMP ENDDO
        !$OMP ENDPARALLEL
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_E_FIELD_FOR_SPH_MT_SRC_MANY(theta, phi,  &
            SPH_MT_SRC, E_SC,  E)
        REAL(DP), INTENT(IN) :: theta, phi
        TYPE(SPH_MT_1D_DATA_SCALARS), INTENT(IN) :: SPH_MT_SRC
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN) :: E_SC
        COMPLEX(DP), INTENT(OUT) :: E(:,:)
        COMPLEX(DP)::v(1, SIZE(E,1))
        INTEGER :: II(1)
        REAL(DP) ::  sin_alpha(1)
        REAL(DP) :: sin_beta, cos_beta
        REAL(DP) ::  func_corr

        E=C_ZERO
        
        CALL GET_INTERVAL_AND_ANGLES(theta, phi,  SPH_MT_SRC, II, &
            sin_alpha, sin_beta, cos_beta, func_corr )

        v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, E_SC%TF(1))

        E(:, E_THETA )=v(1, :)*cos_beta
        E(:, E_PHI)=v(1, : )*sin_beta

        v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, E_SC%TF(2))
        E(:, E_R)=v(1, :)*func_corr

    ENDSUBROUTINE

ENDMODULE  
