MODULE  SECS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GLOBE_1D_MODULE
    USE GEMMIE_CONSTANTS
    USE GAUSS_INTEGRATION_MODULE
    USE SOURCES_MODULE
    USE TABLE_FUNCTIONS
    USE ANGULAR_UTILITIES_MODULE
    IMPLICIT NONE
    PRIVATE
    
    REAL(DP), PARAMETER :: s_table=1.e-2_DP
    INTEGER , PARAMETER :: s_pow_table=STEP_POW_DEFAULT
    TYPE SECS_SOURCE_TYPE
        COMPLEX(DP), ALLOCATABLE :: Sf(:)
        REAL(DP), ALLOCATABLE :: theta_p(:), phi_p(:)
        REAL(DP) :: h_p, r_s
        INTEGER :: N=2500
        LOGICAL ::use_sc=.FALSE.
    ENDTYPE

    TYPE SECS_1D_DATA
        REAL(DP) :: r_m=EARTH_MEAN_RADIUS
        REAL(DP), ALLOCATABLE :: z(:)
        COMPLEX(DP), ALLOCATABLE :: qt_e(:,:)
        COMPLEX(DP), ALLOCATABLE :: qt_h(:, :, :)
        TYPE(SECS_SOURCE_TYPE), POINTER :: SECS_src=>NULL()
    ENDTYPE

    TYPE SECS_1D_DATA_SCALARS
        REAL(DP) :: r_m=EARTH_MEAN_RADIUS
        REAL(DP), ALLOCATABLE :: z(:)
        TYPE(GREEN_SCALARS_TABLE_TYPE) ::  sc_e
        TYPE(GREEN_SCALARS_TABLE_TYPE) ::  sc_h_lat
        TYPE(GREEN_SCALARS_TABLE_TYPE) ::  sc_h_r
        TYPE(SECS_SOURCE_TYPE), POINTER :: SECS_src=>NULL()
    ENDTYPE

    INTERFACE CALCULATE_TOTAL_H_FIELD_FOR_SECS_POLES_SET_1D
        MODULE PROCEDURE CALCULATE_TOTAL_H_FIELD_FOR_SECS_POLES_SET_1D_1
        MODULE PROCEDURE CALCULATE_TOTAL_H_FIELD_FOR_SECS_POLES_SET_1D_2
    ENDINTERFACE
    
    INTERFACE CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D
        MODULE PROCEDURE CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D_1
        MODULE PROCEDURE CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D_2
    ENDINTERFACE

    PUBLIC :: CALCULATE_TOTAL_H_FIELD_FOR_SECS_POLES_SET_1D
    PUBLIC :: CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D
    PUBLIC :: SECS_SOURCE_TYPE
    PUBLIC :: GET_SECS_E_FIELD_LAT_INTEGRALS_SPH_SC
    PUBLIC :: QT_TO_SECS_TOT_COEFFS_FOR_E
    PUBLIC :: QT_TO_SECS_TOT_COEFFS_FOR_H
    PUBLIC :: QT_TO_SECS_SCALARS_FOR_E
    PUBLIC :: QT_TO_SECS_SCALARS_FOR_H
    PUBLIC :: SECS_1D_DATA, SECS_1D_DATA_SCALARS
    PUBLIC :: CALCULATE_E_FIELD_SECS_WRP, CALCULATE_E_FIELD_SECS
    PUBLIC :: CALCULATE_H_FIELD_SECS_WRP, CALCULATE_H_FIELD_SECS
    PUBLIC :: CALCULATE_E_FIELD_SECS_SCALARS
    PUBLIC :: CALCULATE_H_FIELD_SECS_SCALARS
CONTAINS

    SUBROUTINE CALCULATE_TOTAL_H_FIELD_FOR_SECS_POLES_SET_1D_1(Q_LAT, Q_R, &
             SECS_src, theta_s, phi_s,  H, Nmax) 
        COMPLEX(DP), INTENT(IN) :: Q_LAT(:,:), Q_R(:,:)
        TYPE(SECS_SOURCE_TYPE), INTENT(IN) :: SECS_src
        REAL(DP), INTENT(IN) :: theta_s(:)
        REAL(DP), INTENT(IN) :: phi_s(:)
        COMPLEX(DP), INTENT(INOUT) :: H(:, :, H_THETA:)
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        INTEGER :: Nshs
        Nshs=SIZE(Q_LAT,2)
        IF (PRESENT(Nmax)) Nshs=MIN(Nshs, Nmax)
        CALL CALCULATE_TOTAL_H_FIELD_FOR_SECS_POLES_SET_1D(Q_LAT, Q_R, &
            SECS_src%Sf, SECS_src%theta_p, SECS_src%phi_p, SECS_src%h_p,&
            theta_s, phi_s, SECS_src%r_s,  H, Nshs)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TOTAL_H_FIELD_FOR_SECS_POLES_SET_1D_2(Q_LAT, Q_R, Sf,&
            theta_p, phi_p,   h_p,  theta_s, phi_s, r_s,  H, Nmax) 
        COMPLEX(DP), INTENT(IN) :: Q_LAT(:,:), Q_R(:,:), Sf(:)
        REAL(DP), INTENT(IN) :: theta_p(:), phi_p(:), h_p, r_s
        REAL(DP), INTENT(IN) :: theta_s(:)
        REAL(DP), INTENT(IN) :: phi_s(:)
        COMPLEX(DP), INTENT(INOUT) :: H(:, :, H_THETA:)
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        COMPLEX(DP), ALLOCATABLE :: CC(:, :)
        COMPLEX(DP), ALLOCATABLE :: F_t(:), F_p(:)
        REAL(DP) :: q, s
        INTEGER :: I_n, I_p
        INTEGER :: I, N_sites, Nshs, Nf
        s=r_s/(r_s+h_p)
        N_sites=SIZE(phi_s)
        Nshs=SIZE(Q_LAT,2)
        IF (PRESENT(Nmax)) Nshs=MIN(Nshs, Nmax)
        Nf=SIZE(Q_LAT, 1)
        ALLOCATE(CC(Nf, Nshs))
        ALLOCATE(F_t(Nf), F_p(Nf))
        H=C_ZERO

        q=s/r_s/PI4
        DO I_n=1, Nshs
            CC(:, I_n)=Q_R(:, I_n)/I_n*q
            q=q*s
        ENDDO
        DO I_p=1, SIZE(Sf)
            DO I=1, N_sites
                CALL CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE(CC, &
                    theta_p(I_p), phi_p(I_p), &
                    theta_s(I), phi_s(I),  F_t)
                H(:, I, H_R)=H(:, I, H_R)+Sf(I_p)*F_t
            ENDDO
        ENDDO

        q=s/r_s/PI4
        DO I_n=1, Nshs
            CC(:, I_n)=Q_LAT(:, I_n)/I_n*q
            q=q*s
        ENDDO
        DO I_p=1, SIZE(Sf)
            DO I=1, N_sites
                CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE(CC, &
                    theta_p(I_p), phi_p(I_p), &
                    theta_s(I), phi_s(I),  F_t, F_p)
                H(:, I, H_THETA)=H(:, I, H_THETA)+Sf(I_p)*F_t
                H(:, I, H_PHI)=H(:, I, H_PHI)+Sf(I_p)*F_p
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D_1(Q_LAT, &
             SECS_src, theta_s, phi_s,  E, Nmax) 
        COMPLEX(DP), INTENT(IN) :: Q_LAT(:,:)
        TYPE(SECS_SOURCE_TYPE), INTENT(IN) :: SECS_src
        REAL(DP), INTENT(IN) :: theta_s(:)
        REAL(DP), INTENT(IN) :: phi_s(:)
        COMPLEX(DP), INTENT(INOUT) :: E(:, :, E_THETA:)
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        INTEGER :: Nshs
        Nshs=SIZE(Q_LAT,2)
        IF (PRESENT(Nmax)) Nshs=MIN(Nshs, Nmax)
        CALL CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D(Q_LAT, &
            SECS_src%Sf, SECS_src%theta_p, SECS_src%phi_p, SECS_src%h_p,&
            theta_s, phi_s, SECS_src%r_s,  E, Nshs)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D_2(Q_LAT, Sf,&
            theta_p, phi_p,   h_p,  theta_s, phi_s, r_s,  E, Nmax) 
        COMPLEX(DP), INTENT(IN) :: Q_LAT(:,:), Sf(:)
        REAL(DP), INTENT(IN) :: theta_p(:), phi_p(:), h_p, r_s
        REAL(DP), INTENT(IN) :: theta_s(:)
        REAL(DP), INTENT(IN) :: phi_s(:)
        COMPLEX(DP), INTENT(INOUT) :: E(:, :, E_THETA:)
        INTEGER, INTENT(IN), OPTIONAL :: Nmax
        COMPLEX(DP), ALLOCATABLE :: CC(:, :)
        COMPLEX(DP), ALLOCATABLE :: F_t(:), F_p(:)
        REAL(DP) :: q, s
        INTEGER :: I_n
        INTEGER :: N_sites, Nshs, Nf
        s=r_s/(r_s+h_p)
        N_sites=SIZE(phi_s)
        Nshs=SIZE(Q_LAT,2)
        IF (PRESENT(Nmax)) Nshs=MIN(Nshs, Nmax)
        Nf=SIZE(Q_LAT, 1)
        ALLOCATE(CC(Nf, Nshs))
        ALLOCATE(F_t(Nf), F_p(Nf))
        E=C_ZERO

        q=s/r_s/PI4
        DO I_n=1, Nshs
            CC(:, I_n)=Q_LAT(:, I_n)/I_n*q
            q=q*s
        ENDDO
        
        CALL CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D_PL(CC, Sf,&
            theta_p, phi_p,  theta_s, phi_s, E, F_t, F_p)
    ENDSUBROUTINE
    
    SUBROUTINE QT_TO_SECS_TOT_COEFFS_FOR_E(N, Nz, Q_LAT, SECS_1D)
        INTEGER, INTENT(IN) :: N, Nz
        COMPLEX(DP), INTENT(IN) :: Q_LAT(N, 3, Nz)
        TYPE(SECS_1D_DATA), INTENT(INOUT) :: SECS_1D
        REAL(DP) :: q, s
        INTEGER :: I_n, Iz
        s=SECS_1D%SECS_src%r_s/(SECS_1D%SECS_src%r_s+SECS_1D%SECS_src%h_p)
        IF (ALLOCATED(SECS_1D%qt_e)) DEALLOCATE(SECS_1D%qt_e)
        ALLOCATE(SECS_1D%qt_e(N, Nz))
        DO Iz=1, Nz
            q=s/SECS_1D%SECS_src%r_s/PI4
            DO I_n=1, N
                SECS_1D%qt_e(I_n, Iz)=Q_LAT(I_n, 1, Iz )/I_n*q
                q=q*s
            ENDDO
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE QT_TO_SECS_SCALARS_FOR_E(N, Nz, Q_LAT, SECS_1D)
        INTEGER, INTENT(IN) :: N, Nz
        COMPLEX(DP), INTENT(IN) :: Q_LAT(N, 3, Nz)
        TYPE(SECS_1D_DATA_SCALARS), INTENT(INOUT) :: SECS_1D
        TYPE(TENSOR_COMPONENT_SERIES), ALLOCATABLE :: QS(:)
        REAL(DP) :: q, s
        INTEGER :: I_n, Iz
        s=SECS_1D%SECS_src%r_s/(SECS_1D%SECS_src%r_s+SECS_1D%SECS_src%h_p)
        ALLOCATE(QS(Nz))

        DO Iz=1, Nz
            q=s/SECS_1D%SECS_src%r_s/PI4
            CALL ALLOCATE_SERIES(N, 1, QS(Iz))
            DO I_n=1, N
                QS(Iz)%S(I_n, 1)=Q_LAT(I_n, 1, Iz )/I_n*q
                q=q*s
            ENDDO
        ENDDO
        CALL PREPARE_GREENS_SCALARS_TABLES(s_table, s_pow_table, SECS_1D%sc_e)
        SECS_1D%sc_e%TENSOR_TYPE=COLLOC_KERNEL
        CALL SERIES_TO_TABLE_FUNC_SERIAL(QS, SECS_1D%sc_e)
        CALL DEALLOCATE_SERIES(QS)
    ENDSUBROUTINE


    SUBROUTINE QT_TO_SECS_TOT_COEFFS_FOR_H(N, Nz, Q_LAT, SECS_1D)
        INTEGER, INTENT(IN) :: N, Nz
        COMPLEX(DP), INTENT(IN) :: Q_LAT(N, 3, Nz)
        TYPE(SECS_1D_DATA), INTENT(INOUT) :: SECS_1D
        REAL(DP) :: q, s
        INTEGER :: I_n, Iz
        s=SECS_1D%SECS_src%r_s/(SECS_1D%SECS_src%r_s+SECS_1D%SECS_src%h_p)
        IF (ALLOCATED(SECS_1D%qt_h)) DEALLOCATE(SECS_1D%qt_h)
        ALLOCATE(SECS_1D%qt_h(N, 2, Nz))
        DO Iz=1, Nz
            q=s/SECS_1D%SECS_src%r_s/PI4
            DO I_n=1, N
                SECS_1D%qt_h(I_n, 1, Iz)=Q_LAT(I_n, 2, Iz )/I_n*q
                SECS_1D%qt_h(I_n, 2, Iz)=Q_LAT(I_n, 3, Iz )/I_n*q
                q=q*s
            ENDDO
        ENDDO
        
    ENDSUBROUTINE

    SUBROUTINE QT_TO_SECS_SCALARS_FOR_H(N, Nz, Q_LAT, SECS_1D)
        INTEGER, INTENT(IN) :: N, Nz
        COMPLEX(DP), INTENT(IN) :: Q_LAT(N, 3, Nz)
        TYPE(SECS_1D_DATA_SCALARS), INTENT(INOUT) :: SECS_1D
        TYPE(TENSOR_COMPONENT_SERIES), ALLOCATABLE :: QS(:,:)
        REAL(DP) :: q, s
        INTEGER :: I_n, Iz
        s=SECS_1D%SECS_src%r_s/(SECS_1D%SECS_src%r_s+SECS_1D%SECS_src%h_p)
        ALLOCATE(QS(Nz,2))

        DO Iz=1, Nz
            q=s/SECS_1D%SECS_src%r_s/PI4
            CALL ALLOCATE_SERIES(N, 1, QS(Iz, 1 ))
            CALL ALLOCATE_SERIES(N, 1, QS(Iz, 2 ))
            DO I_n=1, N
                QS(Iz, 1)%S(I_n, 1)=Q_LAT(I_n, 2, Iz )/I_n*q
                QS(Iz, 2)%S(I_n, 1)=Q_LAT(I_n, 3, Iz )/I_n*q
                q=q*s
            ENDDO
        ENDDO
        CALL PREPARE_GREENS_SCALARS_TABLES(s_table, s_pow_table, SECS_1D%sc_h_lat)
        CALL PREPARE_GREENS_SCALARS_TABLES(s_table, s_pow_table, SECS_1D%sc_h_r)
        SECS_1D%sc_h_lat%TENSOR_TYPE=COLLOC_KERNEL
        SECS_1D%sc_h_r%TENSOR_TYPE=COLLOC_KERNEL
        CALL SERIES_TO_TABLE_FUNC_SERIAL(QS(:,1), SECS_1D%sc_h_lat)
        CALL SERIES_TO_TABLE_FUNC_SERIAL(QS(:,2), SECS_1D%sc_h_r)
        CALL DEALLOCATE_SERIES(QS(:,1))
        CALL DEALLOCATE_SERIES(QS(:,2))
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D_PL(Q_LAT, Sf,&
            theta_p, phi_p,  theta_s, phi_s, E, F_t, F_p) 
        COMPLEX(DP), INTENT(IN) :: Q_LAT(:,:), Sf(:)
        REAL(DP), INTENT(IN) :: theta_p(:), phi_p(:)
        REAL(DP), INTENT(IN) :: theta_s(:)
        REAL(DP), INTENT(IN) :: phi_s(:)
        COMPLEX(DP), INTENT(INOUT) :: E(:, :, E_THETA:)
        COMPLEX(DP), ALLOCATABLE, INTENT(INOUT) :: F_t(:), F_p(:)
        INTEGER ::  I_p
        INTEGER :: I, N_sites, Nshs, Nf
        N_sites=SIZE(phi_s)
        Nshs=SIZE(Q_LAT,2)
        Nf=SIZE(Q_LAT, 1)
        IF (.NOT. ALLOCATED(F_t)) THEN
            ALLOCATE(F_t(Nf), F_p(Nf))
        ENDIF
        E=C_ZERO


        DO I_p=1, SIZE(Sf)
            DO I=1, N_sites
                CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE(Q_LAT, &
                    theta_p(I_p), phi_p(I_p), &
                    theta_s(I), phi_s(I),  F_t, F_p)
                E(:, I, E_THETA)=E(:, I, E_THETA)+Sf(I_p)*F_p
                E(:, I, E_PHI)=E(:, I, E_PHI)-Sf(I_p)*F_t
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE GET_SECS_E_FIELD_LAT_INTEGRALS_SPH_SC(Nr, N, dphi, start_phi,  Nphi, theta_s, coeffs, &
           SECS_src, E)
        INTEGER, INTENT(IN) :: Nr, N
        COMPLEX(DP), INTENT(IN) :: coeffs(Nr, 1:N)
        REAL(DP), INTENT(IN) :: theta_s(0:)
        REAL(DP), INTENT(IN) :: dphi, start_phi
        INTEGER, INTENT(IN) :: Nphi(2)
        TYPE(SECS_SOURCE_TYPE), INTENT(IN) :: SECS_src
        COMPLEX(DP), INTENT(INOUT) :: E(Nr, SIZE(theta_s)-1 , E_THETA:E_R, Nphi(1):Nphi(2)  )
        TYPE(TENSOR_COMPONENT_SERIES), ALLOCATABLE :: QS(:)
        TYPE(GREEN_SCALARS_TABLE_TYPE) ::  SC_E
        COMPLEX(DP) :: E0(Nr, 3)
        INTEGER, PARAMETER :: Ng=4
        REAL(DP), ALLOCATABLE  :: W_theta(:,:), theta_g(:,:)
        REAL(DP) :: W_phi(Ng), phi_g(Ng)
        REAL(DP) ::  phi0, s_theta
        INTEGER :: I_theta, I_phi
        INTEGER :: J_theta, J_phi
        INTEGER :: I
        REAL(DP) :: s, q
        s=SECS_src%r_s/(SECS_src%r_s+SECS_src%h_p)
        
        ALLOCATE(QS(1))
        CALL ALLOCATE_SERIES(N, Nr, QS(1))
        E=C_ZERO


        q=s/SECS_src%r_s/PI4
        DO I=1, N
            QS(1)%S(I, :)=coeffs(:, I)/I*q
            q=q*s
        ENDDO
        
        CALL PREPARE_GREENS_SCALARS_TABLES(s_table, s_pow_table, SC_E)
        SC_E%TENSOR_TYPE=COLLOC_KERNEL
        CALL SERIES_TO_TABLE_FUNC_SERIAL(QS, SC_E)
        CALL DEALLOCATE_SERIES(QS)
        DEALLOCATE(QS)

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
                        CALL CALCULATE_E_FIELD_SECS_SCALARS_MANY(&
                            theta_g(J_theta, I_theta), phi0, SECS_src, &
                            SC_E, E0)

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
    
    SUBROUTINE CALCULATE_E_FIELD_SECS_WRP(theta, phi, r, p, E)
        REAL(DP), INTENT(IN) :: theta, phi, r
        CLASS(*), POINTER, INTENT(IN) :: p
        COMPLEX(DP), INTENT(INOUT) :: E(3)
        SELECTTYPE(p)
            TYPE IS (SECS_1D_DATA)
                CALL CALCULATE_E_FIELD_SECS(&
                    theta, phi, r, p, E)
            TYPE IS (SECS_1D_DATA_SCALARS)
                CALL CALCULATE_E_FIELD_SECS_SCALARS(&
                    theta, phi, r, p, E)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_H_FIELD_SECS_WRP(theta, phi, r, p, H)
        REAL(DP), INTENT(IN) :: theta, phi, r
        CLASS(*), POINTER, INTENT(IN) :: p
        COMPLEX(DP), INTENT(INOUT) :: H(3)
        SELECTTYPE(p)
            TYPE IS (SECS_1D_DATA)
                CALL CALCULATE_H_FIELD_SECS(&
                    theta, phi, r, p, H)
            TYPE IS (SECS_1D_DATA_SCALARS)
                CALL CALCULATE_H_FIELD_SECS_SCALARS(&
                    theta, phi, r, p, H)
        ENDSELECT
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_FIELD_SECS(theta, phi, r, SECS_1D, E)
        REAL(DP), INTENT(IN) :: theta, phi, r
        TYPE(SECS_1D_DATA), INTENT(IN) :: SECS_1D
        COMPLEX(DP), INTENT(INOUT) :: E(3)
        REAL(DP) :: z0
        INTEGER :: Iz, I_pole
        COMPLEX(DP) :: F_t, F_p
        z0=SECS_1D%r_m-r
        Iz=MINLOC(ABS(SECS_1D%z-z0),1)
        E=C_ZERO
        DO I_pole=1, SIZE(SECS_1D%SECS_src%Sf)
            CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE(&
                SECS_1D%qt_e(:,Iz), &
                SECS_1D%SECS_src%theta_p(I_pole), SECS_1D%SECS_src%phi_p(I_pole), &
                theta, phi,  F_t, F_p)
            E(E_THETA)=E(E_THETA)+F_p*SECS_1D%SECS_src%Sf(I_pole)
            E(E_PHI)=E(E_PHI)-F_t*SECS_1D%SECS_src%Sf(I_pole)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_E_FIELD_SECS_SCALARS(theta, phi, r, SECS_1D, E)
        REAL(DP), INTENT(IN) :: theta, phi, r
        TYPE(SECS_1D_DATA_SCALARS), INTENT(IN) :: SECS_1D
        COMPLEX(DP), INTENT(INOUT) :: E(3)
        REAL(DP) :: z0
        INTEGER :: Iz, I_pole

        REAL(DP) :: theta_p, phi_p
        COMPLEX(DP)::v(1, 1)

        INTEGER :: II(1)
        REAL(DP) :: sin_alpha2, sin_alpha(1)
        REAL(DP) :: sin_beta, cos_beta
        
        z0=SECS_1D%r_m-r
        Iz=MINLOC(ABS(SECS_1D%z-z0),1)
        E=C_ZERO
        DO I_pole=1, SIZE(SECS_1D%SECS_src%Sf)
            theta_p=SECS_1D%SECS_src%theta_p(I_pole)
            phi_p=SECS_1D%SECS_src%phi_p(I_pole)
            CALL GET_ANGULAR_DIST(theta_p, theta,&
                phi_p, phi, sin_alpha2)

            sin_alpha=SQRT(sin_alpha2)

            CALL GET_ROTATION_ANGLE_SCALED(theta_p, phi_p, theta,&
                phi, sin_beta, cos_beta)

            II=GET_INTERVAL(sin_alpha, SECS_1D%sc_e%TABLE)
            II(1)=MAX(II(1),0)

            v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SECS_1D%sc_e%TF(Iz))
            v=v*SECS_1D%SECS_src%Sf(I_pole)
            E(E_THETA)=E(E_THETA) -  v(1,1)*sin_beta
            E(E_PHI)=E(E_PHI) + v(1,1)*cos_beta

        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_E_FIELD_SECS_SCALARS_MANY(theta, phi, SECS_src, SECS_TABLE, E)
        REAL(DP), INTENT(IN) :: theta, phi
        TYPE(SECS_SOURCE_TYPE), INTENT(IN) :: SECS_src
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN) ::  SECS_TABLE
        COMPLEX(DP), INTENT(INOUT) :: E(:,:)
        INTEGER ::  I_pole

        REAL(DP) :: theta_p, phi_p
        COMPLEX(DP)::v(1, SIZE(E, 1) )

        INTEGER :: II(1)
        REAL(DP) :: sin_alpha2, sin_alpha(1)
        REAL(DP) :: sin_beta, cos_beta
        
        E=C_ZERO
        DO I_pole=1, SIZE(SECS_src%Sf)
            theta_p=SECS_src%theta_p(I_pole)
            phi_p=SECS_src%phi_p(I_pole)
            CALL GET_ANGULAR_DIST(theta_p, theta,&
                phi_p, phi, sin_alpha2)

            sin_alpha=SQRT(sin_alpha2)

            CALL GET_ROTATION_ANGLE_SCALED(theta_p, phi_p, theta,&
                phi, sin_beta, cos_beta)

            II=GET_INTERVAL(sin_alpha, SECS_TABLE%TABLE)
            II(1)=MAX(II(1),0)

            v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SECS_TABLE%TF(1))
            v=v*SECS_src%Sf(I_pole)
            E(:, E_THETA)=E(:, E_THETA) -  v(1, :)*sin_beta
            E(:, E_PHI)=E(:, E_PHI) + v(1, :)*cos_beta

        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_H_FIELD_SECS(theta, phi, r, SECS_1D, H)
        REAL(DP), INTENT(IN) :: theta, phi, r
        TYPE(SECS_1D_DATA), INTENT(IN) :: SECS_1D
        COMPLEX(DP), INTENT(INOUT) :: H(H_THETA:)
        REAL(DP) :: z0
        INTEGER :: Iz, I_pole
        COMPLEX(DP) :: F_t, F_p, F_r
        z0=SECS_1D%r_m-r
        Iz=MINLOC(ABS(SECS_1D%z-z0),1)
        H=C_ZERO
        DO I_pole=1, SIZE(SECS_1D%SECS_src%Sf)
            CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE(&
                SECS_1D%qt_h(:, 1, Iz), &
                SECS_1D%SECS_src%theta_p(I_pole), SECS_1D%SECS_src%phi_p(I_pole), &
                theta, phi,  F_t, F_p)
                H(H_THETA)=H(H_THETA)+F_t*SECS_1D%SECS_src%Sf(I_pole)
                H(H_PHI)=H(H_PHI)+F_p*SECS_1D%SECS_src%Sf(I_pole)

            CALL CALCULATE_TOTAL_RAD_FIELD_FOR_SYMMETRIC_SOURCE(&
                SECS_1D%qt_h(:, 2, Iz), &
                SECS_1D%SECS_src%theta_p(I_pole), SECS_1D%SECS_src%phi_p(I_pole), &
                theta, phi,  F_r)
                H(H_R)=H(H_R)+F_r*SECS_1D%SECS_src%Sf(I_pole)
        ENDDO
    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_H_FIELD_SECS_SCALARS(theta, phi, r, SECS_1D, H)
        REAL(DP), INTENT(IN) :: theta, phi, r
        TYPE(SECS_1D_DATA_SCALARS), INTENT(IN) :: SECS_1D
        COMPLEX(DP), INTENT(INOUT) :: H(H_THETA:H_R)
        REAL(DP) :: z0
        INTEGER :: Iz, I_pole

        REAL(DP) :: theta_p, phi_p
        COMPLEX(DP)::v(1, 1)

        INTEGER :: II(1)
        REAL(DP) :: sin_alpha2, sin_alpha(1)
        REAL(DP) :: sin_beta, cos_beta
        
        z0=SECS_1D%r_m-r
        Iz=MINLOC(ABS(SECS_1D%z-z0),1)
        H=C_ZERO
        DO I_pole=1, SIZE(SECS_1D%SECS_src%Sf)
            theta_p=SECS_1D%SECS_src%theta_p(I_pole)
            phi_p=SECS_1D%SECS_src%phi_p(I_pole)
            CALL GET_ANGULAR_DIST(theta_p, theta,&
                phi_p, phi, sin_alpha2)

            sin_alpha=SQRT(sin_alpha2)

            CALL GET_ROTATION_ANGLE_SCALED(theta_p, phi_p, theta,&
                phi, sin_beta, cos_beta)

            II=GET_INTERVAL(sin_alpha, SECS_1D%sc_h_lat%TABLE)
            II(1)=MAX(II(1),0)

            v=CALCULATE_DERIV_1_BY_TABLE(II, sin_alpha, SECS_1D%sc_h_lat%TF(Iz))
            v=-v*SECS_1D%SECS_src%Sf(I_pole)

            H(H_THETA)=H(H_THETA)+v(1,1)*cos_beta
            H(H_PHI)=H(H_PHI)+v(1,1)*sin_beta
            v=CALCULATE_FUNC_BY_TABLE(II, sin_alpha, SECS_1D%sc_h_r%TF(Iz))
            H(H_R)=H(H_R)+v(1,1)
        ENDDO
    ENDSUBROUTINE
ENDMODULE  
