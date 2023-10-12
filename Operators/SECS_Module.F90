MODULE  SECS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GLOBE_1D_MODULE
    USE GEMMIE_CONSTANTS
    USE GAUSS_INTEGRATION_MODULE
    USE SOURCES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE PROJECTIONS_MODULE
    IMPLICIT NONE
    PRIVATE
    
    TYPE SECS_SOURCE_TYPE
        COMPLEX(DP), ALLOCATABLE :: Sf(:)
        REAL(DP), ALLOCATABLE :: theta_p(:), phi_p(:)
        REAL(DP) :: h_p, r_s
        INTEGER :: N=2500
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
    PUBLIC :: GET_SECS_E_FIELD_LAT_INTEGRALS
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

        q=s/r_s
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

        q=s/r_s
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

        q=s/r_s
        DO I_n=1, Nshs
            CC(:, I_n)=Q_LAT(:, I_n)/I_n*q
            q=q*s
        ENDDO
        
        CALL CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D_PL(CC, Sf,&
            theta_p, phi_p,  theta_s, phi_s, E, F_t, F_p)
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

    SUBROUTINE GET_SECS_E_FIELD_LAT_INTEGRALS(Nr, N, dphi, start_phi,  Nphi, theta_s, coeffs, &
           SECS_src, E)
        INTEGER, INTENT(IN) :: Nr, N
        COMPLEX(DP), INTENT(IN) :: coeffs(Nr, 1:N)
        REAL(DP), INTENT(IN) :: theta_s(0:)
        REAL(DP), INTENT(IN) :: dphi, start_phi
        INTEGER, INTENT(IN) :: Nphi(2)
        TYPE(SECS_SOURCE_TYPE), INTENT(IN) :: SECS_src
        COMPLEX(DP), INTENT(INOUT) :: E(Nr, SIZE(theta_s)-1 , E_THETA:E_R, Nphi(1):Nphi(2)  )

        INTEGER, PARAMETER :: Ng=8
        REAL(DP) :: W_theta(Ng), theta_g(Ng)
        REAL(DP) :: W_phi(Ng), phi_g(Ng), phi_g2(Ng)
        REAL(DP) :: dphi2, phi0
        COMPLEX(DP) :: E0(Nr, Ng, E_THETA:E_R)
        INTEGER :: I_theta, I_phi
        INTEGER :: J_theta, J_phi
        INTEGER :: I
        COMPLEX(DP), ALLOCATABLE :: CC(:, :)
        COMPLEX(DP), ALLOCATABLE :: F_t(:), F_p(:)
        REAL(DP) :: s, q
        s=SECS_src%r_s/(SECS_src%r_s+SECS_src%h_p)
        
        ALLOCATE(CC(Nr, N))
        ALLOCATE(F_t(Nr), F_p(Nr))
        E=C_ZERO


        q=s/SECS_src%r_s
        DO I=1, N
            CC(:, I)=coeffs(:, I)/I*q
            q=q*s
        ENDDO

        E=C_ZERO
        dphi2=dphi/R_TWO
        
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, dphi,&
            phi_g, W_phi)
        DO I_phi=Nphi(1), Nphi(2)
            phi0=dphi*(I_phi-0.5_DP)+start_phi
            DO I_theta=1, SIZE(theta_s)-1
                CALL GET_GAUSS_WEIGHTS_NODES(theta_s(I_theta-1),&
                    theta_s(I_theta), theta_g, W_theta)
                DO J_phi=1, Ng
                    phi_g2=phi0+phi_g(J_phi)

                    CALL CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D_PL(&
                        CC, SECS_src%Sf, SECS_src%theta_p, SECS_src%phi_p, &
                        theta_g, phi_g2,  E0, F_t, F_p)

                    DO J_theta=1, Ng
                        E(:, I_theta, E_THETA, I_phi)=&
                            E(:, I_theta, E_THETA, I_phi)&
                            +E0(:, J_theta, E_THETA)&
                            *W_theta(J_theta)*W_phi(J_phi)

                        E(:, I_theta, E_PHI, I_phi)=&
                            E(:, I_theta, E_PHI, I_phi)&
                            +E0(:, J_theta, E_PHI)&
                            *W_theta(J_theta)*W_phi(J_phi)
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

#ifdef rrr
    SUBROUTINE GET_SECS_E_FIELD_LAT_INTEGRALS_CART(Cart_domain, PROJ, N, Ngz, coeffs, Wz, rg, SECS_src, E)
        INTEGER, INTENT(IN) ::  N
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Cart_domain
        TYPE(PROJ_SUB ), INTENT(IN) :: PROJ
        COMPLEX(DP), INTENT(IN) :: coeffs(1:N, Ngz, 1:Cart_domain%Nz )
        REAL(DP), INTENT(IN) :: rg(Ngz, 1:Cart_domain%Nz), Wz(Ngz, 1:Cart_domain%Nz)
        TYPE(SECS_SOURCE_TYPE), INTENT(IN) :: SECS_src
        COMPLEX(DP), INTENT(INOUT) :: E( :, :, :, :, :, :, :)

        INTEGER, PARAMETER :: Ng=8
        REAL(DP) :: W_x(Ng), x_g(Ng)
        REAL(DP) :: W_y(Ng), y_g(Ng)
        REAL(DP) :: theta_g(1), phi_g(1), angle
        COMPLEX(DP), ALLOCATABLE :: E0(:, :, :), Ex(:), Ey(:)
        INTEGER :: Nd, I,  Iz, Izg
        INTEGER :: Ix, Iy, Jy, Jx
        COMPLEX(DP), ALLOCATABLE :: CC(:, :)
        COMPLEX(DP), ALLOCATABLE :: F_t(:), F_p(:)
        REAL(DP) :: s, q, y0, x0
        REAL(DP) :: proj_data(SIZE(PROJ%add_data))
        s=SECS_src%r_s/(SECS_src%r_s+SECS_src%h_p)
        Nd=Cart_domain%Nz*(Cart_domain%Pz+1)
        ALLOCATE(CC(1, N))
        ALLOCATE(F_t(1), F_p(1))
        ALLOCATE(E0(1, 1, E_THETA:E_R))
        ALLOCATE(Ex(Nd), Ey(Nd))
        E=C_ZERO
        proj_data=PROJ%add_data

        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, Cart_domain%dx,&
            x_g, W_x)

        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, Cart_domain%dy,&
            y_g, W_y)
        E=C_ZERO
        Kz=1
        DO Iz=1, Cart_domain%Nz
            DO Izg=1, Ngz
                q=s/SECS_src%r_s
                DO I=1, N
                    CC(1, I)=coeffs(I, Izg, Iz)/I*q
                    q=q*s
                ENDDO
                proj_data(1)=rg(Kz)
                DO Iy=Cart_domain%Ny_loc(1),Cart_domain%Ny_loc(2)
                    DO Jy=1, Ng
                        y0=(Iy-1)*Cart_domain%dy+y_g(Jy)-Cart_domain%Y_origin
                        DO Ix=1, Cart_domain%Nx
                            DO Jx=1, Ng
                                x0=(Ix-1)*Cart_domain%dx+x_g(Jx)-Cart_domain%X_origin

                                CALL PROJ%CART_TO_SPH(x0, y0, theta_g(1), phi_g(1), proj_data)
                                CALL CALCULATE_TOTAL_E_FIELD_FOR_SECS_POLES_SET_1D_PL(&
                                    CC, SECS_src%Sf, SECS_src%theta_p, SECS_src%phi_p, &
                                    theta_g, phi_g,  E0, F_t, F_p)
                                angle= PROJ%GET_ANGLE_SPH(theta_g(1), phi_g(1), proj_data)
                                ca=COS(angle)
                                sa=SIN(angle)
                                f_x=-E0(1,1, E_THETA)*ca-E0(1,1, E_PHI)*sa
                                f_y=-E0(1,1, E_THETA)*sa+E0(1,1, E_PHI)*ca

                                f_x*leg_pol_x(Jx,:)*leg_pol_y(Jy,:)*leg_pol_z(Jz,:)
                                E=E+
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
                Kz=Kz+1
            ENDDO
        ENDDO
    ENDSUBROUTINE
#endif

ENDMODULE  
