MODULE  SECS_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GLOBE_1D_MODULE
    USE GEMMIE_CONSTANTS
    USE GAUSS_INTEGRATION_MODULE
    USE SOURCES_MODULE
    USE CARTESIAN_DATA_TYPES
    USE PROJECTIONS_MODULE
    USE LEGENDRE_POLYNOMIALS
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
    PUBLIC :: GET_SECS_E_FIELD_LAT_INTEGRALS_SPH
    PUBLIC :: GET_SECS_E_FIELD_LAT_INTEGRALS_CART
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

    SUBROUTINE GET_SECS_E_FIELD_LAT_INTEGRALS_SPH(Nr, N, dphi, start_phi,  Nphi, theta_s, coeffs, &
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

    SUBROUTINE GET_SECS_E_FIELD_LAT_INTEGRALS_CART(Cart_domain, PROJ, N, Ngz, coeffs, Wz, zg, SECS_src, E)
        TYPE(CART_DOMAIN_SHAPE_TYPE), INTENT(IN) :: Cart_domain
        TYPE(PROJ_SUB ), INTENT(IN) :: PROJ
        INTEGER, INTENT(IN) ::  N, Ngz
        COMPLEX(DP), INTENT(IN) :: coeffs(1:N, 1:Ngz, 1:Cart_domain%Nz )
        REAL(DP), INTENT(IN) :: zg(Ngz, 1:Cart_domain%Nz), Wz(Ngz, 1:Cart_domain%Nz)
        TYPE(SECS_SOURCE_TYPE), INTENT(IN) :: SECS_src
        COMPLEX(DP), INTENT(INOUT) :: E( :, :, :, :, :, :, Cart_domain%Ny_loc(1):)

        INTEGER, PARAMETER :: Ng=8
        REAL(DP) :: W_x(Ng), x_g(Ng)
        REAL(DP) :: W_y(Ng), y_g(Ng)
        COMPLEX(DP) :: E0(E_THETA:E_R)
        INTEGER :: I,  Iz, Izg
        INTEGER :: Ix, Iy, Jy, Jx
        COMPLEX(DP), ALLOCATABLE :: CC(:, :)
        REAL(DP) :: s, q, y0, x0
        REAL(DP) :: pol_x(Ng, 0:Cart_domain%Px)
        REAL(DP) :: pol_y(Ng, 0:Cart_domain%Py)
        REAL(DP) :: pol_z(Ngz, 0:Cart_domain%Pz)

        E=C_ZERO

        s=SECS_src%r_s/(SECS_src%r_s+SECS_src%h_p)
        ALLOCATE(CC(1, N))

        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, Cart_domain%dx,&
            x_g, W_x)
        W_x=W_x/Cart_domain%dx

        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO, Cart_domain%dy,&
            y_g, W_y)
        W_y=W_y/Cart_domain%dy


        pol_x=COMPUTE_LEGENDRE_POLYNOMIALS(x_g, R_ZERO, Cart_domain%dx, Cart_domain%Px)
        DO Jx=1, Ng
            pol_x(Jx,:)=pol_x(Jx,:)*W_x(Jx)
        ENDDO
        pol_y=COMPUTE_LEGENDRE_POLYNOMIALS(y_g, R_ZERO, Cart_domain%dy, Cart_domain%Py)
        
        DO Jy=1, Ng
            pol_y(Jy,:)=pol_y(Jy,:)*W_y(Jy)
        ENDDO

        DO Iz=1, Cart_domain%Nz
            pol_z=COMPUTE_LEGENDRE_POLYNOMIALS(zg(:, Iz), &
                Cart_domain%z(Iz-1), Cart_domain%z(Iz), Cart_domain%Pz)
            DO Izg=1, Ngz
                q=s/SECS_src%r_s
                DO I=1, N
                    CC(1, I)=coeffs(I, Izg, Iz)/I*q
                    q=q*s
                ENDDO
                pol_z(Izg, :)=pol_z(Izg, :)*Wz(Izg, Iz)

                DO Iy=Cart_domain%Ny_loc(1), Cart_domain%Ny_loc(2)
                    DO Jy=1, Ng
                        y0=(Iy-1)*Cart_domain%dy+y_g(Jy)-Cart_domain%Y_origin
                        DO Ix=1, Cart_domain%Nx
                            DO Jx=1, Ng
                                x0=(Ix-1)*Cart_domain%dx+x_g(Jx)-Cart_domain%X_origin
                                CALL CALCULATE_SECS_BASED_FIELD_FOR_SITE_CART(&
                                    N, x0, y0, zg(Izg, Iz), PROJ, CC, SECS_src, E0)

                                CALL CALCULATE_EXPANSION_COEFFICIENTS(Iz, &
                                    Cart_domain%Pz, Cart_domain%Px, Cart_domain%Py, &
                                    pol_z(Izg,:), pol_x(Jx,:), pol_y(Jy,:),&
                                    E0, E(:,:,:,:,:, Ix, Iy) )
                            ENDDO
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_SECS_BASED_FIELD_FOR_SITE_CART(Nshs, x0, y0, z0, PROJ, coeffs, SECS_src, E)
        INTEGER, INTENT(IN) :: Nshs
        REAL(DP), INTENT(IN) :: x0, y0, z0
        TYPE(PROJ_SUB ), INTENT(IN) :: PROJ
        COMPLEX(DP), INTENT(IN) :: coeffs(1,1:Nshs)
        TYPE(SECS_SOURCE_TYPE), INTENT(IN) :: SECS_src
        COMPLEX(DP), INTENT(INOUT) :: E(3)

        REAL(DP) :: theta, phi, angle
        COMPLEX(DP) :: E0(E_THETA:E_R)
        COMPLEX(DP) :: F_t(1), F_p(1)
        REAL(DP) :: proj_data(SIZE(PROJ%add_data))
        REAL(DP) :: ca, sa
        INTEGER :: I_p

        
        proj_data=PROJ%add_data
        proj_data(1)=PROJ%add_data(1)-z0

        CALL PROJ%CART_TO_SPH(x0, y0, theta, phi, proj_data)
        E0=C_ZERO
        DO I_p=1, SIZE(SECS_src%Sf)
            CALL CALCULATE_TOTAL_LAT_FIELD_FOR_SYMMETRIC_SOURCE(coeffs, &
                SECS_src%theta_p(I_p), SECS_src%phi_p(I_p), &
                theta, phi,  F_t, F_p)
            E0(E_THETA)=E0(E_THETA)+SECS_src%Sf(I_p)*F_p(1)
            E0(E_PHI)=E0(E_PHI)-SECS_src%Sf(I_p)*F_t(1)
        ENDDO

        angle= PROJ%GET_ANGLE_SPH(theta, phi, proj_data)
        ca=COS(angle)
        sa=SIN(angle)
        E(E_THETA)=-E0(E_THETA)*ca-E0(E_PHI)*sa
        E(E_PHI)=-E0(E_THETA)*sa+E0(E_PHI)*ca
        E(E_R)=C_ZERO

    ENDSUBROUTINE

    !J_BNDS(:,1)=[1, 1, 0,0,0,   1,  Domain%Ny_loc(1)]
    !J_BNDS(:,2)=[Domain%Nz, 3, Pz, Px, Py,  Domain%Nx,   Domain%Ny_loc(2)]
    SUBROUTINE CALCULATE_EXPANSION_COEFFICIENTS(Iz, Pz, Px, Py, az, ax, ay, E0, E )
        INTEGER, INTENT(IN) :: Iz, Pz, Px, Py
        REAL(DP), INTENT(IN) :: az(0:), ax(0:), ay(0:)
        COMPLEX(DP), INTENT(IN) :: E0(3)
        COMPLEX(DP), INTENT(INOUT) :: E(1:,:,0:,0:,0:)
        INTEGER :: Ipx, Ipy, Ipz
        REAL(DP) :: Sx, Sy, Sz, S
        DO Ipy=0, Py
            Sy=(R_TWO*Ipy+R_ONE)*ay(Ipy)
            DO Ipx=0, Px
                Sx=(R_TWO*Ipx+R_ONE)*ax(Ipx)
                DO Ipz=0, Pz 
                    Sz=(R_TWO*Ipz+R_ONE)*az(Ipz)
                    S=Sx*Sy*Sz
                    E(Iz,:,Ipz, Ipx, Ipy)=E(Iz,:, Ipz, Ipx, Ipy)+E0*S
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE

ENDMODULE  
