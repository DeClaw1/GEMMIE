MODULE SPHERICAL_HARMONICS
    USE PRECISION_CONTROL_MODULE
    PRIVATE
    
    INTERFACE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES
        MODULE PROCEDURE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD
        MODULE PROCEDURE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM
    ENDINTERFACE
    PUBLIC :: GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES
    PUBLIC :: EXPAND_BR
CONTAINS

    SUBROUTINE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD(Nx, N, COS_X,SIN_X,  PM, PD)
        !Schmidt-normalized
        INTEGER, INTENT(IN) :: Nx, N
        REAL(DP), INTENT(IN) :: COS_X(Nx), SIN_X(Nx)
        REAL(DP), INTENT(OUT) :: PM(Nx, 0:N, 0:N)
        REAL(DP), INTENT(OUT) :: PD(Nx, 0:N, 0:N)
        INTEGER :: I_n, I_m

        PD=R_ZERO
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM(Nx, N, COS_X,SIN_X,  PM)

        PD(:,0,1)=-SIN_X
        DO I_n=2,N
            PD(:,0,I_n)=-(R_TWO*I_n-R_ONE)*PM(:,0,I_n-1)*SIN_X+PD(:,0,I_n-2)
        ENDDO
        DO I_n=1, N
            DO I_m=1, I_n-1
                PD(:,I_m,I_n)=-0.5_DP*(SQRT((I_n+I_m)*(I_n-I_m+R_ONE))*PM(:,I_m-1,I_n)+&
                    SQRT((I_n+I_m+1.D0)*(I_n-I_m))*PM(:,I_m+1, I_n))
            ENDDO
            PD(:,I_n,I_n)=-0.5_DP*SQRT(R_TWO*I_n)*PM(:,I_m-1,I_n)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM(Nx, N, COS_X,SIN_X,  PM)
        !Schmidt-normalized
        INTEGER, INTENT(IN) :: Nx, N
        REAL(DP), INTENT(IN) :: COS_X(Nx), SIN_X(Nx)
        REAL(DP), INTENT(OUT) :: PM(Nx, 0:N, 0:N)
        INTEGER :: I_n, I_m
        REAL(DP) :: a, b

        PM=R_ZERO
        PD=R_ZERO
        PM(:,0,0)=R_ONE
        PM(:,0,1)=COS_X
        DO I_n=1,N-1
            PM(:,I_n,I_n)=-SQRT(R_ONE-R_ONE/(R_TWO*I_n))*SIN_X*PM(:,I_n-1,I_n-1)
            PM(:,I_n,I_n+1)=COS_X*SQRT(R_TWO*I_n+R_ONE)*PM(:,I_n,I_n)
        ENDDO
        PM(:, N, N)=-SQRT(R_ONE-R_ONE/(R_TWO*N))*SIN_X*PM(:, N-1, N-1)

        DO I_n=2, N
            DO I_m=0, I_n-1
                a = I_n**2 - I_m**2 
                b = R_TWO*I_n - R_ONE
                PM(:,I_m, I_n) = (b*COS_X*PM(:, I_m,  I_n-1)-&
                    SQRT(a-b)*PM(:, I_m, I_n-2))/SQRT(a)
            ENDDO
        ENDDO

    ENDSUBROUTINE


    SUBROUTINE EXPAND_BR(N, Br, theta_s, phi_s, coeffs)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: Br(:,:,:)
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: coeffs(-N:N, 1:N, SIZE(Br,3))
        REAL(DP) :: COS_THETA(1), SIN_THETA(1)
        REAL(DP) :: PM(1, 0:N, 0:N)
        COMPLEX(DP) :: EXP_PHI(-N:N, SIZE(phi_s))
        REAL(DP) :: W_theta(SIZE(theta_s)), W_phi(SIZE(phi_s))
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, I_t
        REAL(DP) :: s

        coeffs=C_ZERO
        W_theta=theta_s(2)-theta_s(1) ! UNIFORM GRID
        W_phi=phi_s(2)-phi_s(1) !UNIFORM GRID
        DO I_phi=1, SIZE(phi_s)
            DO I_m=-N, N
                EXP_PHI(I_m, I_phi)=EXP(-C_IONE*I_m*phi_s(I_phi))
            ENDDO
            EXP_PHI(0, I_phi)=C_ONE
        ENDDO
        
        DO I_theta=1, SIZE(theta_s)
            COS_THETA=COS(theta_s(I_theta))
            SIN_THETA=SIN(theta_s(I_theta))
            CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(1, N, &
                COS_THETA, SIN_THETA,  PM)

            DO I_n=1,N
                DO I_m=0, N
                    PM(:,I_m,I_n)=-PM(:, I_m,I_n)/4.0_DP/PI*(R_TWO*I_n+R_ONE)/I_n
                ENDDO
            ENDDO


            DO I_phi=1, SIZE(phi_s)
                DO I_t=1, SIZE(Br, 3)
                    DO I_n=1,N
                        DO I_m=0, I_n
                            coeffs(I_m, I_n, I_t)=coeffs(I_m, I_n, I_t) &
                                +Br(I_theta, I_phi, I_t)*PM(1, I_m, I_n)*EXP_PHI(I_m,I_phi) &
                                *W_theta(I_theta)*W_phi(I_phi)*SIN_THETA(1)
                        ENDDO
                        s=-R_ONE
                        DO I_m=1, I_n
                            coeffs(-I_m, I_n, I_t)=coeffs(-I_m, I_n, I_t) &
                                +Br(I_theta, I_phi, I_t)*PM(1, I_m, I_n)*EXP_PHI(-I_m,I_phi) &
                                *W_theta(I_theta)*W_phi(I_phi)*SIN_THETA(1)*s
                            s=-s
                        ENDDO
                    ENDDO
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE
ENDMODULE
