MODULE SPHERICAL_HARMONICS
    USE PRECISION_CONTROL_MODULE
    PRIVATE
    PUBLIC :: GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES
CONTAINS

    SUBROUTINE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(Nx, N, COS_X,SIN_X,  PM, PD)
        !Schmidt-normalized
        INTEGER, INTENT(IN) :: Nx, N
        REAL(DP), INTENT(IN) :: COS_X(Nx), SIN_X(Nx)
        REAL(DP), INTENT(OUT) :: PM(Nx, 0:N, 0:N)
        REAL(DP), INTENT(OUT) :: PD(Nx, 0:N, 0:N)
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
        PD(:,0,1)=SIN_X
        DO I_n=2,N
            PD(:,0,I_n)=(R_TWO*I_n-R_ONE)*PM(:,0,I_n-1)*SIN_X+PD(:,0,I_n-2)
        ENDDO
        DO I_n=1, N
            DO I_m=1, I_n-1
                PD(:,I_m,I_n)=0.5_DP*(SQRT((I_n+I_m)*(I_n-I_m+R_ONE))*PM(:,I_m-1,I_n)-&
                    SQRT((I_n+I_m+1.D0)*(I_n-I_m))*PM(:,I_m+1, I_n))
            ENDDO
            PD(:,I_n,I_n)=0.5_DP*(SQRT(R_TWO*I_n*(R_TWO*I_n-R_ONE)))*PM(:,I_n-1,I_n)
        ENDDO
        PD=-PD
    ENDSUBROUTINE
ENDMODULE
