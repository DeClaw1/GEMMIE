MODULE SPHERICAL_HARMONICS
    USE PRECISION_CONTROL_MODULE
    
    USE FFT_Module
    IMPLICIT NONE
    PRIVATE
    
    INTERFACE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES
        MODULE PROCEDURE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD
        MODULE PROCEDURE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM
    ENDINTERFACE


    PUBLIC :: GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES
CONTAINS

#ifdef old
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
                PD(:,I_m,I_n)=-0.5_DP*(SQRT((I_n+I_m)*(I_n-I_m+R_ONE))*PM(:,I_m-1,I_n)&
                    -SQRT((I_n+I_m+1.D0)*(I_n-I_m))*PM(:,I_m+1, I_n))
            ENDDO
            PD(:,I_n,I_n)=-0.5_DP*SQRT(R_TWO*I_n)*PM(:,I_n-1,I_n)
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
                PM(:,I_m, I_n) = (b*COS_X*PM(:, I_m,  I_n-1)&
                    -SQRT(a-b)*PM(:, I_m, I_n-2))/SQRT(a)
            ENDDO
        ENDDO

    ENDSUBROUTINE
#else
    SUBROUTINE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD(Nx, N, COS_X,SIN_X,  PM, PD)
        !Schmidt-normalized
        INTEGER, INTENT(IN) :: Nx, N
        REAL(DP), INTENT(IN) :: COS_X(Nx), SIN_X(Nx)
        REAL(DP), INTENT(OUT) :: PM(Nx, 0:N, 0:N)
        REAL(DP), INTENT(OUT) :: PD(Nx, 0:N, 0:N)
        INTEGER :: I_n, I_m
        REAL(DP) :: s

        PD=R_ZERO
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM(Nx, N, COS_X,SIN_X,  PM)

        PD(:,0,1)=-SIN_X
        DO I_n=2,N
            PD(:,0,I_n)=-(R_TWO*I_n-R_ONE)*PM(:,0,I_n-1)*SIN_X+PD(:,0,I_n-2)
        ENDDO
        s=R_ONE
        DO I_n=1, N
            PD(:, 1, I_n)=-0.5_DP*(SQRT((I_n+R_ONE)*(I_n))*PM(:, 0, I_n)*s&
                -SQRT((I_n+2.D0)*(I_n-1))*PM(:, 2, I_n))
            s=-s
            DO I_m=2, I_n-1 
                PD(:,I_m,I_n)=-0.5_DP*(SQRT((I_n+I_m)*(I_n-I_m+R_ONE))*PM(:,I_m-1,I_n)&
                    -SQRT((I_n+I_m+1.D0)*(I_n-I_m))*PM(:,I_m+1, I_n))
            ENDDO
            PD(:,I_n,I_n)=-0.5_DP*SQRT(R_TWO*I_n)*PM(:,I_n-1,I_n)
        ENDDO
    ENDSUBROUTINE
#endif

    SUBROUTINE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM(Nx, N, COS_X,SIN_X,  PM)
        !Schmidt-normalized
        INTEGER, INTENT(IN) :: Nx, N
        REAL(DP), INTENT(IN) :: COS_X(Nx), SIN_X(Nx)
        REAL(DP), INTENT(OUT) :: PM(Nx, 0:N, 0:N)
        INTEGER :: I_n, I_m
        REAL(DP) :: a, b

        PM=R_ZERO
        PM(:,0,0)=-R_ONE
        PM(:,0,1)=COS_X
        DO I_n=1,N-1
            PM(:,I_n,I_n)=SQRT(R_ONE-R_ONE/(R_TWO*I_n))*SIN_X*PM(:,I_n-1,I_n-1)
            PM(:,I_n,I_n+1)=COS_X*SQRT(R_TWO*I_n+R_ONE)*PM(:,I_n,I_n)
        ENDDO
        PM(:, N, N)=SQRT(R_ONE-R_ONE/(R_TWO*N))*SIN_X*PM(:, N-1, N-1)

        PM(:,0,0)=R_ONE
        DO I_n=2, N
            a = I_n**2 
            b = R_TWO*I_n - R_ONE
            PM(:,0, I_n) = (b*COS_X*PM(:, 0,  I_n-1)&
                -SQRT(a-b)*PM(:, 0, I_n-2))/SQRT(a)
            DO I_m=1, I_n-1
                a = I_n**2 - I_m**2 
                b = R_TWO*I_n - R_ONE
                PM(:,I_m, I_n) = (-b*COS_X*PM(:, I_m,  I_n-1)&
                    -SQRT(a-b)*PM(:, I_m, I_n-2))/SQRT(a)
            ENDDO
        ENDDO

    ENDSUBROUTINE

    PURE SUBROUTINE GET_NEXT_ASSOCIATED_LEGENDRE_POLYNOMAIL_ALONG_N(N, M,  COS_X, Anm, Bnm,  P)
        INTEGER, INTENT(IN) ::  N, M
        REAL(DP), INTENT(IN) :: COS_X
        REAL(DP), INTENT(IN) :: Anm(2:, 0:), Bnm(2:, 0:)
        REAL(DP), INTENT(INOUT) :: P(-2:0)
        P(-2)=P(-1)
        P(-1)=P(0)
        P(0)=Anm(N, M)*P(-1)*COS_X+Bnm(N, M)*P(-2)
    ENDSUBROUTINE

    PURE SUBROUTINE GET_NEXT_ASSOCIATED_LEGENDRE_POLYNOMAIL_ALONG_N_V(N, COS_X, Anm, Bnm,  P)
        INTEGER, INTENT(IN) ::  N
        REAL(DP), INTENT(IN) :: COS_X(:)
        REAL(DP), INTENT(IN) :: Anm(2:), Bnm(2:)
        REAL(DP), INTENT(INOUT) :: P(SIZE(COS_X), -2:0)
        P(:,-2)=P(:,-1)
        P(:,-1)=P(:,0)
        P(:,0)=Anm(N)*P(:, -1)*COS_X+Bnm(N)*P(:, -2)
    ENDSUBROUTINE





ENDMODULE
