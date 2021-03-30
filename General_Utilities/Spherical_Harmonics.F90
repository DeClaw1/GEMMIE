MODULE SPHERICAL_HARMONICS
    USE PRECISION_CONTROL_MODULE
    
    USE FFT_Module
    USE TIMER_MODULE
    IMPLICIT NONE
    PRIVATE
    
    INTERFACE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES
        MODULE PROCEDURE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD
        MODULE PROCEDURE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM
    ENDINTERFACE

    INTEGER, PUBLIC, PARAMETER :: GAUSS_QUADRATURE=-1
    INTEGER, PUBLIC, PARAMETER :: FEJER_QUADRATURE=0
    INTEGER, PUBLIC, PARAMETER :: CENTRE_BASED_QUADRATURE=1

    PUBLIC :: GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES
    PUBLIC :: EXPAND_BR, GET_EPS_N_M_BY_BR,  CALCULATE_BR, GET_EPS_N_M_BY_Bt_Bp
    PUBLIC :: CALCULATE_ANGULAR_DERIVATIVES, CALC_D2_PSI
    PUBLIC :: CALCULATE_ANGULAR_DERIVATIVES2
    PUBLIC :: CALCULATE_CURL_R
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
                PD(:,I_m,I_n)=-0.5_DP*(SQRT((I_n+I_m)*(I_n-I_m+R_ONE))*PM(:,I_m-1,I_n)&
                    -SQRT((I_n+I_m+1.D0)*(I_n-I_m))*PM(:,I_m+1, I_n))
            ENDDO
            PD(:,I_n,I_n)=-0.5_DP*SQRT(R_TWO*I_n)*PM(:,I_n-1,I_n)
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD_NRM(Nx, N, COS_X,SIN_X,  PM, PD)
        !Schmidt-normalized
        INTEGER, INTENT(IN) :: Nx, N
        REAL(DP), INTENT(IN) :: COS_X(Nx), SIN_X(Nx)
        REAL(DP), INTENT(OUT) :: PM(Nx, 0:N, 0:N)
        REAL(DP), INTENT(OUT) :: PD(Nx, 0:N, 0:N)
        INTEGER :: I_n, I_m

        PD=R_ZERO
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_NRM(Nx, N, COS_X,SIN_X,  PM)

        PD(:,0,1)=-R_ONE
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

    SUBROUTINE GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_NRM(Nx, N, COS_X,SIN_X,  PM)
        !Schmidt-normalized
        INTEGER, INTENT(IN) :: Nx, N
        REAL(DP), INTENT(IN) :: COS_X(Nx), SIN_X(Nx)
        REAL(DP), INTENT(OUT) :: PM(Nx, 0:N, 0:N)
        INTEGER :: I_n, I_m
        REAL(DP) :: a, b

        PM=R_ZERO
        PM(:,0,0)=R_ONE/SIN_X
        PM(:,0,1)=COS_X/SIN_X
        IF (N>1) THEN
            PM(:, 1, 1)=-SQRT(R_ONE/(R_TWO))
            PM(:, 1, 2)=COS_X*SQRT(R_THREE)*PM(:,1,1)
            DO I_n=2,N-1
                PM(:,I_n,I_n)=-SQRT(R_ONE-R_ONE/(R_TWO*I_n))*SIN_X*PM(:,I_n-1,I_n-1)
                PM(:,I_n,I_n+1)=COS_X*SQRT(R_TWO*I_n+R_ONE)*PM(:,I_n,I_n)
            ENDDO
            PM(:, N, N)=-SQRT(R_ONE-R_ONE/(R_TWO*N))*SIN_X*PM(:, N-1, N-1)
        ELSE
            PM(:, 1, 1)=-SQRT(R_ONE/(R_TWO))
        ENDIF

        DO I_n=2, N
            DO I_m=0, I_n-1
                a = I_n**2 - I_m**2 
                b = R_TWO*I_n - R_ONE
                PM(:,I_m, I_n) = (b*COS_X*PM(:, I_m,  I_n-1)-&
                    SQRT(a-b)*PM(:, I_m, I_n-2))/SQRT(a)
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


    PURE SUBROUTINE GET_NEXT_ASSOCIATED_LEGENDRE_POLYNOMAIL_ALONG_N1(N,  COS_X, Anm, Bnm,  P)
        INTEGER, INTENT(IN) ::  N
        REAL(DP), INTENT(IN) :: COS_X
        REAL(DP), INTENT(IN) :: Anm(2:), Bnm(2:)
        REAL(DP), INTENT(INOUT) :: P(-2:0)
        P(-2)=P(-1)
        P(-1)=P(0)
        P(0)=Anm(N)*P(-1)*COS_X+Bnm(N)*P(-2)
    ENDSUBROUTINE


    SUBROUTINE CALCULATE_COEFFS_FOR_PM(N, Ann, Ann1, Anm, Bnm)
        !Schmidt-normalized
        INTEGER, INTENT(IN) ::  N
        REAL(DP), INTENT(OUT) :: Ann(0:N), Ann1(0:N)
        REAL(DP), INTENT(OUT) :: Anm(2:N, 0:N), Bnm(2:N, 0:N)
        INTEGER :: I_n, I_m
        REAL(DP) :: a, b

        Ann(0)=R_ONE
        Ann1(0)=R_ONE
        DO I_n=1,N
            Ann(I_n)=-SQRT(R_ONE-R_ONE/(R_TWO*I_n))
            Ann1(I_n)=SQRT(R_TWO*I_n+R_ONE)
        ENDDO

        DO I_n=2, N
            DO I_m=0, I_n-1
                a = I_n**2 - I_m**2 
                b = R_TWO*I_n - R_ONE
                Anm(I_n , I_m)=b/SQRT(a)
                Bnm(I_n , I_m)=-SQRT(a-b)/SQRT(a)
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE EXPAND_BR(N, Br, theta_s, phi_s, coeffs, N2)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: Br(:,:,:)
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: coeffs(-N:N, 1:N, SIZE(Br,3))
        INTEGER, INTENT(IN), OPTIONAL :: N2
        REAL(DP) :: COS_THETA(1), SIN_THETA(1)
        REAL(DP) :: PM(1, 0:N, 0:N)
        COMPLEX(DP) :: EXP_PHI(-N:N, SIZE(phi_s))
        REAL(DP) :: W_theta(SIZE(theta_s)), W_phi(SIZE(phi_s))
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, I_t, Nm
        REAL(DP) :: s
        Nm=N
        IF (PRESENT(N2)) Nm=N2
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
                    PM(:,I_m,I_n)=PM(:, I_m,I_n)/4.0_DP/PI*(R_TWO*I_n+R_ONE)
                ENDDO
            ENDDO


            DO I_phi=1, SIZE(phi_s)
                DO I_t=1, SIZE(Br, 3)
                    DO I_n=1,N
                        DO I_m=0, MIN(I_n, N2)
                            coeffs(I_m, I_n, I_t)=coeffs(I_m, I_n, I_t) &
                                +Br(I_theta, I_phi, I_t)*PM(1, I_m, I_n)*EXP_PHI(I_m,I_phi) &
                                *W_theta(I_theta)*W_phi(I_phi)*SIN_THETA(1)
                        ENDDO
                        s=-R_ONE
                        DO I_m=1, MIN(I_n, N2)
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

    SUBROUTINE GET_EPS_N_M_BY_BR(N, Br, Q_type, coeffs)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: Br(:,:,:)
        INTEGER, INTENT(IN) :: Q_type
        COMPLEX(DP), INTENT(OUT) :: coeffs(-N:, 1:, 1:)
        
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        REAL(DP) :: COS_THETA(SIZE(Br,1)), SIN_THETA(SIZE(Br,1))
        COMPLEX(DP)  :: coeffs_t(1:N, -N:N)
        COMPLEX(DP) :: Br_fft(SIZE(Br,1), 0:SIZE(Br,2)-1, 2), EXP_CR(-N:N)
        COMPLEX(DP) ::  R1, R2
        REAL(DP) :: Ann(0:N), Ann1(0:N)
        REAL(DP) :: Anm(2:N, 0:N), Bnm(2:N, 0:N)
        REAL(DP) :: W_theta(SIZE(Br,1)),  NRM(1:N)
        REAL(DP) :: Pnm(SIZE(Br,1),-2:0), P(-2:0)
        REAL(DP) :: Pmm(SIZE(Br, 1),2)
        INTEGER :: I_n, I_m, I_theta, Ntheta
        INTEGER ::  Nphi, I_t

        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))

        Nphi=SIZE(Br,2)
        Ntheta=SIZE(Br,1)

        CALL INIT_SHS_EXPANSION (N, Ntheta, Nphi,  Q_type, FFT_calc, COS_THETA, SIN_THETA, &
            W_theta, EXP_CR, NRM,   Ann, Ann1, Anm, Bnm)

        DO I_n=1, N
            NRM(I_n)=-NRM(I_n)/I_n
        ENDDO

        Pnm=R_ZERO
        Pmm=R_ZERO

        CALL STOP_TIMER(TC(1))
        CALL START_TIMER(TC(2))

        DO I_t=1, SIZE(Br, 3)
            CALL START_TIMER(TC(3))
            coeffs_t=C_ZERO

            CALL CALC_FFT(Br(:,:,I_t), FFT_calc, FFT_FWD, Br_fft(:,:,1))
            CALL CALC_FFT(Br(:,:,I_t), FFT_calc, FFT_BWD, Br_fft(:,:,2))

            Br_fft(:,:,2)=(Br_fft(:,:,2))*Nphi

            CALL STOP_TIMER(TC(3))

            Pmm(:,1)=R_ONE
            Pmm(:,2)=COS_THETA

            Pmm(:,1)=Pmm(:,1)*W_theta
            Pmm(:,2)=Pmm(:,2)*W_theta

            coeffs_t(1, 0)=SUM(Br_fft(:, 0, 1)*Pmm(:,2))*NRM(1)*EXP_CR(0)
            Pnm(:,-1:0)=Pmm

            DO I_n=2 ,N
                CALL GET_NEXT_ASSOCIATED_LEGENDRE_POLYNOMAIL_ALONG_N_V(I_n,  COS_THETA, Anm(:, 0), Bnm(:,0),  Pnm)
                coeffs_t(I_n, 0)=SUM(Br_fft(:,0,1)*Pnm(:,0))*NRM(I_n)*EXP_CR(0) 
            ENDDO

            DO I_m=1, N-1

                Pmm(:,1)=Ann(I_m)*SIN_THETA*Pmm(:, 1)
                Pmm(:,2)=COS_THETA*Ann1(I_m)*Pmm(:, 1)

                Pnm(:,-1:0)=Pmm

                coeffs_t(I_m, I_m)=SUM(Br_fft(:, I_m,1)*Pnm(:,-1))*EXP_CR(I_m)*NRM(I_m)
                coeffs_t(I_m, -I_m)=SUM(Br_fft(:, I_m,2)*Pnm(:,-1))*EXP_CR(-I_m)*NRM(I_m)

                coeffs_t(I_m+1, I_m)=SUM(Br_fft(:, I_m,1)*Pnm(:, 0))*EXP_CR(I_m)*NRM(I_m+1)
                coeffs_t(I_m+1, -I_m)=SUM(Br_fft(:, I_m,2)*Pnm(:, 0))*EXP_CR(-I_m)*NRM(I_m+1)

                DO I_n=I_m+2 ,N
                    R1=C_ZERO
                    R2=C_ZERO
                    DO I_theta=1, Ntheta
                        P=Pnm(I_theta, :)

                        CALL GET_NEXT_ASSOCIATED_LEGENDRE_POLYNOMAIL_ALONG_N1(I_n, &
                            COS_THETA(I_theta), Anm(:, I_m), Bnm(:, I_m),  P)

                        R1=R1+Br_fft(I_theta, I_m, 1)*P(0)
                        R2=R2+Br_fft(I_theta, I_m, 2)*P(0)

                        Pnm(I_theta, :)=P
                    ENDDO
                    coeffs_t(I_n, I_m)=R1*NRM(I_n)*EXP_CR(I_m)
                    coeffs_t(I_n, -I_m)=R2*NRM(I_n)*EXP_CR(-I_m)
                ENDDO

            ENDDO

            Pmm(:,1)=Ann(N)*SIN_THETA*Pmm(:, 1)
            coeffs_t(N, N)=SUM(Br_fft(:, I_m, 1)*Pmm(:, 1))*NRM(N)*EXP_CR(N)
            coeffs_t(N, -N)=SUM(Br_fft(:, I_m, 2)*Pmm(:, 1))*NRM(N)*EXP_CR(-N)
            coeffs(:,:, I_t)=TRANSPOSE(coeffs_t)
        ENDDO

        CALL DELETE_FFT_CALCULATOR(FFT_calc)
        CALL STOP_TIMER(TC(2))

        PRINT*,  TC(1)%T, TC(2)%T, TC(3)%T, TC(1)%T+TC(2)%T
    ENDSUBROUTINE

    SUBROUTINE GET_EPS_N_M_BY_Bt_Bp(N, Bt, Bp, Q_type, coeffs)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: Bt(:,:,:), Bp(:,:,:)
        INTEGER, INTENT(IN) :: Q_type
        COMPLEX(DP), INTENT(OUT) :: coeffs(-N:, 1:, 1:)
        
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        REAL(DP) :: COS_THETA(SIZE(Bt,1)), SIN_THETA(SIZE(Bt,1))
        COMPLEX(DP)  :: coeffs_t(1:N, -N:N), EXP_CR(-N:N)
        COMPLEX(DP)  :: coeffs_p(1:N, -N:N)
        COMPLEX(DP) :: Bt_fft(SIZE(Bt,1), 0:SIZE(Bt,2)-1, 2) 
        COMPLEX(DP) :: Bp_fft(SIZE(Bp,1), 0:SIZE(Bp,2)-1, 2) 
        COMPLEX(DP) ::  Rp1, Rp2, Rt1, Rt2
        REAL(DP) :: Ann(0:N), Ann1(0:N)
        REAL(DP) :: Anm(2:N, 0:N), Bnm(2:N, 0:N), Cnm(0:N, 0:N)
        REAL(DP) :: W_theta(SIZE(Bt,1)),  NRM(1:N)
        REAL(DP) :: Pnm(SIZE(Bt,1),-2:0), P(-2:0)
        REAL(DP) :: Pmm(SIZE(Bt, 1),2)
        REAL(DP) :: Dnm(SIZE(Bt,1)), D
        INTEGER :: I_n, I_m, I_theta, Ntheta
        INTEGER ::  Nphi, I_t

        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))

        Nphi=SIZE(Bt, 2)
        Ntheta=SIZE(Bp,1)

        CALL INIT_SHS_EXPANSION (N, Ntheta, Nphi,  Q_type, FFT_calc, COS_THETA, SIN_THETA, &
            W_theta, EXP_CR, NRM,   Ann, Ann1, Anm, Bnm)
        Cnm=R_ZERO

        DO I_n=0, N
            DO I_m=0, I_n
                Cnm(I_n, I_m)=SQRT(( I_n-I_m)*(I_n+I_m)*R_ONE)
            ENDDO
        ENDDO
        DO I_n=1, N
            NRM(I_n)=-NRM(I_n)/(I_n+R_ONE)/I_n
        ENDDO

        Pnm=R_ZERO
        Pmm=R_ZERO

        CALL STOP_TIMER(TC(1))
        CALL START_TIMER(TC(2))

        DO I_t=1, SIZE(Bt, 3)
            CALL START_TIMER(TC(3))
            coeffs_t=C_ZERO
            coeffs_p=C_ZERO

            CALL CALC_FFT(Bt(:,:,I_t), FFT_calc, FFT_FWD, Bt_fft(:,:,1))
            CALL CALC_FFT(Bt(:,:,I_t), FFT_calc, FFT_BWD, Bt_fft(:,:,2))
            Bt_fft(:,:,2)=(Bt_fft(:,:,2))*Nphi

            CALL CALC_FFT(Bp(:,:,I_t), FFT_calc, FFT_FWD, Bp_fft(:,:,1))
            CALL CALC_FFT(Bp(:,:,I_t), FFT_calc, FFT_BWD, Bp_fft(:,:,2))
            Bp_fft(:,:,2)=(Bp_fft(:,:,2))*Nphi

            CALL STOP_TIMER(TC(3))

            Pmm(:,1)=R_ONE
            Pmm(:,2)=COS_THETA

            Pmm(:,1)=Pmm(:,1)*W_theta/SIN_THETA
            Pmm(:,2)=Pmm(:,2)*W_theta/SIN_THETA

            Pnm(:,-1:0)=Pmm
            Dnm=-SIN_THETA*W_theta
            coeffs_p(1, 0)=C_ZERO
            coeffs_t(1, 0)=SUM(Bt_fft(:,0,1)*Dnm)*NRM(1)*EXP_CR(0)
            DO I_n=2 ,N
                CALL GET_NEXT_ASSOCIATED_LEGENDRE_POLYNOMAIL_ALONG_N_V(I_n,  COS_THETA, Anm(:, 0), Bnm(:,0),  Pnm)
                Dnm=(I_n*COS_THETA*Pnm(:,0)-Cnm(I_n,0)*Pnm(:,-1))
                coeffs_p(I_n, 0)=C_ZERO
                coeffs_t(I_n, 0)=SUM(Bt_fft(:,0,1)*Dnm)*NRM(I_n)*EXP_CR(0) 
            ENDDO

            DO I_m=1, N-1

                Pmm(:,1)=Ann(I_m)*SIN_THETA*Pmm(:, 1)
                Pmm(:,2)=COS_THETA*Ann1(I_m)*Pmm(:, 1)

                Pnm(:,-1:0)=Pmm

                coeffs_p(I_m, I_m)=SUM(Bp_fft(:, I_m,1)*Pnm(:,-1))
                coeffs_p(I_m, -I_m)=SUM(Bp_fft(:, I_m,2)*Pnm(:,-1))

                coeffs_p(I_m, I_m)= coeffs_p(I_m, I_m)*EXP_CR(I_m)*NRM(I_m)*(-C_IONE*I_m)
                coeffs_p(I_m, -I_m)= coeffs_p(I_m, -I_m)*EXP_CR(-I_m)*NRM(I_m)*(C_IONE*I_m)

                Dnm=(I_m*COS_THETA*Pnm(:,-1))
                coeffs_t(I_m, I_m)=SUM(Bt_fft(:, I_m,1)*Dnm)*EXP_CR(I_m)*NRM(I_m)
                coeffs_t(I_m, -I_m)=SUM(Bt_fft(:, I_m,2)*Dnm)*EXP_CR(-I_m)*NRM(I_m)

                coeffs_p(I_m+1, I_m)=SUM(Bp_fft(:, I_m,1)*Pnm(:, 0))
                coeffs_p(I_m+1, -I_m)=SUM(Bp_fft(:, I_m,2)*Pnm(:, 0))

                coeffs_p(I_m+1, I_m)= coeffs_p(I_m+1, I_m)*EXP_CR(I_m)*NRM(I_m+1)*(-C_IONE*I_m)
                coeffs_p(I_m+1, -I_m)= coeffs_p(I_m+1, -I_m)*EXP_CR(-I_m)*NRM(I_m+1)*(C_IONE*I_m)

                Dnm=((I_m+1)*COS_THETA*Pnm(:,0)-Cnm(I_m+1, I_m)*Pnm(:,-1))
                coeffs_t(I_m+1, I_m)=SUM(Bt_fft(:, I_m,1)*Dnm)*EXP_CR(I_m)*NRM(I_m+1)
                coeffs_t(I_m+1, -I_m)=SUM(Bt_fft(:, I_m,2)*Dnm)*EXP_CR(-I_m)*NRM(I_m+1)

                DO I_n=I_m+2 ,N
                    Rp1=C_ZERO
                    Rp2=C_ZERO
                    Rt1=C_ZERO
                    Rt2=C_ZERO
                    DO I_theta=1, Ntheta
                        P=Pnm(I_theta, :)

                        CALL GET_NEXT_ASSOCIATED_LEGENDRE_POLYNOMAIL_ALONG_N1(I_n, &
                            COS_THETA(I_theta), Anm(:, I_m), Bnm(:, I_m),  P)

                        D=(I_n*COS_THETA(I_theta)*P(0)-Cnm(I_n, I_m)*P(-1))
                        Rp1=Rp1+Bp_fft(I_theta, I_m, 1)*P(0)
                        Rp2=Rp2+Bp_fft(I_theta, I_m, 2)*P(0)

                        Rt1=Rt1+Bt_fft(I_theta, I_m, 1)*D
                        Rt2=Rt2+Bt_fft(I_theta, I_m, 2)*D

                        Pnm(I_theta, :)=P
                    ENDDO
                    coeffs_p(I_n, I_m)=Rp1*NRM(I_n)*EXP_CR(I_m)*(-C_IONE*I_m)
                    coeffs_p(I_n, -I_m)=Rp2*NRM(I_n)*EXP_CR(-I_m)*(C_IONE*I_m)

                    coeffs_t(I_n, I_m)=Rt1*NRM(I_n)*EXP_CR(I_m)
                    coeffs_t(I_n, -I_m)=Rt2*NRM(I_n)*EXP_CR(-I_m)
                ENDDO

            ENDDO

            Pmm(:,1)=Ann(N)*SIN_THETA*Pmm(:, 1)
            coeffs_p(N, N)=SUM(Bp_fft(:, I_m, 1)*Pmm(:, 1))*NRM(N)*EXP_CR(N)*(-C_IONE*N)
            coeffs_p(N, -N)=SUM(Bp_fft(:, I_m, 2)*Pmm(:, 1))*NRM(N)*EXP_CR(-N)*(-C_IONE*N)

            Dnm=(N*COS_THETA*Pmm(:,1))
            coeffs_t(N, N)=SUM(Bt_fft(:, N,1)*Dnm)*EXP_CR(N)*NRM(N)
            coeffs_t(N, -N)=SUM(Bt_fft(:, N,2)*Dnm)*EXP_CR(-N)*NRM(N)
            coeffs(:,:, I_t)=TRANSPOSE(coeffs_p+coeffs_t)
        ENDDO

        CALL DELETE_FFT_CALCULATOR(FFT_calc)
        CALL STOP_TIMER(TC(2))

        PRINT*,  TC(1)%T, TC(2)%T, TC(3)%T, TC(1)%T+TC(2)%T
    ENDSUBROUTINE

    SUBROUTINE INIT_SHS_EXPANSION (N, Ntheta, Nphi,  Q_type, FFT_calc, COS_THETA, SIN_THETA, W_theta, EXP_CR, NRM, &
            Ann, Ann1, Anm, Bnm)
        USE GAUSS_INTEGRATION_MODULE
        INTEGER, INTENT(IN) :: N, Nphi, Ntheta
        INTEGER, INTENT(IN) :: Q_type
        TYPE(FFT_CALCULATOR_TYPE), INTENT(OUT) :: FFT_calc
        REAL(DP), INTENT(OUT) :: COS_THETA(:), SIN_THETA(:)
        COMPLEX(DP), INTENT(OUT) ::  EXP_CR(-N:)
        REAL(DP), INTENT(OUT) :: W_theta(:),  NRM(:)
        REAL(DP), INTENT(OUT) :: Ann(:), Ann1(:)
        REAL(DP), INTENT(OUT) :: Anm(:, :), Bnm(:, :)
        INTEGER :: I_n, I_m, I_theta
        REAL(DP) :: s, dphi, dtheta
        
        FFT_calc=CREATE_FFT_CALCULATOR(Ntheta, Nphi)
        dphi=R_ONE/Nphi 
        
        DO I_m=0, N
            EXP_CR(I_m)=dphi*EXP(-C_IONE*PI/Nphi*I_m)
        ENDDO
        s=-R_ONE
        DO I_m=-1, -N, -1
            EXP_CR(I_m)=dphi*EXP(-C_IONE*PI/Nphi*I_m)*s
            s=-s
        ENDDO
        CALL CALCULATE_COEFFS_FOR_PM(N, Ann, Ann1, Anm, Bnm)

        DO I_n=1, N
            NRM(I_n)=R_ONE/R_TWO*(R_TWO*I_n+R_ONE)
        ENDDO

        IF (Q_type/=GAUSS_QUADRATURE) THEN
            dtheta=PI/Ntheta
            DO I_theta=0, Ntheta-1
                SIN_THETA(I_theta+1)=SIN(dtheta/R_TWO+I_theta*dtheta)
                COS_THETA(I_theta+1)=COS(dtheta/R_TWO+I_theta*dtheta)
            ENDDO
            IF (Q_type==FEJER_QUADRATURE) THEN
                CALL GENERATE_FEJER_WEIGHTS(Ntheta, W_theta)
            ELSE
                W_theta=dtheta*SIN_THETA
            ENDIF
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(COS_THETA, W_theta)
            SIN_THETA=SQRT((R_ONE-COS_THETA)*(R_ONE+COS_THETA))
        ENDIF

    ENDSUBROUTINE
    
    SUBROUTINE CALCULATE_BR(N,  coeffs, theta_s, phi_s, q0, Br)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(OUT) :: Br(:,:,:)
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:N, 1:N, SIZE(Br,3))
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        REAL(DP), INTENT(IN) :: q0
        REAL(DP) :: COS_THETA(SIZE(Br,1)), SIN_THETA(SIZE(Br,1))
        REAL(DP) :: PM(1, 0:N, 0:N)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        COMPLEX(DP) :: TMP(SIZE(Br,1), 0:MAX(SIZE(Br,2), N)-1, 2), EXP_CR(-N:N)
        COMPLEX(DP) :: TMP2(0:MAX(SIZE(Br,2), N)-1, SIZE(Br,1), 2)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, I_t, Nphi
        REAL(DP) :: s, q 
        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))
        Br=C_ZERO
        FFT_calc=CREATE_FFT_CALCULATOR(TMP(:,:,1))
        Nphi=SIZE(Br,2)
       
        DO I_m=-N, N
            EXP_CR(I_m)=EXP(C_IONE*I_m*phi_s(1))
        ENDDO

        COS_THETA=COS(theta_s)
        SIN_THETA=SIN(theta_s)
        DO I_t=1, SIZE(Br,3)
            TMP2=C_ZERO
            DO I_theta=1, SIZE(theta_s)
                CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(1, N, &
                    COS_THETA(I_theta:I_theta), SIN_THETA(I_theta:I_theta),  PM)

                q=R_ONE
                DO I_n=1, N
                    s=R_ONE
                    DO I_m=0, I_n
                        TMP2(I_m, I_theta,  1)=TMP2(I_m, I_theta, 1)+coeffs(I_m, I_n, I_t)*PM(1, I_m, I_n)*EXP_CR(I_m)*q*(-I_n)
                        TMP2(I_m, I_theta,  2)=TMP2(I_m, I_theta, 2)+coeffs(-I_m, I_n, I_t)*PM(1, I_m, I_n)*s*EXP_CR(-I_m)*q*(-I_n)
                        s=-s
                    ENDDO
                    q=q*q0
                ENDDO

                TMP2( 0, I_theta , 2)=C_ZERO
            ENDDO


            TMP(:,:,1)=TRANSPOSE(TMP2(:,:,1))
            TMP(:,:,2)=TRANSPOSE(TMP2(:,:,2))

            CALL CALC_FFT(TMP(:,:,1), FFT_calc, FFT_BWD)
            CALL CALC_FFT(TMP(:,:,2), FFT_calc, FFT_FWD)
            
            DO I_phi=1, Nphi
                DO I_theta=1, SIZE(Br,1)
                    Br(I_theta, I_phi, I_t)=Br(I_theta, I_phi, I_t) &
                        + (TMP(I_theta, I_phi-1, 2)+TMP(I_theta, I_phi-1, 1)*SIZE(TMP,2)) 
                ENDDO
            ENDDO
        ENDDO
        CALL STOP_TIMER(TC(1))
        PRINT*, TC(1)%T
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_ANGULAR_DERIVATIVES(N,  coeffs, theta_s, phi_s, q0, Dphi, Dtheta)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:, 1:, 1:)
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        REAL(DP), INTENT(IN) :: q0
        COMPLEX(DP), INTENT(OUT) :: Dphi(:,:,:)
        COMPLEX(DP), INTENT(OUT) :: Dtheta(:,:,:)
        REAL(DP) :: COS_THETA(SIZE(theta_s)), SIN_THETA(SIZE(theta_s))
        REAL(DP) :: PM(1, 0:N, 0:N)
        REAL(DP) :: PD(1, 0:N, 0:N)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        COMPLEX(DP) :: TMP(SIZE(Dtheta,1), 0:MAX(SIZE(Dphi,2), N)-1, 2), EXP_CR(-N:N)
        COMPLEX(DP) :: TMPp(0:MAX(SIZE(Dphi,2), N)-1, SIZE(Dphi,1), 2)
        COMPLEX(DP) :: TMPt(0:MAX(SIZE(Dphi,2), N)-1, SIZE(Dphi,1), 2)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, I_t, Nphi
        REAL(DP) :: s, q, phi0, w0
        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))
        Dphi=C_ZERO
        Dtheta=C_ZERO
        phi0=phi_s(1) 
        FFT_calc=CREATE_FFT_CALCULATOR(TMP(:,:,1))
        Nphi=SIZE(Dphi,2)
       
        DO I_m=-N, N
            EXP_CR(I_m)=EXP(C_IONE*I_m*phi0)
        ENDDO

        COS_THETA=COS(theta_s)
        SIN_THETA=SIN(theta_s)

        DO I_t=1, SIZE(Dphi,3)
            TMPp=C_ZERO
            TMPt=C_ZERO
            DO I_theta=1, SIZE(theta_s)
                CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD(1, N, &
                    COS_THETA(I_theta:I_theta), SIN_THETA(I_theta:I_theta),  PM, PD)
                q=R_ONE
                DO I_n=1, N
                    s=R_ONE
                    w0=-R_ONE!(R_TWO*I_n+R_ONE)/(R_ONE+I_n)
                    DO I_m=0, I_n
                        TMPt(I_m, I_theta,  1)=TMPt(I_m, I_theta, 1)+coeffs(I_m, I_n, I_t)*PD(1, I_m, I_n)*EXP_CR(I_m)*q*w0
                        TMPt(I_m, I_theta,  2)=TMPt(I_m, I_theta, 2)+coeffs(-I_m, I_n, I_t)*PD(1, I_m, I_n)*s*EXP_CR(-I_m)*q*w0

                        TMPp(I_m, I_theta,  1)=TMPp(I_m, I_theta, 1)+coeffs(I_m, I_n, I_t)&
                            *PM(1, I_m, I_n)*EXP_CR(I_m)*q*w0*C_IONE*I_m/SIN_THETA(I_theta)

                        TMPp(I_m, I_theta,  2)=TMPp(I_m, I_theta, 2)+coeffs(-I_m, I_n, I_t)&
                            *PM(1, I_m, I_n)*s*EXP_CR(-I_m)*q*w0*(-C_IONE*I_m)/SIN_THETA(I_theta)
                        s=-s
                    ENDDO
                    q=q*q0
                ENDDO

                TMPp( 0, I_theta , 2)=C_ZERO
                TMPt( 0, I_theta , 2)=C_ZERO
            ENDDO


            TMP(:,:,1)=TRANSPOSE(TMPp(:,:,1))
            TMP(:,:,2)=TRANSPOSE(TMPp(:,:,2))

            CALL CALC_FFT(TMP(:,:,1), FFT_calc, FFT_BWD)
            CALL CALC_FFT(TMP(:,:,2), FFT_calc, FFT_FWD)
            
            DO I_phi=1, Nphi
                DO I_theta=1, SIZE(Dphi,1)
                    Dphi(I_theta, I_phi, I_t)=Dphi(I_theta, I_phi, I_t) &
                        + (TMP(I_theta, I_phi-1, 2)+TMP(I_theta, I_phi-1, 1)*SIZE(TMP,2)) 
                ENDDO
            ENDDO

            TMP(:,:,1)=TRANSPOSE(TMPt(:,:,1))
            TMP(:,:,2)=TRANSPOSE(TMPt(:,:,2))

            CALL CALC_FFT(TMP(:,:,1), FFT_calc, FFT_BWD)
            CALL CALC_FFT(TMP(:,:,2), FFT_calc, FFT_FWD)
            
            DO I_phi=1, Nphi
                DO I_theta=1, SIZE(Dtheta,1)
                    Dtheta(I_theta, I_phi, I_t)=Dtheta(I_theta, I_phi, I_t) &
                        + (TMP(I_theta, I_phi-1, 2)+TMP(I_theta, I_phi-1, 1)*SIZE(TMP,2))!&
    !                    *SIN_THETA(I_theta) 
                ENDDO
            ENDDO
        ENDDO
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
        CALL STOP_TIMER(TC(1))
        PRINT*, TC(1)%T
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_CURL_R(N,  coeffs, theta_s, phi_s, q0, CURL_R)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:, 1:, 1:)
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        REAL(DP), INTENT(IN) :: q0
        COMPLEX(DP), INTENT(OUT) :: CURL_R(:,:,:)
        REAL(DP) :: COS_THETA(SIZE(theta_s)), SIN_THETA(SIZE(theta_s))
        REAL(DP) :: PM(1, 0:N, 0:N)
        REAL(DP) :: PD(1, 0:N, 0:N)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        COMPLEX(DP) :: TMP(SIZE(CURL_R,1), 0:MAX(SIZE(CURL_R,2), N)-1, 2), EXP_CR(-N:N)
        COMPLEX(DP) :: TMPp(0:MAX(SIZE(CURL_R,2), N)-1, SIZE(CURL_R,1), 2)
        COMPLEX(DP) :: TMPt(0:MAX(SIZE(CURL_R,2), N)-1, SIZE(CURL_R,1), 2)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, I_t, Nphi
        REAL(DP) :: s, q, phi0, w0
        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))
        CURL_R=C_ZERO
        phi0=phi_s(1) 
        FFT_calc=CREATE_FFT_CALCULATOR(TMP(:,:,1))
        Nphi=SIZE(CURL_R,2)
       
        DO I_m=-N, N
            EXP_CR(I_m)=EXP(C_IONE*I_m*phi0)
        ENDDO

        COS_THETA=COS(theta_s)
        SIN_THETA=SIN(theta_s)

        DO I_t=1, SIZE(CURL_R,3)
            TMPp=C_ZERO
            TMPt=C_ZERO
            DO I_theta=1, SIZE(theta_s)
                CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD(1, N, &
                    COS_THETA(I_theta:I_theta), SIN_THETA(I_theta:I_theta),  PM, PD)
                q=q0!R_ONE
                DO I_n=1, N
                    s=R_ONE
                    w0=-R_ONE!(R_TWO*I_n+R_ONE)/(R_ONE+I_n)
                    DO I_m=0, I_n
                        TMPt(I_m, I_theta,  1)=TMPt(I_m, I_theta, 1)+coeffs(I_m, I_n, I_t)*PD(1, I_m, I_n)&
                            *EXP_CR(I_m)*q*w0*C_IONE*I_m
                        TMPt(I_m, I_theta,  2)=TMPt(I_m, I_theta, 2)+coeffs(-I_m, I_n, I_t)*PD(1, I_m, I_n)&
                            *s*EXP_CR(-I_m)*q*w0*(-C_IONE*I_m)

                        TMPp(I_m, I_theta,  1)=TMPp(I_m, I_theta, 1)+coeffs(I_m, I_n, I_t)&
                            *PD(1, I_m, I_n)*EXP_CR(I_m)*q*w0*C_IONE*I_m

                        TMPp(I_m, I_theta,  2)=TMPp(I_m, I_theta, 2)+coeffs(-I_m, I_n, I_t)&
                            *PD(1, I_m, I_n)*s*EXP_CR(-I_m)*q*w0*(-C_IONE*I_m)
                        s=-s
                    ENDDO
                    q=q*q0
                ENDDO

                TMPp( 0, I_theta , 2)=C_ZERO
                TMPt( 0, I_theta , 2)=C_ZERO
            ENDDO


            TMP(:,:,1)=TRANSPOSE(TMPp(:,:,1))
            TMP(:,:,2)=TRANSPOSE(TMPp(:,:,2))

            CALL CALC_FFT(TMP(:,:,1), FFT_calc, FFT_BWD)
            CALL CALC_FFT(TMP(:,:,2), FFT_calc, FFT_FWD)
            
            DO I_phi=1, Nphi
                DO I_theta=1, SIZE(CURL_R,1)
                    CURL_R(I_theta, I_phi, I_t)=CURL_R(I_theta, I_phi, I_t) &
                        + (TMP(I_theta, I_phi-1, 2)+TMP(I_theta, I_phi-1, 1)*SIZE(TMP,2))&
                        /SIN_THETA(I_theta) 
                ENDDO
            ENDDO

            TMP(:,:,1)=TRANSPOSE(TMPt(:,:,1))
            TMP(:,:,2)=TRANSPOSE(TMPt(:,:,2))

            CALL CALC_FFT(TMP(:,:,1), FFT_calc, FFT_BWD)
            CALL CALC_FFT(TMP(:,:,2), FFT_calc, FFT_FWD)
            
            DO I_phi=1, Nphi
                DO I_theta=1, SIZE(CURL_R,1)
                    CURL_R(I_theta, I_phi, I_t)=CURL_R(I_theta, I_phi, I_t) &
                        - (TMP(I_theta, I_phi-1, 2)+TMP(I_theta, I_phi-1, 1)*SIZE(TMP,2))&
                        /SIN_THETA(I_theta)
                ENDDO
            ENDDO
        ENDDO
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
        CALL STOP_TIMER(TC(1))
        PRINT*, TC(1)%T
    ENDSUBROUTINE
    SUBROUTINE CALCULATE_CURL_R2(N,  coeffs, theta_s, phi_s, q0, CURL_R)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:, 1:, 1:)
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        REAL(DP), INTENT(IN) :: q0
        COMPLEX(DP), INTENT(OUT) :: CURL_R(:,:,:)
        REAL(DP) :: COS_THETA(SIZE(theta_s)), SIN_THETA(SIZE(theta_s))
        REAL(DP) :: PM(1, 0:N, 0:N)
        REAL(DP) :: PD(1, 0:N, 0:N)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        COMPLEX(DP) :: TMP(SIZE(CURL_R,1), 0:MAX(SIZE(CURL_R,2), N)-1, 2), EXP_CR(-N:N)
        COMPLEX(DP) :: TMPp(0:MAX(SIZE(CURL_R,2), N)-1, SIZE(CURL_R,1), 2)
        COMPLEX(DP) :: TMPt(0:MAX(SIZE(CURL_R,2), N)-1, SIZE(CURL_R,1), 2)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, I_t, Nphi
        REAL(DP) :: s, q, phi0, w0, c
        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))
        CURL_R=C_ZERO
        phi0=phi_s(1) 
        FFT_calc=CREATE_FFT_CALCULATOR(TMP(:,:,1))
        Nphi=SIZE(CURL_R,2)
       
        DO I_m=-N, N
            EXP_CR(I_m)=EXP(C_IONE*I_m*phi0)
        ENDDO

        COS_THETA=COS(theta_s)
        SIN_THETA=SIN(theta_s)

        DO I_t=1, SIZE(CURL_R,3)
            TMPp=C_ZERO
            TMPt=C_ZERO
            DO I_theta=1, SIZE(theta_s)
                CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD(1, N, &
                    COS_THETA(I_theta:I_theta), SIN_THETA(I_theta:I_theta),  PM, PD)
                q=R_ONE
                DO I_n=1, N
                    s=R_ONE
                    w0=-R_ONE!(R_TWO*I_n+R_ONE)/(R_ONE+I_n)
                    DO I_m=0, I_n
                        c=-SIN_THETA(I_theta)*(I_n*(I_n+R_ONE)-I_m**2/SIN_THETA(I_theta)**2)
                        TMPt(I_m, I_theta,  1)=TMPt(I_m, I_theta, 1)+coeffs(I_m, I_n, I_t)*PM(1, I_m, I_n)*EXP_CR(I_m)*q*w0*c
                        TMPt(I_m, I_theta,  2)=TMPt(I_m, I_theta, 2)+coeffs(-I_m, I_n, I_t)*PM(1, I_m, I_n)*s*EXP_CR(-I_m)*q*w0*c

                        TMPp(I_m, I_theta,  1)=TMPp(I_m, I_theta, 1)-coeffs(I_m, I_n, I_t)&
                            *PM(1, I_m, I_n)*EXP_CR(I_m)*q*w0*I_m**2/SIN_THETA(I_theta)

                        TMPp(I_m, I_theta,  2)=TMPp(I_m, I_theta, 2)-coeffs(-I_m, I_n, I_t)&
                            *PM(1, I_m, I_n)*s*EXP_CR(-I_m)*q*w0*I_m**2/SIN_THETA(I_theta)
                        s=-s
                    ENDDO
                    q=q*q0
                ENDDO

                TMPp( 0, I_theta , 2)=C_ZERO
                TMPt( 0, I_theta , 2)=C_ZERO
            ENDDO


            TMP(:,:,1)=TRANSPOSE(TMPp(:,:,1))
            TMP(:,:,2)=TRANSPOSE(TMPp(:,:,2))

            CALL CALC_FFT(TMP(:,:,1), FFT_calc, FFT_BWD)
            CALL CALC_FFT(TMP(:,:,2), FFT_calc, FFT_FWD)
            
            DO I_phi=1, Nphi
                DO I_theta=1, SIZE(CURL_R,1)
                    CURL_R(I_theta, I_phi, I_t)=CURL_R(I_theta, I_phi, I_t) &
                        + (TMP(I_theta, I_phi-1, 2)+TMP(I_theta, I_phi-1, 1)*SIZE(TMP,2))&
                        /SIN_THETA(I_theta)
                ENDDO
            ENDDO

            TMP(:,:,1)=TRANSPOSE(TMPt(:,:,1))
            TMP(:,:,2)=TRANSPOSE(TMPt(:,:,2))

            CALL CALC_FFT(TMP(:,:,1), FFT_calc, FFT_BWD)
            CALL CALC_FFT(TMP(:,:,2), FFT_calc, FFT_FWD)
            
            DO I_phi=1, Nphi
                DO I_theta=1, SIZE(CURL_R,1)
                    CURL_R(I_theta, I_phi, I_t)=CURL_R(I_theta, I_phi, I_t) &
                        - (TMP(I_theta, I_phi-1, 2)+TMP(I_theta, I_phi-1, 1)*SIZE(TMP,2))&
                        /SIN_THETA(I_theta) 
                ENDDO
            ENDDO
        ENDDO
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
        CALL STOP_TIMER(TC(1))
        PRINT*, TC(1)%T
    ENDSUBROUTINE

    SUBROUTINE CALCULATE_ANGULAR_DERIVATIVES2(N,  coeffs, theta_s, phi_s, q0, Dphi, Dtheta)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:, 1:)
        REAL(DP), INTENT(IN) :: theta_s, phi_s
        REAL(DP), INTENT(IN) :: q0
        COMPLEX(DP), INTENT(OUT) :: Dphi
        COMPLEX(DP), INTENT(OUT) :: Dtheta
        REAL(DP) :: COS_THETA(1), SIN_THETA(1)
        REAL(DP) :: PM(1, 0:N, 0:N)
        REAL(DP) :: PD(1, 0:N, 0:N)
        INTEGER :: I_n, I_m
        REAL(DP) :: s, q, w0
        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))
        Dphi=C_ZERO
        Dtheta=C_ZERO
       

        COS_THETA=COS(theta_s)
        SIN_THETA=SIN(theta_s)
        Dphi=C_ZERO
        Dtheta=C_ZERO
        CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD(1, N, &
            COS_THETA(1), SIN_THETA(1),  PM, PD)
        q=q0
        DO I_n=1, N
            s=-R_ONE
            w0=-R_ONE
            Dtheta=Dtheta+coeffs(0, I_n)*PD(1, 0, I_n)*q*w0
            DO I_m=1, I_n
                Dtheta=Dtheta+coeffs(I_m, I_n)*PD(1, I_m, I_n)*EXP(C_IONE*I_m*phi_s)*q*w0
                Dtheta=Dtheta+coeffs(-I_m, I_n)*PD(1, I_m , I_n)*EXP(-C_IONE*I_m*phi_s)*q*w0*s

                Dphi=Dphi+coeffs(I_m, I_n)*PM(1, I_m, I_n)*EXP(C_IONE*I_m*phi_s)*q*w0*(C_IONE*I_m)
                Dphi=Dphi+coeffs(-I_m, I_n)*PM(1, I_m , I_n)*EXP(-C_IONE*I_m*phi_s)*q*w0*s*(-C_IONE*I_m)

                s=-s
            ENDDO
            q=q*q0
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE CALC_D2_PSI(N, M1,  coeffs, theta_s, phi_s, q0, D2_PSI)
        INTEGER, INTENT(IN) :: N, M1
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:, 1:, 1:)
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        REAL(DP), INTENT(IN) :: q0
        COMPLEX(DP), INTENT(OUT) :: D2_PSI(:,:,:)
        REAL(DP) :: COS_THETA(1), SIN_THETA(1), SIN_THETA2(size(theta_s))
        REAL(DP) :: PM(1, 0:N, 0:N)
        REAL(DP) :: PD(1, 0:N, 0:N)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        COMPLEX(DP) :: TMP(SIZE(D2_PSI,1), 0:MAX(SIZE(D2_PSI,2), N)-1, 2), EXP_CR(-N:N)
        COMPLEX(DP) :: TMPp(0:MAX(SIZE(D2_PSI,2), N)-1, SIZE(D2_PSI,1), 2)
        INTEGER :: I_n, I_m, M
        INTEGER :: I_theta, I_phi, I_t, Nphi
        REAL(DP) :: s, q, dphi, w0
        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))
        D2_PSI=C_ZERO
        dphi=phi_s(2)-phi_s(1) 
        FFT_calc=CREATE_FFT_CALCULATOR(TMP(:,:,1))
        Nphi=SIZE(D2_PSI,2)

        M=MIN(N,M1)
        DO I_m=-M, M
            EXP_CR(I_m)=EXP(C_IONE*I_m*dphi/R_TWO)
        ENDDO
        SIN_THETA2=SIN(theta_s)
        DO I_t=1, SIZE(D2_PSI,3)
            TMPp=C_ZERO
            DO I_theta=1, SIZE(theta_s)
                COS_THETA=COS(theta_s(I_theta))
                SIN_THETA=SIN_THETA2(I_theta)
                CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES_PM_PD_NRM(1, N, &
                    COS_THETA, SIN_THETA,  PM, PD)

                q=R_ONE
                DO I_n=1, N
                    s=-R_ONE
                    w0=-(R_TWO*I_n+R_ONE)/(R_ONE+I_n)/I_n/MU0
                    DO I_m=1, MIN(I_n, M)
                        TMPp(I_m, I_theta,  1)=TMPp(I_m, I_theta, 1)+coeffs(I_m, I_n, I_t)*PD(1, I_m, I_n)&
                            *EXP_CR(I_m)*q*w0*C_IONE*I_m
                        TMPp(I_m, I_theta,  2)=TMPp(I_m, I_theta, 2)+coeffs(-I_m, I_n, I_t)*PD(1, I_m, I_n)&
                            *s*EXP_CR(-I_m)*q*w0*(-C_IONE*I_m)
                        s=-s
                    ENDDO
                    q=q*q0
                ENDDO

                TMPp( 0, I_theta , 2)=C_ZERO
            ENDDO


            TMP(:,:,1)=TRANSPOSE(TMPp(:,:,1))
            TMP(:,:,2)=TRANSPOSE(TMPp(:,:,2))

            CALL CALC_FFT(TMP(:,:,1), FFT_calc, FFT_BWD)
            CALL CALC_FFT(TMP(:,:,2), FFT_calc, FFT_FWD)
            
            DO I_phi=1, Nphi
                DO I_theta=1, SIZE(D2_PSI,1)
                    D2_PSI(I_theta, I_phi, I_t)=D2_PSI(I_theta, I_phi, I_t) &
                        + (TMP(I_theta, I_phi-1, 2)+TMP(I_theta, I_phi-1, 1)*SIZE(TMP,2)) 
                ENDDO
            ENDDO

        ENDDO
        CALL STOP_TIMER(TC(1))
        PRINT*, TC(1)%T
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
    ENDSUBROUTINE

    SUBROUTINE GENERATE_FEJER_WEIGHTS(Ntheta, W)
        INTEGER, INTENT(IN) :: Ntheta
        REAL(DP), INTENT(OUT) :: W(Ntheta)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        COMPLEX(DP) :: a0(0:2*Ntheta-1)
        INTEGER :: I
        REAL(DP) :: s
        a0=C_ZERO
        a0(0)=C_ONE
        a0(1)=C_ZERO
        s=R_ONE
        DO I=2, Ntheta, 2
            a0(I)=R_TWO/(R_ONE-I**2)
            a0(I)=a0(I)*EXP(-C_IONE*PI/Ntheta/R_TWO*I)
        ENDDO

        FFT_calc=CREATE_FFT_CALCULATOR(a0)
        CALL CALC_FFT(a0, FFT_calc, FFT_FWD)
        W=R_TWO*REAL(a0(0:Ntheta-1), DP)/Ntheta
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
    ENDSUBROUTINE

ENDMODULE
