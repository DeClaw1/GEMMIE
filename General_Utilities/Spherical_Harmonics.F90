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
    PUBLIC :: GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES
    PUBLIC :: EXPAND_BR, REBUILD_BR, EXPAND_BR_FFT, REBUILD_BR_FFT, REBUILD_BR_FFT2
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

    SUBROUTINE EXPAND_BR_FFT(N, Br, theta_s, phi_s, coeffs)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(IN) :: Br(:,:,:)
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        COMPLEX(DP), INTENT(OUT) :: coeffs(-N:N, 1:N, SIZE(Br,3))
        !REAL(DP) :: COS_THETA, SIN_THETA
        REAL(DP) :: COS_THETA2(SIZE(theta_s)), SIN_THETA2(SIZE(theta_s))
        COMPLEX(DP)  :: coeffs2(1:N, -N:N)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        COMPLEX(DP) :: TMP(SIZE(Br,1), 0:SIZE(Br,2)-1, 2), EXP_CR(-N:N)
        COMPLEX(DP) ::  R1, R2
        REAL(DP) :: Ann(0:N), Ann1(0:N)
        REAL(DP) :: Anm(2:N, 0:N), Bnm(2:N, 0:N)
        REAL(DP) :: W_theta(SIZE(theta_s)),  NRM(0:N)
        REAL(DP) :: PP_T(SIZE(theta_s),-2:0), PP(-2:0)
        REAL(DP) :: PP0_T(SIZE(theta_s),2)
        INTEGER :: I_n, I_m, I_theta, Ntheta
        INTEGER ::  Nphi, I_t
        REAL(DP) :: s, dphi
        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))
!        CALL START_TIMER(TC(2))
        FFT_calc=CREATE_FFT_CALCULATOR(Br(:,:,1))
        Nphi=SIZE(Br,2)
        Ntheta=SIZE(Br,1)
        W_theta=theta_s(2)-theta_s(1) ! UNIFORM GRID
        dphi=phi_s(2)-phi_s(1) 
        DO I_m=0, N
            EXP_CR(I_m)=dphi*EXP(-C_IONE*dphi/R_TWO*I_m)
        ENDDO
        s=-R_ONE
        DO I_m=-1, -N, -1
            EXP_CR(I_m)=dphi*EXP(-C_IONE*dphi/R_TWO*I_m)*s
            s=-s
        ENDDO
        CALL CALCULATE_COEFFS_FOR_PM(N, Ann, Ann1, Anm, Bnm)

        DO I_n=0, N
            NRM(I_n)=R_ONE/4.0_DP/PI*(R_TWO*I_n+R_ONE)
        ENDDO


 !       CALL STOP_TIMER(TC(2))
        PP_T=C_ZERO
        PP0_T=C_ZERO
        SIN_THETA2=SIN(theta_s)
        COS_THETA2=COS(theta_s)
        CALL START_TIMER(TC(4))
        DO I_t=1, SIZE(Br, 3)
            CALL START_TIMER(TC(2))
            coeffs2=C_ZERO
            CALL CALC_FFT(Br(:,:,I_t),FFT_calc, FFT_FWD, TMP(:,:,1))
            CALL CALC_FFT(Br(:,:,I_t),FFT_calc, FFT_BWD, TMP(:,:,2))

            TMP(:,:,2)=(TMP(:,:,2))*Nphi

            CALL STOP_TIMER(TC(2))

            PP0_T(:,1)=R_ONE
            PP0_T(:,2)=COS_THETA2

            PP0_T(:,1)=PP0_T(:,1)*W_theta*SIN_THETA2
            PP0_T(:,2)=PP0_T(:,2)*W_theta*SIN_THETA2

            coeffs2(1, 0)=SUM(TMP(:, 0, 1)*PP0_T(:,2))*NRM(1)*EXP_CR(0)

            PP_T(:,-1:0)=PP0_T

            DO I_n=2 ,N
                CALL GET_NEXT_ASSOCIATED_LEGENDRE_POLYNOMAIL_ALONG_N_V(I_n,  COS_THETA2, Anm(:, 0), Bnm(:,0),  PP_T)
                coeffs2(I_n, 0)=SUM(TMP(:,0,1)*PP_T(:,0))*NRM(I_n)*EXP_CR(0) 
            ENDDO

            DO I_m=1, N-1

                PP0_T(:,1)=Ann(I_m)*SIN_THETA2*PP0_T(:, 1)
                PP0_T(:,2)=COS_THETA2*Ann1(I_m)*PP0_T(:, 1)

                PP_T(:,-1:0)=PP0_T

                coeffs2(I_m, I_m)=SUM(TMP(:, I_m,1)*PP_T(:,-1))*EXP_CR(I_m)*NRM(I_m)
                coeffs2(I_m, -I_m)=SUM(TMP(:, I_m,2)*PP_T(:,-1))*EXP_CR(-I_m)*NRM(I_m)

                coeffs2(I_m+1, I_m)=SUM(TMP(:, I_m,1)*PP_T(:, 0))*EXP_CR(I_m)*NRM(I_m+1)
                coeffs2(I_m+1, -I_m)=SUM(TMP(:, I_m,2)*PP_T(:, 0))*EXP_CR(-I_m)*NRM(I_m+1)
                
            CALL START_TIMER(TC(3))
                DO I_n=I_m+2 ,N
                    
                    R1=C_ZERO
                    R2=C_ZERO
                    DO I_theta=1, Ntheta
                        PP=PP_T(I_theta, :)
                        CALL GET_NEXT_ASSOCIATED_LEGENDRE_POLYNOMAIL_ALONG_N1(I_n, &
                            COS_THETA2(I_theta), Anm(:, I_m), Bnm(:, I_m),  PP)

                        R1=R1+TMP(I_theta, I_m, 1)*PP(0)
                        R2=R2+TMP(I_theta, I_m, 2)*PP(0)

                        PP_T(I_theta, :)=PP
                    ENDDO

                    coeffs2(I_n, I_m)=R1*NRM(I_n)*EXP_CR(I_m)
                    coeffs2(I_n, -I_m)=R2*NRM(I_n)*EXP_CR(-I_m)
                ENDDO

            CALL STOP_TIMER(TC(3))
            ENDDO

            PP0_T(:,1)=Ann(N)*SIN_THETA2*PP0_T(:, 1)

            coeffs2(N, N)=SUM(TMP(:, I_m, 1)*PP0_T(:, 1))*NRM(N)*EXP_CR(N)
            coeffs2(N, -N)=SUM(TMP(:, I_m, 2)*PP0_T(:, 1))*NRM(N)*EXP_CR(-N)


            coeffs(:,:, I_t)=TRANSPOSE(coeffs2)
        ENDDO
        CALL STOP_TIMER(TC(1))
        CALL STOP_TIMER(TC(4))

        PRINT*,  TC(1)%T, TC(2)%T, TC(3)%T, TC(4)%T
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
    ENDSUBROUTINE


    SUBROUTINE REBUILD_BR(N,  coeffs, theta_s, phi_s, q0, Br)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(OUT) :: Br(:,:,:)
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:N, 1:N, SIZE(Br,3))
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        REAL(DP), INTENT(IN) :: q0
        REAL(DP) :: COS_THETA(1), SIN_THETA(1)
        REAL(DP) :: PM(1, 0:N, 0:N)
        COMPLEX(DP) :: EXP_PHI(-N:N, SIZE(phi_s))
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, I_t
        REAL(DP) :: s, q

        Br=C_ZERO
        DO I_phi=1, SIZE(phi_s)
            DO I_m=-N, N
                EXP_PHI(I_m, I_phi)=EXP(C_IONE*I_m*phi_s(I_phi))
            ENDDO
            EXP_PHI(0, I_phi)=C_ONE
        ENDDO
        
        DO I_theta=1, SIZE(theta_s)
            COS_THETA=COS(theta_s(I_theta))
            SIN_THETA=SIN(theta_s(I_theta))
            CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(1, N, &
                COS_THETA, SIN_THETA,  PM)

            DO I_phi=1, SIZE(phi_s)
                DO I_t=1, SIZE(Br, 3)
                    q=R_ONE
                    DO I_n=1,N
                        DO I_m=0, I_n
                            Br(I_theta, I_phi, I_t)=Br(I_theta, I_phi, I_t) &
                                + coeffs(I_m, I_n, I_t)*PM(1, I_m, I_n)*EXP_PHI(I_m,I_phi)*q
                        ENDDO
                        s=-R_ONE
                        DO I_m=1, I_n
                            Br(I_theta, I_phi, I_t)=Br(I_theta, I_phi, I_t) &
                                + coeffs(-I_m, I_n, I_t)*PM(1, I_m, I_n)*EXP_PHI(-I_m,I_phi)*s*q
                            s=-s
                        ENDDO
                        q=q*q0
                    ENDDO
                ENDDO
            ENDDO
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE REBUILD_BR_FFT(N,  coeffs, theta_s, phi_s, q0, Br)
        USE FFT_Module
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(OUT) :: Br(:,:,:)
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:N, 1:N, SIZE(Br,3))
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        REAL(DP), INTENT(IN) :: q0
        REAL(DP) :: COS_THETA(1), SIN_THETA(1)
        REAL(DP) :: PM(1, 0:N, 0:N)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        COMPLEX(DP) :: TMP(SIZE(Br,3), 0:MAX(SIZE(Br,2), N)-1, 2), EXP_CR(-N:N)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, I_t, Nphi
        REAL(DP) :: s, q, dphi
        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))
        Br=C_ZERO
        dphi=phi_s(2)-phi_s(1) 
        FFT_calc=CREATE_FFT_CALCULATOR(TMP(:,:,1))
        Nphi=SIZE(Br,2)
       
        DO I_m=-N, N
            EXP_CR(I_m)=EXP(C_IONE*I_m*dphi/R_TWO)
        ENDDO
        
        DO I_theta=1, SIZE(theta_s)
            COS_THETA=COS(theta_s(I_theta))
            SIN_THETA=SIN(theta_s(I_theta))
            CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(1, N, &
                COS_THETA, SIN_THETA,  PM)

            q=R_ONE
            DO I_n=1, N
                
                s=R_ONE
                DO I_m=0, I_n
                    DO I_t=1, SIZE(Br, 3)
                        TMP(I_t, I_m, 1)=coeffs(I_m, I_n, I_t)*EXP_CR(I_m)*PM(1, I_m, I_n)
                        TMP(I_t, I_m, 2)=coeffs(-I_m, I_n, I_t)*PM(1, I_m, I_n)*s*EXP_CR(-I_m)
                    ENDDO
                    s=-s
                ENDDO

                DO I_m=I_n+1, SIZE(TMP,2)
                    TMP(:, I_m, 1)=C_ZERO
                    TMP(:, I_m, 2)=C_ZERO
                ENDDO

                TMP(:, 0 , 2)=C_ZERO


                CALL CALC_FFT(TMP(:,:,1), FFT_calc, FFT_BWD)
                CALL CALC_FFT(TMP(:,:,2), FFT_calc, FFT_FWD)

                DO I_t=1, SIZE(Br, 3)
                    DO I_phi=1, Nphi
                        Br(I_theta, I_phi, I_t)=Br(I_theta, I_phi, I_t) &
                            + (TMP(I_t, I_phi-1, 2)+TMP(I_t, I_phi-1, 1)*SIZE(TMP,2)) *q

                    ENDDO
                ENDDO
                q=q*q0
            ENDDO
        ENDDO
        CALL STOP_TIMER(TC(1))
        PRINT*, TC(1)%T
        CALL DELETE_FFT_CALCULATOR(FFT_calc)
    ENDSUBROUTINE

    SUBROUTINE REBUILD_BR_FFT2(N,  coeffs, theta_s, phi_s, q0, Br)
        INTEGER, INTENT(IN) :: N
        COMPLEX(DP), INTENT(OUT) :: Br(:,:,:)
        COMPLEX(DP), INTENT(IN) :: coeffs(-N:N, 1:N, SIZE(Br,3))
        REAL(DP), INTENT(IN) :: theta_s(:), phi_s(:)
        REAL(DP), INTENT(IN) :: q0
        REAL(DP) :: COS_THETA(1), SIN_THETA(1)
        REAL(DP) :: PM(1, 0:N, 0:N)
        TYPE(FFT_CALCULATOR_TYPE) :: FFT_calc
        COMPLEX(DP) :: TMP(SIZE(Br,1), 0:MAX(SIZE(Br,2), N)-1, 2), EXP_CR(-N:N)
        COMPLEX(DP) :: TMP2(0:MAX(SIZE(Br,2), N)-1, SIZE(Br,1), 2)
        INTEGER :: I_n, I_m
        INTEGER :: I_theta, I_phi, I_t, Nphi
        REAL(DP) :: s, q, dphi
        TYPE(TIMER_COUNTER) :: TC(4)
        CALL START_TIMER(TC(1))
        Br=C_ZERO
        dphi=phi_s(2)-phi_s(1) 
        FFT_calc=CREATE_FFT_CALCULATOR(TMP(:,:,1))
        Nphi=SIZE(Br,2)
       
        DO I_m=-N, N
            EXP_CR(I_m)=EXP(C_IONE*I_m*dphi/R_TWO)
        ENDDO
        DO I_t=1, SIZE(Br,3)
            TMP2=C_ZERO
            DO I_theta=1, SIZE(theta_s)
                COS_THETA=COS(theta_s(I_theta))
                SIN_THETA=SIN(theta_s(I_theta))
                CALL GET_ASSOCIATED_LEGENDRE_POLYNOMAILS_FOR_ANGLES(1, N, &
                    COS_THETA, SIN_THETA,  PM)

                q=R_ONE
                DO I_n=1, N
                    s=R_ONE
                    DO I_m=0, I_n
                        !TMP(I_theta, I_m, 1)=TMP(I_theta, I_m, 1)+coeffs(I_m, I_n, I_t)*PM(1, I_m, I_n)*EXP_CR(I_m)*q
                        !TMP(I_theta, I_m, 2)=TMP(I_theta, I_m, 2)+coeffs(-I_m, I_n, I_t)*PM(1, I_m, I_n)*s*EXP_CR(-I_m)*q
                        TMP2(I_m, I_theta,  1)=TMP2(I_m, I_theta, 1)+coeffs(I_m, I_n, I_t)*PM(1, I_m, I_n)*EXP_CR(I_m)*q
                        TMP2(I_m, I_theta,  2)=TMP2(I_m, I_theta, 2)+coeffs(-I_m, I_n, I_t)*PM(1, I_m, I_n)*s*EXP_CR(-I_m)*q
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
ENDMODULE
