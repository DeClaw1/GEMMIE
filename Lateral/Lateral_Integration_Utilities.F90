
!File=Lateral/Lateral_Integration_Utilities.F90
!Author=kruglyakovms
!Created=Mon 23 Sep 2019 01:39:02 PM CEST
!Last Modified=Mon 23 Sep 2019 01:39:02 PM CEST
MODULE  Lateral_Integration_Utilities
    USE PRECISION_CONTROL_MODULE
    USE ANALYTICAL_INTEGRATION_MODULE, ONLY: PMAX
    USE LOGGER_MODULE
IMPLICIT NONE
   
    REAL(DP), PARAMETER::X_CHANGE=0.125_DP
    REAL(DP), PARAMETER::Y_CHANGE=R_ONE-R_TWO*X_CHANGE**2
    REAL(DP), PARAMETER:: GAMMA_CHANGE_DEG=R_TWO*ASIN(X_CHANGE)/PI*180.0_DP

    REAL(DP), PARAMETER::STEP_POW=32.0_DP
    REAL(DP),PARAMETER::GEOM_STEP=R_TWO**(R_ONE/STEP_POW)


    TYPE GRID_TRIGONOMETRY
        INTEGER::Nphi=-1
        INTEGER::Ntheta=-1
        INTEGER::Nphi1,Nphi2
        INTEGER::Ntheta1,Ntheta2
        REAL(DP)::Dphi=-1
        REAL(DP), ALLOCATABLE :: Dtheta(:) !Ntheta
        REAL(DP), ALLOCATABLE :: thetas(:)
        REAL(DP), ALLOCATABLE :: SinPhi(:) !Nphi
        REAL(DP), ALLOCATABLE :: CosPhi(:) !Nphi
        REAL(DP), ALLOCATABLE :: SinTheta(:) !Ntheta
        REAL(DP), ALLOCATABLE :: CosTheta(:) !Ntheta
        REAL(DP), ALLOCATABLE :: SC_Phi_d(:,:,:) !Pphi,2,Nphi
        REAL(DP), ALLOCATABLE :: SC_Theta_d(:,:,:) !Ptheta,2,Ntheta
        REAL(DP), ALLOCATABLE :: SC_Phi_s(:,:,:) !Pphi,2
        REAL(DP), ALLOCATABLE :: SC_Theta_s(:,:,:) !Ptheta,2,Ntheta
    ENDTYPE
CONTAINS
    FUNCTION LOAD_GRID_TRIGONOMETRY(dphi,thetas,Nphi) RESULT(RES)
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::thetas(0:)
        INTEGER,INTENT(IN)::Nphi
        TYPE(GRID_TRIGONOMETRY)::RES
        INTEGER::N,I,J
        N=SIZE(thetas)-1
        RES%Nphi=Nphi
        RES%Ntheta=N
        RES%dphi=dphi
        ALLOCATE(RES%thetas(0:N))
        RES%thetas=thetas

        ALLOCATE(RES%Dtheta(1:N))

        RES%Dtheta=thetas(1:N)-thetas(0:N-1)

        ALLOCATE(RES%SinPhi(0:Nphi))
        ALLOCATE(RES%CosPhi(0:Nphi))
        ALLOCATE(RES%SinTheta(0:N))
        ALLOCATE(RES%CosTheta(0:N))

        ALLOCATE(RES%SC_Phi_d(PMAX,2,Nphi)) !Pphi,2,Nphi
        ALLOCATE(RES%SC_Theta_d(PMAX,2,N)) !Ptheta,2,Ntheta
        ALLOCATE(RES%SC_Phi_s(1:PMAX,2,Nphi)) !Pphi,2,Nphi
        ALLOCATE(RES%SC_Theta_s(PMAX,2,N)) !Ptheta,2,Ntheta
        RES%SinPhi(0)=R_ZERO
        RES%CosPhi(0)=R_ONE

        RES%SinPhi(1:)=SIN_KX(dphi,Nphi)
        RES%CosPhi(1:)=COS_KX(dphi,Nphi)

        DO I=1,Nphi
            RES%SC_Phi_s(:,:,I)=INTEGRATE_K_SIN_COS(dphi*(I-1.5_DP),dphi*(I-0.5_DP),PMAX)
            RES%SC_Phi_d(:,:,I)=INTEGRATE_K_SIN_COS2(dphi,I-1,PMAX)
        ENDDO

        RES%SinTheta(:)=SIN(thetas)
        RES%CosTheta(:)=COS(thetas)
        DO I=1,N
            RES%SC_Theta_s(:,1,I)=COS_KX(SUM(thetas(I-1:I))/R_TWO,PMAX)
            RES%SC_Theta_s(:,2,I)=SIN_KX(SUM(thetas(I-1:I))/R_TWO,PMAX)
            RES%SC_Theta_d(:,:,I)=INTEGRATE_K_SIN_COS(thetas(I-1),thetas(I),PMAX)
        ENDDO
    ENDFUNCTION

    SUBROUTINE PREPARE_INTERVALS(GRID,INTERVAL_DATA, g_cos, min_cos0, min_cos1, max_sin, dist) 
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(OUT)  :: INTERVAL_DATA(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        REAL(DP),INTENT(OUT) :: g_cos, min_cos0, min_cos1, max_sin
        REAL(DP),OPTIONAL,INTENT(OUT) :: dist(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        REAL(DP) :: M(2), Q(2), M0, M1
        REAL(DP) :: D_change
        REAL(DP) :: DISTANCES(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        REAL(DP) :: e,lg
        INTEGER :: I1,I2,J1,J2
        INTEGER :: N1, N2
        LOGICAL :: GOOD_G
        INTEGER :: counts(3),II
        GOOD_G=.FALSE.
        D_change=R_ZERO
        DO Iphi=0,GRID%Nphi-1
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    M=MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s)
                    DISTANCES(:,Itheta_s,Itheta_r,Iphi+1)=M
                    IF (M(1)>=Y_CHANGE .AND. M(2) <=Y_CHANGE)&
                        & D_change=MAX(D_change,M(1)-M(2))
                ENDDO
            ENDDO
        ENDDO
        e=0.025
        II=0
        DO WHILE (.NOT. GOOD_G)
            counts=0
            II=II+1
            g_cos=CALC_COS_STEP(D_change*(R_ONE+e))
            lg=LOG(g_cos)
            min_cos0=X_CHANGE
            min_cos1=min_cos0*(g_cos+R_ONE)/R_TWO
            M1=R_ONE
            N1=GET_POSITION(R_ONE,min_cos0,lg)
!            N2=GET_POSITION(R_ONE,min_cos1,lg)
            DO Iphi=1,GRID%Nphi
                DO Itheta_r=1,GRID%Ntheta
                    DO Itheta_s=1,GRID%Ntheta
                        M=DISTANCES(:,Itheta_s,Itheta_r,Iphi)
                        IF (MAXVAL(M)<Y_CHANGE) THEN
                            Q=SQRT((R_ONE-M)/R_TWO)
                            I1=GET_POSITION(Q(1),min_cos0,lg)
                            I2=GET_POSITION(Q(2),min_cos0,lg)
                            IF (I1==I2) THEN
                                INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)=I1
                                counts(2)=counts(2)+1
                            ELSEIF (ABS(I1-I2)==1 ) THEN
                                J1=GET_POSITION(Q(1),min_cos1, lg)
                                J2=GET_POSITION(Q(2),min_cos1, lg)
                                N1=GET_POSITION(R_ONE,min_cos1,lg)
                                IF (J1==J2) THEN 
                                    INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)=-J1
                                    counts(3)=counts(3)+1
                                ELSE
                                    e=e*R_TWO
                                    GO TO 42
                                ENDIF
                            ELSE
                                PRINT*,"ERROR!!", Iphi, Itheta_r, Itheta_s, I1,I2, M
                                STOP
                            ENDIF
                        ELSE
                            M1=MIN(M1,MINVAL(M))              
                            INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)=0
                            counts(1)=counts(1)+1
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
            GOOD_G=.TRUE.
            42 CONTINUE
        ENDDO
        max_sin=SQRT((R_ONE-M1)/R_TWO)*1.001_DP
        CALL PRINT_CALC_NUMBER("FORMAL GAMMA SWITCH:             ", GAMMA_CHANGE_DEG)
        CALL PRINT_CALC_NUMBER("SWITCH FROM SINE TO COSINE AT:   ", R_TWO*ASIN(max_sin)/PI*180.0_DP)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT SINE PART:   ", GEOM_STEP)
        CALL PRINT_CALC_NUMBER("GEOMETRICAL STEP AT COSINE PART: ", g_cos)
        M1=counts(1)/REAL(SUM(counts))
        CALL PRINT_CALC_NUMBER("SINE PART PORTION:               ", M1)
        IF (PRESENT(dist)) dist=SUM(DISTANCES,1)/R_TWO
    CONTAINS

        ELEMENTAL FUNCTION GET_POSITION(x,d0,log_g) RESULT(RES)
            REAL(DP),INTENT(IN)::x,d0,log_g
            INTEGER::RES
            RES=0
            IF (x<d0) RETURN
            RES=INT(-(LOG(d0/x))/log_g)+1
        ENDFUNCTION
    ENDSUBROUTINE

    FUNCTION ESTIMATE_STEP(Y,D) RESULT(RES)
        REAL(DP),INTENT(IN)::Y,D
        REAL(DP)::RES
        REAL(DP)::S
        S=CALC_COS_STEP(D)
        RES=(R_ONE-Y)*S**2+Y-R_ONE
    ENDFUNCTION


    FUNCTION CALC_COS_STEP(D) RESULT(RES)
        REAL(DP),INTENT(IN)::D
        REAL(DP)::RES
        RES=SQRT(R_ONE+D/(X_CHANGE**2))
    ENDFUNCTION

    FUNCTION MINMAX_COS(GRID,Iphi,Itheta_r,Itheta_s) RESULT(RES)
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(IN)::Iphi,Itheta_r,Itheta_s
        REAL(DP)::RES(2)
        REAL(DP)::TMP(0:1,0:1)
        INTEGER::Is,Ir,I
        I=MAX(0,Iphi-1)
        DO Ir=0,1
            DO Is=0,1
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir)*GRID%CosTheta(Itheta_s-Is)+&
                    GRID%SinTheta(Itheta_r-Ir)*GRID%SinTheta(Itheta_s-Is)*&
                    GRID%CosPhi(I)

            ENDDO
        ENDDO
        RES(1)=MAXVAL(TMP)
        DO Ir=0,1
            DO Is=0,1
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir)*GRID%CosTheta(Itheta_s-Is)+&
                    GRID%SinTheta(Itheta_r-Ir)*GRID%SinTheta(Itheta_s-Is)*&
                    GRID%CosPhi(Iphi+1)
            ENDDO
        ENDDO
        RES(2)=MINVAL(TMP)
    ENDFUNCTION


    FUNCTION COS_KX(X,K) RESULT(RES)
        REAL(DP),INTENT(IN)::X
        INTEGER,INTENT(IN)::K
        REAL(DP)::RES(1:K)
        REAL(DP)::TMP(0:K)
        INTEGER::I
        TMP(0)=R_ONE
        TMP(1)=COS(X)
        DO I=2,K
            TMP(I)=R_TWO*TMP(1)*TMP(I-1)-TMP(I-2)
        ENDDO
        RES=TMP(1:)
    ENDFUNCTION
    
    FUNCTION SIN_KX(X,K) RESULT(RES)
        REAL(DP),INTENT(IN)::X
        INTEGER,INTENT(IN)::K
        REAL(DP)::RES(1:K)
        REAL(DP)::TMP(0:K-1)
        INTEGER::I
        TMP(0)=R_ONE
        TMP(1)=COS(X)*R_TWO
        DO I=2,K-1
            TMP(I)=TMP(1)*TMP(I-1)-TMP(I-2)
        ENDDO
        RES=TMP(0:K-1)*SIN(X)
    ENDFUNCTION

    FUNCTION INTEGRATE_K_SIN_COS(x1,x2,K) RESULT(RES)
        REAL(DP),INTENT(IN)::x1,x2
        INTEGER::K
        REAL(DP)::RES(1:K,2)
        REAL(DP)::yd,ys
        REAL(DP)::sinkd(1:K), sinks(1:K)
        REAL(DP):: cosks(1:K)
        INTEGER::I
        yd=(x2-x1)/R_TWO
        ys=(x1+x2)/R_TWO

        sinkd=SIN_KX(yd,K)
        sinks=SIN_KX(ys,K)
        
        cosks=COS_KX(ys,K)
        DO I=1,K
            RES(I,1)=R_TWO*sinkd(I)*cosks(I)/I
            RES(I,2)=R_TWO*sinkd(I)*sinks(I)/I
        ENDDO

    ENDFUNCTION 
    
    FUNCTION INTEGRATE_K_SIN_COS2(dx,N,K) RESULT(RES)
        REAL(DP),INTENT(IN)::dx
        INTEGER::N,K
        REAL(DP)::RES(1:K,2)
        REAL(DP)::yd,ys
        REAL(DP)::sinkd(1:K), sinks(1:K)
        REAL(DP):: cosks(1:K)
        INTEGER::I
        yd=(dx)/R_TWO
        ys=dx*N

        sinkd=SIN_KX(yd,K)
        sinks=SIN_KX(ys,K)
        cosks=COS_KX(ys,K)
        DO I=1,K
            RES(I,1)=4.0_DP*sinkd(I)**2*cosks(I)/I/I
            RES(I,2)=4.0_DP*sinkd(I)**2*sinks(I)/I/I
        ENDDO
    ENDFUNCTION 
END MODULE  Lateral_Integration_Utilities
