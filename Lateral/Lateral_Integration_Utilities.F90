
!File=Lateral/Lateral_Integration_Utilities.F90
!Author=kruglyakovms
!Created=Mon 23 Sep 2019 01:39:02 PM CEST
!Last Modified=Mon 23 Sep 2019 01:39:02 PM CEST
MODULE  Lateral_Integration_Utilities
    USE PRECISION_CONTROL_MODULE
IMPLICIT NONE
   
    REAL(DP),PARAMETER::X_CHANGE=0.25_DP
    REAL(DP),PARAMETER::Y_CHANGE=R_ONE-R_TWO*X_CHANGE**2

    TYPE GRID_TRIGONOMETRY
        INTEGER::Nphi=-1
        INTEGER::Ntheta=-1
        INTEGER::Pphi=-1,Ptheta=-1
        INTEGER::Nphi1,Nphi2
        INTEGER::Ntheta1,Ntheta2
        REAL(DP)::dphi=-1
        REAL(DP),ALLOCATABLE::thetas(:)
        REAL(DP),ALLOCATABLE::SinPhi(:,:) !Nphi,Pphi
        REAL(DP),ALLOCATABLE::CosPhi(:,:) !Nphi,Pphi
        REAL(DP),ALLOCATABLE::SinTheta(:,:) !Ntheta,Ptheta
        REAL(DP),ALLOCATABLE::CosTheta(:,:) !Ntheta,Ptheta
    ENDTYPE
CONTAINS
    FUNCTION LOAD_GRID_TRIGONOMETRY(dphi,thetas,Nphi,Pphi,Ptheta) RESULT(RES)
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::thetas(0:)
        INTEGER,INTENT(IN)::Nphi,Pphi,Ptheta
        TYPE(GRID_TRIGONOMETRY)::RES
        INTEGER::N,I,J
        N=SIZE(thetas)-1
        RES%Nphi=Nphi
        RES%Ntheta=N
        RES%Pphi=Pphi
        RES%Ptheta=Ptheta
        RES%dphi=dphi
        ALLOCATE(RES%thetas(0:N))
        RES%thetas=thetas
        ALLOCATE(RES%SinPhi(0:Nphi,Pphi))
        ALLOCATE(RES%CosPhi(0:Nphi,Pphi))
        ALLOCATE(RES%SinTheta(0:N,Ptheta))
        ALLOCATE(RES%CosTheta(0:N,Ptheta))
        DO I=0,Nphi
            RES%SinPhi(I,1)=SIN(dphi*I)
            RES%CosPhi(I,1)=COS(dphi*I)
        ENDDO
        RES%SinTheta(:,1)=SIN(thetas)
        RES%CosTheta(:,1)=COS(thetas)
        DO J=2,Pphi
            RES%SinPhi(:,J)=RES%SinPhi(:,J-1)*RES%SinPhi(:,1)
            RES%CosPhi(:,J)=RES%CosPhi(:,J-1)*RES%CosPhi(:,1)
        ENDDO
        DO J=2,Ptheta
            RES%SinTheta(:,J)=RES%SinTheta(:,J-1)*RES%SinTheta(:,1)
            RES%CosTheta(:,J)=RES%CosTheta(:,J-1)*RES%CosTheta(:,1)
        ENDDO
    ENDFUNCTION

    SUBROUTINE PREPARE_INTERVALS(GRID,INTERVAL_DATA,g,dd0,dd1) 
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(OUT)  :: INTERVAL_DATA(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        REAL(DP),INTENT(OUT) ::g,dd0,dd1
        INTEGER  :: Iphi,Itheta_r,Itheta_s
        REAL(DP) :: M(2),Q(2),M0
        REAL(DP) :: D_change
        REAL(DP) :: DISTANCES(2,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        REAL(DP) :: e,lg
        INTEGER :: I1,I2,J1,J2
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
            g=CALC_COS_STEP(D_change*(R_ONE+e))
            lg=LOG(g)
            dd0=X_CHANGE
            dd1=dd0*(g+R_ONE)/R_TWO
            DO Iphi=1,GRID%Nphi
                DO Itheta_r=1,GRID%Ntheta
                    DO Itheta_s=1,GRID%Ntheta
                        M=DISTANCES(:,Itheta_s,Itheta_r,Iphi)
                        IF (MAXVAL(M)<Y_CHANGE) THEN
                            Q=SQRT((R_ONE-M)/R_TWO)
                            I1=GET_POSITION(Q(1),dd0,LOG(g))
                            I2=GET_POSITION(Q(2),dd0,LOG(g))
                            IF (I1==I2) THEN
                                INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)=I1
                                counts(2)=counts(2)+1
                            ELSEIF (ABS(I1-I2)==1 ) THEN
                                J1=GET_POSITION(Q(1),dd1, LOG(g))
                                J2=GET_POSITION(Q(2),dd1, LOG(g))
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
                            INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)=0
                            counts(1)=counts(1)+1
                        ENDIF
                    ENDDO
                ENDDO
            ENDDO
            GOOD_G=.TRUE.
            42 CONTINUE
        ENDDO
        PRINT*,"% COS STEP:",g 
        PRINT*, "% CHECK IS DONE"
        PRINT*, "%", counts/REAL(SUM(counts)), II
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
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir,1)*GRID%CosTheta(Itheta_s-Is,1)+&
                    GRID%SinTheta(Itheta_r-Ir,1)*GRID%SinTheta(Itheta_s-Is,1)*&
                    GRID%CosPhi(I,1)

            ENDDO
        ENDDO
        RES(1)=MAXVAL(TMP)
        DO Ir=0,1
            DO Is=0,1
                TMP(Is,Ir)=GRID%CosTheta(Itheta_r-Ir,1)*GRID%CosTheta(Itheta_s-Is,1)+&
                    GRID%SinTheta(Itheta_r-Ir,1)*GRID%SinTheta(Itheta_s-Is,1)*&
                    GRID%CosPhi(Iphi+1,1)
            ENDDO
        ENDDO
        RES(2)=MINVAL(TMP)
    ENDFUNCTION
END MODULE  Lateral_Integration_Utilities
