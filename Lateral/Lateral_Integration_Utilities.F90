
MODULE  Lateral_Integration_Utilities
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE GAUSS_INTEGRATION_MODULE
    USE LOGGER_MODULE
    IMPLICIT NONE
    PUBLIC

    TYPE GRID_TRIGONOMETRY
        INTEGER::Nphi=-1
        INTEGER::Ntheta=-1
        INTEGER :: Ntheta_obs=-1
        INTEGER :: Nphi_loc(2)=[1, -1]
        INTEGER :: Ntheta2=-1
        INTEGER :: Nphi_loc_max=-1
        REAL(DP) :: Dphi=-1
        REAL(DP), ALLOCATABLE :: Dtheta(:) !Ntheta
        REAL(DP), ALLOCATABLE :: thetas(:)
        REAL(DP), ALLOCATABLE :: phis(:)
        REAL(DP), ALLOCATABLE :: SinPhi(:) !Nphi
        REAL(DP), ALLOCATABLE :: CosPhi(:) !Nphi
        REAL(DP), ALLOCATABLE :: SinTheta(:) !Ntheta
        REAL(DP), ALLOCATABLE :: CosTheta(:) !Ntheta

        REAL(DP), ALLOCATABLE :: SinPhi_C(:) 
        REAL(DP), ALLOCATABLE :: CosPhi_C(:) 
        REAL(DP), ALLOCATABLE :: SinTheta_C(:) 
        REAL(DP), ALLOCATABLE :: CosTheta_C(:) 

        REAL(DP), ALLOCATABLE :: elem_sq(:) !Ntheta

        REAL(DP), ALLOCATABLE :: thetas_obs(:)

        REAL(DP), ALLOCATABLE :: SinTheta_obs(:) !Ntheta_obs
        REAL(DP), ALLOCATABLE :: CosTheta_obs(:) !Ntheta_obs

    ENDTYPE

    TYPE NODES_WEIGHTS_PHI_TYPE
        INTEGER::Nphi=-1
        INTEGER::Ng_r,Ng_s
        REAL(DP),ALLOCATABLE :: Phi(:,:) !Ng_s, 1:Nphi
        REAL(DP),ALLOCATABLE :: Phi_r(:) !Ng_r, 1:Nphi
        REAL(DP),ALLOCATABLE :: Q_delta_sin2(:,:,:) !Ng_s,Ng_r, 1:Nphi
        REAL(DP),ALLOCATABLE :: Q_delta_sin(:,:,:) !Ng_s,Ng_r,  1:Nphi
        REAL(DP),ALLOCATABLE :: Q_delta_cos(:,:,:) !Ng_s,Ng_r,  1:Nphi
        REAL(DP),ALLOCATABLE :: Ws(:) !Ng_s
        REAL(DP),ALLOCATABLE :: Wr(:) !Ng_r
        REAL(DP),ALLOCATABLE :: Wsr(:,:) 
        REAL(DP),ALLOCATABLE :: G_delta_sin2(:,:,:) !2,Ng_r, 1:Nphi
        REAL(DP),ALLOCATABLE :: G_delta_sin(:,:,:) !2,Ng_r, 1:Nphi
        REAL(DP),ALLOCATABLE :: SinGrid(:, :,:) !2, Ng_r, 1:Nphi
        REAL(DP),ALLOCATABLE :: CosGrid(:, :,:) !2, Ng_r, 1:Nphi
    ENDTYPE

    TYPE CACHED_DTHETA_SINES_ARRAY
        INTEGER :: N_hash=-1
        INTEGER :: M=-1
        INTEGER :: NM=-1
        INTEGER :: N_s=-1
        INTEGER :: N_r=-1
        INTEGER, ALLOCATABLE :: Itheta2(:) !Itheta2(0:N_hash-1)
        REAL(DP), ALLOCATABLE :: SinDtheta(:) ! SinDtheta(M, 0:N_hash-1)
        REAL(DP), ALLOCATABLE :: SinDtheta2(:)! SinDtheta2(M,0:N_hash-1)
        INTEGER :: calcs=0
        INTEGER :: calls=0
        INTEGER :: collisions=0
    ENDTYPE

    TYPE NODES_WEIGHTS_THETA_TYPE
        INTEGER :: Ntheta=-1
        INTEGER::Ng_r,Ng_s
        REAL(DP), ALLOCATABLE :: Thetas_s(:,:) !Ng_s, 1:Ntheta
        REAL(DP), ALLOCATABLE :: Thetas_r(:,:) !Ng_r, 1:Ntheta


        REAL(DP), ALLOCATABLE :: Q_Sin_Theta_s(:,:) !Ng_s,1:Ntheta
        REAL(DP), ALLOCATABLE :: Q_Cos_Theta_s(:,:) !Ng_s,1:Ntheta
        REAL(DP), ALLOCATABLE :: Q_Sin_Theta_r(:,:) !Ng_r,1:Ntheta
        REAL(DP), ALLOCATABLE :: Q_Cos_Theta_r(:,:) !Ng_r,1:Ntheta
        REAL(DP), ALLOCATABLE :: Wr(:,:)
        REAL(DP), ALLOCATABLE :: Ws(:,:)


        REAL(DP), ALLOCATABLE :: G_Sin_Theta_s(:) !0:Ntheta
        REAL(DP), ALLOCATABLE :: G_Cos_Theta_s(:) !0:Ntheta
        REAL(DP), ALLOCATABLE :: M_Sin_Theta_s(:,:,:) !Ng_s, Ng_s, 1:Ntheta
        REAL(DP), ALLOCATABLE :: M_Cos_Theta_s(:,:,:) !Ng_s, Ng_s, 1:Ntheta
        REAL(DP), ALLOCATABLE :: M_Sin_Theta_r(:,:,:) !Ng_s, Ng_s, 1:Ntheta
        REAL(DP), ALLOCATABLE :: M_Cos_Theta_r(:,:,:) !Ng_s, Ng_s, 1:Ntheta
        REAL(DP), ALLOCATABLE :: M_delta_sin(:,:,:) !Ng_s, Ng_s, 1:Ntheta
        REAL(DP), ALLOCATABLE :: M_delta_sin2(:,:,:) !Ng_s, Ng_s, 1:Ntheta
        REAL(DP), ALLOCATABLE :: W_match(:,:,:) !Ng_s, Ng_s, 1:Ntheta
    ENDTYPE

    TYPE INTEGRATION_NODES_GRID
        TYPE(NODES_WEIGHTS_PHI_TYPE) ::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE) ::WN_theta
    ENDTYPE

    TYPE LATERAL_INTEGRATION_UTILITIES_CONTAINER
        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA
        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA2
        TYPE (INTEGRATION_NODES_GRID) :: INT_GRID_LAT
        INTEGER :: pack_shifts(A2A_TT:A2A_PR_T)
    ENDTYPE

CONTAINS
    FUNCTION LOAD_GRID_TRIGONOMETRY(dphi,thetas,Nphi, thetas_obs) RESULT(RES)
        REAL (DP), INTENT(IN)::dphi
        REAL (DP), INTENT(IN)::thetas(0:)
        REAL (DP), INTENT(IN), OPTIONAL :: thetas_obs(1:)
        INTEGER,INTENT(IN)::Nphi
        TYPE(GRID_TRIGONOMETRY)::RES
        INTEGER::N, I, N_obs
        N=SIZE(thetas)-1
        RES%Nphi=Nphi
        RES%Ntheta=N
        RES%Ntheta2=(N*(N+1))/2
        RES%dphi=dphi
        ALLOCATE(RES%thetas(0:N))
        RES%thetas=thetas

        ALLOCATE(RES%Dtheta(1:N))

        RES%Dtheta=thetas(1:N)-thetas(0:N-1)

        ALLOCATE(RES%phis(0:Nphi))

        ALLOCATE(RES%SinPhi(0:Nphi))
        ALLOCATE(RES%CosPhi(0:Nphi))
        ALLOCATE(RES%SinTheta(0:N))
        ALLOCATE(RES%CosTheta(0:N))
        ALLOCATE(RES%elem_sq(1:N))

        ALLOCATE(RES%SinPhi_C(Nphi))
        ALLOCATE(RES%CosPhi_C(Nphi))
        ALLOCATE(RES%SinTheta_C(N))
        ALLOCATE(RES%CosTheta_C(N))


        IF (PRESENT(thetas_obs)) THEN
            N_obs=SIZE(thetas_obs)
            ALLOCATE(RES%thetas_obs(1:N_obs))
            ALLOCATE(RES%SinTheta_obs(1:N_obs))
            ALLOCATE(RES%CosTheta_obs(1:N_obs))
            RES%thetas_obs=thetas_obs
            RES%SinTheta_obs=SIN(thetas_obs)
            RES%CosTheta_obs=COS(thetas_obs)
            RES%Ntheta_obs=N_obs
            RES%Ntheta2=N*N_obs
        ELSE
            N_obs=-1
            RES%Ntheta_obs=-1
        ENDIF

        RES%SinPhi(0)=R_ZERO
        RES%CosPhi(0)=R_ONE

        RES%SinPhi(1:)=SIN_KX(dphi,Nphi)
        RES%CosPhi(1:)=COS_KX(dphi,Nphi)
        RES%phis(0)=R_ZERO
        DO I=1, Nphi
            RES%phis(I)=dphi*I
            RES%SinPhi_C(I)=SIN((I-0.5_DP)*dphi)
            RES%CosPhi_C(I)=COS((I-0.5_DP)*dphi)
        ENDDO


        RES%SinTheta_C=SIN((thetas(1:N)+thetas(0:N-1))/R_TWO)
        RES%CosTheta_C=COS((thetas(1:N)+thetas(0:N-1))/R_TWO)

        RES%SinTheta(:)=SIN(thetas)
        RES%CosTheta(:)=COS(thetas)
        DO I=1, N
            RES%elem_sq(I)=R_TWO*dphi*SIN(RES%Dtheta(I)/R_TWO)*&
                SIN((thetas(I)+thetas(I-1))/R_TWO)

        ENDDO
    ENDFUNCTION

    FUNCTION PREPARE_PHI_WEIGHTS_NODES(dphi, Nphi, Ng_s, Ng_r) RESULT(RES)
        REAL(DP),INTENT(IN)::dphi
        INTEGER,INTENT(IN)::Nphi, Ng_s, Ng_r
        TYPE (NODES_WEIGHTS_PHI_TYPE)::RES
        REAL(DP)::Phi_s(Ng_s), Phi_r(Ng_r),d1,d2
        REAL(DP) :: Phi_rs1(Ng_s, Ng_r), Phi_rs2(Ng_s, Ng_r)

        INTEGER::I,Is,Ir
        RES%Nphi=Nphi
        RES%Ng_r=Ng_r
        RES%Ng_s=Ng_s
        ALLOCATE(RES%Phi(Ng_s,1:Nphi))
        ALLOCATE(RES%Phi_r(Ng_r))
        ALLOCATE(RES%Q_delta_sin2(Ng_s,Ng_r, 1:Nphi))
        ALLOCATE(RES%Q_delta_sin(Ng_s,Ng_r, 1:Nphi))
        ALLOCATE(RES%Q_delta_cos(Ng_s,Ng_r, 1:Nphi))
        ALLOCATE(RES%G_delta_sin2(2,Ng_r,1:Nphi))
        ALLOCATE(RES%G_delta_sin(2,Ng_r, 1:Nphi))
        ALLOCATE(RES%Ws(Ng_s),RES%Wr(Ng_r))

        ALLOCATE(RES%SinGrid(2,Ng_r,1:Nphi))
        ALLOCATE(RES%CosGrid(2,Ng_r, 1:Nphi))

        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Phi_s,RES%Ws)
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Phi_r,RES%Wr)
        IF (Ng_s == Ng_r) THEN
            ALLOCATE(RES%Wsr(Ng_s, Ng_r))
            CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi, R_ZERO, dphi,&
                & Phi_rs1, Phi_rs2,RES%Wsr)
        ENDIF
        RES%Phi_r=Phi_r
        DO I=1, Nphi
            DO Ir=1, Ng_r
                DO Is=1, Ng_s
                    RES%Phi(Is,I)=Phi_s(Is)+(I-1)*dphi
                    d1=Phi_r(Ir)-(Phi_s(Is)+(I-1)*dphi)
                    d2=SIN((d1/R_TWO))**2

                    RES%Q_delta_sin(Is,Ir,I)=SIN(d1)
                    RES%Q_delta_cos(Is,Ir,I)=COS(d1)
                    RES%Q_delta_sin2(Is,Ir,I)=d2
                ENDDO
                d1=Phi_r(Ir)+(I-1)*dphi
                d2=SIN((d1/R_TWO))**2

                RES%SinGrid(1,Ir,I)=SIN(Phi_r(Ir)-(I-1)*dphi)
                RES%CosGrid(1,Ir,I)=COS(Phi_r(Ir)-(I-1)*dphi)


                RES%G_delta_sin(1,Ir,I)=SIN(d1)
                RES%G_delta_sin2(1,Ir,I)=d2

                d1=Phi_r(Ir)+(I-1)*dphi-dphi
                d2=SIN((d1/R_TWO))**2

                RES%SinGrid(2,Ir,I)=SIN(Phi_r(Ir)-(I)*dphi)
                RES%CosGrid(2,Ir,I)=COS(Phi_r(Ir)-(I)*dphi)

                RES%G_delta_sin(2,Ir,I)=SIN(d1)
                RES%G_delta_sin2(2,Ir,I)=d2
            ENDDO
        ENDDO
    ENDFUNCTION
    
    FUNCTION ALLOCATE_INTEGRATION_NODES_GRID(Nphi, thetas, Ng_phi, Ng_theta, MATCH) RESULT(RES)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::thetas(0:)
        INTEGER,INTENT(IN):: Ng_phi, Ng_theta
        LOGICAL, INTENT(IN) :: MATCH
        TYPE(INTEGRATION_NODES_GRID) ::RES
        RES%WN_phi=ALLOCATE_PHI_WEIGHTS_NODES( Nphi, Ng_phi, MATCH)
        RES%WN_theta=ALLOCATE_THETA_WEIGHTS_NODES(thetas, Ng_theta, MATCH)
    ENDFUNCTION

    FUNCTION ALLOCATE_PHI_WEIGHTS_NODES( Nphi, Ng, MATCH) RESULT(RES)
        INTEGER,INTENT(IN)::Nphi, Ng
        LOGICAL, INTENT(IN) :: MATCH
        TYPE (NODES_WEIGHTS_PHI_TYPE)::RES

        RES%Nphi=Nphi
        RES%Ng_r=-1
        RES%Ng_s=-1
        ALLOCATE(RES%Phi(Ng,1:Nphi))
        ALLOCATE(RES%Phi_r(Ng))
        ALLOCATE(RES%Q_delta_sin2(Ng,Ng, 1:Nphi))
        ALLOCATE(RES%Q_delta_sin(Ng,Ng, 1:Nphi))
        ALLOCATE(RES%Q_delta_cos(Ng,Ng, 1:Nphi))
        ALLOCATE(RES%G_delta_sin2(2,Ng,1:Nphi))
        ALLOCATE(RES%G_delta_sin(2,Ng, 1:Nphi))
        ALLOCATE(RES%Ws(Ng),RES%Wr(Ng))

        ALLOCATE(RES%SinGrid(2,Ng,1:Nphi))
        ALLOCATE(RES%CosGrid(2,Ng, 1:Nphi))

        IF ( MATCH) THEN
            ALLOCATE(RES%Wsr(Ng, Ng))
        ENDIF
    ENDFUNCTION

    SUBROUTINE CALCULATE_PHI_WEIGHTS_NODES(dphi, Nphi, Ng, MATCH, WN) 
        REAL(DP),INTENT(IN)::dphi
        INTEGER,INTENT(IN)::Nphi, Ng
        LOGICAL, INTENT(IN) :: MATCH
        TYPE (NODES_WEIGHTS_PHI_TYPE), INTENT(INOUT):: WN
        REAL(DP)::Phi_s(Ng), Phi_r(Ng), d1, d2
        REAL(DP) :: Phi_rs1(Ng, Ng), Phi_rs2(Ng, Ng)

        INTEGER::I,Is,Ir
        WN%Nphi=Nphi
        WN%Ng_r=Ng
        WN%Ng_s=Ng

        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Phi_s,WN%Ws(1:Ng))
        CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi,Phi_r,WN%Wr(1:Ng))

        IF (MATCH) THEN
           CALL GET_GAUSS_WEIGHTS_NODES(R_ZERO,dphi, R_ZERO, dphi,&
               & Phi_rs1, Phi_rs2,WN%Wsr(1:Ng, 1:Ng))
        ENDIF
        WN%Phi_r=Phi_r
        DO I=1, Nphi
            DO Ir=1, Ng
                DO Is=1, Ng
                    WN%Phi(Is,I)=Phi_s(Is)+(I-1)*dphi
                    d1=Phi_r(Ir)-(Phi_s(Is)+(I-1)*dphi)
                    d2=SIN((d1/R_TWO))**2

                    WN%Q_delta_sin(Is,Ir,I)=SIN(d1)
                    WN%Q_delta_cos(Is,Ir,I)=COS(d1)
                    WN%Q_delta_sin2(Is,Ir,I)=d2
                ENDDO
                d1=Phi_r(Ir)+(I-1)*dphi
                d2=SIN((d1/R_TWO))**2

                WN%SinGrid(1,Ir,I)=SIN(Phi_r(Ir)-(I-1)*dphi)
                WN%CosGrid(1,Ir,I)=COS(Phi_r(Ir)-(I-1)*dphi)


                WN%G_delta_sin(1,Ir,I)=SIN(d1)
                WN%G_delta_sin2(1,Ir,I)=d2

                d1=Phi_r(Ir)+(I-1)*dphi-dphi
                d2=SIN((d1/R_TWO))**2

                WN%SinGrid(2,Ir,I)=SIN(Phi_r(Ir)-(I)*dphi)
                WN%CosGrid(2,Ir,I)=COS(Phi_r(Ir)-(I)*dphi)

                WN%G_delta_sin(2,Ir,I)=SIN(d1)
                WN%G_delta_sin2(2,Ir,I)=d2
            ENDDO
        ENDDO
    ENDSUBROUTINE

    FUNCTION PREPARE_THETA_WEIGHTS_NODES(thetas, Ng_s, Ng_r) RESULT(RES)
        REAL(DP),INTENT(IN)::thetas(0:)
        INTEGER,INTENT(IN):: Ng_s, Ng_r
        TYPE (NODES_WEIGHTS_THETA_TYPE)::RES
        REAL(DP)::Theta_s(Ng_s,0:SIZE(thetas)-1),Theta_r(Ng_r,0:SIZE(thetas)-1),d1,d2
        REAL(DP)::M_Theta_s(Ng_s, Ng_s), M_Theta_r(Ng_s, Ng_s)
        INTEGER::I1,I2,Is,Ir
        INTEGER :: Ntheta

        Ntheta=SIZE(thetas)-1
        RES%Ntheta=Ntheta
        RES%Ng_r=Ng_r
        RES%Ng_s=Ng_s

        ALLOCATE(RES%Wr(Ng_r,Ntheta))
        ALLOCATE(RES%Thetas_r(Ng_r,  Ntheta)) !Ng_s, Ntheta
        ALLOCATE(RES%Q_Sin_Theta_r(Ng_r,  Ntheta)) !Ng_s, Ntheta
        ALLOCATE(RES%Q_Cos_Theta_r(Ng_r,  Ntheta)) !Ng_s, Ntheta

        DO I1=1, Ntheta
            CALL GET_GAUSS_WEIGHTS_NODES(thetas(I1-1),thetas(I1),Theta_r(:,I1),RES%Wr(:,I1))
            RES%Thetas_r(:,I1)=Theta_r(:,I1)
            RES%Q_Sin_Theta_r(:,I1)=SIN(Theta_r(:,I1))
            RES%Q_Cos_Theta_r(:,I1)=COS(Theta_r(:,I1))
        ENDDO


        ALLOCATE(RES%Thetas_s(Ng_s, Ntheta)) !Ng_s,0:Ntheta-1
        ALLOCATE(RES%Q_Sin_Theta_s(Ng_s,  Ntheta)) !Ng_s,0:Ntheta-1
        ALLOCATE(RES%Q_Cos_Theta_s(Ng_s,  Ntheta)) !Ng_s,0:Ntheta-1
        ALLOCATE(RES%G_Sin_Theta_s(0:Ntheta)) !0:Ntheta-1
        ALLOCATE(RES%G_Cos_Theta_s(0:Ntheta)) !0:Ntheta-1
        ALLOCATE(RES%Ws(Ng_s, Ntheta))

        DO I2=1, Ntheta
            CALL GET_GAUSS_WEIGHTS_NODES(thetas(I2-1),thetas(I2),Theta_s(:,I2),RES%Ws(:,I2))
            RES%Thetas_s(:,I2)=Theta_s(:,I2)
            RES%Q_Sin_Theta_s(:,I2)=SIN(Theta_s(:,I2))
            RES%Q_Cos_Theta_s(:,I2)=COS(Theta_s(:,I2))

            RES%G_Sin_Theta_s(I2)=SIN(thetas(I2))
            RES%G_Cos_Theta_s(I2)=COS(thetas(I2))
        ENDDO
        RES%G_Sin_Theta_s(0)=SIN(thetas(0))
        RES%G_Cos_Theta_s(0)=COS(thetas(0))

#ifdef qqq
        ALLOCATE(RES%G_delta_sin2(2,Ng_r, Ntheta, Ntheta))
        ALLOCATE(RES%G_delta_sin(2,Ng_r,  Ntheta, Ntheta))

        DO I1=1, Ntheta; DO I2=1,Ntheta
            DO Ir=1,Ng_r
                d1=Theta_r(Ir,I1)-thetas(I2-1)
                d2=SIN((d1/R_TWO))**2
                d1=SIN(d1)

                RES%G_delta_sin(1,Ir,I2,I1)=d1
                RES%G_delta_sin2(1,Ir,I2,I1)=d2

                d1=Theta_r(Ir,I1)-thetas(I2)
                d2=SIN((d1/R_TWO))**2
                d1=SIN(d1)

                RES%G_delta_sin(2,Ir,I2,I1)=d1
                RES%G_delta_sin2(2,Ir,I2,I1)=d2
            ENDDO
        ENDDO;ENDDO
#endif
        !#ifdef tmp
        IF (Ng_s>1) THEN

            ALLOCATE(RES%M_Sin_Theta_s(Ng_s, Ng_s, Ntheta)) !Ng_s, Ng_s, 0:Ntheta-1
            ALLOCATE(RES%M_Cos_Theta_s(Ng_s, Ng_s, Ntheta)) !Ng_s, Ng_s, 0:Ntheta-1
            ALLOCATE(RES%M_Sin_Theta_r(Ng_s, Ng_s, Ntheta)) !Ng_s, Ng_s, 0:Ntheta-1
            ALLOCATE(RES%M_Cos_Theta_r(Ng_s, Ng_s, Ntheta)) !Ng_s, Ng_s, 0:Ntheta-1
            ALLOCATE(RES%M_delta_sin(  Ng_s, Ng_s, Ntheta)) !Ng_s, Ng_s, 0:Ntheta-1
            ALLOCATE(RES%M_delta_sin2( Ng_s, Ng_s, Ntheta)) !Ng_s, Ng_s, 0:Ntheta-1
            ALLOCATE(RES%W_match(Ng_s, Ng_s, Ntheta)) !Ng_s, Ng_s, 0:Ntheta-1

            DO I2=1,Ntheta
                CALL GET_GAUSS_WEIGHTS_NODES(thetas(I2-1),thetas(I2),Theta_s(:,I2),RES%Ws(:,I2))
                CALL GET_GAUSS_WEIGHTS_NODES(thetas(I2-1), thetas(I2),&
                    M_Theta_s, M_Theta_r,RES%W_match(:,:,I2))
                RES%M_Sin_Theta_s(:, :, I2)=SIN(M_Theta_s)
                RES%M_Cos_Theta_s(:, :, I2)=COS(M_Theta_s)
                RES%M_Sin_Theta_r(:, :, I2)=SIN(M_Theta_r)
                RES%M_Cos_Theta_r(:, :, I2)=COS(M_Theta_r)
                DO Ir=1,Ng_s
                    DO Is=1,Ng_s
                        d1=M_Theta_r(Is,Ir)-M_Theta_s(Is,Ir)
                        d2=SIN((d1/R_TWO))**2
                        d1=SIN(d1)
                        RES%M_delta_sin(Is,Ir,I2)=d1
                        RES%M_delta_sin2(Is,Ir,I2)=d2
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
        !#endif
    ENDFUNCTION

    FUNCTION ALLOCATE_THETA_WEIGHTS_NODES(thetas, Ng, MATCH) RESULT(RES)
        REAL(DP),INTENT(IN)::thetas(0:)
        INTEGER,INTENT(IN):: Ng
        LOGICAL, INTENT(IN) :: MATCH
        TYPE (NODES_WEIGHTS_THETA_TYPE)::RES
        INTEGER::I1,I2,Is,Ir
        INTEGER :: Ntheta

        Ntheta=SIZE(thetas)-1
        RES%Ntheta=Ntheta
        RES%Ng_r=-1
        RES%Ng_s=-1

        ALLOCATE(RES%Wr(Ng,Ntheta))
        ALLOCATE(RES%Thetas_r(Ng,  Ntheta)) !Ng_s, Ntheta
        ALLOCATE(RES%Q_Sin_Theta_r(Ng,  Ntheta)) !Ng_s, Ntheta
        ALLOCATE(RES%Q_Cos_Theta_r(Ng,  Ntheta)) !Ng_s, Ntheta



        ALLOCATE(RES%Thetas_s(Ng, Ntheta)) !Ng_s,0:Ntheta-1
        ALLOCATE(RES%Q_Sin_Theta_s(Ng,  Ntheta)) !Ng_s,0:Ntheta-1
        ALLOCATE(RES%Q_Cos_Theta_s(Ng,  Ntheta)) !Ng_s,0:Ntheta-1
        ALLOCATE(RES%G_Sin_Theta_s(0:Ntheta)) !0:Ntheta-1
        ALLOCATE(RES%G_Cos_Theta_s(0:Ntheta)) !0:Ntheta-1
        ALLOCATE(RES%Ws(Ng, Ntheta))


        IF (MATCH) THEN
            ALLOCATE(RES%M_Sin_Theta_s(Ng, Ng, Ntheta)) 
            ALLOCATE(RES%M_Cos_Theta_s(Ng, Ng, Ntheta)) 
            ALLOCATE(RES%M_Sin_Theta_r(Ng, Ng, Ntheta)) 
            ALLOCATE(RES%M_Cos_Theta_r(Ng, Ng, Ntheta)) 
            ALLOCATE(RES%M_delta_sin(  Ng, Ng, Ntheta)) 
            ALLOCATE(RES%M_delta_sin2( Ng, Ng, Ntheta)) 
            ALLOCATE(RES%W_match(Ng, Ng, Ntheta)) 
        ENDIF

    ENDFUNCTION

    SUBROUTINE CALCULATE_THETA_WEIGHTS_NODES(thetas, Ng, MATCH, WN) 
        REAL(DP),INTENT(IN)::thetas(0:)
        INTEGER,INTENT(IN):: Ng
        LOGICAL, INTENT(IN) :: MATCH
        TYPE (NODES_WEIGHTS_THETA_TYPE), INTENT(INOUT)::WN
        REAL(DP)::Theta_s(Ng, 0:SIZE(thetas)-1), Theta_r(Ng, 0:SIZE(thetas)-1),d1,d2
        REAL(DP)::M_Theta_s(Ng, Ng), M_Theta_r(Ng, Ng)
        INTEGER::I1,I2,Is,Ir
        INTEGER :: Ntheta

        Ntheta=SIZE(thetas)-1
        WN%Ntheta=Ntheta
        WN%Ng_r=Ng
        WN%Ng_s=Ng


        DO I1=1, Ntheta
            CALL GET_GAUSS_WEIGHTS_NODES(thetas(I1-1),thetas(I1),Theta_r(:,I1),WN%Wr(1:Ng,I1))
            WN%Thetas_r(1:Ng,I1)=Theta_r(:,I1)
            WN%Q_Sin_Theta_r(1:Ng,I1)=SIN(Theta_r(:,I1))
            WN%Q_Cos_Theta_r(1:Ng,I1)=COS(Theta_r(:,I1))
        ENDDO

        DO I2=1, Ntheta
            CALL GET_GAUSS_WEIGHTS_NODES(thetas(I2-1),thetas(I2),Theta_s(:,I2),WN%Ws(1:Ng,I2))
            WN%Thetas_s(1:Ng,I2)=Theta_s(:,I2)
            WN%Q_Sin_Theta_s(1:Ng,I2)=SIN(Theta_s(:,I2))
            WN%Q_Cos_Theta_s(1:Ng,I2)=COS(Theta_s(:,I2))

            WN%G_Sin_Theta_s(I2)=SIN(thetas(I2))
            WN%G_Cos_Theta_s(I2)=COS(thetas(I2))
        ENDDO
        WN%G_Sin_Theta_s(0)=SIN(thetas(0))
        WN%G_Cos_Theta_s(0)=COS(thetas(0))

        IF (MATCH) THEN
            DO I2=1,Ntheta
                CALL GET_GAUSS_WEIGHTS_NODES(thetas(I2-1),thetas(I2),Theta_s(:,I2),WN%Ws(1:Ng,I2))
                CALL GET_GAUSS_WEIGHTS_NODES(thetas(I2-1), thetas(I2),&
                    M_Theta_s, M_Theta_r,WN%W_match(1:Ng, 1:Ng, I2))
                WN%M_Sin_Theta_s(1:Ng, 1:Ng, I2)=SIN(M_Theta_s)
                WN%M_Cos_Theta_s(1: Ng, 1: Ng, I2)=COS(M_Theta_s)
                WN%M_Sin_Theta_r(1: Ng, 1: Ng, I2)=SIN(M_Theta_r)
                WN%M_Cos_Theta_r(1: Ng, 1: Ng, I2)=COS(M_Theta_r)
                DO Ir=1,Ng
                    DO Is=1,Ng
                        d1=M_Theta_r(Is,Ir)-M_Theta_s(Is,Ir)
                        d2=SIN((d1/R_TWO))**2
                        d1=SIN(d1)
                        WN%M_delta_sin(Is,Ir,I2)=d1
                        WN%M_delta_sin2(Is,Ir,I2)=d2
                    ENDDO
                ENDDO
            ENDDO
        ENDIF
    ENDSUBROUTINE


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
        REAL(DP)::TMP(0:K)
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

    FUNCTION INTEGRATE_K_SIN_COS_W(x1,x2,K) RESULT(RES)
        REAL(DP),INTENT(IN)::x1,x2
        INTEGER::K
        REAL(DP)::RES(0:K,2)
        REAL(DP)::yd,ys
        REAL(DP)::sinkd(K+1), sinks(K+1)
        REAL(DP):: cosks(K+1)
        INTEGER::I

        yd=(x2-x1)/R_TWO
        ys=(x1+x2)/R_TWO

        sinkd=SIN_KX(yd,K+1)

        sinks=SIN_KX(ys,K+1)
        cosks=COS_KX(ys,K+1)

        RES(0,1)=R_TWO*sinkd(1)*sinks(1)

        RES(0,2)=R_ZERO

        RES(1,1)=sinkd(2)*sinks(2)/(R_TWO)

        RES(1,2)=(x2-x1)-&
            sinkd(2)*cosks(2)/(R_TWO)

        DO I=2,K

            RES(I,1)=sinkd(I+1)*sinks(I+1)/(I+R_ONE)-&
                sinkd(I-1)*sinks(I-1)/(I-R_ONE)

            RES(I,2)=sinkd(I-1)*cosks(I-1)/(I-R_ONE)-&
                sinkd(I+1)*cosks(I+1)/(I+R_ONE)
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

    FUNCTION INIT_CACHED_DTHETA_SINES_ARRAY(N_max, Ng_min, Ng_max) RESULT(RES)
        INTEGER, INTENT(IN) :: N_max, Ng_min, Ng_max
        TYPE (CACHED_DTHETA_SINES_ARRAY) :: RES
        INTEGER :: NM
        RES%N_hash=N_max
        RES%M=Ng_min**2
        NM=MAX(N_max*Ng_min**2, Ng_max**2)
        RES%NM=NM
        RES%N_s=Ng_min
        RES%N_r=Ng_min
        ALLOCATE(RES%Itheta2(0:N_max-1))
        RES%Itheta2=-1
        ALLOCATE(RES%SinDtheta(0:NM-1))
        ALLOCATE(RES%SinDtheta2(0:NM-1))
        RES%SinDtheta=R_ZERO
        RES%SinDtheta2=R_ZERO
        RES%calls=0
        RES%calcs=0
        RES%collisions=0
    ENDFUNCTION

    SUBROUTINE GET_DTHETA_SINES_AT_NODES(WN_THETA,  H_SINES, Itheta_s, Itheta_r,DTheta_Sin, DTheta_Sin2)
        TYPE (NODES_WEIGHTS_THETA_TYPE), INTENT(IN):: WN_THETA
        INTEGER, INTENT(IN) :: Itheta_s, Itheta_r
        TYPE (CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SINES
        REAL(DP), INTENT(INOUT) :: DTheta_Sin(WN_THETA%Ng_s, WN_THETA%Ng_r)
        REAL(DP), INTENT(INOUT) :: DTheta_Sin2(WN_THETA%Ng_s, WN_THETA%Ng_r)

        INTEGER :: I, Itheta2, Ir, Is, K, N1, N2
        REAL(DP) :: d1, d2
        !$OMP CRITICAL (SIN_THETA_CACHE)
        ASSOCIATE(Ng_s=>WN_THETA%Ng_s, Ng_r=>WN_THETA%Ng_r)
            IF (Ng_s/=H_SINES%N_s .OR. Ng_r/=H_SINES%N_r) THEN
                H_SINES%N_r=Ng_r
                H_SINES%N_s=Ng_s
                H_SINES%M=Ng_s*Ng_r
                H_SINES%Itheta2=-1
                H_SINES%N_hash=MIN(H_SINES%NM/(Ng_r*Ng_s), SIZE(H_SINES%Itheta2))
            ENDIF

            Itheta2=Itheta_r+WN_THETA%Ntheta*(Itheta_s-1)
            
            I=MODULO(Itheta2, H_SINES%N_hash)
            IF (H_SINES%Itheta2(I)/=Itheta2) THEN
                IF (H_SINES%Itheta2(I)>-1) H_SINES%collisions=H_SINES%collisions+Ng_r*Ng_s
                H_SINES%Itheta2(I)=Itheta2
                K=0
                DO Ir=1,Ng_r
                    DO Is=1,Ng_s
                        d1=WN_THETA%Thetas_r(Ir,Itheta_r)-WN_THETA%Thetas_s(Is,Itheta_s)
                        d2=SIN((d1/R_TWO))**2
                        d1=SIN(d1)
                        H_SINES%SinDtheta(K+I*H_SINES%M)=d1
                        H_SINES%SinDtheta2(K+I*H_SINES%M)=d2
                        K=K+1
                    ENDDO
                ENDDO
                H_SINES%calcs=H_SINES%calcs+Ng_r*Ng_s
            ENDIF

            H_SINES%calls=H_SINES%calls+Ng_r*Ng_s
            N1=I*H_SINES%M
            N2=I*H_SINES%M+H_SINES%M-1
            DTheta_Sin=RESHAPE(H_SINES%SinDtheta(N1:N2),[Ng_s, Ng_r])
            DTheta_Sin2=RESHAPE(H_SINES%SinDtheta2(N1:N2),[Ng_s, Ng_r])
        ENDASSOCIATE
        !$OMP ENDCRITICAL (SIN_THETA_CACHE)
    ENDSUBROUTINE 

    SUBROUTINE GET_DTHETA_SINES_AT_NODES2(WN_THETA, Itheta_s, Itheta_r, DTheta_Sin2)
        TYPE (NODES_WEIGHTS_THETA_TYPE), INTENT(IN):: WN_THETA
        INTEGER, INTENT(IN) :: Itheta_s, Itheta_r
        REAL(DP), INTENT(INOUT) :: DTheta_Sin2(WN_THETA%Ng_s, WN_THETA%Ng_r)

        REAL(DP) :: d1, d2
        INTEGER :: Ir, Is
        ASSOCIATE(Ng_s=>WN_THETA%Ng_s, Ng_r=>WN_THETA%Ng_r)
            
                DO Ir=1,Ng_r
                    DO Is=1,Ng_s
                        d1=WN_THETA%Thetas_r(Ir,Itheta_r)-WN_THETA%Thetas_s(Is,Itheta_s)
                        d2=SIN((d1/R_TWO))**2
                        d1=SIN(d1)
                        DTheta_Sin2(Is, Ir)=d2
                    ENDDO
                ENDDO
        ENDASSOCIATE
    ENDSUBROUTINE 

    FUNCTION PACK_CELL_DATA_TO_INT_64(GRID, Iphi, Itheta_s, Itheta_r, Int_type, Int_map) RESULT(RES)
        TYPE (GRID_TRIGONOMETRY), INTENT(IN) :: GRID
        INTEGER, INTENT(IN) :: Iphi, Itheta_s, Itheta_r, Int_type, Int_map
        INTEGER(C_INT64_T) :: RES
        INTEGER(C_INT64_T):: L1, Nphi, Ntheta
        Nphi=INT(GRID%Nphi, C_INT64_T)
        Ntheta=INT(GRID%Ntheta, C_INT64_T)
        RES=Iphi-1+(Itheta_s-1)*Nphi+&
            (Itheta_r-1)*Nphi*Ntheta+&
            Int_type*Nphi*Ntheta**2+&
            Int_map*3*Nphi*Ntheta**2
    ENDFUNCTION

    SUBROUTINE UNPACK_GRID_COORDS(L, GRID, Iphi, Itheta_s, Itheta_r, Int_type, Int_map) 
        INTEGER(C_INT64_T), INTENT(IN) :: L
        TYPE (GRID_TRIGONOMETRY), INTENT(IN) :: GRID
        INTEGER, INTENT(OUT) :: Iphi, Itheta_s, Itheta_r, Int_type, Int_map
        INTEGER(C_INT64_T):: L1, Nphi, Ntheta
        L1=L
        Nphi=INT(GRID%Nphi, C_INT64_T)
        Ntheta=INT(GRID%Ntheta, C_INT64_T)
        Iphi=INT(MODULO(L1, Nphi))
        L1=(L1-Iphi)/Nphi
        Iphi=Iphi+1

        Itheta_s=INT(MODULO(L1, Ntheta))
        L1=(L1-Itheta_s)/Ntheta
        Itheta_s=Itheta_s+1

        Itheta_r=INT(MODULO(L1, Ntheta))
        L1=(L1-Itheta_r)/Ntheta
        Itheta_r=Itheta_r+1
        Int_type=INT(MODULO(L1, INT(3, C_INT64_T)))
        Int_map=INT((L1-Int_type)/INT(3,C_INT64_T))
    ENDSUBROUTINE

    FUNCTION PACK_CELL_DATA_TO_INT_64_2(Iphi, Itheta_s, Itheta_r, Ikind) RESULT(RES)
        INTEGER, INTENT(IN) :: Iphi, Itheta_s, Itheta_r, Ikind
        INTEGER(C_INT16_T) :: RES(4)

        RES(1)=INT(Iphi, C_INT16_T)
        RES(2)=INT(Itheta_s, C_INT16_T)
        RES(3)=INT(Itheta_r, C_INT16_T)
        RES(4)=INT(Ikind, C_INT16_T)

    ENDFUNCTION

    SUBROUTINE UNPACK_GRID_COORDS_2(L, Iphi, Itheta_s, Itheta_r, Ikind) 
        !$ACC ROUTINE
        INTEGER(COORDS_KIND), INTENT(IN) :: L(4)
        INTEGER, INTENT(OUT) :: Iphi, Itheta_s, Itheta_r, Ikind
        Iphi=L(1)
        Itheta_s=L(2)
        Itheta_r=L(3)
        Ikind=L(4)
    ENDSUBROUTINE

END MODULE  Lateral_Integration_Utilities
