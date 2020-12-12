MODULE  LATERAL_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE GAUSS_INTEGRATION_MODULE
    USE LATERAL_INTEGRATION_UTILITIES
!    USE CALCULATE_BY_TABLE
    USE INTEGRATE_RECV_INSIDE_SOURCE_MODULE
    USE INTEGRATE_RECV_OUTSIDE_SOURCE_MODULE
    USE INTEGRATE_RECV_IS_SOURCE_MODULE
    USE TABLE_FUNCTIONS
    USE TIMER_MODULE
    USE MAPPERS_MODULE
    USE MPI_UTILITIES_MODULE
    USE INTEGRATION_TRICKS
    !USE DEBUG_UTILITIES
    USE ARRAYS_UTILITIES
    IMPLICIT NONE
    PRIVATE

    INTERFACE INTEGRATE_G_COMPONENTS_DOUBLE
        MODULE PROCEDURE CALCULATE_G_COMPONENTS_DOUBLE_NUMERICAL
        MODULE PROCEDURE CALCULATE_G_COMPONENTS_DOUBLE_NUMERICAL2
    ENDINTERFACE

    INTERFACE INTEGRATE_G_COMPONENTS_SINGLE
        MODULE PROCEDURE CALCULATE_G_COMPONENTS_SINGLE_NUMERICAL
    ENDINTERFACE

    INTERFACE INTEGRATE_G_E_COMPONENTS_SINGLE
        MODULE PROCEDURE CALCULATE_G_E_COMPONENTS_SINGLE_NUMERICAL

    ENDINTERFACE

    INTERFACE GET_PHI_S_R
        MODULE PROCEDURE GET_PHI_SR1
        MODULE PROCEDURE GET_PHI_SR2
    ENDINTERFACE

    INTEGER, PUBLIC, PARAMETER :: MAX_SIN_DTHETA_CACHE_SIZE=180*180
    INTEGER, PUBLIC, PARAMETER :: SIN_DTHETA_MAX_NODES_N=4


    INTEGER, PUBLIC, PROTECTED :: COUNTER2(6)=0
    REAL(DP), PUBLIC, PROTECTED :: timers(6)=R_ZERO
    REAL(DP), PUBLIC, PROTECTED :: timers2(2)=R_ZERO

    REAL(DP), PUBLIC, PROTECTED :: CHECK_ERR(6)=R_ZERO


    PUBLIC :: PREPARE_PACK_SHIFTS

    PUBLIC :: INTEGRATE_G_COMPONENTS_DOUBLE
    PUBLIC :: INTEGRATE_G_COMPONENTS_SINGLE
    PUBLIC :: INTEGRATE_G_E_COMPONENTS_SINGLE
CONTAINS

!#define TR_by_func
#define TP_PR_by_func
    FUNCTION CALCULATE_G_COMPONENTS_DOUBLE_NUMERICAL(NR, GRID_LAT, INT_GRID, INT_GRID2, GR_TABLE, &
            Nphi, Ntheta_s, Ntheta_r, H_SIN_DTHETA, H_SIN_DTHETA2, I_kind) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID2
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER,INTENT(IN)::Nphi
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA2
        INTEGER, INTENT(IN) :: I_kind

        COMPLEX(DP) :: RES ( 5*((Nr*(Nr+1))/2)+4*Nr**2 )

        COMPLEX(DP), DIMENSION( 4*((Nr*(Nr+1))/2)+2*Nr**2 ) :: G_1, G_2
        COMPLEX(DP), DIMENSION( ((Nr*(Nr+1))/2),3 ) :: G_DIAG
        COMPLEX(DP), DIMENSION( ((Nr*(Nr+1))/2),2) :: G_TP
        COMPLEX(DP), DIMENSION( Nr**2, 2) :: G_PR, G_TR
        INTEGER :: NN, CORR_TYPE(2)

        INTEGER :: Mtheta_s, Mtheta_r, Nrr

        ASSOCIATE(Ng_theta=>INT_GRID%WN_theta%Ng_s, Ng_phi=>INT_GRID%WN_phi%Ng_r,&
                dphi=>GRID_LAT%dphi,&
                theta_s=>GRID_LAT%thetas(Ntheta_s-1:Ntheta_s),&
                theta_r=>GRID_LAT%thetas(Ntheta_r-1:Ntheta_r),&
                TABLE=>GR_TABLE%TABLE,&
                TF=>GR_TABLE%TF&
                )
            Nrr=(Nr*(Nr+1))/2
            NN=Nphi+ABS(Ntheta_s-Ntheta_r)
            CORR_TYPE=LONG_SPHERICAL_DIST

            Mtheta_s=MAX(Ntheta_s, Ntheta_r)
            Mtheta_r=MIN(Ntheta_s, Ntheta_r)
#ifndef TRUNCATED_SERIES
            IF (NN<=1 ) THEN
                IF (NN==0) THEN
                    G_1=INTEGRATE_DOUBLE_MATCH_NUMERICAL(NR, GR_TABLE, dphi,theta_s,theta_r,&
                        &Ng_phi, Ng_theta,  Ntheta_s,  INT_GRID%WN_theta)
                    G_2=G_1
                    CALL PACK_TENSOR2(Nr, G_1, G_2, RES)
                    RETURN
                ELSEIF (Nphi==0  ) THEN 
                    CALL INTEGRATE_DOUBLE_SAME_PHI_DIAG(NR, GR_TABLE, Nphi,dphi,theta_s,theta_r,&
                        &Ng_phi, Ng_theta, Mtheta_s, Mtheta_r, INT_GRID%WN_phi, &
                        INT_GRID%WN_theta, H_SIN_DTHETA, &
                        G_DIAG, G_TR)

                    CORR_TYPE(2)=USE_CORR_FOR_GALERKIN

                ELSE
                    CALL INTEGRATE_DOUBLE_SAME_THETA_DIAG(NR, GR_TABLE, Nphi,dphi,theta_s,&
                        &Ng_phi, Ng_theta,Ntheta_s, INT_GRID%WN_phi, INT_GRID%WN_theta, &
                        G_DIAG, G_TR)
                    
                    CORR_TYPE(2)=USE_CORR_FOR_GALERKIN
                ENDIF
            ELSEIF (ABS(Ntheta_s-Ntheta_r)==1  .AND. I_kind==1 ) THEN
                
                CALL INTEGRATE_DOUBLE_SAME_PHI_DIAG(NR, GR_TABLE, Nphi,dphi,theta_s,theta_r,&
                    &Ng_phi, Ng_theta, Mtheta_s, Mtheta_r, INT_GRID%WN_phi,&
                    INT_GRID%WN_theta, H_SIN_DTHETA,&
                    G_DIAG, G_TR)

                CORR_TYPE(2)=USE_CORR_FOR_GALERKIN
            ELSEIF  ( IS_THETA_MATCH_NEAR_POLE(Ntheta_s, Ntheta_r, theta_s) .AND. I_kind == 1  ) THEN
                    CALL INTEGRATE_DOUBLE_SAME_THETA_DIAG(NR, GR_TABLE, Nphi,dphi,theta_s,&
                        &Ng_phi, Ng_theta,Ntheta_s, INT_GRID%WN_phi, INT_GRID%WN_theta, &
                        G_DIAG, G_TR)
                    CORR_TYPE(2)=USE_CORR_FOR_GALERKIN
            ENDIF
           
            IF (Nphi>0) THEN

#ifndef TP_PR_by_func
                IF (CORR_TYPE(2)==USE_CORR_FOR_GALERKIN) THEN
#endif
                    CALL INTEGRATE_DOUBLE_TP_PR(NR, GR_TABLE, Nphi,dphi,theta_s,&
                        &Ntheta_s, Ntheta_r, INT_GRID%WN_phi, INT_GRID%WN_theta, H_SIN_DTHETA, 1,&
                        G_TP(:,1), G_PR(:,1))
                    CALL INTEGRATE_DOUBLE_TP_PR(NR, GR_TABLE, Nphi,dphi,theta_s,&
                        &Ntheta_r, Ntheta_s, INT_GRID%WN_phi, INT_GRID%WN_theta, H_SIN_DTHETA, 1,&
                        G_TP(:,2), G_PR(:,2))
#ifndef TP_PR_by_func
                ENDIF
#endif
            ELSE
                G_TP=C_ZERO
                G_PR=C_ZERO
            ENDIF

            IF (I_kind==1 ) THEN
                IF (IN_NORTH_POLAR_AREA(theta_s, theta_r)) THEN
                    CORR_TYPE(1)=NEAR_NORTH_POLE
                ELSEIF (IN_SOUTH_POLAR_AREA(theta_s, theta_r)) THEN
                    CORR_TYPE(1)=NEAR_SOUTH_POLE
                ENDIF

            ENDIF

#endif

#ifndef TR_by_func
                CALL  INTEGRATE_DOUBLE_NUMERICAL_BY_EXPLICIT_DERIVATIVES(CORR_TYPE, NR, TF, TABLE,&
                    &GRID_LAT, INT_GRID2, Nphi, &
                    &Ntheta_s, Ntheta_r, H_SIN_DTHETA2, G_1, G_2)
#endif

            IF (CORR_TYPE(2)/=USE_CORR_FOR_GALERKIN) THEN
#ifdef TR_by_func
                CALL  INTEGRATE_DOUBLE_NUMERICAL_BY_EXPLICIT_DERIVATIVES(CORR_TYPE, NR, TF, TABLE,&
                    &GRID_LAT, INT_GRID2, Nphi, &
                    &Ntheta_s, Ntheta_r, H_SIN_DTHETA2, G_1, G_2)
                
                CALL INTEGRATE_DOUBLE_TR(NR, GR_TABLE, Nphi,dphi,theta_s,theta_r,&
                    &Ng_phi, Ng_theta, Mtheta_s, Mtheta_r, INT_GRID%WN_phi,&
                    INT_GRID%WN_theta, H_SIN_DTHETA, 1,&
                    G_TR)
                G_1(4*Nrr+1:4*Nrr+NR**2)=G_TR(:,1)
                G_2(4*Nrr+1:4*Nrr+NR**2)=G_TR(:,2)

#endif
#ifdef TP_PR_by_func
                
                G_1(2*Nrr+1:3*Nrr)=G_TP(:,1)
                G_1(4*Nrr+NR**2+1:)=G_PR(:,1)
                G_2(2*Nrr+1:3*Nrr)=G_TP(:,2)
                G_2(4*Nrr+NR**2+1:)=G_PR(:,2)
#endif
            ELSE
                G_1(1:Nrr)=G_DIAG(:,1)
                G_1(Nrr+1:2*Nrr)=G_DIAG(:,2)

                G_1(2*Nrr+1:3*Nrr)=G_TP(:,1)
                G_1(3*Nrr+1:4*Nrr)=G_DIAG(:,3)
#ifdef TR_by_func
                G_1(4*Nrr+1:4*Nrr+NR**2)=G_TR(:,1)
#endif
                G_1(4*Nrr+NR**2+1:)=G_PR(:,1)
                G_2(2*Nrr+1:3*Nrr)=G_TP(:,2)

#ifdef TR_by_func
                G_2(4*Nrr+1:4*Nrr+NR**2)=G_TR(:,2)
#endif

                G_2(4*Nrr+NR**2+1:)=G_PR(:,2)
            ENDIF

            CALL PACK_TENSOR2(Nr, G_1, G_2, RES)

        ENDASSOCIATE
    ENDFUNCTION

    FUNCTION CALCULATE_G_COMPONENTS_DOUBLE_NUMERICAL2(NR, GRID_LAT,  INT_GRID2, GR_TABLE, &
            Nphi, Ntheta_s, Ntheta_r,  H_SIN_DTHETA2) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID2
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER,INTENT(IN)::Nphi
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA2

        COMPLEX(DP) :: RES ( 5*((Nr*(Nr+1))/2)+4*Nr**2 )

        COMPLEX(DP), DIMENSION( 4*((Nr*(Nr+1))/2)+2*Nr**2 ) :: G_1, G_2

        COMPLEX(DP), DIMENSION( Nr**2, 2) :: G_PR, G_TR
        COMPLEX(DP), DIMENSION( ((Nr*(Nr+1))/2),2) :: G_TP
        INTEGER :: Mtheta_s, Mtheta_r, Nrr
        ASSOCIATE(&
                Ng_theta=>INT_GRID2%WN_theta%Ng_s, Ng_phi=>INT_GRID2%WN_phi%Ng_r,&
                dphi=>GRID_LAT%dphi,&
                TABLE=>GR_TABLE%TABLE,&
                TF=>GR_TABLE%TF,&
                theta_s=>GRID_LAT%thetas(Ntheta_s-1:Ntheta_s),&
                theta_r=>GRID_LAT%thetas(Ntheta_r-1:Ntheta_r)&
                )

            CALL  INTEGRATE_DOUBLE_NUMERICAL_BY_EXPLICIT_DERIVATIVES_ALL( NR, TF, TABLE,&
                & INT_GRID2, Nphi, &
                &Ntheta_s, Ntheta_r, H_SIN_DTHETA2, G_1, G_2)
            Nrr=(Nr*(Nr+1))/2
            Mtheta_s=MAX(Ntheta_s, Ntheta_r)
            Mtheta_r=MIN(Ntheta_s, Ntheta_r)

#ifdef TR_by_func

            CALL INTEGRATE_DOUBLE_TR(NR, GR_TABLE, Nphi,dphi,theta_s,theta_r,&
                &Ng_phi, Ng_theta, Mtheta_s, Mtheta_r, INT_GRID2%WN_phi,&
                INT_GRID2%WN_theta, H_SIN_DTHETA2, 2,&
                G_TR)

            G_1(4*Nrr+1:4*Nrr+NR**2)=G_TR(:,1)
            G_2(4*Nrr+1:4*Nrr+NR**2)=G_TR(:,2)
#endif
!#undef TP_PR_by_func
#ifdef TP_PR_by_func
            IF (Nphi>0) THEN
                CALL INTEGRATE_DOUBLE_TP_PR(NR, GR_TABLE, Nphi, dphi, theta_s,&
                    &Mtheta_s, Mtheta_r, INT_GRID2%WN_phi, INT_GRID2%WN_theta, H_SIN_DTHETA2, 2,&
                    G_TP(:,1), G_PR(:,1))

                CALL INTEGRATE_DOUBLE_TP_PR(NR, GR_TABLE, Nphi, dphi, theta_s,&
                    &Mtheta_r, Mtheta_s, INT_GRID2%WN_phi, INT_GRID2%WN_theta, H_SIN_DTHETA2, 2, &
                    G_TP(:,2), G_PR(:,2))
!                PRINT*, G_1(2*Nrr+1), G_TP(1,1), "#", G_TP(1,2) ,"||", Nphi, Ntheta_s, Ntheta_r
                G_1(2*Nrr+1:3*Nrr)=G_TP(:,1)
  !              PRINT*, G_1(4*Nrr+NR**2+1), G_PR(1,1), "#", G_PR(1,2) ,"||", Nphi, Ntheta_s, Ntheta_r

                G_1(4*Nrr+NR**2+1:)=G_PR(:,1)

                G_2(2*Nrr+1:3*Nrr)=G_TP(:,2)
                G_2(4*Nrr+NR**2+1:)=G_PR(:,2)
            ENDIF
#endif
            CALL PACK_TENSOR2(Nr, G_1, G_2, RES)

        ENDASSOCIATE
    ENDFUNCTION


    FUNCTION IS_THETA_MATCH_NEAR_POLE(Ntheta_s, Ntheta_r, theta_s) RESULT(RES)
        INTEGER, INTENT(IN) :: Ntheta_s, Ntheta_r
        REAL(DP), INTENT(IN) :: theta_s(2)
        LOGICAL :: RES
        RES=IN_POLAR_AREA(theta_s, theta_s)
        RES= RES .AND. Ntheta_s==Ntheta_r
    ENDFUNCTION

    SUBROUTINE INTEGRATE_DOUBLE_NUMERICAL_BY_EXPLICIT_DERIVATIVES(CORR_TYPE, NR, TF, TABLE, GRID_LAT, INT_GRID, Nphi, &
            &Ntheta_s, Ntheta_r, H_SIN_DTHETA, G_1, G_2) 
        INTEGER, INTENT(IN) ::CORR_TYPE(2),  NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(IE_LP:IE_RR)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
        INTEGER,INTENT(IN)::Nphi
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA
        COMPLEX(DP), INTENT(OUT), DIMENSION( 4*((Nr*(Nr+1))/2)+2*Nr**2 ) :: G_1, G_2


        REAL(DP) ::  Wr(2)
        INTEGER  :: Iphi, Itheta, NN
        COMPLEX(DP) :: G_E_SYMM1(TF(IE_LP)%Nrr, PR_A2A_TT: PR_A2A_RR ),&
            G_E_NSYMM1(TF(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)
        COMPLEX(DP) :: G_E_SYMM2(TF(IE_LP)%Nrr, PR_A2A_TP: PR_A2A_TP ),&
            G_E_NSYMM2(TF(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)
        REAL(DP) :: Q_delta_sin2_SR(INT_GRID%WN_theta%Ng_s, INT_GRID%WN_theta%Ng_r)
        REAL(DP) :: Q_delta_sin(INT_GRID%WN_theta%Ng_s, INT_GRID%WN_theta%Ng_r)
        REAL(DP) :: Q_delta_sin2_RS(INT_GRID%WN_theta%Ng_s, INT_GRID%WN_theta%Ng_r)



        G_E_SYMM1=C_ZERO
        G_E_NSYMM1=C_ZERO
        G_E_SYMM2=C_ZERO
        G_E_NSYMM2=C_ZERO

        CALL GET_DTHETA_SINES_AT_NODES(INT_GRID%WN_THETA,  H_SIN_DTHETA,&
            & Ntheta_s, Ntheta_r, Q_delta_sin, Q_delta_sin2_SR)
        CALL GET_DTHETA_SINES_AT_NODES(INT_GRID%WN_THETA,  H_SIN_DTHETA,&
            & Ntheta_r, Ntheta_s, Q_delta_sin, Q_delta_sin2_RS)
        ASSOCIATE(Ng_theta=>INT_GRID%Wn_theta%Ng_r, Ng_phi=>INT_GRID%Wn_phi%Ng_r, &
                WN_phi=>INT_GRID%WN_phi, WN_theta=>INT_GRID%WN_theta )
            IF (CORR_TYPE(2)/=USE_CORR_FOR_GALERKIN)  THEN
                DO Itheta=1, Ng_theta
                    DO Iphi=1, Ng_phi
                        Wr(1)=INT_GRID%Wn_phi%Wr(Iphi)*INT_GRID%Wn_theta%Wr(Itheta, Ntheta_r)*&
                            INT_GRID%Wn_theta%Q_Sin_Theta_r(Itheta, Ntheta_r)

                        Wr(2)=INT_GRID%Wn_phi%Wr(Iphi)*INT_GRID%Wn_theta%Wr(Itheta, Ntheta_s)*&
                            INT_GRID%Wn_theta%Q_Sin_Theta_r(Itheta, Ntheta_s)
                        
                        !CALL INTEGRATE_DOUBLE_EJ_CORR(CORR_TYPE(1), GRID_LAT, INT_GRID, TABLE, TF, &
                        CALL INTEGRATE_DOUBLE_EJ_NAIVE(INT_GRID, TABLE, TF, &
                            Iphi, Itheta,  Nphi+1, Ntheta_s, Ntheta_r,&
                            Wr,  Q_delta_sin2_SR, Q_delta_sin2_RS, &
                            G_E_SYMM1, G_E_NSYMM1, G_E_SYMM2, G_E_NSYMM2)
                        
                    ENDDO
                ENDDO
            ELSE
                DO Itheta=1, Ng_theta
                    DO Iphi=1, Ng_phi
                        Wr(1)=INT_GRID%Wn_phi%Wr(Iphi)*INT_GRID%Wn_theta%Wr(Itheta, Ntheta_r)*&
                            INT_GRID%Wn_theta%Q_Sin_Theta_r(Itheta, Ntheta_r)

                        Wr(2)=INT_GRID%Wn_phi%Wr(Iphi)*INT_GRID%Wn_theta%Wr(Itheta, Ntheta_s)*&
                            INT_GRID%Wn_theta%Q_Sin_Theta_r(Itheta, Ntheta_s)

                        CALL INTEGRATE_DOUBLE_EJ2(GRID_LAT, INT_GRID, TABLE, TF, &
                            Iphi, Itheta,  Nphi+1, Ntheta_s, Ntheta_r,&
                            Wr,  Q_delta_sin2_SR, Q_delta_sin2_RS, &
                            G_E_NSYMM1, G_E_NSYMM2) 
                    ENDDO
                ENDDO
            ENDIF
        ENDASSOCIATE
        IF (Nphi==0) THEN
            G_E_SYMM1(:, PR_A2A_TP)=C_ZERO
            G_E_SYMM2(:, PR_A2A_TP)=C_ZERO
            G_E_NSYMM1(:, PR_A2A_PR)=C_ZERO
            G_E_NSYMM2(:, PR_A2A_PR)=C_ZERO
        ENDIF

        NN=(NR*(NR+1))/2
        G_1(1:NN)=G_E_SYMM1(:,PR_A2A_TT)
        G_1(NN+1:2*NN)=G_E_SYMM1(:,PR_A2A_PP)
        G_1(2*NN+1:3*NN)=G_E_SYMM1(:,PR_A2A_TP)
        G_1(3*NN+1:4*NN)=G_E_SYMM1(:,PR_A2A_RR)

        G_1(4*NN+1:4*NN+NR**2)=G_E_NSYMM1(:,PR_A2A_TR)
        G_1(4*NN+NR**2+1:)=G_E_NSYMM1(:, PR_A2A_PR)

        G_2(1:NN)=C_ZERO
        G_2(NN+1:2*NN)=C_ZERO
        G_2(2*NN+1:3*NN)=G_E_SYMM2(:,PR_A2A_TP)
        G_2(3*NN+1:4*NN)=C_ZERO

        G_2(4*NN+1:4*NN+NR**2)=G_E_NSYMM2(:,PR_A2A_TR)
        G_2(4*NN+NR**2+1:)=G_E_NSYMM2(:, PR_A2A_PR)

    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_DOUBLE_NUMERICAL_BY_EXPLICIT_DERIVATIVES_ALL(NR, TF, TABLE,  INT_GRID, Nphi, &
            &Ntheta_s, Ntheta_r, H_SIN_DTHETA, G_1, G_2) 
        INTEGER, INTENT(IN) ::  NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(IE_LP:IE_RR)
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
        INTEGER,INTENT(IN)::Nphi
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA
        COMPLEX(DP), INTENT(OUT), DIMENSION( 4*((Nr*(Nr+1))/2)+2*Nr**2 ) :: G_1, G_2


        REAL(DP) ::  Wr(2)
        INTEGER  :: Iphi, Itheta, NN
        COMPLEX(DP) :: G_E_SYMM1(TF(IE_LP)%Nrr, PR_A2A_TT: PR_A2A_RR ),&
            G_E_NSYMM1(TF(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)
        COMPLEX(DP) :: G_E_SYMM2(TF(IE_LP)%Nrr, PR_A2A_TP: PR_A2A_TP ),&
            G_E_NSYMM2(TF(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)
        REAL(DP) :: Q_delta_sin2_SR(INT_GRID%WN_theta%Ng_s, INT_GRID%WN_theta%Ng_r)
        REAL(DP) :: Q_delta_sin(INT_GRID%WN_theta%Ng_s, INT_GRID%WN_theta%Ng_r)
        REAL(DP) :: Q_delta_sin2_RS(INT_GRID%WN_theta%Ng_s, INT_GRID%WN_theta%Ng_r)



        G_E_SYMM1=C_ZERO
        G_E_NSYMM1=C_ZERO
        G_E_SYMM2=C_ZERO
        G_E_NSYMM2=C_ZERO


        CALL GET_DTHETA_SINES_AT_NODES(INT_GRID%WN_THETA,  H_SIN_DTHETA,&
            & Ntheta_s, Ntheta_r, Q_delta_sin, Q_delta_sin2_SR)
        CALL GET_DTHETA_SINES_AT_NODES(INT_GRID%WN_THETA,  H_SIN_DTHETA,&
            & Ntheta_r, Ntheta_s, Q_delta_sin, Q_delta_sin2_RS)
        
        ASSOCIATE(Ng_theta=>INT_GRID%Wn_theta%Ng_r, Ng_phi=>INT_GRID%Wn_phi%Ng_r, &
                WN_phi=>INT_GRID%WN_phi, WN_theta=>INT_GRID%WN_theta )

            DO Itheta=1, Ng_theta
                DO Iphi=1, Ng_phi
                    Wr(1)=INT_GRID%Wn_phi%Wr(Iphi)*INT_GRID%Wn_theta%Wr(Itheta, Ntheta_r)*&
                        INT_GRID%Wn_theta%Q_Sin_Theta_r(Itheta, Ntheta_r)

                    Wr(2)=INT_GRID%Wn_phi%Wr(Iphi)*INT_GRID%Wn_theta%Wr(Itheta, Ntheta_s)*&
                        INT_GRID%Wn_theta%Q_Sin_Theta_r(Itheta, Ntheta_s)

                    CALL INTEGRATE_DOUBLE_EJ_NAIVE(INT_GRID, TABLE, TF, &
                        Iphi, Itheta,  Nphi+1, Ntheta_s, Ntheta_r,&
                        Wr,  Q_delta_sin2_SR, Q_delta_sin2_RS, &
                        G_E_SYMM1, G_E_NSYMM1, G_E_SYMM2, G_E_NSYMM2) 
                ENDDO
            ENDDO
        ENDASSOCIATE

        IF (Nphi==0) THEN
            G_E_SYMM1(:, PR_A2A_TP)=C_ZERO
            G_E_SYMM2(:, PR_A2A_TP)=C_ZERO
            G_E_NSYMM1(:, PR_A2A_PR)=C_ZERO
            G_E_NSYMM2(:, PR_A2A_PR)=C_ZERO
        ENDIF

        NN=(NR*(NR+1))/2
        G_1(1:NN)=G_E_SYMM1(:,PR_A2A_TT)
        G_1(NN+1:2*NN)=G_E_SYMM1(:,PR_A2A_PP)
        G_1(2*NN+1:3*NN)=G_E_SYMM1(:,PR_A2A_TP)
        G_1(3*NN+1:4*NN)=G_E_SYMM1(:,PR_A2A_RR)

        G_1(4*NN+1:4*NN+NR**2)=G_E_NSYMM1(:,PR_A2A_TR)
        G_1(4*NN+NR**2+1:)=G_E_NSYMM1(:, PR_A2A_PR)

        G_2(1:NN)=C_ZERO
        G_2(NN+1:2*NN)=C_ZERO
        G_2(2*NN+1:3*NN)=G_E_SYMM2(:,PR_A2A_TP)
        G_2(3*NN+1:4*NN)=C_ZERO

        G_2(4*NN+1:4*NN+NR**2)=G_E_NSYMM2(:,PR_A2A_TR)
        G_2(4*NN+NR**2+1:)=G_E_NSYMM2(:, PR_A2A_PR)
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_DOUBLE_SAME_PHI_DIAG(NR, GR_TABLE, Nphi,dphi,theta_s,theta_r,&
            &Ng_phi, Ng_theta,Ntheta_s, Ntheta_r, WN_phi, WN_theta, H_SIN_DTHETA, G_DIAG, G_TR) 
        INTEGER, INTENT(IN) :: NR
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_phi, Ng_theta
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA

        COMPLEX(DP), INTENT(OUT)::G_DIAG(3*((NR*(NR+1))/2))
        COMPLEX(DP), INTENT(OUT)::G_TR(NR**2, 2)

        REAL(DP) :: TrigMult(Ng_theta, Ng_theta, 2)
        REAL(DP) :: phi_s(2), phi_r(2), sin_delta_phi(2)
        INTEGER  :: I1, I2, NN
        COMPLEX(DP) ::S(2,2)
        COMPLEX(DP) :: TT_PP_TMP(GR_TABLE%TF(1)%Nrr, 2)
        COMPLEX(DP) :: TR_TMP(GR_TABLE%TF(IE_LR)%Nrr)
        COMPLEX(DP) :: S_PHI_THETA2((NR*(NR+1))/2, 2)
        COMPLEX(DP) ::  S_PHI_2((NR*(NR+1))/2, 3)
        COMPLEX(DP) :: S_THETA_THETA((NR*(NR+1))/2, 3)
        COMPLEX(DP) :: S_PHI_PHI((NR*(NR+1))/2,2)
        COMPLEX(DP) :: S_THETA_R(NR**2, 2)
        COMPLEX(DP) :: S_THETA_R2(NR**2, 2)
        
        REAL(DP) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)
        REAL(DP) :: Q_delta_sin(WN_theta%Ng_s, WN_theta%Ng_s)

        REAL(DP) :: Q_delta_sin2_T(WN_theta%Ng_s, WN_theta%Ng_s)
        REAL(DP) :: Q_delta_sin_T(WN_theta%Ng_s, WN_theta%Ng_s)

        CALL GET_DTHETA_SINES_AT_NODES(WN_THETA,  H_SIN_DTHETA,&
            & Ntheta_s, Ntheta_r, Q_delta_sin, Q_delta_sin2)
        Q_delta_sin2_T=TRANSPOSE(Q_delta_sin2)
        Q_delta_sin_T=TRANSPOSE(Q_delta_sin)

        CALL GET_PHI_S_R(Nphi, dphi, phi_s, phi_r)

        S=C_ZERO
        S_PHI_THETA2=C_ZERO
        S_THETA_R=C_ZERO
        TT_PP_TMP=C_ZERO
        TR_TMP=C_ZERO


        DO I1=1, Ng_theta
            TrigMult(:,I1,1)=WN_theta%Q_Cos_Theta_s(1:Ng_theta,Ntheta_s)*&
                WN_theta%Q_Sin_Theta_s(I1, Ntheta_r)
        ENDDO

        TrigMult(:,:,2)=TrigMult(:,:,1)
        
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF)
            DO I2=1,Ng_phi
                DO I1=1,Ng_phi

                    sin_delta_phi(1)=WN_phi%Q_delta_sin(I1, I2,Nphi+1)
                    sin_delta_phi(2)=WN_phi%Q_delta_sin2(I1, I2,Nphi+1)

                    CALL INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(TF,TABLE,&
                        & sin_delta_phi, Ng_theta,&
                        &WN_theta, Q_delta_sin, Q_delta_sin2,&
                        & TrigMult, Ntheta_s, Ntheta_r, TT_PP_TMP, TR_TMP)

                    S_PHI_THETA2=S_PHI_THETA2-TT_PP_TMP*WN_phi%Wsr(I1,I2)
                    S_THETA_R(:, 1)=S_THETA_R(:, 1)+TR_TMP*WN_phi%Wsr(I1,I2)

                    CALL INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(TF,TABLE,&
                        & sin_delta_phi, Ng_theta,&
                        &WN_theta, Q_delta_sin2_T,&
                        & Ntheta_r, Ntheta_s, TR_TMP)

                    S_THETA_R(:, 2)=S_THETA_R(:, 2)+TR_TMP*WN_phi%Wsr(I1,I2)
                ENDDO
            ENDDO
        ENDASSOCIATE
        
        S_PHI_PHI=C_ZERO
        S_THETA_THETA=C_ZERO
        S_PHI_2=C_ZERO

        IF (Ntheta_s > Ntheta_r) THEN
            CALL  GET_ADDITION_TERMS_FOR_DIAG_COMPONENTS(NR, GR_TABLE, dphi, Nphi, theta_s, theta_r,&
                &Ng_phi, Ng_theta,  Ntheta_s, Ntheta_r,  WN_theta, Q_delta_sin2,&
                &S_PHI_2, S_PHI_PHI, S_THETA_THETA, S_THETA_R2(:, 1))
            
            CALL  GET_ADDITION_TERMS_FOR_TR(NR, GR_TABLE, dphi, Nphi, theta_r, theta_s,&
                &Ng_phi, Ng_theta,  Ntheta_r, Ntheta_s,  WN_theta,&
                &S_THETA_R2(:, 2))
        ELSE
            CALL  GET_ADDITION_TERMS_FOR_TR(NR, GR_TABLE, dphi, Nphi, theta_s, theta_r,&
                &Ng_phi, Ng_theta,  Ntheta_s, Ntheta_r,  WN_theta,&
                &S_THETA_R2(:, 1))

            CALL  GET_ADDITION_TERMS_FOR_TR(NR, GR_TABLE, dphi, Nphi, theta_r, theta_s,&
                &Ng_phi, Ng_theta,  Ntheta_r, Ntheta_s,  WN_theta,&
                &S_THETA_R2(:, 2))
        ENDIF

        NN=(NR*(NR+1))/2
        


        G_DIAG(1:NN)=S_PHI_THETA2(:, 1)+S_PHI_2(:, 1)+S_PHI_PHI(:, 1)+S_THETA_THETA(:, 2)
        G_DIAG(NN+1:2*NN)=S_PHI_THETA2(:, 2)+S_PHI_2(:, 2)+S_PHI_PHI(:, 2)+S_THETA_THETA(:, 1)
        G_DIAG(2*NN+1:3*NN)=S_PHI_2(:, 3)+S_THETA_THETA(:, 3)
        
        G_TR=S_THETA_R+S_THETA_R2
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_DOUBLE_TR(NR, GR_TABLE, Nphi,dphi,theta_s,theta_r,&
            &Ng_phi, Ng_theta,Ntheta_s, Ntheta_r, WN_phi, WN_theta, H_SIN_DTHETA, Ikind, G_TR) 
        INTEGER, INTENT(IN) :: NR
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_phi, Ng_theta
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA
        INTEGER, INTENT(IN) :: Ikind

        COMPLEX(DP), INTENT(OUT)::G_TR(NR**2, 2)

        REAL(DP) :: phi_s(2), phi_r(2), sin_delta_phi(2)
        INTEGER  :: I1, I2, NN
        COMPLEX(DP) ::S(2,2)
        COMPLEX(DP) :: TR_TMP(GR_TABLE%TF(IE_LR)%Nrr)
        COMPLEX(DP) :: S_THETA_R(NR**2, 2)
        COMPLEX(DP) :: S_THETA_R2(NR**2, 2)
        
        REAL(DP) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)
        REAL(DP) :: Q_delta_sin2_T(WN_theta%Ng_s, WN_theta%Ng_s)
        REAL(DP) :: CHECK

        CALL GET_DTHETA_SINES_AT_NODES2(WN_THETA, &
            & Ntheta_s, Ntheta_r, Q_delta_sin2)
        
        Q_delta_sin2_T=TRANSPOSE(Q_delta_sin2)


        CALL GET_PHI_S_R(Nphi, dphi, phi_s, phi_r)
        TR_TMP=C_ZERO
        S_THETA_R=C_ZERO
        S_THETA_R2=C_ZERO

        
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF)
            IF (Ntheta_s>Ntheta_r .OR. Ikind/=1  ) THEN
                DO I2=1,Ng_phi
                    DO I1=1,Ng_phi

                        sin_delta_phi(1)=WN_phi%Q_delta_sin(I1, I2,Nphi+1)
                        sin_delta_phi(2)=WN_phi%Q_delta_sin2(I1, I2,Nphi+1)

                        CALL INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(TF,TABLE,&
                            & sin_delta_phi, Ng_theta,&
                            &WN_theta, Q_delta_sin2,&
                            & Ntheta_s, Ntheta_r, TR_TMP)

                        S_THETA_R(:, 1)=S_THETA_R(:, 1)-TR_TMP*WN_phi%Wr(I1)*WN_phi%Ws(I2)

                        CALL INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(TF,TABLE,&
                            & sin_delta_phi, Ng_theta,&
                            &WN_theta, Q_delta_sin2_T,&
                            & Ntheta_r, Ntheta_s, TR_TMP)

                        S_THETA_R(:, 2)=S_THETA_R(:, 2)-TR_TMP*WN_phi%Wr(I1)*WN_phi%Ws(I2)
                    ENDDO
                ENDDO
            ELSEIF( Ntheta_s==Ntheta_r ) THEN
                DO I2=1, Ng_phi
                    DO I1=1, Ng_phi

                        sin_delta_phi(1)=WN_phi%Q_delta_sin(I1, I2,Nphi+1)
                        sin_delta_phi(2)=WN_phi%Q_delta_sin2(I1, I2,Nphi+1)
                        
                        CALL INTEGRATE_ALONG_THETA_THETA_MATCH(TF,TABLE,&
                            & sin_delta_phi,theta_s,  Ng_theta,&
                            &WN_theta, Ntheta_s, TR_TMP)

                        S_THETA_R(:,1)=S_THETA_R(:,1)-TR_TMP*WN_phi%Wsr(I1,I2)

                    ENDDO
                ENDDO
                S_THETA_R(:,2)=S_THETA_R(:,1)
            ELSE
                PRINT*, " ???? "
                STOP 121
            ENDIF
        ENDASSOCIATE
        


        CALL  GET_ADDITION_TERMS_FOR_TR(NR, GR_TABLE, dphi, Nphi, theta_s, theta_r,&
            &Ng_phi, Ng_theta,  Ntheta_s, Ntheta_r,  WN_theta, S_THETA_R2(:, 1))

        CALL  GET_ADDITION_TERMS_FOR_TR(NR, GR_TABLE, dphi, Nphi, theta_r, theta_s,&
            &Ng_phi, Ng_theta,  Ntheta_r, Ntheta_s,  WN_theta, S_THETA_R2(:, 2))
       
        G_TR=S_THETA_R+S_THETA_R2
     !   PRINT*, G_TR(1,2), "$$", S_THETA_R(1,1), S_THETA_R2(1,1)
        CHECK=MINVAL( ABS(G_TR)/(ABS(S_THETA_R2)+ABS(S_THETA_R)) )
        IF (CHECK < 1e-3) THEN
            PRINT*, "TR ?", CHECK,  Nphi, Ntheta_s, Ntheta_r
        !    STOP
        ENDIF
    ENDSUBROUTINE
    
    SUBROUTINE INTEGRATE_DOUBLE_SAME_THETA_DIAG(NR, GR_TABLE, Nphi,dphi, theta_s,&
            &Ng_phi, Ng_theta, Itheta_rs, WN_phi, WN_theta, G_DIAG, G_TR) 
        INTEGER, INTENT(IN) :: NR
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        INTEGER,INTENT(IN)::Ng_phi, Ng_theta
        INTEGER,INTENT(IN):: Itheta_rs
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP), INTENT(OUT)::G_DIAG(((NR*(NR+1))/2),3)
        COMPLEX(DP), INTENT(OUT)::G_TR(NR**2, 2)

        REAL(DP) :: TrigMult(Ng_theta, Ng_theta, 2)
        REAL(DP) :: phi_s(2), phi_r(2), sin_delta_phi(2)
        INTEGER  :: I1, I2, NN
        COMPLEX(DP) ::S(2,2)
        COMPLEX(DP) :: TT_PP_TMP(GR_TABLE%TF(1)%Nrr, 2)
        COMPLEX(DP) :: TR_TMP(GR_TABLE%TF(IE_LR)%Nrr)
        COMPLEX(DP) :: S_PHI_THETA2((NR*(NR+1))/2, 2)
        COMPLEX(DP) ::  S_PHI_2((NR*(NR+1))/2, 3)
        COMPLEX(DP) :: S_THETA_THETA((NR*(NR+1))/2, 3)
        COMPLEX(DP) :: S_PHI_PHI((NR*(NR+1))/2,2)
        COMPLEX(DP) :: S_THETA_R(NR**2)
        COMPLEX(DP) :: S_THETA_R2(NR**2)
        REAL(DP) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)




        CALL GET_PHI_S_R(Nphi, dphi, phi_s, phi_r)
        S=C_ZERO
        S_PHI_THETA2=C_ZERO
        S_THETA_R=C_ZERO



        TrigMult(:,:,1)=WN_theta%M_Cos_Theta_s(1:Ng_theta, 1:Ng_theta, Itheta_rs)*&
            WN_theta%M_Sin_Theta_r(1:Ng_theta, 1:Ng_theta, Itheta_rs)

        TrigMult(:,:,2)=TrigMult(:,:,1)
        
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF)
            DO I2=1, Ng_phi
                DO I1=1, Ng_phi

                    sin_delta_phi(1)=WN_phi%Q_delta_sin(I1, I2,Nphi+1)
                    sin_delta_phi(2)=WN_phi%Q_delta_sin2(I1, I2,Nphi+1)

                    CALL INTEGRATE_ALONG_THETA_THETA_MATCH(TF,TABLE,&
                        & sin_delta_phi,theta_s,  Ng_theta,&
                        &WN_theta, TrigMult, Itheta_rs, TT_PP_TMP, TR_TMP)

                    S_PHI_THETA2=S_PHI_THETA2-TT_PP_TMP*WN_phi%Wsr(I1,I2)
                    S_THETA_R=S_THETA_R+TR_TMP*WN_phi%Wsr(I1,I2)

                ENDDO
            ENDDO
        ENDASSOCIATE
        
        S_PHI_PHI=C_ZERO
        S_THETA_THETA=C_ZERO
        S_PHI_2=C_ZERO

        Q_delta_sin2=C_ZERO

        CALL  GET_ADDITION_TERMS_FOR_DIAG_COMPONENTS(NR, GR_TABLE, dphi, Nphi, theta_s, theta_s,&
            &Ng_phi, Ng_theta,  Itheta_rs, Itheta_rs,  WN_theta, Q_delta_sin2,&
            &S_PHI_2, S_PHI_PHI, S_THETA_THETA, S_THETA_R2) 


        NN=(NR*(NR+1))/2
        G_DIAG(:, 1)=S_PHI_THETA2(:, 1)+S_PHI_2(:, 1)+S_PHI_PHI(:, 1)+S_THETA_THETA(:, 2)
        G_DIAG(:, 2)=S_PHI_THETA2(:, 2)+S_PHI_2(:, 2)+S_PHI_PHI(:, 2)+S_THETA_THETA(:, 1)
        G_DIAG(:, 3)=S_PHI_2(:,3)+S_THETA_THETA(:,3)

        G_TR(:, 1)=S_THETA_R+S_THETA_R2
        G_TR(:, 2)=S_THETA_R+S_THETA_R2
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_DOUBLE_TP_PR(NR, GR_TABLE, Nphi,dphi,theta_s,&
            & Ntheta_s, Ntheta_r, WN_phi, WN_theta, H_SIN_DTHETA, Ikind, S_G_THETA_PHI, S_G_PHI_R )
        INTEGER, INTENT(IN) :: NR
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA

        INTEGER, INTENT(IN) :: Ikind
        COMPLEX(DP), INTENT(OUT) :: S_G_THETA_PHI( (NR*(NR+1))/2 )
        COMPLEX(DP), INTENT(OUT) :: S_G_PHI_R(NR**2)

        REAL(DP) :: TrigMult(WN_theta%Ng_s, WN_theta%Ng_s, 2)
        INTEGER  :: I1, I2
        COMPLEX(DP) :: TMP_SYMM(GR_TABLE%TF(1)%Nrr, 3)
        COMPLEX(DP) :: S_G_THETA_PHI2( (NR*(NR+1))/2 )
        COMPLEX(DP) :: S_G_THETA_PHI3( (NR*(NR+1))/2 )
        COMPLEX(DP) :: S_G_PHI_R_TMP(NR**2)
        REAL(DP) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)
        REAL(DP) :: Q_delta_sin(WN_theta%Ng_s, WN_theta%Ng_s)

        CALL GET_DTHETA_SINES_AT_NODES(WN_THETA,  H_SIN_DTHETA,&
            & Ntheta_s, Ntheta_r, Q_delta_sin, Q_delta_sin2)


        TMP_SYMM=C_ZERO

        S_G_THETA_PHI=C_ZERO
        S_G_THETA_PHI2=C_ZERO
        S_G_THETA_PHI3=C_ZERO
        S_G_PHI_R=C_ZERO
        
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF,&
                Ng_phi=>WN_phi%Ng_r, Ng_theta=>WN_theta%Ng_r)
        IF (Nphi /= 0) THEN
            IF (Ntheta_s /= Ntheta_r .OR. Ikind/=1 ) THEN 
                DO I1=1, Ng_theta
                    TrigMult(I1,:,1)=WN_theta%Q_Sin_Theta_s(1 : WN_theta%Ng_s, Ntheta_r)
                    TrigMult(:,I1,2)=WN_theta%Q_Sin_Theta_s(1 : WN_theta%Ng_s, Ntheta_s)
                ENDDO

                DO I2=1, Ng_phi

                    CALL INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(TF, TABLE,&
                        & WN_phi%G_delta_sin2(1, I2, Nphi+1), Ng_theta,&
                        &WN_theta, Q_delta_sin, Q_delta_sin2, &
                        TrigMult, Ntheta_s, Ntheta_r, TMP_SYMM(:,1:2), S_G_PHI_R_TMP )
                    S_G_THETA_PHI=S_G_THETA_PHI+(TMP_SYMM(:,1)+TMP_SYMM(:, 2))*WN_phi%Ws(I2)
                    S_G_PHI_R=S_G_PHI_R-S_G_PHI_R_TMP *WN_phi%Ws(I2)


                    CALL INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(TF,TABLE,&
                        & WN_phi%G_delta_sin2(2, I2, Nphi+1), Ng_theta,&
                        &WN_theta, Q_delta_sin, Q_delta_sin2, &
                        TrigMult, Ntheta_s, Ntheta_r, TMP_SYMM(:,1:2), S_G_PHI_R_TMP)

                    S_G_THETA_PHI=S_G_THETA_PHI-(TMP_SYMM(:,1)+TMP_SYMM(:, 2))*WN_phi%Ws(I2)
                    S_G_PHI_R=S_G_PHI_R+S_G_PHI_R_TMP *WN_phi%Ws(I2)
                ENDDO
            ELSE
                
                TrigMult(:,:,1)=WN_theta%M_Cos_Theta_r(:,:, Ntheta_s)
                TrigMult(:,:,2)=WN_theta%M_Cos_Theta_s(:,:, Ntheta_s)


                DO I2=1, Ng_phi

                    CALL INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS2(TF,TABLE,&
                        & WN_phi%G_delta_sin2(1, I2, Nphi+1), theta_s,  Ng_theta,&
                        &WN_theta, TrigMult, Ntheta_s, TMP_SYMM(:,1:2), S_G_PHI_R_TMP)

                    S_G_THETA_PHI2=S_G_THETA_PHI2+(TMP_SYMM(:,1)+TMP_SYMM(:,2))*WN_phi%Ws(I2)
                    S_G_PHI_R=S_G_PHI_R-S_G_PHI_R_TMP *WN_phi%Ws(I2)

                    CALL INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS2(TF,TABLE,&
                        & WN_phi%G_delta_sin2(2, I2, Nphi+1), theta_s,  Ng_theta,&
                        &WN_theta, TrigMult, Ntheta_s, TMP_SYMM(:,1:2), S_G_PHI_R_TMP)

                    S_G_THETA_PHI2=S_G_THETA_PHI2-(TMP_SYMM(:,1)+TMP_SYMM(:,2))*WN_phi%Ws(I2)
                    S_G_PHI_R=S_G_PHI_R+S_G_PHI_R_TMP *WN_phi%Ws(I2)
                ENDDO

                DO I2=1, Ng_phi

                    CALL INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS3(TF,TABLE,&
                        & WN_phi%G_delta_sin2(1, I2, Nphi+1), theta_s,  Ng_theta,&
                        &WN_theta, TrigMult, Ntheta_s, TMP_SYMM(:,1:2))

                    S_G_THETA_PHI3=S_G_THETA_PHI3+(TMP_SYMM(:,1)+TMP_SYMM(:,2))*WN_phi%Ws(I2)

                    CALL INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS3(TF,TABLE,&
                        & WN_phi%G_delta_sin2(2, I2, Nphi+1), theta_s,  Ng_theta,&
                        &WN_theta, TrigMult, Ntheta_s, TMP_SYMM(:,1:2))
                    S_G_THETA_PHI3=S_G_THETA_PHI3-(TMP_SYMM(:,1)+TMP_SYMM(:,2))*WN_phi%Ws(I2)
                ENDDO

                S_G_THETA_PHI=S_G_THETA_PHI3-S_G_THETA_PHI2

            ENDIF
        ENDIF
    ENDASSOCIATE
ENDSUBROUTINE

     FUNCTION INTEGRATE_DOUBLE_MATCH_NUMERICAL(NR, GR_TABLE, dphi,theta_s,theta_r,&
            &Ng_phi, Ng_theta, Itheta_rs,  WN_theta) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_theta, Ng_phi
        INTEGER,INTENT(IN):: Itheta_rs
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta

        COMPLEX(DP)::RES(4*((NR*(NR+1))/2)+2*NR**2)

        REAL(DP), DIMENSION(Ng_phi, Ng_theta) :: Phi, Theta, W_r
        REAL(DP) :: phi_s(2)
        INTEGER  :: I_phi, I_theta, NN
        COMPLEX(DP) ::S(2,2)
        COMPLEX(DP) :: TT_PP_TMP(GR_TABLE%TF(IE_LP)%Nrr, 2), TR_TMP(GR_TABLE%TF(IE_LR)%Nrr)
        COMPLEX(DP) :: S_PHI_THETA2((NR*(NR+1))/2, 2)
        COMPLEX(DP) ::  S_PHI_2((NR*(NR+1))/2, 3)
        COMPLEX(DP) :: S_THETA_THETA((NR*(NR+1))/2, 3)
        COMPLEX(DP) :: S_PHI_PHI((NR*(NR+1))/2,2)
        COMPLEX(DP) :: S_RR((NR*(NR+1))/2), S_TR(NR**2)
        REAL(DP) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)
        COMPLEX(DP) :: S_TR2(NR**2)

        Q_delta_sin2=R_ZERO


        RES=C_ZERO

        S=C_ZERO
        S_PHI_THETA2=C_ZERO

        S_RR=C_ZERO
        S_TR=C_ZERO

        phi_s(1)=R_ZERO
        phi_s(2)=dphi

!#define check_for_nans
        CALL GET_GAUSS_WEIGHTS_NODES(&
            &R_ZERO,dphi,&
            &theta_r(1),theta_r(2), Phi, Theta, W_r)
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF)

            DO I_theta=1, Ng_theta
                DO I_phi=1, Ng_phi

                    CALL INTEGRATE_ALONG_PHI_THETA_FUNCTION(TF, TABLE,&
                        & Phi(I_phi, I_theta), Theta(I_phi, I_theta),&
                        phi_s,theta_s, Ng_theta, Ng_theta,&
                        TT_PP_TMP, TR_TMP)


                    S_PHI_THETA2=S_PHI_THETA2-TT_PP_TMP*SIN(THETA(I_phi, I_theta))*W_r(I_phi, I_theta)

                    S_TR=S_TR+TR_TMP*COS(Theta(I_phi, I_theta))*W_r(I_phi, I_theta)

             !       S_RR=S_RR-TMP_SYMM(:, 3)*SIN(Theta(I_phi, I_theta))*W_r(I_phi, I_theta)
                ENDDO
            ENDDO
        ENDASSOCIATE

        CALL  GET_ADDITION_TERMS_FOR_DIAG_COMPONENTS(NR, GR_TABLE, dphi, 0, theta_s,theta_r,&
            &Ng_phi, Ng_theta,  Itheta_rs, Itheta_rs,  WN_theta, Q_delta_sin2,&
            &S_PHI_2, S_PHI_PHI, S_THETA_THETA, S_TR2 )


        NN=(NR*(NR+1))/2
        RES(1:NN)=S_PHI_THETA2(:, 1)+S_PHI_2(:, 1)+S_PHI_PHI(:, 1)+S_THETA_THETA(:, 2)
        RES(NN+1:2*NN)=S_PHI_THETA2(:, 2)+S_PHI_2(:, 2)+S_PHI_PHI(:, 2)+S_THETA_THETA(:, 1)
        RES(2*NN+1:3*NN)=C_ZERO
        RES(3*NN+1:4*NN)=S_PHI_2(:,3)+S_THETA_THETA(:,3)!S_RR
        RES(4*NN+1:4*NN+NR**2)=S_TR+S_TR2
        RES(4*NN+NR**2+1:)=C_ZERO
    ENDFUNCTION

    PURE FUNCTION CALC_CONST_TERM_IE_RR2(GR_TABLE, dphi, theta_s, theta_r) RESULT(RES)
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        REAL(DP) :: dtheta_s, dtheta_r, stheta_s, stheta_r
        COMPLEX(DP) :: RES(GR_TABLE%TF(IE_RR2)%Nrr)

        dtheta_s=(theta_s(2)-theta_s(1))/R_TWO
        dtheta_r=(theta_r(2)-theta_r(1))/R_TWO
        stheta_s=SUM(theta_s)/R_TWO
        stheta_r=SUM(theta_r)/R_TWO
        RES=GR_TABLE%TF(IE_RR2)%CORR_MULT(2,:)*dphi**2
        RES=RES*4.0_DP*SIN(stheta_s)*SIN(stheta_r)*SIN(dtheta_s)*SIN(dtheta_r)
    ENDFUNCTION

   SUBROUTINE GET_ADDITION_TERMS_FOR_DIAG_COMPONENTS(NR, GR_TABLE, dphi,Nphi, theta_s,theta_r,&
            &Ng_phi, Ng_theta,  Itheta_s, Itheta_r,  WN_theta, Q_delta_sin2,&
            &S_PHI_2, S_PHI_PHI, S_THETA_THETA, S_THETA_R) 
        INTEGER, INTENT(IN) :: NR
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_phi, Ng_theta
        INTEGER,INTENT(IN):: Nphi, Itheta_s, Itheta_r
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)
        COMPLEX(DP), INTENT(OUT) ::  S_PHI_2((NR*(NR+1))/2, 3)
        COMPLEX(DP), INTENT(OUT) :: S_THETA_THETA((NR*(NR+1))/2, 3)
        COMPLEX(DP), INTENT(OUT) :: S_PHI_PHI((NR*(NR+1))/2,2)
        COMPLEX(DP), INTENT(OUT) :: S_THETA_R(NR**2)
        REAL(DP) :: Theta(Ng_theta), WT(Ng_theta)
        REAL(DP) :: phi_s(2), phi_r(2)
        INTEGER  :: I1 
        INTEGER  :: POLE_NS
        COMPLEX(DP) :: DIAG_TMP(GR_TABLE%TF(1)%Nrr, 3)
        COMPLEX(DP) :: TR_TMP(GR_TABLE%TF(IE_LR)%Nrr)
        COMPLEX(DP) ::A_RR((NR*(NR+1)/2))


        POLE_NS=-1


        CALL GET_PHI_S_R(Nphi, dphi, phi_s, phi_r)

        S_PHI_PHI=C_ZERO
        S_THETA_THETA=C_ZERO
        S_PHI_2=C_ZERO
        S_THETA_R=C_ZERO

        Theta=WN_theta%Thetas_s(1:Ng_theta, Itheta_r)
        WT=WN_theta%Ws(1:Ng_theta, Itheta_r)
        A_RR=CALC_CONST_TERM_IE_RR2(GR_TABLE, dphi, theta_s, theta_r)
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF)
            !  CALL INTEGRATE_ALONG_THETA_THETA_FUNCTION(GR_TABLE,&
            CALL INTEGRATE_ALONG_THETA_THETA_FUNCTION(TF, TABLE,&
                & phi_s, phi_r, theta_s, theta_r, Ng_theta,&
                WN_theta,  Q_delta_sin2, &
                Itheta_s, Itheta_r, S_THETA_THETA)
            S_THETA_THETA(:,3)=S_THETA_THETA(:,3)+A_RR

            POLE_NS=-1
            
            IF (WN_theta%G_Sin_Theta_s(Itheta_s-1) <HL_CORR) POLE_NS=0
            IF (WN_theta%G_Sin_Theta_s(Itheta_s) <HL_CORR) POLE_NS=1
            IF (Nphi==0) THEN 
                CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                    & phi_r, theta_s, theta_r, Ng_phi, S_PHI_PHI)
            ELSE
                CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                    & phi_r, theta_s, theta_r, Ng_phi, S_PHI_PHI, phi_s)
            ENDIF

            S_PHI_2=C_ZERO
            IF ( POLE_NS == - 1) THEN 
                DO I1=1, Ng_theta

                    CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION_NO_POLE(TF,TABLE, Nphi, dphi,&
                        &theta_s, Theta(I1), Ng_phi, DIAG_TMP, TR_TMP)
                    S_PHI_2(:,1:2)=S_PHI_2(:,1:2)-DIAG_TMP(:,1:2)*WN_theta%Q_Cos_Theta_s(I1, Itheta_r)*WT(I1)
                    S_PHI_2(:,3)=S_PHI_2(:,3)+DIAG_TMP(:,3)*WN_theta%Q_Sin_Theta_r(I1, Itheta_r)*WT(I1)
                
                    !S_THETA_R=S_THETA_R+TR_TMP*WN_theta%Q_Sin_Theta_r(I1, Itheta_r)*WT(I1)
                ENDDO
            ELSE
                DO I1=1, Ng_theta

                    CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION_POLE(TF,TABLE, Nphi, dphi, &
                        & theta_s, Theta(I1),POLE_NS,  Ng_phi, DIAG_TMP, TR_TMP)
                    S_PHI_2(:,1:2)=S_PHI_2(:,1:2)-DIAG_TMP(:,1:2)*WN_theta%Q_Cos_Theta_s(I1, Itheta_r)*WT(I1)
                    S_PHI_2(:,3)=S_PHI_2(:,3)+DIAG_TMP(:,3)*WN_theta%Q_Sin_Theta_r(I1, Itheta_r)*WT(I1)
                
                    !S_THETA_R=S_THETA_R+TR_TMP*WN_theta%Q_Sin_Theta_r(I1, Itheta_r)*WT(I1)
                ENDDO
            ENDIF

        ENDASSOCIATE
        
        CALL GET_ADDITION_TERMS_FOR_TR(NR, GR_TABLE, dphi,Nphi, theta_s,theta_r,&
            &Ng_phi, Ng_theta,  Itheta_s, Itheta_r,  WN_theta, S_THETA_R) 

    ENDSUBROUTINE

   SUBROUTINE GET_ADDITION_TERMS_FOR_TR(NR, GR_TABLE, dphi,Nphi, theta_s,theta_r,&
            &Ng_phi, Ng_theta,  Itheta_s, Itheta_r,  WN_theta, S_THETA_R) 
        INTEGER, INTENT(IN) :: NR
        TYPE(GREEN_SCALARS_TABLE_TYPE), INTENT(IN)  :: GR_TABLE
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_phi, Ng_theta
        INTEGER,INTENT(IN):: Nphi, Itheta_s, Itheta_r
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP), INTENT(OUT) :: S_THETA_R(NR**2)
        REAL(DP) :: Theta(Ng_theta), WT(Ng_theta)
        REAL(DP) :: phi_s(2), phi_r(2)
        INTEGER  :: I1 
        INTEGER  :: POLE_NS
        COMPLEX(DP) :: TR_TMP(GR_TABLE%TF(IE_LR)%Nrr)

        POLE_NS=-1


        CALL GET_PHI_S_R(Nphi, dphi, phi_s, phi_r)

        S_THETA_R=C_ZERO

        Theta=WN_theta%Thetas_s(1:Ng_theta, Itheta_s)
        WT=WN_theta%Ws(1:Ng_theta, Itheta_s)
        ASSOCIATE(TABLE=>GR_TABLE%TABLE, TF=>GR_TABLE%TF)

            POLE_NS=-1
            
            IF (WN_theta%G_Sin_Theta_s(Itheta_r-1) <HL_CORR) POLE_NS=0
            IF (WN_theta%G_Sin_Theta_s(Itheta_r) <HL_CORR) POLE_NS=1
            
            IF ( POLE_NS == - 1) THEN 
                DO I1=1, Ng_theta

                    CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION_NO_POLE(TF,TABLE, Nphi, dphi,&
                        &theta_r, Theta(I1), Ng_phi, TR_TMP)
                
                    S_THETA_R=S_THETA_R-TR_TMP*WN_theta%Q_Sin_Theta_s(I1, Itheta_s)*WT(I1)
                ENDDO
            ELSE
                DO I1=1, Ng_theta

                    CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION_POLE(TF,TABLE, Nphi, dphi, &
                        & theta_r, Theta(I1),POLE_NS,  Ng_phi,  TR_TMP)

                    S_THETA_R=S_THETA_R-TR_TMP*WN_theta%Q_Sin_Theta_s(I1, Itheta_s)*WT(I1)
                ENDDO
            ENDIF

        ENDASSOCIATE


    ENDSUBROUTINE
!#define use_old

#ifndef use_old
    FUNCTION CALCULATE_G_COMPONENTS_SINGLE_NUMERICAL(NR, TF, TABLE, Nphi,dphi, theta_s, theta_r,&
#else
    FUNCTION CALCULATE_G_COMPONENTS_SINGLE_NUMERICAL2(NR, TF, TABLE, Nphi,dphi, theta_s, theta_r,&
#endif
            &Ng_s, I_kind) RESULT(RES)
        !$ACC ROUTINE
        INTEGER, VALUE,  INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(RC_E_LP:)
        INTEGER, VALUE, INTENT(IN)::Nphi
        REAL(DP), INTENT(IN)::dphi
        REAL(DP), INTENT(IN)::theta_s(2)
        REAL(DP), VALUE, INTENT(IN)::theta_r
        INTEGER,INTENT(IN)::Ng_s!,Ng_r
        INTEGER, VALUE, INTENT(IN) :: I_kind
        INTEGER :: CORR_TYPE(2)

        COMPLEX(DP)::RES(17*NR)

        REAL(DP) :: phi_s(2), phi_r, dtheta, q
        COMPLEX(DP) :: G_E(TF(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR ),&
            G_H(TF(RC_H_LP)%Nrr, S2O_H_TT:S2O_H_RP)
        INTEGER :: N_E, N_H
        !PRINT *, "???", theta_s(1), theta_s(2), Nphi
        !RETURN
        CALL ZERIFY_ARRAY_COMPLEX(SIZE(RES),RES)
        CALL GET_PHI_S_R(Nphi, dphi, phi_s, phi_r)
        dtheta=theta_s(2)-theta_s(1)

        q=SQRT((Nphi**2*dphi**2+(theta_r-SUM(theta_s)/R_TWO)**2)/dphi/dtheta)

        CORR_TYPE=LONG_SPHERICAL_DIST
        IF (Nphi==0 .AND. theta_r< theta_s(2) .AND. theta_r > theta_s(1)) THEN
            CORR_TYPE(1)=MATCH_DIST_1
            CORR_TYPE(2)=USE_CORR_FOR_COLLOCATION
        ELSEIF (I_kind ==1 ) THEN
                CORR_TYPE(2)=USE_CORR_FOR_COLLOCATION
            !IF (IN_NORTH_POLAR_AREA_FOR_COLLOCATION(theta_s, theta_r))&
            !    CORR_TYPE(2)=USE_CORR_FOR_COLLOCATION
            !IF (IN_SOUTH_POLAR_AREA_FOR_COLLOCATION(theta_s, theta_r))&
            !    CORR_TYPE(2)=USE_CORR_FOR_COLLOCATION

        ENDIF

#ifdef  TRUNCATED_SERIES
        CORR_TYPE=LONG_SPHERICAL_DIST
#endif

        CALL INTEGRATE_EJ_AND_HJ_TENSORS_RECV_OUTSIDE_SRC(CORR_TYPE, TF, TABLE, phi_r, theta_r, phi_s,&
            theta_s, Ng_s, Ng_s, G_E, G_H)
        IF (Nphi==0) THEN
            G_E(:,S2O_E_TP)=C_ZERO
            G_E(:,S2O_E_PT)=C_ZERO
        ENDIF
        N_E=TF(RC_E_LP)%Nrr*(S2O_E_RR-S2O_E_TT+1)
        N_H=TF(RC_H_LP)%Nrr*(S2O_H_RP-S2O_H_TT+1)
        RES(1:N_E)=RESHAPE(G_E,[N_E])
        RES(N_E+1:N_E+N_H)=RESHAPE(G_H,[N_H])
    ENDFUNCTION

    FUNCTION CALCULATE_G_E_COMPONENTS_SINGLE_NUMERICAL(NR, TF, TABLE, Nphi, dphi, theta_s, theta_r,&
            &Ng_s, I_kind) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(RC_E_LP:)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r
        INTEGER,INTENT(IN)::Ng_s!,Ng_r
        INTEGER, INTENT(IN) :: I_kind
        INTEGER :: CORR_TYPE(2)

        COMPLEX(DP)::RES(9*NR)

        REAL(DP) :: phi_s(2), phi_r, dtheta, q
        COMPLEX(DP) :: G_E(TF(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR )
        INTEGER :: N_E



        RES=C_ZERO
        CALL GET_PHI_S_R(Nphi, dphi, phi_s, phi_r)
        dtheta=theta_s(2)-theta_s(1)

        q=SQRT((Nphi**2*dphi**2+(theta_r-SUM(theta_s)/R_TWO)**2)/dphi/dtheta)

        CORR_TYPE=LONG_SPHERICAL_DIST
        IF (Nphi==0 .AND. theta_r< theta_s(2) .AND. theta_r > theta_s(1)) THEN
            CORR_TYPE(1)=MATCH_DIST_1
            CORR_TYPE(2)=USE_CORR_FOR_COLLOCATION
        ELSEIF (I_kind ==1 ) THEN
                CORR_TYPE(2)=USE_CORR_FOR_COLLOCATION
        ENDIF

#ifdef  TRUNCATED_SERIES
        CORR_TYPE=LONG_SPHERICAL_DIST
#endif

        CALL INTEGRATE_EJ_TENSORS_RECV_OUTSIDE_SRC(CORR_TYPE, TF, TABLE, phi_r, theta_r, phi_s,&
            theta_s, Ng_s, Ng_s, G_E)

        IF (Nphi==0) THEN
            G_E(:,S2A_E_TP)=C_ZERO
            G_E(:,S2A_E_PT)=C_ZERO
        ENDIF
        N_E=TF(RC_E_LP)%Nrr*(S2A_E_RR-S2A_E_TT+1)

        RES=RESHAPE(G_E,[N_E])
    ENDFUNCTION

#ifdef use_old
    FUNCTION CALCULATE_G_COMPONENTS_SINGLE_NUMERICAL(NR, TF, TABLE, Nphi,dphi, theta_s, theta_r,&
#else
    FUNCTION CALCULATE_G_COMPONENTS_SINGLE_NUMERICAL2(NR, TF, TABLE, Nphi,dphi, theta_s, theta_r,&
#endif
            &Ng_s, I_kind) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(RC_E_LP:)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r
        INTEGER,INTENT(IN)::Ng_s!,Ng_r
        INTEGER, INTENT(IN) :: I_kind
        INTEGER :: CORR_TYPE(2)

        COMPLEX(DP)::RES(17*NR)

        REAL(DP) :: phi_s(2), phi_r, dtheta, q
        COMPLEX(DP) :: G_E(TF(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR ),&
            G_H(TF(RC_H_LP)%Nrr, S2O_H_TT:S2O_H_RP)
        INTEGER :: N_E, N_H



        RES=C_ZERO
        CALL GET_PHI_S_R(Nphi, dphi, phi_s, phi_r)

        dtheta=theta_s(2)-theta_s(1)

        q=SQRT((Nphi**2*dphi**2+(theta_r-SUM(theta_s)/R_TWO)**2)/dphi/dtheta)

        CORR_TYPE=LONG_SPHERICAL_DIST
        IF (Nphi==0 .AND. theta_r< theta_s(2) .AND. theta_r > theta_s(1)) THEN
            CORR_TYPE(1)=MATCH_DIST_1
            CORR_TYPE(2)=USE_CORR_FOR_COLLOCATION
        ELSEIF (I_kind ==1 ) THEN
            CORR_TYPE(2)=USE_CORR_FOR_COLLOCATION
            IF (IN_NORTH_POLAR_AREA_FOR_COLLOCATION(theta_s, theta_r)) CORR_TYPE(1)=NEAR_NORTH_POLE
            IF (IN_SOUTH_POLAR_AREA_FOR_COLLOCATION(theta_s, theta_r)) CORR_TYPE(1)=NEAR_SOUTH_POLE
        ENDIF

#ifdef  TRUNCATED_SERIES
        CORR_TYPE=LONG_SPHERICAL_DIST
#endif

        CALL INTEGRATE_EJ_AND_HJ_TENSORS_RECV_INSIDE_SRC(CORR_TYPE, TF, TABLE, phi_r, theta_r, phi_s,&
            theta_s, Ng_s, Ng_s, G_E, G_H)

        IF (Nphi==0) THEN
            G_E(:,S2O_E_TP)=C_ZERO
            G_E(:,S2O_E_PT)=C_ZERO
        ENDIF
        N_E=TF(RC_E_LP)%Nrr*(S2O_E_RR-S2O_E_TT+1)
        N_H=TF(RC_H_LP)%Nrr*(S2O_H_RP-S2O_H_TT+1)

        RES(1:N_E)=RESHAPE(G_E,[N_E])
        RES(N_E+1:N_E+N_H)=RESHAPE(G_H,[N_H])
    ENDFUNCTION

    SUBROUTINE PACK_TENSOR2(Nr, G_1, G_2, G)
        INTEGER, INTENT(IN) :: Nr
        COMPLEX(DP), DIMENSION( 4*((Nr*(Nr+1))/2)+2*Nr**2 ), INTENT(IN):: G_1, G_2
        COMPLEX(DP), INTENT(OUT) :: G ( 5*((Nr*(Nr+1))/2)+4*Nr**2 )
        INTEGER:: N1, N2, L
        N1=(Nr*(Nr+1))/2
        N2= Nr**2
        L=SIZE(G_1)
        G(1:SIZE(G_1))=G_1
        G(L+1:L+N1)=G_2(2*N1+1:3*N1)
        G(L+N1+1:L+N1+N2)=G_2(4*N1+1:4*N1+N2)
        G(L+N1+N2+1:L+N1+2*N2)=G_2(4*N1+N2+1:4*N1+2*N2)
    ENDSUBROUTINE

    FUNCTION PREPARE_PACK_SHIFTS(Nr) RESULT(RES)
        INTEGER, INTENT(IN) :: Nr
        INTEGER :: RES(A2A_TT:A2A_PR_T)
        INTEGER :: N1, N2
        N1=(Nr*(Nr+1))/2
        N2=Nr**2
        RES(A2A_TT)=0
        RES(A2A_PP)=N1
        RES(A2A_TP)=2*N1
        RES(A2A_RR)=3*N1
        RES(A2A_TR)=4*N1
        RES(A2A_PR)=4*N1+N2
        RES(A2A_TP_T)=4*N1+2*N2
        RES(A2A_TR_T)=5*N1+2*N2
        RES(A2A_PR_T)=5*N1+3*N2
    ENDFUNCTION

    SUBROUTINE GET_PHI_SR1(Nphi, dphi, phi_s, phi_r)
        INTEGER, INTENT(IN) :: Nphi
        REAL(DP), INTENT(IN) :: dphi
        REAL(DP), INTENT(OUT) :: phi_s(2)
        REAL(DP), INTENT(OUT) :: phi_r

        phi_s(1)=R_ZERO
        phi_s(2)=dphi
        phi_r=(Nphi+R_HALF)*dphi
    ENDSUBROUTINE

    SUBROUTINE GET_PHI_SR2(Nphi, dphi, phi_s, phi_r)
        INTEGER, INTENT(IN) :: Nphi
        REAL(DP), INTENT(IN) :: dphi
        REAL(DP), INTENT(OUT) :: phi_s(2)
        REAL(DP), INTENT(OUT) :: phi_r(2)

        phi_s(1)=R_ZERO
        phi_s(2)=dphi
        phi_r(1)=Nphi*dphi
        phi_r(2)=(Nphi+1)*dphi

    ENDSUBROUTINE
END MODULE  
