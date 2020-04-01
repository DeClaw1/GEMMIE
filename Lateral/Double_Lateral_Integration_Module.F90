MODULE  DOUBLE_LATERAL_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GEMMIE_CONSTANTS
    USE GAUSS_INTEGRATION_MODULE
    USE LATERAL_INTEGRATION_UTILITIES
    USE ANALYTICAL_INTEGRATION_MODULE
    USE CALCULATE_BY_TABLE
    USE TABLE_FUNCTIONS
    USE TIMER_MODULE
    USE MAPPERS_MODULE
    USE MPI_UTILITIES_MODULE
    IMPLICIT NONE
    PRIVATE

    INTERFACE CALCULATE_G_COMPONENTS_DOUBLE
        MODULE PROCEDURE CALCULATE_G_COMPONENTS_DOUBLE_SEMI_ANALYTICAL
        MODULE PROCEDURE CALCULATE_G_COMPONENTS_DOUBLE_NUMERICAL
    ENDINTERFACE

    INTERFACE CALCULATE_G_COMPONENTS_SINGLE
        MODULE PROCEDURE CALCULATE_G_COMPONENTS_SINGLE_SEMI_ANALYTICAL
        MODULE PROCEDURE CALCULATE_G_COMPONENTS_SINGLE_NUMERICAL
    ENDINTERFACE

    


    INTEGER, PARAMETER :: MIN_SIN_DTHETA_CACHE_SIZE=180*180
    INTEGER, PARAMETER :: SIN_DTHETA_MIN_NODES_N=4

    INTEGER, PUBLIC, PROTECTED :: COUNTER2(6)=0
    REAL(DP), PUBLIC, PROTECTED :: timers(6)=R_ZERO
    REAL(DP), PUBLIC, PROTECTED :: timers2(2)=R_ZERO
    
    REAL(DP), PUBLIC, PROTECTED :: CHECK_ERR(6)=R_ZERO

    TYPE( TIMER_COUNTER), PUBLIC, PROTECTED :: TC(7)
    TYPE( TIMER_COUNTER), PUBLIC, PROTECTED :: TI(7)
    PUBLIC :: INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE
    PUBLIC :: INTEGRATE_TENSOR_COMPONENTS_LATERALLY_SINGLE
CONTAINS





    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE(Nr, GRID, INT_GRID, INT_GRID2, TABLE, TF,&
            mpi,  G1_out, G2_out)
        INTEGER, INTENT(IN) :: Nr
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID(:)
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID2(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)::TF(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: G1_out(:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: G2_out(:,:,:,:)


        INTEGER(C_INT64_T) :: cells(TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP), DIMENSION( 4*((Nr*(Nr+1))/2)+2*Nr**2 ):: G2_1, G2_2
        COMPLEX(DP) :: tensor_elems(5*((Nr*(Nr+1))/2)+4*Nr**2,TABLE%L_MAP%max_chunk_size)
        INTEGER :: shifts(0: mpi%comm_size)
        INTEGER :: Iphi, Itheta_r, Itheta_s
        INTEGER :: I, J , KK,  I2, Ikind, K_chunk, L_chunk
        INTEGER :: pack_shifts(A2A_TT:A2A_PR_T)
        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA
        TYPE (CACHED_DTHETA_SINES_ARRAY) :: H_SIN_DTHETA2
        INTEGER :: tot_counter(0:2)
        pack_shifts=PREPARE_PACK_SHIFTS(Nr)
        H_SIN_DTHETA=INIT_CACHED_DTHETA_SINES_ARRAY(MAX(GRID%Ntheta**2, &
            MIN_SIN_DTHETA_CACHE_SIZE), SIN_DTHETA_MIN_NODES_N)
        H_SIN_DTHETA2=INIT_CACHED_DTHETA_SINES_ARRAY(MAX(GRID%Ntheta**2, &
            MIN_SIN_DTHETA_CACHE_SIZE), SIN_DTHETA_MIN_NODES_N)
        DO Ikind=1, SIZE(TABLE%L_MAP%counters)-1
            K_chunk=1
            CALL START_TIMER(TI(Ikind))
            CHUNKS_N: DO WHILE (K_chunk>0) 
                CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                    [0, Ikind], K_chunk, cells, L_chunk, shifts)
                IF (shifts(mpi%comm_size) <=0 ) EXIT CHUNKS_N
                !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, I2, J) 
                !$OMP  DO SCHEDULE(GUIDED) 
                DO KK=1, L_chunk
                    CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                        Itheta_r, I2, J)

                    tensor_elems(:,KK) = CALCULATE_G_COMPONENTS_DOUBLE(&
                        &NR, TF,TABLE,Iphi-1,GRID%dphi,&
                        &GRID%thetas(Itheta_s-1:Itheta_s),&
                        &GRID%thetas(Itheta_r-1:Itheta_r),&
                        Itheta_s, Itheta_r,&
                        INT_GRID(J),&
                        INT_GRID2(J),&
                        H_SIN_DTHETA, H_SIN_DTHETA2)

                ENDDO
                !$OMP END DO
                !$OMP END PARALLEL 
                CALL REPACK_OUTPUT_OF_DOUBLE_INTEGRATION(Nr, pack_shifts, GRID, TABLE, mpi, &
                    & [0, Ikind], K_chunk, tensor_elems, shifts,  G1_out, G2_out)
            ENDDO CHUNKS_N
            CALL STOP_TIMER(TI(Ikind))
        ENDDO
        tot_counter(0)=H_SIN_DTHETA%collisions
        tot_counter(1)=H_SIN_DTHETA%calcs
        tot_counter(2)=H_SIN_DTHETA%calls
        CALL GET_ARRAY_SUM(tot_counter, mpi%comm)
        IF (mpi%master) THEN 
            PRINT *, "%Hashed sines:",  tot_counter,  tot_counter(0)/REAL(tot_counter(1))
        ENDIF
        K_chunk=1
        CALL START_TIMER(TI(Ikind))
        CHUNKS_A: DO WHILE (K_chunk>0)
            CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                [1, SIZE(TABLE%L_MAP%counters)], K_chunk, cells, L_chunk,  shifts)

            IF (shifts(mpi%comm_size) <=0 ) EXIT CHUNKS_A
            !$OMP  PARALLEL DEFAULT(SHARED), PRIVATE(KK, Iphi, Itheta_s, Itheta_r, I, J, G2_1, G2_2) 
            !$OMP  DO SCHEDULE(GUIDED) 
            DO KK=1, L_chunk
                CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                    Itheta_r, I, J)

                G2_1 = CALCULATE_G_COMPONENTS_DOUBLE(NR, J, I, Iphi, Itheta_s, Itheta_r, &
                    GRID, TF)
                G2_2 = CALCULATE_G_COMPONENTS_DOUBLE(NR, J, I, Iphi, Itheta_r, Itheta_s, &
                    GRID, TF)
                CALL PACK_TENSOR2(Nr, G2_1, G2_2, tensor_elems(:,KK))
            ENDDO
            !$OMP END DO
            !$OMP END PARALLEL 
            CALL REPACK_OUTPUT_OF_DOUBLE_INTEGRATION(Nr, pack_shifts, GRID, TABLE, mpi, &
                & [1, SIZE(TABLE%L_MAP%counters)], K_chunk,& 
                tensor_elems, shifts, G1_out, G2_out)
        ENDDO CHUNKS_A
        CALL STOP_TIMER(TI(Ikind))
        CALL GET_ARRAY_SUM(TC(:)%T, mpi%comm)
        CALL GET_ARRAY_SUM(TC(:)%N, mpi%comm)
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_SINGLE(GRID, INT_GRID, TABLE, TF,&
            mpi,  G_E_out, G_H_out)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)::TF(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: G_E_out(TF(RC_E_LP)%Nrr, GRID%Ntheta2, GRID%Nphi, S2O_E_TT:S2O_E_RR)
        COMPLEX(DP), INTENT(INOUT) :: G_H_out(TF(RC_H_LP)%Nrr, GRID%Ntheta2, GRID%Nphi, S2O_H_TT:S2O_H_RP)


        INTEGER(C_INT64_T) :: cells(TABLE%L_MAP%max_chunk_size)
        COMPLEX(DP) :: tensor_elems(17*TF(RC_E_LP)%Nrr,TABLE%L_MAP%max_chunk_size)
        INTEGER :: shifts(0: mpi%comm_size)
        INTEGER :: Iphi, Itheta_r, Itheta_s, III
        INTEGER :: I, J , KK, Ns1, Nr1,  I2, Ikind, K_chunk, L_chunk
        III=0
        ASSOCIATE(Nr=>TF(RC_E_LP)%Nrr)
            DO Ikind=1, SIZE(TABLE%L_MAP%counters)-1
                K_chunk=1
                CHUNKS_N: DO WHILE (K_chunk>0) 
                    CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                        [0, Ikind], K_chunk, cells, L_chunk, shifts)
                    IF (shifts(mpi%comm_size) <=0 ) EXIT CHUNKS_N
                    DO KK=1, L_chunk
                        CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                            Itheta_r, I2, J)
                        Ns1=INT_GRID(J)%WN_theta%Ng_s
                        Nr1=INT_GRID(J)%WN_phi%Ng_r
                        CALL START_TIMER(TC(2))
                        tensor_elems(:, KK) = CALCULATE_G_COMPONENTS_SINGLE(&
                            &NR, TF,TABLE,Iphi-1,GRID%dphi,&
                            &GRID%thetas(Itheta_s-1:Itheta_s),&
                            &GRID%thetas_obs(Itheta_r),&
                            &Ns1,Nr1,&
                            Itheta_s-1, Itheta_r-1,&
                            INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)

                        CALL STOP_TIMER(TC(2))

                    ENDDO
                    CALL REPACK_OUTPUT_OF_SINGLE_INTEGRATION(GRID, TABLE, mpi, &
                        & [0, Ikind], K_chunk, tensor_elems, shifts,  G_E_out, G_H_out)
                ENDDO CHUNKS_N
            ENDDO
            K_chunk=1
            CHUNKS_A: DO WHILE (K_chunk>0)
                CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                    [1, SIZE(TABLE%L_MAP%counters)], K_chunk, cells, L_chunk,  shifts)

                IF (shifts(mpi%comm_size) <=0 ) EXIT CHUNKS_A
                DO KK=1, L_chunk
                    CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                        Itheta_r, I, J)

                    tensor_elems(:, KK) =C_ZERO

                ENDDO
                CALL REPACK_OUTPUT_OF_SINGLE_INTEGRATION(GRID, TABLE, mpi, &
                    & [1, SIZE(TABLE%L_MAP%counters)], K_chunk,& 
                    tensor_elems, shifts, G_E_out, G_H_out)
            ENDDO CHUNKS_A
        ENDASSOCIATE
    ENDSUBROUTINE

    FUNCTION CALCULATE_G_COMPONENTS_DOUBLE_NUMERICAL(NR, TF, TABLE, Nphi,dphi,theta_s,theta_r,&
            Ntheta_s, Ntheta_r, INT_GRID,INT_GRID2, H_SIN_DTHETA, H_SIN_DTHETA2) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(1:5)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID2
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA2

        COMPLEX(DP) :: RES ( 5*((Nr*(Nr+1))/2)+4*Nr**2 )
        !        COMPLEX(DP)::RES(4*((NR*(NR+1))/2)+2*NR**2)

        COMPLEX(DP), DIMENSION( 4*((Nr*(Nr+1))/2)+2*Nr**2 ) :: G_1, G_2
        INTEGER, PARAMETER :: N_FAR=2
        INTEGER :: NN
        ASSOCIATE(Ng_s=>INT_GRID%WN_theta%Ng_s, Ng_r=>INT_GRID%WN_phi%Ng_r)
            NN=Nphi+ABS(Ntheta_s-Ntheta_r)
            SELECTCASE(NN)
            CASE(0)
                G_1=INTEGRATE_DOUBLE_MATCH_NUMERICAL(NR, TF, TABLE, dphi,theta_s,theta_r,&
                    &Ng_s, Ng_r, Ntheta_s,  INT_GRID%WN_theta)
                G_2=G_1
            CASE(1:N_FAR)
                IF (Ntheta_s==Ntheta_r) THEN
                    G_1=INTEGRATE_DOUBLE_THETA_MATCH(NR, TF, TABLE, Nphi,dphi, theta_s,&
                        &Ng_s, Ng_r, Ntheta_s, INT_GRID%WN_phi, INT_GRID%WN_theta) 
                    G_2=G_1
                ELSE
                    G_1= INTEGRATE_DOUBLE_THETA_NOT_MATCH(NR, TF, TABLE, Nphi,dphi, theta_s, theta_r,&
                        &Ng_s, Ng_r, Ntheta_s, Ntheta_r, INT_GRID%WN_phi, INT_GRID%WN_theta, H_SIN_DTHETA) 
                    G_2= INTEGRATE_DOUBLE_THETA_NOT_MATCH(NR, TF, TABLE, Nphi,dphi, theta_r, theta_s,&
                        &Ng_s, Ng_r, Ntheta_r, Ntheta_s, INT_GRID%WN_phi, INT_GRID%WN_theta, H_SIN_DTHETA) 
                ENDIF

            CASE(N_FAR+1:)
                CALL  INTEGRATE_DOUBLE_FAR_FROM_SINGULARITY(NR, TF, TABLE, Nphi,&
                    &Ntheta_s, Ntheta_r, INT_GRID2, H_SIN_DTHETA2, &
                    &G_1, G_2) 
            ENDSELECT
        CALL PACK_TENSOR2(Nr, G_1, G_2, RES)
    ENDASSOCIATE
ENDFUNCTION

SUBROUTINE INTEGRATE_DOUBLE_FAR_FROM_SINGULARITY(NR, TF, TABLE, Nphi, &
            &Ntheta_s, Ntheta_r, INT_GRID, H_SIN_DTHETA, G_1, G_2) 
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(1:5)
        INTEGER,INTENT(IN)::Nphi
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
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
        


        CALL START_TIMER(TC(7))
        G_E_SYMM1=C_ZERO
        G_E_NSYMM1=C_ZERO
        G_E_SYMM2=C_ZERO
        G_E_NSYMM2=C_ZERO

        CALL GET_DTHETA_SINES_AT_NODES(INT_GRID%WN_THETA,  H_SIN_DTHETA,&
            & Ntheta_s, Ntheta_r, Q_delta_sin, Q_delta_sin2_SR)
        CALL GET_DTHETA_SINES_AT_NODES(INT_GRID%WN_THETA,  H_SIN_DTHETA,&
            & Ntheta_r, Ntheta_s, Q_delta_sin, Q_delta_sin2_RS)

        ASSOCIATE(Ng_r=>INT_GRID%Wn_theta%Ng_r, Ng_s=>INT_GRID%Wn_theta%Ng_s, &
                    WN_phi=>INT_GRID%WN_phi, WN_theta=>INT_GRID%WN_theta )
            DO Itheta=1,Ng_r
                DO Iphi=1,Ng_r
                    Wr(1)=INT_GRID%Wn_phi%Wr(Iphi)*INT_GRID%Wn_theta%Wr(Itheta, Ntheta_r)*&
                        INT_GRID%Wn_theta%Q_Sin_Theta_r(Itheta, Ntheta_r)

                    Wr(2)=INT_GRID%Wn_phi%Wr(Iphi)*INT_GRID%Wn_theta%Wr(Itheta, Ntheta_s)*&
                        INT_GRID%Wn_theta%Q_Sin_Theta_r(Itheta, Ntheta_s)
                    CALL INTEGRATE_EJ_FOR_DOUBLE(TF, TABLE, Iphi, Itheta, &
                        INT_GRID, Nphi+1, Ntheta_s, Ntheta_r, Wr, &
                        Q_delta_sin2_SR, Q_delta_sin2_RS, &
                        G_E_SYMM1, G_E_NSYMM1, G_E_SYMM2, G_E_NSYMM2) 
                ENDDO
            ENDDO
        ENDASSOCIATE
        CALL STOP_TIMER(TC(7))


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

    FUNCTION INTEGRATE_DOUBLE_THETA_NOT_MATCH(NR, TF, TABLE, Nphi,dphi,theta_s,theta_r,&
            &Ng_s,Ng_r,Ntheta_s, Ntheta_r, WN_phi, WN_theta, H_SIN_DTHETA) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(1:5)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        TYPE(CACHED_DTHETA_SINES_ARRAY), INTENT(INOUT) :: H_SIN_DTHETA

        COMPLEX(DP)::RES(4*((NR*(NR+1))/2)+2*NR**2)

        REAL(DP) :: TrigMult(Ng_s, Ng_s, 2)
        REAL(DP) :: phi_s(2), phi_r(2), sin_delta_phi(2)
        INTEGER  :: I1, I2, NN
        COMPLEX(DP) ::S(2,2)
        COMPLEX(DP) :: TMP_SYMM(TF(1)%Nrr, 3), TMP_NSYM(TF(3)%Nrr, 2)
        COMPLEX(DP) :: S_PHI_THETA2((NR*(NR+1))/2, 2)
        COMPLEX(DP) ::  S_PHI_2((NR*(NR+1))/2, 2)
        COMPLEX(DP) :: S_THETA_THETA((NR*(NR+1))/2, 2)
        COMPLEX(DP) :: S_PHI_PHI((NR*(NR+1))/2,2)
        COMPLEX(DP) :: S_G_THETA_PHI( (NR*(NR+1))/2 )
        COMPLEX(DP) :: S_RR((NR*(NR+1))/2), S_TR(NR**2), S_PR(NR**2)
        REAL(DP) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)
        REAL(DP) :: Q_delta_sin(WN_theta%Ng_s, WN_theta%Ng_s)

        CALL START_TIMER(TC(3))
        CALL GET_DTHETA_SINES_AT_NODES(WN_THETA,  H_SIN_DTHETA,&
            & Ntheta_s, Ntheta_r, Q_delta_sin, Q_delta_sin2)

        RES=C_ZERO
        phi_s(1)=Nphi*dphi
        phi_s(2)=(Nphi+1)*dphi
        phi_r(1)=R_ZERO
        phi_r(2)=dphi
        RES=C_ZERO

        S=C_ZERO
        S_PHI_THETA2=C_ZERO
        TMP_SYMM=C_ZERO
        TMP_NSYM=C_ZERO

        S_G_THETA_PHI=C_ZERO
        S_RR=C_ZERO
        S_TR=C_ZERO
        S_PR=C_ZERO

        DO I1=1, Ng_s
            TrigMult(:,I1,1)=WN_theta%Q_Cos_Theta_s(:,Ntheta_s)*&
                WN_theta%Q_Sin_Theta_s(I1, Ntheta_r)
        ENDDO

        TrigMult(:,:,2)=TrigMult(:,:,1)

        DO I2=1,Ng_r
            DO I1=1,Ng_r
                
                sin_delta_phi(1)=WN_phi%Q_delta_sin(I1, I2,Nphi+1)
                sin_delta_phi(2)=WN_phi%Q_delta_sin2(I1, I2,Nphi+1)

                CALL INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(TF,TABLE,&
                    & sin_delta_phi, Ng_s,&
                    &WN_theta, Q_delta_sin, Q_delta_sin2,&
                    & TrigMult, Ntheta_s, Ntheta_r, TMP_SYMM, TMP_NSYM)

                TMP_SYMM=-TMP_SYMM
                TMP_NSYM=-TMP_NSYM

                S_PHI_THETA2=S_PHI_THETA2+TMP_SYMM(:,1:2)*WN_phi%Wsr(I1,I2)

                S_TR=S_TR-TMP_NSYM(:,1)*WN_phi%Wsr(I1,I2)
                S_PR=S_PR+TMP_NSYM(:,2)*WN_phi%Wsr(I1,I2)

                S_RR=S_RR-TMP_SYMM(:,3)*WN_phi%Wsr(I1,I2)
            ENDDO
        ENDDO
        CALL STOP_TIMER(TC(3))

        CALL START_TIMER(TC(4))
        IF (Nphi /= 0) THEN
            DO I1=1, Ng_s
                TrigMult(I1,:,1)=WN_theta%Q_Sin_Theta_s(:,Ntheta_r)
                TrigMult(:,I1,2)=WN_theta%Q_Sin_Theta_s(:,Ntheta_s)
            ENDDO
            DO I2=1, Ng_r

                CALL INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(TF(1:2),TABLE,&
                    & WN_phi%G_delta_sin2(1,I2, Nphi+1), Ng_s,&
                    &WN_theta, Q_delta_sin, Q_delta_sin2, &
                    TrigMult, Ntheta_s, Ntheta_r, TMP_SYMM(:,1:2) )
                S_G_THETA_PHI=S_G_THETA_PHI+(TMP_SYMM(:,1)+TMP_SYMM(:, 2))*WN_phi%Ws(I2)


                CALL INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(TF(1:2),TABLE,&
                    & WN_phi%G_delta_sin2(2,I2, Nphi+1), Ng_s,&
                    &WN_theta, Q_delta_sin, Q_delta_sin2, &
                    TrigMult, Ntheta_s, Ntheta_r, TMP_SYMM(:,1:2))

                S_G_THETA_PHI=S_G_THETA_PHI-(TMP_SYMM(:,1)+TMP_SYMM(:, 2))*WN_phi%Ws(I2)
            ENDDO
        ENDIF

        CALL STOP_TIMER(TC(4))

        S_PHI_PHI=C_ZERO
        S_THETA_THETA=C_ZERO
        S_PHI_2=C_ZERO

        IF (Ntheta_s > Ntheta_r) THEN
            CALL  GET_ADDITION_TERMS_FOR_LAT_COMPONENTS(NR, TF, TABLE, dphi, Nphi, theta_s, theta_r,&
                &Ng_s,  Ntheta_s, Ntheta_r,  WN_theta, Q_delta_sin2,&
                &S_PHI_2, S_PHI_PHI, S_THETA_THETA) 


        ENDIF

        NN=(NR*(NR+1))/2


        RES(1:NN)=S_PHI_THETA2(:, 1)+S_PHI_2(:, 1)+S_PHI_PHI(:, 1)+S_THETA_THETA(:, 2)
        RES(NN+1:2*NN)=S_PHI_THETA2(:, 2)+S_PHI_2(:, 2)+S_PHI_PHI(:, 2)+S_THETA_THETA(:, 1)
        RES(2*NN+1:3*NN)=S_G_THETA_PHI
        RES(3*NN+1:4*NN)=S_RR
        RES(4*NN+1:4*NN+NR**2)=S_TR
        RES(4*NN+NR**2+1:)=S_PR


    ENDFUNCTION

    FUNCTION INTEGRATE_DOUBLE_THETA_MATCH(NR, TF, TABLE, Nphi,dphi, theta_s,&
            &Ng_s, Ng_r, Itheta_rs, WN_phi, WN_theta) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(1:5)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        INTEGER,INTENT(IN):: Itheta_rs
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta

        COMPLEX(DP)::RES(4*((NR*(NR+1))/2)+2*NR**2)

        REAL(DP) :: TrigMult(Ng_s, Ng_s, 2)
        REAL(DP) :: phi_s(2), phi_r(2), sin_delta_phi(2)
        INTEGER  :: I1, I2, NN
        COMPLEX(DP) ::S(2,2)
        COMPLEX(DP) :: TMP_SYMM(TF(1)%Nrr, 3), TMP_NSYM(TF(3)%Nrr, 2)
        COMPLEX(DP) :: S_PHI_THETA2((NR*(NR+1))/2, 2)
        COMPLEX(DP) ::  S_PHI_2((NR*(NR+1))/2, 2)
        COMPLEX(DP) :: S_THETA_THETA((NR*(NR+1))/2, 2)
        COMPLEX(DP) :: S_PHI_PHI((NR*(NR+1))/2,2)
        COMPLEX(DP) :: S_G_THETA_PHI( (NR*(NR+1))/2 )
        COMPLEX(DP) :: S_RR((NR*(NR+1))/2), S_TR(NR**2), S_PR(NR**2)
        REAL(DP) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)



        CALL START_TIMER(TC(2))
        RES=C_ZERO
        phi_s(1)=Nphi*dphi
        phi_s(2)=(Nphi+1)*dphi
        phi_r(1)=R_ZERO
        phi_r(2)=dphi
        RES=C_ZERO

        S=C_ZERO
        S_PHI_THETA2=C_ZERO
        TMP_SYMM=C_ZERO
        TMP_NSYM=C_ZERO

        S_G_THETA_PHI=C_ZERO
        S_RR=C_ZERO
        S_TR=C_ZERO
        S_PR=C_ZERO



        TrigMult(:,:,1)=WN_theta%M_Cos_Theta_s(:,:,Itheta_rs)*&
            WN_theta%M_Sin_Theta_r(:,:,Itheta_rs)

        TrigMult(:,:,2)=TrigMult(:,:,1)

        DO I2=1,Ng_r
            DO I1=1,Ng_r
                
                sin_delta_phi(1)=WN_phi%Q_delta_sin(I1, I2,Nphi+1)
                sin_delta_phi(2)=WN_phi%Q_delta_sin2(I1, I2,Nphi+1)

                CALL INTEGRATE_ALONG_THETA_THETA_MATCH_THETA(TF,TABLE,&
                    & sin_delta_phi,theta_s,  Ng_s,&
                    &WN_theta, TrigMult, Itheta_rs, TMP_SYMM, TMP_NSYM)
                TMP_SYMM=-TMP_SYMM
                TMP_NSYM=-TMP_NSYM

                S_PHI_THETA2=S_PHI_THETA2+TMP_SYMM(:,1:2)*WN_phi%Wsr(I1,I2)

                S_TR=S_TR-TMP_NSYM(:, 1)*WN_phi%Wsr(I1,I2)
                S_PR=S_PR+TMP_NSYM(:, 2)*WN_phi%Wsr(I1,I2)

                S_RR=S_RR-TMP_SYMM(:, 3)*WN_phi%Wsr(I1,I2)
            ENDDO
        ENDDO


        TrigMult(:,:,1)=WN_theta%M_Sin_Theta_r(:,:,Itheta_rs)
        TrigMult(:,:,2)=WN_theta%M_Sin_Theta_s(:,:,Itheta_rs)


        DO I2=1,Ng_r

            CALL INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS(TF,TABLE,&
                & WN_phi%G_delta_sin2(1,I2, Nphi+1), theta_s,  Ng_s,&
                &WN_theta, TrigMult, Itheta_rs, TMP_SYMM(:,1:2))

            S_G_THETA_PHI=S_G_THETA_PHI+(TMP_SYMM(:,1)+TMP_SYMM(:,2))*WN_phi%Ws(I2)

            CALL INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS(TF,TABLE,&
                & WN_phi%G_delta_sin2(2,I2, Nphi+1), theta_s,  Ng_s,&
                &WN_theta, TrigMult, Itheta_rs, TMP_SYMM(:,1:2))
            S_G_THETA_PHI=S_G_THETA_PHI-(TMP_SYMM(:,1)+TMP_SYMM(:,2))*WN_phi%Ws(I2)
        ENDDO

        S_PHI_PHI=C_ZERO
        S_THETA_THETA=C_ZERO
        S_PHI_2=C_ZERO

        Q_delta_sin2=C_ZERO
        CALL  GET_ADDITION_TERMS_FOR_LAT_COMPONENTS(NR, TF, TABLE, dphi, Nphi, theta_s, theta_s,&
            &Ng_s,  Itheta_rs, Itheta_rs,  WN_theta, Q_delta_sin2,&
            &S_PHI_2, S_PHI_PHI, S_THETA_THETA) 

        CALL STOP_TIMER(TC(2))


        NN=(NR*(NR+1))/2
        RES(1:NN)=S_PHI_THETA2(:, 1)+S_PHI_2(:, 1)+S_PHI_PHI(:, 1)+S_THETA_THETA(:, 2)
        RES(NN+1:2*NN)=S_PHI_THETA2(:, 2)+S_PHI_2(:, 2)+S_PHI_PHI(:, 2)+S_THETA_THETA(:, 1)
        RES(2*NN+1:3*NN)=S_G_THETA_PHI
        RES(3*NN+1:4*NN)=S_RR
        RES(4*NN+1:4*NN+NR**2)=S_TR
        RES(4*NN+NR**2+1:)=S_PR


    ENDFUNCTION

    FUNCTION INTEGRATE_DOUBLE_MATCH_NUMERICAL(NR, TF, TABLE, dphi,theta_s,theta_r,&
            &Ng_s, Ng_r, Itheta_rs,  WN_theta) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(1:5)
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        INTEGER,INTENT(IN):: Itheta_rs
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta

        COMPLEX(DP)::RES(4*((NR*(NR+1))/2)+2*NR**2)

        REAL(DP) :: X(Ng_r,Ng_r), W(Ng_r,Ng_r), Y(Ng_r,Ng_r)
        REAL(DP) :: phi_s(2)
        INTEGER  :: I1, I2, NN
        INTEGER  :: POLE_NS
        COMPLEX(DP) ::S(2,2)
        COMPLEX(DP) :: TMP_SYMM(TF(1)%Nrr, 3), TMP_NSYM(TF(3)%Nrr, 2)
        COMPLEX(DP) :: S_PHI_THETA2((NR*(NR+1))/2, 2)
        COMPLEX(DP) ::  S_PHI_2((NR*(NR+1))/2, 2)
        COMPLEX(DP) :: S_THETA_THETA((NR*(NR+1))/2, 2)
        COMPLEX(DP) :: S_PHI_PHI((NR*(NR+1))/2,2)
        COMPLEX(DP) :: S_RR((NR*(NR+1))/2), S_TR(NR**2)
        REAL(DP) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)

        CALL START_TIMER(TC(1))
        POLE_NS=-1
        Q_delta_sin2=R_ZERO


        RES=C_ZERO
        phi_s(1)=R_ZERO
        phi_s(2)=dphi
        RES=C_ZERO

        S=C_ZERO
        S_PHI_THETA2=C_ZERO
        TMP_SYMM=C_ZERO
        TMP_NSYM=C_ZERO

        S_RR=C_ZERO
        S_TR=C_ZERO


        CALL GET_GAUSS_WEIGHTS_NODES(&
            &R_ZERO,dphi,&
            &theta_r(1),theta_r(2),X,Y,W)

        DO I1=1,Ng_r
            DO I2=1,Ng_r

                CALL INTEGRATE_ALONG_PHI_THETA_FUNCTION(TF, TABLE,&
                    & X(I1,I2),Y(I1,I2),phi_s,theta_s,Ng_s, Ng_s,&
                    TMP_SYMM, TMP_NSYM)

                TMP_SYMM=-TMP_SYMM
                TMP_NSYM=-TMP_NSYM

                S_PHI_THETA2=S_PHI_THETA2+TMP_SYMM(:, 1:2)*SIN(Y(I1,I2))*W(I1,I2)

                S_TR=S_TR+TMP_NSYM(:, 1)*SIN(Y(I1,I2))*W(I1,I2)

                S_RR=S_RR-TMP_SYMM(:, 3)*SIN(Y(I1,I2))*W(I1,I2)
            ENDDO
        ENDDO

        CALL START_TIMER(TC(6))
        CALL  GET_ADDITION_TERMS_FOR_LAT_COMPONENTS(NR, TF, TABLE, dphi, 0, theta_s,theta_r,&
            &Ng_s,  Itheta_rs, Itheta_rs,  WN_theta, Q_delta_sin2,&
            &S_PHI_2, S_PHI_PHI, S_THETA_THETA) 

        CALL STOP_TIMER(TC(6))
        NN=(NR*(NR+1))/2
        RES(1:NN)=S_PHI_THETA2(:, 1)+S_PHI_2(:, 1)+S_PHI_PHI(:, 1)+S_THETA_THETA(:, 2)
        RES(NN+1:2*NN)=S_PHI_THETA2(:, 2)+S_PHI_2(:, 2)+S_PHI_PHI(:, 2)+S_THETA_THETA(:, 1)
        RES(2*NN+1:3*NN)=C_ZERO
        RES(3*NN+1:4*NN)=S_RR
        RES(4*NN+1:4*NN+NR**2)=S_TR
        RES(4*NN+NR**2+1:)=C_ZERO
        
        !PRINT*, Itheta_rs, RES(1), RES(2)
        CALL STOP_TIMER(TC(1))
    ENDFUNCTION

    SUBROUTINE GET_ADDITION_TERMS_FOR_LAT_COMPONENTS(NR, TF, TABLE, dphi,Nphi, theta_s,theta_r,&
            &Ng_s,  Itheta_s, Itheta_r,  WN_theta, Q_delta_sin2,&
            &S_PHI_2, S_PHI_PHI, S_THETA_THETA) 
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(1:5)
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_s
        INTEGER,INTENT(IN):: Nphi, Itheta_s, Itheta_r
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) :: Q_delta_sin2(WN_theta%Ng_s, WN_theta%Ng_s)
        COMPLEX(DP), INTENT(OUT) ::  S_PHI_2((NR*(NR+1))/2, 2)
        COMPLEX(DP), INTENT(OUT) :: S_THETA_THETA((NR*(NR+1))/2, 2)
        COMPLEX(DP), INTENT(OUT) :: S_PHI_PHI((NR*(NR+1))/2,2)

        REAL(DP) :: Theta(Ng_s), WT(Ng_s)
        REAL(DP) :: phi_s(2), phi_r(2)
        INTEGER  :: I1 
        INTEGER  :: POLE_NS
        COMPLEX(DP) :: TMP_SYMM(TF(1)%Nrr, 2)

        CALL START_TIMER(TC(5))
        POLE_NS=-1

        phi_s(1)=Nphi*dphi
        phi_s(2)=(Nphi+1)*dphi
        phi_r(1)=R_ZERO
        phi_r(2)=dphi

        TMP_SYMM=C_ZERO

        S_PHI_PHI=C_ZERO
        S_THETA_THETA=C_ZERO
        S_PHI_2=C_ZERO

        Theta=WN_theta%Thetas_s(:, Itheta_r)
        WT=WN_theta%Ws(:, Itheta_r)


        CALL INTEGRATE_ALONG_THETA_THETA_FUNCTION(TF(1:2),TABLE,&
            & phi_r, phi_s, theta_r, theta_s, Ng_s,&
            WN_theta,  Q_delta_sin2, &
            Itheta_r, Itheta_s, S_THETA_THETA)

        POLE_NS=-1

        IF (WN_theta%G_Sin_Theta_s(Itheta_s-1) <1d-7) POLE_NS=0
        IF (WN_theta%G_Sin_Theta_s(Itheta_s) <1d-7) POLE_NS=1

        IF (Nphi==0) THEN 
            CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                & phi_r, theta_s, theta_r, Ng_s, S_PHI_PHI)
        ELSE
            CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                & phi_r, theta_s, theta_r, Ng_s, S_PHI_PHI, phi_s)
        ENDIF

        S_PHI_2=C_ZERO
        IF ( POLE_NS == - 1) THEN 
            DO I1=1,Ng_s

                CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(TF(1:2),TABLE,&
                    & phi_r, theta_s, Theta(I1), Ng_s, TMP_SYMM(:,1:2), phi_s)
                S_PHI_2=S_PHI_2-TMP_SYMM(:,1:2)*WN_theta%Q_Cos_Theta_s(I1, Itheta_r)*WT(I1)

            ENDDO
        ELSE
            DO I1=1,Ng_s

                CALL INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(TF(1:2),TABLE,&
                    & phi_r, theta_s, Theta(I1),POLE_NS,  Ng_s, TMP_SYMM(:,1:2), phi_s)
                S_PHI_2=S_PHI_2-TMP_SYMM(:,1:2)*WN_theta%Q_Cos_Theta_s(I1, Itheta_r)*WT(I1)

            ENDDO
        ENDIF


        CALL STOP_TIMER(TC(5))


    ENDSUBROUTINE


    FUNCTION CALCULATE_G_COMPONENTS_SINGLE_NUMERICAL(NR, TF, TABLE, Nphi,dphi, theta_s, theta_r,&
            &Ng_s,Ng_r,Ntheta_s, Ntheta_r, WN_phi, WN_theta) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(RC_E_LP:)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta

        COMPLEX(DP)::RES(17*NR)

        REAL(DP) :: phi_s(2), phi_r
        COMPLEX(DP) :: G_E(TF(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR ),&
            G_H(TF(RC_H_LP)%Nrr, S2O_H_TT:S2O_H_RP)
        INTEGER :: N_E, N_H



        RES=C_ZERO
        phi_s(1)=Nphi*dphi
        phi_s(2)=(Nphi+1)*dphi
        phi_r=dphi/R_TWO
        CALL START_TIMER(TC(1))
        IF (Nphi>0 .OR. theta_r>theta_s(2) .OR. theta_r<theta_s(1)) THEN
            CALL INTEGRATE_EJ_AND_HJ_TENSORS(TF, TABLE, phi_r, theta_r, phi_s,&
                theta_s, Ng_s, Ng_s, G_E, G_H) 
            IF (Nphi<8 .AND. Ntheta_s==0) THEN

!                PRINT*, Nphi, theta_s, theta_r
!                PRINT*, Ng_s
                PRINT*, Nphi, "RE_TT" , G_E(1,S2O_E_TT), Ng_s
                PRINT*, Nphi, "RE_TP" , G_E(1,S2O_E_TP), Ng_s
                PRINT*, Nphi, "RE_PP" , G_E(1,S2O_E_PP), Ng_s
                PRINT*, Nphi, "RE_TR" , G_E(1,S2O_E_TR), Ng_s
                PRINT*, Nphi, "RE_RT" , G_E(1,S2O_E_RT), Ng_s
                PRINT*, Nphi, "RE_PR" , G_E(1,S2O_E_PR), Ng_s
                PRINT*, Nphi, "RE_RP" , G_E(1,S2O_E_RP), Ng_s

                PRINT*, Nphi, "RH_TT" , G_H(1,S2O_H_TT), Ng_s
                PRINT*, Nphi, "RH_TP" , G_H(1,S2O_H_TP), Ng_s
                PRINT*, Nphi, "RH_PP" , G_H(1,S2O_H_PP), Ng_s
                PRINT*, Nphi, "RH_TR" , G_H(1,S2O_H_TR), Ng_s
                PRINT*, Nphi, "RH_RT" , G_H(1,S2O_H_RT), Ng_s
                PRINT*, Nphi, "RH_PR" , G_H(1,S2O_H_PR), Ng_s
                PRINT*, Nphi, "RH_RP" , G_H(1,S2O_H_RP), Ng_s
            ENDIF
        ELSE
            CALL INTEGRATE_EJ_AND_HJ_TENSORS_AT_SINGULARITY(TF, TABLE, phi_r, theta_r, phi_s,&
                theta_s, Ng_s, Ng_s, G_E, G_H)
           PRINT*, Nphi, "RE_TT" , G_E(1,S2O_E_TT), Ng_s
           PRINT*, Nphi, "RE_TP" , G_E(1,S2O_E_TP), Ng_s
           PRINT*, Nphi, "RE_PP" , G_E(1,S2O_E_PP), Ng_s
           PRINT*, Nphi, "RE_TR" , G_E(1,S2O_E_TR), Ng_s
           PRINT*, Nphi, "RE_RT" , G_E(1,S2O_E_RT), Ng_s
           PRINT*, Nphi, "RE_PR" , G_E(1,S2O_E_PR), Ng_s
           PRINT*, Nphi, "RE_RP" , G_E(1,S2O_E_RP), Ng_s

           PRINT*, Nphi, "RH_TT" , G_H(1,S2O_H_TT), Ng_s
           PRINT*, Nphi, "RH_TP" , G_H(1,S2O_H_TP), Ng_s
           PRINT*, Nphi, "RH_PP" , G_H(1,S2O_H_PP), Ng_s
           PRINT*, Nphi, "RH_TR" , G_H(1,S2O_H_TR), Ng_s
           PRINT*, Nphi, "RH_RT" , G_H(1,S2O_H_RT), Ng_s
           PRINT*, Nphi, "RH_PR" , G_H(1,S2O_H_PR), Ng_s
           PRINT*, Nphi, "RH_RP" , G_H(1,S2O_H_RP), Ng_s

        ENDIF

        CALL STOP_TIMER(TC(1))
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

    FUNCTION CALCULATE_G_COMPONENTS_DOUBLE_SEMI_ANALYTICAL(NR, Icos,II, Nphi, Ntheta_s, Ntheta_r,&
            GRID, TF) RESULT(RES)
        INTEGER,INTENT(IN)::NR, Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        COMPLEX(DP)::RES(2*NR*(2*NR+1))
        COMPLEX(DP)::Gtt(TF(1)%Nrr, 3), Gpp(TF(1)%Nrr, 3), Grr(TF(1)%Nrr)
        COMPLEX(DP)::Gtr(TF(3)%Nrr), Gpr(TF(3)%Nrr)
        INTEGER :: I, NN

        Gtt=C_ZERO
        Gpp=C_ZERO
        RES=C_ZERO
        Gtr=C_ZERO
        Gpr=C_ZERO

        ASSOCIATE (SC_X=>GRID%SC_Theta_d(:,:,Ntheta_r),&  
                SC_Y=>GRID%SC_Theta_d(:,:,Ntheta_s),&
                SC_Z=>GRID%SC_Phi_d(:,:,Nphi),&
                S0_X=>GRID%Dtheta(Ntheta_r),&
                S0_Y=>GRID%Dtheta(Ntheta_s),&
                S0_Z=>GRID%dphi**2&
                &)
            !          IF (Ntheta_s >= Ntheta_r) THEN
            DO I=1, TF(1)%Nrr

                Gpp(I, 1)=CALCULATE_ANALYTICALLY_G_2(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(1)%G(2, I)%C(:,II,Icos))
                Gtt(I, 1)=CALCULATE_ANALYTICALLY_G_1(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(2)%G(1, I)%C(:,II,Icos))

                Gpp(I, 2)=CALCULATE_ANALYTICALLY_G_1(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(1)%G(1, I)%C(:,II,Icos))
                Gtt(I, 2)=CALCULATE_ANALYTICALLY_G_2(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(2)%G(2, I)%C(:,II,Icos)) 
            ENDDO
            !          ENDIF
            DO I=1, TF(1)%Nrr
                Gpp(I, 3)=CALCULATE_ANALYTICALLY_G_3(S0_X, S0_Y, S0_Z,& !! CHECK!
                    SC_X, SC_Y, SC_Z, TF(1)%G(3, I)%C(:,II,Icos))

                Gtt(I, 3)=CALCULATE_ANALYTICALLY_G_3(S0_Y, S0_X, S0_Z,&
                    SC_Y, SC_X, SC_Z, TF(2)%G(3, I)%C(:,II,Icos))

            ENDDO

            DO I=1, TF(3)%Nrr
                Gtr(I)=CALCULATE_ANALYTICALLY_G_5(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(3)%G(1,I)%C(:,II,Icos))

                Gpr(I)=-CALCULATE_ANALYTICALLY_G_6(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(3)%G(2,I)%C(:,II,Icos))
            ENDDO
            !            IF (Ntheta_s >= Ntheta_r) THEN
            DO I=1, TF(1)%Nrr
                Grr(I)=CALCULATE_ANALYTICALLY_G_7(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(4)%G(1, I)%C(:,II,Icos))

            ENDDO
            !            ENDIF
        ENDASSOCIATE

        NN=(NR*(NR+1))/2
        RES(1:NN)=Gtt(:,1)+Gpp(:,1)
        RES(NN+1:2*NN)=Gtt(:,2)+Gpp(:,2)

        RES(2*NN+1:3*NN)=Gtt(:,3)+Gpp(:,3)
        RES(3*NN+1:4*NN)=Grr

        RES(4*NN+1:4*NN+NR**2)=Gtr
        RES(4*NN+NR**2+1:)=Gpr
    ENDFUNCTION

    FUNCTION CALCULATE_G_COMPONENTS_SINGLE_SEMI_ANALYTICAL(NR, Icos,II, Nphi, Ntheta_s, Ntheta_r,&
            GRID, TF) RESULT(RES)
        INTEGER,INTENT(IN)::NR, Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        COMPLEX(DP)::RES(2*NR*(2*NR+1))
        COMPLEX(DP)::Gtt(TF(1)%Nrr, 3), Gpp(TF(1)%Nrr, 3), Grr(TF(1)%Nrr)
        COMPLEX(DP)::Gtr(TF(3)%Nrr), Gpr(TF(3)%Nrr)
        INTEGER :: I, NN
        RES=C_ZERO
    ENDFUNCTION
END MODULE  Double_Lateral_Integration_Module
