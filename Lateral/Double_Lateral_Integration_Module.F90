MODULE  Double_Lateral_Integration_Module
    USE PRECISION_CONTROL_MODULE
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

    INTERFACE CALCULATE_G_ELEMENT_DOUBLE
        MODULE PROCEDURE CALCULATE_G_ELEMENT_DOUBLE_SEMI_ANALYTICAL
        MODULE PROCEDURE CALCULATE_G_ELEMENT_DOUBLE_NUMERICAL
    ENDINTERFACE

    INTEGER, PUBLIC, PROTECTED :: COUNTER2(6)=0
    REAL(DP), PUBLIC, PROTECTED :: timers(6)=R_ZERO
    REAL(DP), PUBLIC, PROTECTED :: timers2(2)=R_ZERO


    TYPE( TIMER_COUNTER), PUBLIC, PROTECTED :: TC(180)
    PUBLIC :: INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE_MPI
CONTAINS





    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE_MPI(GRID, INT_GRID, TABLE, TF,&
            mpi, Ir_s, Ir_r,  G1_out, G2_out)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)::TF(:)
        TYPE(MPI_STATE_TYPE), INTENT(IN) :: mpi
        COMPLEX(DP), INTENT(INOUT) :: G1_out(:,:,:)
        COMPLEX(DP), INTENT(INOUT) :: G2_out(:,:,:,:)
        INTEGER, INTENT(IN) :: Ir_s, Ir_r


        COMPLEX(DP) ::G2(9), G2_1(8), G2_2(8)
        INTEGER(C_INT64_T), ALLOCATABLE::cells(:)
        COMPLEX(DP), ALLOCATABLE ::tensor_elems(:,:)
        INTEGER :: shifts(0: mpi%comm_size)
        INTEGER :: Iphi, Itheta_r,Itheta_s
        INTEGER :: I, J , KK, Ns1, Nr1,  I2, Ikind
        INTEGER :: NR
        NR=5
        IF (Ir_s /= Ir_r) NR=7
        
        DO Ikind=1, SIZE(TABLE%L_MAP%counters)-1
            CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
                 [0, Ikind], cells, shifts)
            IF (ALLOCATED(tensor_elems)) DEALLOCATE(tensor_elems)
            ALLOCATE(tensor_elems(9, LBOUND(cells, 1): UBOUND(cells, 1)))
            DO KK=LBOUND(cells, 1), UBOUND(cells, 1)
                CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                    Itheta_r, I2, J)
                
                Ns1=INT_GRID(J)%WN_theta%Ng_s
                Nr1=INT_GRID(J)%WN_phi%Ng_r

                G2_1(1:NR+1) = CALCULATE_G_ELEMENT_DOUBLE(&
                    &NR, TF,TABLE,Iphi-1,GRID%dphi,&
                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                    &Ns1,Nr1,&
                    Itheta_s-1, Itheta_r-1,&
                    INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                G2_2(1:NR+1) = CALCULATE_G_ELEMENT_DOUBLE(&
                    &NR, TF,TABLE,Iphi-1,GRID%dphi,&
                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                    &Ns1,Nr1,&
                    Itheta_r-1, Itheta_s-1,&
                    INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                G2(1:6)=G2_1(1:6)
                G2(7)=G2_2(E_TP)
                G2(8)=G2_2(E_TR)
                G2(9)=G2_2(E_PR)
                tensor_elems(:,KK)=G2
            ENDDO
            CALL PROCESS_OUTPUT_OF_INTEGRATION(GRID, TABLE, mpi, &
            & [0, Ikind], tensor_elems, shifts, Ir_s, Ir_r,  G1_out, G2_out)
        ENDDO

        CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi,&
            [1, -1], cells, shifts)

        IF (ALLOCATED(tensor_elems)) DEALLOCATE(tensor_elems)
            ALLOCATE(tensor_elems(9, LBOUND(cells, 1): UBOUND(cells, 1)))
        DO KK=LBOUND(cells,1), UBOUND(cells,1)
            CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                Itheta_r, I, J)
            G2_1(1:NR+1) = CALCULATE_G_ELEMENT_DOUBLE(NR, J, I, Iphi, Itheta_s, Itheta_r, &
                GRID, TF)
            G2_2(1:NR+1) = CALCULATE_G_ELEMENT_DOUBLE(NR, J, I, Iphi, Itheta_r, Itheta_s, &
                GRID, TF)

            G2(1:6)=G2_1(1:6)
            G2(7)=G2_2(E_TP)
            G2(8)=G2_2(E_TR)
            G2(9)=G2_2(E_PR)
            
                tensor_elems(:,KK)=G2
        ENDDO
        CALL PROCESS_OUTPUT_OF_INTEGRATION(GRID, TABLE, mpi, &
            & [1, - 1], tensor_elems, shifts, Ir_s, Ir_r,  G1_out, G2_out)

    ENDSUBROUTINE

    FUNCTION CALCULATE_G_ELEMENT_DOUBLE_NUMERICAL(NR, TF, TABLE, Nphi,dphi,theta_s,theta_r,&
            &Ng_s,Ng_r,Ntheta_s, Ntheta_r, WN_phi, WN_theta) RESULT(RES)
        INTEGER, INTENT(IN) :: NR
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        INTEGER,INTENT(IN):: Ntheta_s, Ntheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta

        COMPLEX(DP)::RES(NR+1)

        REAL(DP) :: X(Ng_r,Ng_r), W(Ng_r,Ng_r), Y(Ng_r,Ng_r)
        REAL(DP) :: Theta(Ng_s), WT(Ng_s)
        REAL(DP) :: TrigMult(Ng_s, Ng_s, 2)
        REAL(DP) :: Phi1(Ng_r, Ng_r), Phi2(Ng_r, Ng_r), WP(Ng_r, Ng_r)
        REAL(DP) :: Phi3(Ng_r), WP3(Ng_r)
        REAL(DP) :: phi_s(2), phi_r(2), sin_delta_phi(2)
        INTEGER  :: I1, I2
        INTEGER  :: POLE_NS
        COMPLEX(DP) ::S(2,2)
        COMPLEX(DP) :: TMP0(NR),  TMP2(2)
        COMPLEX(DP) :: S_PHI_THETA2(2)
        COMPLEX(DP) ::  S_PHI_2(2)
        COMPLEX(DP) :: S_THETA_THETA(2)
        COMPLEX(DP) :: S_PHI_PHI(2)
        COMPLEX(DP) :: S_G_THETA_PHI
        COMPLEX(DP) :: S_RR, S_TR, S_PR
        COMPLEX(DP) :: S_TR2, S_PR2

        REAL(DP)::time1
        POLE_NS=-1



        RES=C_ZERO
        phi_s(1)=Nphi*dphi
        phi_s(2)=(Nphi+1)*dphi
        phi_r(1)=R_ZERO
        phi_r(2)=dphi
        RES=C_ZERO

        S=C_ZERO
        S_PHI_THETA2=C_ZERO
        TMP2=C_ZERO

        S_G_THETA_PHI=C_ZERO
        S_RR=C_ZERO
        S_TR=C_ZERO
        S_PR=C_ZERO

        S_TR2=C_ZERO
        S_PR2=C_ZERO

        time1=GetTime()
        IF  (Ntheta_r/= Ntheta_s ) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(&
                &R_ZERO,dphi,&
                &phi_s(1),phi_s(2),Phi1,Phi2,WP)
            DO I1=1, Ng_s
                TrigMult(:,I1,1)=WN_theta%Q_Cos_Theta_s(:,Ntheta_s)*&
                    WN_theta%Q_Sin_Theta_s(I1, Ntheta_r)
            ENDDO

            TrigMult(:,:,2)=TrigMult(:,:,1)

            DO I1=1,Ng_r
                DO I2=1,Ng_r
                    sin_delta_phi(1)=SIN ((Phi1(I2,I1)-Phi2(I2,I1)))
                    sin_delta_phi(2)=(SIN ((Phi1(I2,I1)-Phi2(I2,I1))/R_TWO))**2

                    TMP0=-INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(NR, TF,TABLE,&
                        & sin_delta_phi, Ng_s,&
                        &WN_theta, TrigMult, Ntheta_s, Ntheta_r)
                    S_PHI_THETA2=S_PHI_THETA2+TMP0(1:2)*WP(I1,I2)

                    S_TR=S_TR+TMP0(3)*WP(I1,I2)
                    S_PR=S_PR+TMP0(4)*WP(I1,I2)

                    S_RR=S_RR-TMP0(5)*WP(I1,I2)
                    IF (NR==7) THEN
                        S_TR2=S_TR2+TMP0(6)*WP(I1,I2)
                        S_PR2=S_PR2+TMP0(7)*WP(I1,I2)
                    ENDIF
                ENDDO
            ENDDO

            IF (Nphi /= 0) THEN
                CALL GET_GAUSS_WEIGHTS_NODES(&
                    &phi_s(1), phi_s(2), Phi3, WP3)
                DO I1=1, Ng_s
                    TrigMult(I1,:,1)=WN_theta%Q_Sin_Theta_s(:,Ntheta_r)
                    TrigMult(:,I1,2)=WN_theta%Q_Sin_Theta_s(:,Ntheta_s)
                ENDDO
                DO I2=1, Ng_r
                    sin_delta_phi=SIN((phi_r(1)-Phi3(I2))/R_TWO)**2
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(TF,TABLE,&
                        & sin_delta_phi, Ng_s,&
                        &WN_theta, TrigMult, Ntheta_s, Ntheta_r)
                    S_G_THETA_PHI=S_G_THETA_PHI+(TMP0(1)+TMP0(2))*WP3(I2)

                    sin_delta_phi=SIN((phi_r(2)-Phi3(I2))/R_TWO)**2
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(TF,TABLE,&
                        & sin_delta_phi, Ng_s,&
                        &WN_theta, TrigMult, Ntheta_s, Ntheta_r)
                    S_G_THETA_PHI=S_G_THETA_PHI-(TMP0(1)+TMP0(2))*WP3(I2)
                ENDDO
            ENDIF
            
        ELSEIF (Nphi /= 0 ) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(&
                &R_ZERO,dphi,&
                &phi_s(1),phi_s(2),Phi1,Phi2,WP)

            TrigMult(:,:,1)=WN_theta%M_Cos_Theta_s(:,:,Ntheta_s)*&
                WN_theta%M_Sin_Theta_r(:,:,Ntheta_r)

            TrigMult(:,:,2)=TrigMult(:,:,1)
            DO I1=1,Ng_r
                DO I2=1,Ng_r
                    sin_delta_phi(1)=SIN ((Phi1(I2,I1)-Phi2(I2,I1)))
                    sin_delta_phi(2)=(SIN ((Phi1(I2,I1)-Phi2(I2,I1))/R_TWO))**2
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_MATCH_THETA(NR, TF,TABLE,&
                        & sin_delta_phi,theta_s,  Ng_s,&
                        &WN_theta, TrigMult, Ntheta_s)
                    S_PHI_THETA2=S_PHI_THETA2+TMP0(1:2)*WP(I1,I2)

                    S_TR=S_TR+TMP0(3)*WP(I1,I2)
                    S_PR=S_PR+TMP0(4)*WP(I1,I2)

                    S_RR=S_RR-TMP0(5)*WP(I1,I2)
                    IF (NR==7) THEN
                        S_TR2=S_TR2+TMP0(6)*WP(I1,I2)
                        S_PR2=S_PR2+TMP0(7)*WP(I1,I2)
                    ENDIF
                ENDDO
            ENDDO
            
            CALL GET_GAUSS_WEIGHTS_NODES(&
                &phi_s(1), phi_s(2), Phi3, WP3)

            TrigMult(:,:,1)=WN_theta%M_Sin_Theta_r(:,:,Ntheta_s)
            TrigMult(:,:,2)=WN_theta%M_Sin_Theta_s(:,:,Ntheta_s)


            DO I2=1,Ng_r
                sin_delta_phi=SIN((phi_r(1)-Phi3(I2))/R_TWO)**2
                TMP0=-INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS(TF,TABLE,&
                    & sin_delta_phi,theta_s,  Ng_s,&
                    &WN_theta, TrigMult, Ntheta_s)
                S_G_THETA_PHI=S_G_THETA_PHI+(TMP0(1)+TMP0(2))*WP3(I2)

                sin_delta_phi=SIN((phi_r(2)-Phi3(I2))/R_TWO)**2
                TMP0=-INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS(TF,TABLE,&
                    & sin_delta_phi,theta_s,  Ng_s,&
                    &WN_theta, TrigMult, Ntheta_s)
                S_G_THETA_PHI=S_G_THETA_PHI-(TMP0(1)+TMP0(2))*WP3(I2)
            ENDDO
        ELSE

            CALL GET_GAUSS_WEIGHTS_NODES(&
                &R_ZERO,dphi,&
                &theta_r(1),theta_r(2),X,Y,W)

            DO I1=1,Ng_r
                DO I2=1,Ng_r
                    TMP0=-INTEGRATE_ALONG_PHI_THETA_FUNCTION(NR, TF, TABLE,&
                        & X(I1,I2),Y(I1,I2),phi_s,theta_s,Ng_s, Ng_s)

                    S_PHI_THETA2=S_PHI_THETA2+TMP0(1:2)*SIN(Y(I1,I2))*W(I1,I2)

                    S_TR=S_TR-TMP0(3)*SIN(Y(I1,I2))*W(I1,I2)
                    S_PR=S_PR+TMP0(4)*W(I1,I2)
                    
                    S_RR=S_RR-TMP0(5)*SIN(Y(I1,I2))*W(I1,I2)
                    IF (NR==7) THEN
                        S_TR2=S_TR2-TMP0(6)*SIN(Y(I1,I2))*W(I1,I2)
                        S_PR2=S_PR2+TMP0(7)*W(I1,I2)
                    ENDIF
                ENDDO
            ENDDO
        ENDIF

        timers2(1)=timers2(1)+GetTime()-time1
        time1=GetTime()
        S_PHI_PHI=C_ZERO
        S_THETA_THETA=C_ZERO
        S_PHI_2=C_ZERO
        IF (Ntheta_s >= Ntheta_r) THEN
            Theta=WN_theta%Thetas_s(:, Ntheta_r)
            WT=WN_theta%Ws(:, Ntheta_r)

            S_THETA_THETA=INTEGRATE_ALONG_THETA_THETA_FUNCTION(TF(1:2),TABLE,&
                & phi_r, phi_s, theta_r, theta_s, Ng_s,&
                WN_theta, Ntheta_r, Ntheta_s)

            POLE_NS=-1
            IF (SIN(theta_s(1))<1d-7) POLE_NS=0
            IF (SIN(theta_s(2))<1d-7) POLE_NS=1


            IF (Ntheta_r==Ntheta_s .AND. Nphi==0 ) THEN
                S_PHI_PHI=INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                    & phi_r, theta_s, theta_r, Ng_s)
                S_PHI_2=C_ZERO

                IF (POLE_NS == - 1) THEN 
                    DO I1=1,Ng_s

                        TMP0(1:2)=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(TF(1:2),TABLE,&
                            & phi_r, theta_s, Theta(I1), Ng_s)
                        S_PHI_2=S_PHI_2+TMP0(1:2)*WN_theta%Q_Cos_Theta_s(I1, Ntheta_r)*WT(I1)

                    ENDDO
                ELSE
                    DO I1=1,Ng_s

                        TMP0(1:2)=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(TF(1:2),TABLE,&
                            & phi_r, theta_s, Theta(I1),POLE_NS, Ng_s)
                        S_PHI_2=S_PHI_2+TMP0(1:2)*WN_theta%Q_Cos_Theta_s(I1, Ntheta_r)*WT(I1)

                    ENDDO
                ENDIF
            ELSE
                IF (Nphi==0) THEN 
                    S_PHI_PHI=INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                        & phi_r, theta_s, theta_r, Ng_s)
                ELSE
                    S_PHI_PHI=INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                        & phi_r, theta_s, theta_r, Ng_s, phi_s)
                ENDIF

                S_PHI_2=C_ZERO
                IF ( POLE_NS == - 1) THEN 
                    DO I1=1,Ng_s

                        TMP0(1:2)=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(TF(1:2),TABLE,&
                            & phi_r, theta_s, Theta(I1), Ng_s, phi_s)
                        S_PHI_2=S_PHI_2+TMP0(1:2)*WN_theta%Q_Cos_Theta_s(I1, Ntheta_r)*WT(I1)

                    ENDDO
                ELSE
                    DO I1=1,Ng_s

                        TMP0(1:2)=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(TF(1:2),TABLE,&
                            & phi_r, theta_s, Theta(I1),POLE_NS,  Ng_s, phi_s)
                        S_PHI_2=S_PHI_2+TMP0(1:2)*WN_theta%Q_Cos_Theta_s(I1, Ntheta_r)*WT(I1)

                    ENDDO
                ENDIF
            ENDIF
        ENDIF
        timers2(2)=timers2(2)+GetTime()-time1

        RES(E_TT)=S_PHI_THETA2(1)+S_PHI_2(1)+S_PHI_PHI(1)+S_THETA_THETA(2)
        RES(E_PP)=S_PHI_THETA2(2)+S_PHI_PHI(2)+S_PHI_2(2)+S_THETA_THETA(1)

        RES(E_TP)=S_G_THETA_PHI

        RES(E_TR)=S_TR
        RES(E_PR)=S_PR
        
        RES(E_RR)=S_RR
        IF (NR==7) THEN
            RES(7)=S_TR2
            RES(8)=S_PR2
        ENDIF
    ENDFUNCTION



    FUNCTION CALCULATE_G_ELEMENT_DOUBLE_SEMI_ANALYTICAL(NR, Icos,II, Nphi, Ntheta_s, Ntheta_r,&
            GRID, TF) RESULT(G)
        INTEGER,INTENT(IN)::NR, Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        COMPLEX(DP)::G(NR+1)
        COMPLEX(DP)::Gtt(3), Gpp(3), Grr
        COMPLEX(DP)::Gtr, Gpr, Gtr2, Gpr2
        Gtt=C_ZERO
        Gpp=C_ZERO
        G=C_ZERO
        Gtr=C_ZERO
        Gpr=C_ZERO

        Gtr2=C_ZERO
        Gpr2=C_ZERO

        ASSOCIATE (SC_X=>GRID%SC_Theta_d(:,:,Ntheta_r),&  
                SC_Y=>GRID%SC_Theta_d(:,:,Ntheta_s),&
                SC_Z=>GRID%SC_Phi_d(:,:,Nphi),&
                S0_X=>GRID%Dtheta(Ntheta_r),&
                S0_Y=>GRID%Dtheta(Ntheta_s),&
                S0_Z=>GRID%dphi**2&
                &)
            Gpp(1)=CALCULATE_ANALYTICALLY_G_2(S0_X, S0_Y, S0_Z,&
                SC_X, SC_Y, SC_Z, TF(1)%G(2)%C(:,II,Icos))

            Gtt(1)=CALCULATE_ANALYTICALLY_G_1(S0_X, S0_Y, S0_Z,&
                SC_X, SC_Y, SC_Z, TF(2)%G(1)%C(:,II,Icos))

            Gpp(2)=CALCULATE_ANALYTICALLY_G_1(S0_X, S0_Y, S0_Z,&
                SC_X, SC_Y, SC_Z, TF(1)%G(1)%C(:,II,Icos))

            Gtt(2)=CALCULATE_ANALYTICALLY_G_2(S0_X, S0_Y, S0_Z,&
                SC_X, SC_Y, SC_Z, TF(2)%G(2)%C(:,II,Icos)) 


            Gpp(3)=-CALCULATE_ANALYTICALLY_G_3(S0_X, S0_Y, S0_Z,& !! CHECK!
                SC_X, SC_Y, SC_Z, TF(1)%G(3)%C(:,II,Icos))

            Gtt(3)=-CALCULATE_ANALYTICALLY_G_3(S0_Y, S0_X, S0_Z,&
                SC_Y, SC_X, SC_Z, TF(2)%G(3)%C(:,II,Icos))

            Gtr=-CALCULATE_ANALYTICALLY_G_5(S0_X, S0_Y, S0_Z,&
                SC_X, SC_Y, SC_Z, TF(3)%G(1)%C(:,II,Icos))

            Gpr=-CALCULATE_ANALYTICALLY_G_6(S0_X, S0_Y, S0_Z,&
                SC_X, SC_Y, SC_Z, TF(3)%G(2)%C(:,II,Icos))

            Grr=CALCULATE_ANALYTICALLY_G_7(S0_X, S0_Y, S0_Z,&
                SC_X, SC_Y, SC_Z, TF(4)%G(1)%C(:,II,Icos))

            IF (NR==7) THEN
                Gtr=-CALCULATE_ANALYTICALLY_G_5(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(5)%G(1)%C(:,II,Icos))

                Gpr=-CALCULATE_ANALYTICALLY_G_6(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(5)%G(2)%C(:,II,Icos))
            ENDIF
        ENDASSOCIATE
        G(E_TT)=Gtt(1)+Gpp(1)
        G(E_PP)=Gtt(2)+Gpp(2)
        G(E_TP)=Gtt(3)+Gpp(3)
        G(E_TR)=Gtr
        G(E_PR)=Gpr
        G(E_RR)=Grr
        IF (NR==7) THEN
            G(7)=Gtr2
            G(8)=Gpr2
        ENDIF
    ENDFUNCTION
END MODULE  Double_Lateral_Integration_Module
