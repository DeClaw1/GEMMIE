MODULE  Double_Lateral_Integration_Module
    !USE TABLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE LATERAL_INTEGRATION_UTILITIES
    USE ANALYTICAL_INTEGRATION_MODULE
    USE CALCULATE_BY_TABLE
    USE TABLE_FUNCTIONS
    USE TIMER_MODULE
    USE MAPPERS_MODULE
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
    PUBLIC :: INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE
    PUBLIC :: INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE_MPI
CONTAINS


#define use_symm

!#define old_mapper


#ifdef old_mapper
    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE(GRID, INT_GRID, TABLE, TF, G)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)::TF(:)
        COMPLEX(DP),INTENT(OUT)::G(6,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        COMPLEX(DP) ::G2(6)
        INTEGER::Iphi,Itheta_r,Itheta_s
        INTEGER::I, J , KK, Ns1, Nr1, Ip
        REAL(DP)::time1
        G=C_ZERO
        KK=0
        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1, GRID%Ntheta
                DO Itheta_s=1, GRID%Ntheta !Itheta_r
                    I=TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)
                    SELECT CASE (I)


                    CASE (:-1)
                        COUNTER2(SIZE(INT_GRID)+1)=COUNTER2(SIZE(INT_GRID)+1)+1
                        Ip=MODULO(COUNTER2(SIZE(INT_GRID)+1),SIZE(TC))+1
                        CALL START_TIMER(TC(Ip))
                        J=-I
                        time1=GetTime()
                        G2 = CALCULATE_G_ELEMENT_DOUBLE(J,2, Iphi, Itheta_s, Itheta_r,&
                            GRID, TF)
                        time1=GetTime()-time1
                        timers(SIZE(INT_GRID)+1)=timers(SIZE(INT_GRID)+1)+time1
                    CASE (0)
                        time1=GetTime()
                        J=CHOOSE_QUADRATURE_ORDER(TABLE%DIST(Itheta_s,Itheta_r,Iphi))
                        J=MIN(J, SIZE(INT_GRID))

                        COUNTER2(J)=COUNTER2(J)+1

                        Ip=MODULO(COUNTER2(J), SIZE(TC))+1
                        CALL START_TIMER(TC(Ip))
                        Ns1=INT_GRID(J)%WN_phi%Ng_s
                        Nr1=INT_GRID(J)%WN_phi%Ng_r

                        G2 = CALCULATE_G_ELEMENT_DOUBLE(&
                            &TF,TABLE,Iphi-1,GRID%dphi,&
                            &GRID%thetas(Itheta_s-1:Itheta_s),&
                            &GRID%thetas(Itheta_r-1:Itheta_r),&
                            &Ns1,Nr1,&
                            Itheta_s-1, Itheta_r-1,&
                            INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                        time1=GetTime()-time1
                        timers(J)=timers(J)+time1
                    CASE (1:)
                        time1=GetTime()
                        COUNTER2(SIZE(INT_GRID)+1)=COUNTER2(SIZE(INT_GRID)+1)+1
                        Ip=MODULO(COUNTER2(SIZE(INT_GRID)+1),SIZE(TC))+1
                        CALL START_TIMER(TC(Ip))
                        J=I
                        G2 = CALCULATE_G_ELEMENT_DOUBLE(J,1, Iphi, Itheta_s, Itheta_r,&
                            GRID, TF)
                        KK=KK+1
                        time1=GetTime()-time1
                        timers(SIZE(INT_GRID)+1)=timers(SIZE(INT_GRID)+1)+time1
                    ENDSELECT
                    G(:,Itheta_s,Itheta_r,Iphi)=G2
                    CALL STOP_TIMER(TC(Ip))
                ENDDO
            ENDDO
        ENDDO
#else
    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE(GRID, INT_GRID, TABLE, TF, G)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)::TF(:)
        COMPLEX(DP),INTENT(OUT)::G(6,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        COMPLEX(DP) ::G2(6)
        INTEGER::Iphi,Itheta_r,Itheta_s
        INTEGER::I, J , KK, Ns1, Nr1, Ip, I2(2)
        REAL(DP)::time1
        G=C_ZERO
        KK=0
        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1, GRID%Ntheta
                DO Itheta_s=1, GRID%Ntheta !Itheta_r
#ifdef naive
                    I2=TABLE%L_MAP%int_kind(:,Itheta_s,Itheta_r,Iphi)
#endif
                    SELECT CASE (I2(1))
                    CASE (0)
                        time1=GetTime()
                        J=I2(2)

                        COUNTER2(J)=COUNTER2(J)+1

                        Ip=MODULO(COUNTER2(J), SIZE(TC))+1
                        CALL START_TIMER(TC(Ip))
                        Ns1=INT_GRID(J)%WN_phi%Ng_s
                        Nr1=INT_GRID(J)%WN_phi%Ng_r

                        G2 = CALCULATE_G_ELEMENT_DOUBLE(&
                            &TF,TABLE,Iphi-1,GRID%dphi,&
                            &GRID%thetas(Itheta_s-1:Itheta_s),&
                            &GRID%thetas(Itheta_r-1:Itheta_r),&
                            &Ns1,Nr1,&
                            Itheta_s-1, Itheta_r-1,&
                            INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                        time1=GetTime()-time1
                        timers(J)=timers(J)+time1
                    CASE (1:2)
                        time1=GetTime()
                        COUNTER2(SIZE(INT_GRID)+1)=COUNTER2(SIZE(INT_GRID)+1)+1
                        Ip=MODULO(COUNTER2(SIZE(INT_GRID)+1),SIZE(TC))+1
                        CALL START_TIMER(TC(Ip))
                        J=I2(2)
                        G2 = CALCULATE_G_ELEMENT_DOUBLE(J, I2(1), Iphi, Itheta_s, Itheta_r,&
                            GRID, TF)
                        KK=KK+1
                        time1=GetTime()-time1
                        timers(SIZE(INT_GRID)+1)=timers(SIZE(INT_GRID)+1)+time1
                    CASE DEFAULT
                        STOP 42
                    ENDSELECT
                    G(:,Itheta_s,Itheta_r,Iphi)=G2
                    CALL STOP_TIMER(TC(Ip))
                ENDDO
            ENDDO
        ENDDO
#endif

#ifdef use_symm

        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1, GRID%Ntheta
                DO Itheta_s=1, Itheta_r-1 
                    G(1,Itheta_s,Itheta_r,Iphi)=G(1, Itheta_r, Itheta_s,Iphi)
                    G(2,Itheta_s,Itheta_r,Iphi)=G(2, Itheta_r, Itheta_s,Iphi)
                    G(6,Itheta_s,Itheta_r,Iphi)=G(6, Itheta_r, Itheta_s,Iphi)
                ENDDO
            ENDDO
        ENDDO

#endif
    ENDSUBROUTINE

    FUNCTION CHOOSE_QUADRATURE_ORDER(DIST) RESULT(RES)
        REAL(DP),INTENT(IN)::DIST
        INTEGER::RES
        REAL(DP), PARAMETER :: SWITCHES(0:5)=[-R_ONE, 0.01_DP, 0.036_DP,&
            0.08_DP, 0.14_DP, 2.0_DP]
!        RES=MINLOC(DIM(SWITCHES, DIST), 1, BACK=.TRUE.)
        RES=-10000
    ENDFUNCTION


    FUNCTION CHOOSE_QUADRATURE_ORDER2(Iphi, Itheta1, Itheta2, d) RESULT(RES)
        INTEGER, INTENT(IN):: Iphi, Itheta1, Itheta2
        REAL(DP),INTENT(IN)::d
        INTEGER :: RES
        RES=4
        IF (Iphi<=2 .AND. ABS(Itheta1-Itheta2)<=1) THEN
            RES=1
        ELSEIF (d<0.025) THEN
            RES=2
        ELSEIF (d<0.08) THEN
            RES=3 
        ENDIF

    ENDFUNCTION


    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE_MPI(GRID, INT_GRID, TABLE, TF, mpi_pos,  G)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)::TF(:)
        TYPE(MPI_POSITION_TYPE), INTENT(IN) :: mpi_pos
        COMPLEX(DP),INTENT(OUT)::G(6,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
#ifdef naive
        COMPLEX(DP) ::G2(6)
#else
        COMPLEX(DP) ::G2(9), G2_1(6), G2_2(6)
#endif
        INTEGER(C_INT64_T), ALLOCATABLE::cells(:)
        COMPLEX(DP), ALLOCATABLE ::tensor_elems(:,:)
        INTEGER :: shifts(0: mpi_pos%comm_size)
        INTEGER::Iphi, Itheta_r,Itheta_s
        INTEGER::I, J , KK, Ns1, Nr1, Ip, I2, Ikind
        REAL(DP)::time1
        G=C_ZERO
        DO Ikind=1, SIZE(TABLE%L_MAP%counters)-1
            CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi_pos,&
                 [0, Ikind], cells, shifts)
            IF (ALLOCATED(tensor_elems)) DEALLOCATE(tensor_elems)
#ifdef naive
            ALLOCATE(tensor_elems(6, LBOUND(cells, 1): UBOUND(cells, 1)))
#else
            ALLOCATE(tensor_elems(9, LBOUND(cells, 1): UBOUND(cells, 1)))
#endif
            DO KK=LBOUND(cells, 1), UBOUND(cells, 1)
                CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                    Itheta_r, I2, J)
                Ns1=INT_GRID(J)%WN_phi%Ng_s
                Nr1=INT_GRID(J)%WN_phi%Ng_r
#ifdef naive
                G2 = CALCULATE_G_ELEMENT_DOUBLE(&
                    &TF,TABLE,Iphi-1,GRID%dphi,&
                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                    &Ns1,Nr1,&
                    Itheta_s-1, Itheta_r-1,&
                    INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
#else
                G2_1 = CALCULATE_G_ELEMENT_DOUBLE(&
                    &TF,TABLE,Iphi-1,GRID%dphi,&
                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                    &Ns1,Nr1,&
                    Itheta_s-1, Itheta_r-1,&
                    INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                G2_2 = CALCULATE_G_ELEMENT_DOUBLE(&
                    &TF,TABLE,Iphi-1,GRID%dphi,&
                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                    &Ns1,Nr1,&
                    Itheta_r-1, Itheta_s-1,&
                    INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                G2(1:6)=G2_1
                G2(7:9)=G2_2(3:5)
#endif
                tensor_elems(:,KK)=G2
            ENDDO
            CALL PROCESS_OUTPUT_OF_INTEGRATION(GRID, TABLE, mpi_pos, &
            & [0, Ikind], tensor_elems, shifts, G )
        ENDDO

        CALL PREPARE_INPUT_FOR_INTEGRATION(GRID, TABLE, mpi_pos,&
            [1, -1], cells, shifts)

        IF (ALLOCATED(tensor_elems)) DEALLOCATE(tensor_elems)
#ifdef naive
            ALLOCATE(tensor_elems(6, LBOUND(cells, 1): UBOUND(cells, 1)))
#else
            ALLOCATE(tensor_elems(9, LBOUND(cells, 1): UBOUND(cells, 1)))
#endif
        DO KK=LBOUND(cells,1), UBOUND(cells,1)
            CALL UNPACK_GRID_COORDS(cells(KK), GRID, Iphi, Itheta_s,&
                Itheta_r, I, J)
#ifdef naive
            G2 = CALCULATE_G_ELEMENT_DOUBLE(J, I, Iphi, Itheta_s, Itheta_r,&
                GRID, TF)
#else
            G2_1 = CALCULATE_G_ELEMENT_DOUBLE(J, I, Iphi, Itheta_s, Itheta_r, &
                GRID, TF)
            G2_2 = CALCULATE_G_ELEMENT_DOUBLE(J, I, Iphi, Itheta_r, Itheta_s, &
                GRID, TF)

             G2(1:6)=G2_1
             G2(7:9)=G2_2(3:5)
#endif
                tensor_elems(:,KK)=G2
        ENDDO
        CALL PROCESS_OUTPUT_OF_INTEGRATION(GRID, TABLE, mpi_pos, &
        & [1, -1], tensor_elems, shifts, G )

#ifdef use_symm

        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1, GRID%Ntheta
                DO Itheta_s=1, Itheta_r-1 
                    G(1,Itheta_s,Itheta_r,Iphi)=G(1, Itheta_r, Itheta_s,Iphi)
                    G(2,Itheta_s,Itheta_r,Iphi)=G(2, Itheta_r, Itheta_s,Iphi)
                    G(6,Itheta_s,Itheta_r,Iphi)=G(6, Itheta_r, Itheta_s,Iphi)
                ENDDO
            ENDDO
        ENDDO

#endif
    ENDSUBROUTINE

    FUNCTION CALCULATE_G_ELEMENT_DOUBLE_NUMERICAL(TF, TABLE, Nphi,dphi,theta_s,theta_r,&
            &Ng_s,Ng_r,Ntheta_s, Ntheta_r, WN_phi, WN_theta) RESULT(RES)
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

        COMPLEX(DP)::RES(6)

        REAL(DP) :: X(Ng_r,Ng_r),W(Ng_r,Ng_r),Y(Ng_r,Ng_r)
        REAL(DP) :: Theta(Ng_s),WT(Ng_s)
        REAL(DP) :: TrigMult(Ng_s, Ng_s, 2)
        REAL(DP) :: Phi1(Ng_r, Ng_r), Phi2(Ng_r, Ng_r), WP(Ng_r, Ng_r)
        REAL(DP) :: Phi3(Ng_r), WP3(Ng_r)
        REAL(DP) :: phi_s(2), phi_r(2), sin_delta_phi(2)
        INTEGER  :: I1,I2
        INTEGER  ::   NS
        COMPLEX(DP) ::S(2,2)
        COMPLEX(DP) :: TMP0(5), TMP1(2), TMP2(2)
        COMPLEX(DP) :: S_PHI_THETA2(2)
        COMPLEX(DP) ::  S_PHI_2(2)
        COMPLEX(DP) :: S_THETA_THETA(2)
        COMPLEX(DP) :: S_PHI_PHI(2)
        COMPLEX(DP) :: S_G_THETA_PHI
        COMPLEX(DP) :: S_RR, S_TR, S_PR

        REAL(DP)::time1
        NS=-1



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
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(TF,TABLE,&
                        & sin_delta_phi,theta_s, theta_r, Ng_s,&
                        &WN_theta, TrigMult, Ntheta_s, Ntheta_r)
                    S_PHI_THETA2=S_PHI_THETA2+TMP0(1:2)*WP(I1,I2)

                    S_TR=S_TR+TMP0(3)*WP(I1,I2)
                    S_PR=S_PR+TMP0(4)*WP(I1,I2)

                    S_RR=S_RR-TMP0(5)*WP(I1,I2)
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
                        & sin_delta_phi,theta_s, theta_r, Ng_s,&
                        &WN_theta, TrigMult, Ntheta_s, Ntheta_r)
                    S_G_THETA_PHI=S_G_THETA_PHI+(TMP0(1)+TMP0(2))*WP3(I2)

                    sin_delta_phi=SIN((phi_r(2)-Phi3(I2))/R_TWO)**2
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(TF,TABLE,&
                        & sin_delta_phi,theta_s, theta_r, Ng_s,&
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
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_MATCH_THETA(TF,TABLE,&
                        & sin_delta_phi,theta_s,  Ng_s,&
                        &WN_theta, TrigMult, Ntheta_s)
                    S_PHI_THETA2=S_PHI_THETA2+TMP0(1:2)*WP(I1,I2)
                    S_TR=S_TR+TMP0(3)*WP(I1,I2)
                    S_PR=S_PR+TMP0(4)*WP(I1,I2)
                    S_RR=S_RR-TMP0(5)*WP(I1,I2)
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
                    TMP0=-INTEGRATE_ALONG_PHI_THETA_FUNCTION(TF, TABLE,&
                        & X(I1,I2),Y(I1,I2),phi_s,theta_s,Ng_s, Ng_s)

                    S_PHI_THETA2=S_PHI_THETA2+TMP0(1:2)*SIN(Y(I1,I2))*W(I1,I2)

                    S_TR=S_TR-TMP0(3)*SIN(Y(I1,I2))*W(I1,I2)
                    S_PR=S_PR+TMP0(4)*W(I1,I2)
                    
                    S_RR=S_RR-TMP0(5)*SIN(Y(I1,I2))*W(I1,I2)
                ENDDO
            ENDDO
        ENDIF

        timers2(1)=timers2(1)+GetTime()-time1
        time1=GetTime()
        S_PHI_PHI=C_ZERO
        S_THETA_THETA=C_ZERO
        S_PHI_2=C_ZERO
#ifdef use_symm
        IF (Ntheta_s >= Ntheta_r) THEN
#endif
            CALL GET_GAUSS_WEIGHTS_NODES(&
                &theta_r(1),theta_r(2),Theta,WT)

            S_THETA_THETA=INTEGRATE_ALONG_THETA_THETA_FUNCTION(TF(1:2),TABLE,&
                & phi_r, phi_s, theta_r, theta_s, Ng_s,&
                WN_theta, Ntheta_r, Ntheta_s)

            NS=-1
            IF (SIN(theta_s(1))<1d-7) NS=0
            IF (SIN(theta_s(2))<1d-7) NS=1


            IF (Ntheta_r==Ntheta_s .AND. Nphi==0 ) THEN
                S_PHI_PHI=INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                    & phi_r, theta_s, theta_r, Ng_s)
                S_PHI_2=C_ZERO

                IF (MINVAL(SIN(theta_s))>1d-7) THEN 
                    DO I1=1,Ng_s

                        TMP0(1:2)=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(TF(1:2),TABLE,&
                            & phi_r, theta_s, Theta(I1), Ng_s)
                        S_PHI_2=S_PHI_2+TMP0(1:2)*COS(Theta(I1))*WT(I1)

                    ENDDO
                ELSE
                    DO I1=1,Ng_s

                        TMP0(1:2)=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(TF(1:2),TABLE,&
                            & phi_r, theta_s, Theta(I1),NS, Ng_s)
                        S_PHI_2=S_PHI_2+TMP0(1:2)*COS(Theta(I1))*WT(I1)

                    ENDDO
                ENDIF
            ELSE
                S_PHI_PHI=INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                    & phi_r, theta_s, theta_r, Ng_s, phi_s)

                S_PHI_2=C_ZERO
                IF (MINVAL(SIN(theta_s))>1d-7) THEN 
                    DO I1=1,Ng_s

                        TMP0(1:2)=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(TF(1:2),TABLE,&
                            & phi_r, theta_s, Theta(I1), Ng_s, phi_s)
                        S_PHI_2=S_PHI_2+TMP0(1:2)*COS(Theta(I1))*WT(I1)

                    ENDDO
                ELSE
                    DO I1=1,Ng_s

                        TMP0(1:2)=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(TF(1:2),TABLE,&
                            & phi_r, theta_s, Theta(I1),NS,  Ng_s, phi_s)
                        S_PHI_2=S_PHI_2+TMP0(1:2)*COS(Theta(I1))*WT(I1)

                    ENDDO
                ENDIF
            ENDIF
#ifdef use_symm
        ENDIF
#endif
        timers2(2)=timers2(2)+GetTime()-time1

        RES(1)=S_PHI_THETA2(1)+S_PHI_2(1)+S_PHI_PHI(1)+S_THETA_THETA(2)
        RES(2)=S_PHI_THETA2(2)+S_PHI_PHI(2)+S_PHI_2(2)+S_THETA_THETA(1)

        RES(3)=S_G_THETA_PHI

        RES(4)=S_TR
        RES(5)=S_PR
        
        RES(6)=S_RR
    ENDFUNCTION

    FUNCTION CALCULATE_G_THETA_THETA_SINGLE_A2(Icos,II, Nphi, Ntheta_s, Ntheta_r,&
            GRID, TF) RESULT(G)
        INTEGER,INTENT(IN)::Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        COMPLEX(DP)::G
        COMPLEX(DP)::Gtt,Gpp
        ASSOCIATE (SC_X=>GRID%SC_Theta_s(:,:,Ntheta_r),&  
                SC_Y=>GRID%SC_Theta_d(:,:,Ntheta_s),&
                SC_Z=>GRID%SC_Phi_s(:,:,Nphi),&
                S0_X=>R_ONE,&
                S0_Y=>GRID%Dtheta(Ntheta_s),&
                S0_Z=>GRID%dphi&
                &)
            Gtt=CALCULATE_ANALYTICALLY_G_1(S0_X, S0_Y, S0_Z,&
                SC_X, SC_Y, SC_Z, TF(2)%G(1)%C(:,II,Icos)) 
            Gpp=CALCULATE_ANALYTICALLY_G_2(S0_X, S0_Y, S0_Z,&
                SC_X, SC_Y, SC_Z, TF(1)%G(2)%C(:,II,Icos))
        ENDASSOCIATE
        G=Gtt+Gpp
        G=G/GRID%SC_Theta_s(1,2,Ntheta_r)
    ENDFUNCTION


    FUNCTION CALCULATE_G_ELEMENT_DOUBLE_SEMI_ANALYTICAL(Icos,II, Nphi, Ntheta_s, Ntheta_r,&
            GRID, TF) RESULT(G)
        INTEGER,INTENT(IN)::Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        COMPLEX(DP)::G(6)
        COMPLEX(DP)::Gtt(3), Gpp(3), Grr
        COMPLEX(DP)::Gtr, Gpr
        Gtt=C_ZERO
        Gpp=C_ZERO
        G=C_ZERO
        Gtr=C_ZERO
        Gpr=C_ZERO

        !        PRINT*,II, Icos
        !        PRINT*, LBOUND(TF(1)%G(1)%C)
        !        PRINT*, UBOUND(TF(1)%G(1)%C)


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
        ENDASSOCIATE
        G(1:3)=Gtt+Gpp
        G(4)=Gtr
        G(5)=Gpr
        G(6)=Grr
!#define play
#ifdef play
        G(1)=Gtt(2)
        G(2)=Gpp(2)
#undef play
#endif
    ENDFUNCTION
END MODULE  Double_Lateral_Integration_Module
