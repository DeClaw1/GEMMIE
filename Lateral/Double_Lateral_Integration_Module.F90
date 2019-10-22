MODULE  Double_Lateral_Integration_Module
    !USE TABLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE LATERAL_INTEGRATION_UTILITIES
    USE ANALYTICAL_INTEGRATION_MODULE
    USE TABLE_FUNCTIONS
    USE TIMER_MODULE
    IMPLICIT NONE
    INTERFACE CALCULATE_G_THETA_THETA_SINGLE_A
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_SINGLE_A2
    ENDINTERFACE

    
    INTERFACE CALCULATE_G_THETA_THETA_SINGLE
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_SINGLE_NC
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_SINGLE_C
    ENDINTERFACE

    INTERFACE CALCULATE_G_ELEMENT_DOUBLE

        MODULE PROCEDURE CALCULATE_G_ELEMENT_DOUBLE_A
        MODULE PROCEDURE CALCULATE_G_ELEMENT_DOUBLE_NC
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_DOUBLE_C
    ENDINTERFACE

    INTEGER, PUBLIC, PROTECTED :: COUNTER2(6)=0
    REAL(DP), PUBLIC, PROTECTED :: timers(6)=R_ZERO
CONTAINS


!#define check_num2
    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_SINGLE2(GRID,INT_GRID,TABLE,TF,Ng_s,Ng_r,G)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)::TF(:)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        COMPLEX(DP),INTENT(OUT)::G(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        COMPLEX(DP)::tmp1,tmp2
        INTEGER::Iphi,Itheta_r,Itheta_s
        INTEGER::I,J,KK
        G=C_ZERO
        IF (ANY(INT_GRID(:)%WN_phi%Ng_r>1)) STOP "Wrong nodes number for single integration"
        IF (ANY(INT_GRID(:)%WN_theta%Ng_r>1)) STOP "Wrong nodes number for single integration"
!#define check_num2
        KK=0
        DO Iphi=20, 20! GRID%Nphi
            DO Itheta_r=45,45! GRID%Ntheta
                DO Itheta_s=45, 45! GRID%Ntheta
                    I=TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)
                    SELECT CASE (I)

                    CASE (:-1)
                        J=TABLE%Ny2+I+1
#ifdef check_num2
                        tmp1 = CALCULATE_G_THETA_THETA_SINGLE(&
                                &TF,TABLE,Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &Ng_s)

                        tmp2  = CALCULATE_G_THETA_THETA_SINGLE_A(J,2, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF)
                        PRINT*, Iphi, Itheta_r, Itheta_s, tmp1, tmp2,  ABS(tmp1/tmp2 - R_ONE)
                        PRINT*, "D -1"
                        G(Itheta_s,Itheta_r,Iphi)=tmp1
#else
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_SINGLE_A(J,2, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF)
                            KK=KK+1
#endif
                    CASE (0)
                        J=1
                        !J=J(TABLE%dist,...)
                        IF (Iphi==1 .AND. Itheta_r==Itheta_s) THEN
                            G(Itheta_s,Itheta_r,Iphi)= CALCULATE_G_THETA_THETA_SINGLE(&
                                    &TF,TABLE,Iphi-1,GRID%dphi,&
                                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                                    &Ng_s)
                        ELSE
#ifdef check_num2
                            tmp1 = CALCULATE_G_THETA_THETA_SINGLE(&
                                    &TF,TABLE,Iphi-1,GRID%dphi,&
                                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                                    &Ng_s)
                            tmp2 =  CALCULATE_G_THETA_THETA_SINGLE(&
                                    &TF,TABLE,Iphi-1, Itheta_s-1, Itheta_r-1,&
                                    INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                        !    PRINT*, Iphi, Itheta_r, Itheta_s, tmp1,  tmp2,  ABS(tmp1/tmp2-1)
                        !    PRINT*, "D 0"
                            G(Itheta_s,Itheta_r,Iphi) = tmp2

#else
                            G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_SINGLE(&
                                    &TF,TABLE,Iphi-1, Itheta_s-1, Itheta_r-1,&
                                    INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
#endif
                        ENDIF
                            KK=KK+1
                    CASE (1:)
                        J=TABLE%Ny1-I+1
#ifdef check_num2
                        tmp1 = CALCULATE_G_THETA_THETA_SINGLE(&
                                &TF,TABLE,Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &Ng_s)
                        tmp2  = CALCULATE_G_THETA_THETA_SINGLE_A(J,1, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF)
                        PRINT*, Iphi, Itheta_r, Itheta_s, tmp1, tmp2,  tmp1/tmp2
                        !    PRINT*,"TTT:", tmp1/TF(2)%F_cos1(1,J)*(TF(2)%Y1(J)-TF(2)%Y1(J-1)), tmp1/tmp2
                        PRINT*, "D + 1"
                        G(Itheta_s,Itheta_r,Iphi)=tmp1
#else
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_SINGLE_A(J,1, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF)
                            KK=KK+1
#endif
                    ENDSELECT
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE


    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE2(GRID,INT_GRID,TABLE,TF,Ng_s,Ng_r,G)
        TYPE(GRID_TRIGONOMETRY), INTENT(IN)::GRID
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)::TF(:)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        COMPLEX(DP),INTENT(OUT)::G(3,GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        COMPLEX(DP)::tmp1,tmp2
        COMPLEX(DP) ::G2(3)
        INTEGER::Iphi,Itheta_r,Itheta_s
        INTEGER::I,J,KK, Ns1, Nr1
        REAL(DP)::time1
        G=C_ZERO
        KK=0
#define testing
#ifndef testing
        DO Iphi=1,1,GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1, GRID%Ntheta
#else
                    DO Iphi=1,GRID%Nphi
                        DO Itheta_r=1,  GRID%Ntheta
                            DO Itheta_s=1, GRID%Ntheta !Itheta_r
#endif
                                I=TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)
                                SELECT CASE (I)

                                CASE (:-1)
                                    COUNTER2(6)=COUNTER2(6)+1
                                    J=TABLE%Ny2+I+1
                                    time1=GetTime()
                                    G2 = CALCULATE_G_ELEMENT_DOUBLE(J,2, Iphi, Itheta_s, Itheta_r,&
                                        GRID, TF)
                                    time1=GetTime()-time1
                                    timers(6)=timers(6)+time1
                                CASE (0)
                                    time1=GetTime()
                                    J=CHOOSE_QUADRATURE_ORDER(TABLE%DIST(Itheta_s,Itheta_r,Iphi))

                                    COUNTER2(J)=COUNTER2(J)+1
                                    !J=J(TABLE%dist,...)
#define no_cache
#ifndef no_cache
                                    IF (Iphi==1 .AND. Itheta_r==Itheta_s) THEN
#else

                                        Ns1=INT_GRID(J)%WN_phi%Ng_s
                                        Nr1=INT_GRID(J)%WN_phi%Ng_r

#endif
                                        G2 = CALCULATE_G_ELEMENT_DOUBLE(&
                                            &TF,TABLE,Iphi-1,GRID%dphi,&
                                            &GRID%thetas(Itheta_s-1:Itheta_s),&
                                            &GRID%thetas(Itheta_r-1:Itheta_r),&
                                            &Ns1,Nr1,&
                                            Itheta_s-1, Itheta_r-1,&
                                            INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)

#ifndef no_cache
                                    ELSE
                                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_DOUBLE(&
                                            &TF,TABLE,Iphi-1, Itheta_s-1, Itheta_r-1,&
                                            INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                                    ENDIF
#endif
                                    time1=GetTime()-time1
                                    timers(J)=timers(J)+time1
                                CASE (1:)
                                    time1=GetTime()
                                    COUNTER2(6)=COUNTER2(6)+1
                                    J=TABLE%Ny1-I+1
                                    G2 = CALCULATE_G_ELEMENT_DOUBLE(J,1, Iphi, Itheta_s, Itheta_r,&
                                        GRID, TF)
                                    KK=KK+1
                                    time1=GetTime()-time1
                                    timers(6)=timers(6)+time1
                                ENDSELECT
!                                PRINT '(4ES20.10E3)', G2
                                G(:,Itheta_s,Itheta_r,Iphi)=G2
!                               G(:,Itheta_r,Itheta_s,Iphi)=G2
                            ENDDO
                        ENDDO
                    ENDDO
                ENDSUBROUTINE

    FUNCTION CHOOSE_QUADRATURE_ORDER(DIST) RESULT(RES)
        REAL(DP),INTENT(IN)::DIST
        INTEGER::RES
        RES=5
        IF (DIST<0.14) RES=4
        IF (DIST<0.08) RES=3
        IF (DIST<0.036) RES=2
        IF (DIST<0.01) RES=1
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


    FUNCTION CALCULATE_G_THETA_THETA_SINGLE_NC(TF, TABLE, Nphi,dphi,theta_s,theta_r,&
                &Ng_s) RESULT(RES)
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_s
        COMPLEX(DP)::RES
        INTEGER::Iphi,Itheta
        COMPLEX(DP)::S(2),S1(2)
        REAL(DP)::phi_s(2)

        RES=C_ZERO
        phi_s(1)=Nphi*dphi
        phi_s(2)=(Nphi+1)*dphi

        RES=C_ZERO
        S=C_ZERO
        S1=C_ZERO
        S=INTEGRATE_ALONG_PHI_THETA_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                & dphi/R_TWO,SUM(theta_r)/R_TWO,phi_s,theta_s,Ng_s, Ng_s)

        S=INTEGRATE_ALONG_PHI_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                & dphi/R_TWO,SUM(theta_r)/R_TWO,phi_s,theta_s, Ng_s)-S

        S1=&
                &INTEGRATE_ALONG_THETA_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                & dphi/R_TWO,SUM(theta_r)/R_TWO,phi_s,theta_s,Ng_s)/SIN(SUM(theta_r)/R_TWO)

        RES=S1(2)+S(1)
    ENDFUNCTION

    FUNCTION CALCULATE_G_THETA_THETA_SINGLE_C(TF, TABLE, Nphi, Ntheta_s, Ntheta_r,&
                WN_phi,WN_theta ) RESULT(RES)
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        INTEGER,INTENT(IN)::Nphi, Ntheta_s, Ntheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP)::RES
        COMPLEX(DP)::S(2),S1(2)
        RES=C_ZERO
        S1=C_ZERO
        S=C_ZERO
        S=INTEGRATE_ALONG_PHI_THETA_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                & Nphi,Ntheta_r,Ntheta_s,1,1, WN_phi, WN_theta)

        S=INTEGRATE_ALONG_PHI_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                & Nphi, Ntheta_r, Ntheta_s, 1, 1, WN_phi,WN_theta)-S

        S1=&
                &INTEGRATE_ALONG_THETA_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                & Nphi, Ntheta_r, Ntheta_s, 1, 1, WN_phi, WN_theta)/&
                        WN_theta%Q_Sin_Theta_r(1,Ntheta_r)
        RES=S1(2)+S(1)
    ENDFUNCTION

    FUNCTION CALCULATE_G_ELEMENT_DOUBLE_NC(TF, TABLE, Nphi,dphi,theta_s,theta_r,&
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

        COMPLEX(DP)::RES(3)

        REAL(DP) :: X(Ng_r,Ng_r),W(Ng_r,Ng_r),Y(Ng_r,Ng_r)
        REAL(DP) :: Theta(Ng_s),WT(Ng_s)
        REAL(DP) :: TrigMult(Ng_s, Ng_s, 2)
        REAL(DP) :: Phi1(Ng_r, Ng_r), Phi2(Ng_r, Ng_r), WP(Ng_r, Ng_r)
        REAL(DP) :: Phi3(Ng_r), WP3(Ng_r)
        REAL(DP)::phi_s(2), phi_r(2), sin_delta_phi
        INTEGER::I1,I2
        INTEGER::I, NS
        COMPLEX(DP)::S(2,2),S1(2)
        COMPLEX(DP) :: TMP0(2), TMP1(2), TMP2(2), TMP(2)
        COMPLEX(DP) :: S_PHI_THETA2(2)
        COMPLEX(DP) :: S_PHI_1(2), S_PHI_2(2)
        COMPLEX(DP) :: S_THETA_THETA(2)
        COMPLEX(DP) :: S_PHI_PHI(2)
        COMPLEX(DP) :: S_G_THETA_PHI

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
                    sin_delta_phi=SIN ((Phi1(I2,I1)-Phi2(I2,I1))/R_TWO)
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_DERIV_NOT_MATCH(TF(1:2),TABLE,&
                            & sin_delta_phi,theta_s, theta_r, Ng_s,&
                            &WN_theta, TrigMult,1,1, Ntheta_s, Ntheta_r)
                    S_PHI_THETA2=S_PHI_THETA2+TMP0*WP(I1,I2)

                ENDDO
            ENDDO
            IF (Nphi /= 0) THEN
                CALL GET_GAUSS_WEIGHTS_NODES(&
                    &phi_s(1), phi_s(2), Phi3, WP3)
                    DO I1=1, Ng_s
                        TrigMult(I1,:,1)=WN_theta%Q_Sin_Theta_s(:,Ntheta_r)
                        TrigMult(:,I1,2)=WN_theta%Q_Sin_Theta_s(:,Ntheta_s)
                    ENDDO
                    DO I2=1,Ng_r
                        sin_delta_phi=SIN((phi_r(1)-Phi3(I2))/R_TWO)
                        TMP0=-INTEGRATE_ALONG_THETA_THETA_DERIV_NOT_MATCH(TF(1:2),TABLE,&
                                & sin_delta_phi,theta_s, theta_r, Ng_s,&
                                &WN_theta, TrigMult,1,2, Ntheta_s, Ntheta_r)
                        S_G_THETA_PHI=S_G_THETA_PHI+(TMP0(1)+TMP0(2))*WP3(I2)

                        sin_delta_phi=SIN((phi_r(2)-Phi3(I2))/R_TWO)
                        TMP0=-INTEGRATE_ALONG_THETA_THETA_DERIV_NOT_MATCH(TF(1:2),TABLE,&
                                & sin_delta_phi,theta_s, theta_r, Ng_s,&
                                &WN_theta, TrigMult,1,2, Ntheta_s, Ntheta_r)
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
                    sin_delta_phi=SIN ((Phi1(I2,I1)-Phi2(I2,I1))/R_TWO)
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_DERIV_MATCH_THETA(TF(1:2),TABLE,&
                        & sin_delta_phi,theta_s, theta_r, Ng_s,&
                        &WN_theta, TrigMult,1,1,  Ntheta_s, Ntheta_r)
                    S_PHI_THETA2=S_PHI_THETA2+TMP0*WP(I1,I2)

                ENDDO
            ENDDO
            CALL GET_GAUSS_WEIGHTS_NODES(&
                &phi_s(1), phi_s(2), Phi3, WP3)

                TrigMult(:,:,1)=WN_theta%M_Sin_Theta_r(:,:,Ntheta_s)
                TrigMult(:,:,2)=WN_theta%M_Sin_Theta_s(:,:,Ntheta_s)


                DO I2=1,Ng_r
                    sin_delta_phi=SIN((phi_r(1)-Phi3(I2))/R_TWO)
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_DERIV_MATCH_THETA(TF(1:2),TABLE,&
                            & sin_delta_phi,theta_s, theta_r, Ng_s,&
                            &WN_theta, TrigMult,1,2, Ntheta_s, Ntheta_r)
                    S_G_THETA_PHI=S_G_THETA_PHI+(TMP0(1)+TMP0(2))*WP3(I2)

                    sin_delta_phi=SIN((phi_r(2)-Phi3(I2))/R_TWO)
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_DERIV_MATCH_THETA(TF(1:2),TABLE,&
                            & sin_delta_phi,theta_s, theta_r, Ng_s,&
                            &WN_theta, TrigMult,1,2, Ntheta_s, Ntheta_r)
                    S_G_THETA_PHI=S_G_THETA_PHI-(TMP0(1)+TMP0(2))*WP3(I2)
               ENDDO
        ELSE

            CALL GET_GAUSS_WEIGHTS_NODES(&
                &R_ZERO,dphi,&
                &theta_r(1),theta_r(2),X,Y,W)

            DO I1=1,Ng_r
                DO I2=1,Ng_r
                    !TMP0=-INTEGRATE_ALONG_PHI_THETA_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                    TMP0=-INTEGRATE_ALONG_PHI_THETA_FUNCTION(TF(1:2),TABLE,&
                        & X(I1,I2),Y(I1,I2),phi_s,theta_s,Ng_s, Ng_s)

                    S_PHI_THETA2=S_PHI_THETA2+TMP0*SIN(Y(I1,I2))*W(I1,I2)

                ENDDO
            ENDDO
        ENDIF



        CALL GET_GAUSS_WEIGHTS_NODES(&
            &theta_r(1),theta_r(2),Theta,WT)

         S_THETA_THETA=INTEGRATE_ALONG_THETA_THETA_FUNCTION(TF(1:2),TABLE,&
            & phi_r, phi_s, theta_r, theta_s, Ng_s,&
            WN_theta, Ntheta_r, Ntheta_s)

        NS=-1
        IF (SIN(theta_s(1))<1d-7) NS=0
        IF (SIN(theta_s(2))<1d-7) NS=1


        IF (ALL(theta_s==theta_r) .AND. Nphi==0 ) THEN
            S_PHI_PHI=INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                & phi_r, theta_s, theta_r, Ng_s)
            S_PHI_2=C_ZERO

            IF (MINVAL(SIN(theta_s))>1d-7) THEN 
                DO I1=1,Ng_s

                    TMP0=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(TF(1:2),TABLE,&
                        & phi_r, theta_s, Theta(I1), Ng_s)
                    S_PHI_2=S_PHI_2+TMP0*COS(Theta(I1))*WT(I1)

                ENDDO
            ELSE
                DO I1=1,Ng_s

                    TMP0=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(TF(1:2),TABLE,&
                        & phi_r, theta_s, Theta(I1),NS, Ng_s)
                    S_PHI_2=S_PHI_2+TMP0*COS(Theta(I1))*WT(I1)

                ENDDO
            ENDIF
        ELSE
            S_PHI_PHI=INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                & phi_r, theta_s, theta_r, Ng_s, phi_s)

            S_PHI_2=C_ZERO
            IF (MINVAL(SIN(theta_s))>1d-7) THEN 
                DO I1=1,Ng_s

                    TMP0=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(TF(1:2),TABLE,&
                        & phi_r, theta_s, Theta(I1), Ng_s, phi_s)
                    S_PHI_2=S_PHI_2+TMP0*COS(Theta(I1))*WT(I1)

                ENDDO
            ELSE
                DO I1=1,Ng_s

                    TMP0=-INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(TF(1:2),TABLE,&
                        & phi_r, theta_s, Theta(I1),NS,  Ng_s, phi_s)
                    S_PHI_2=S_PHI_2+TMP0*COS(Theta(I1))*WT(I1)

                ENDDO
            ENDIF
        ENDIF

        TMP1(1)=S_PHI_THETA2(1)+S_PHI_PHI(1)+S_PHI_2(1)+S_THETA_THETA(2)
        TMP1(2)=S_PHI_THETA2(2)+S_PHI_PHI(2)+S_PHI_2(2)+S_THETA_THETA(1)


        RES(1)=S_PHI_THETA2(1)+S_PHI_PHI(1)+S_PHI_2(1)+S_THETA_THETA(2)
        RES(2)=S_PHI_THETA2(2)+S_PHI_PHI(2)+S_PHI_2(2)+S_THETA_THETA(1)
        RES(3)=S_G_THETA_PHI
!        PRINT '(4ES20.10E3)', TMP1
    ENDFUNCTION

    FUNCTION CALCULATE_G_THETA_THETA_DOUBLE_C(TF, TABLE, Nphi, Ntheta_s, Ntheta_r,&
                WN_phi,WN_theta) RESULT(RES)
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        INTEGER,INTENT(IN)::Nphi, Ntheta_s, Ntheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP)::RES
        INTEGER::Iphi,Itheta
        COMPLEX(DP)::S(2),S1(2),S3
        RES=C_ZERO
        DO Iphi=1,WN_phi%Ng_r
            S3=C_ZERO
            DO Itheta=1,WN_theta%Ng_r
                S=C_ZERO

                S1=C_ZERO

                S=INTEGRATE_ALONG_PHI_THETA_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                        & Nphi,Ntheta_r,Ntheta_s,Iphi,Itheta,WN_phi,WN_theta)

                S=INTEGRATE_ALONG_PHI_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                        & Nphi,Ntheta_r,Ntheta_s,Iphi,Itheta,WN_phi,WN_theta)-S

                S=S*WN_theta%Q_Sin_Theta_r(Itheta,Ntheta_r)
                S1=&
                &INTEGRATE_ALONG_THETA_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                & Nphi, Ntheta_r, Ntheta_s, Iphi, Itheta, WN_phi, WN_theta)
                S3=S3+(S1(2)+S(1))*WN_theta%Wr(Itheta,Ntheta_r)
            ENDDO
            RES=RES+S3*WN_phi%Wr(Iphi)
        ENDDO
    ENDFUNCTION


    FUNCTION CALCULATE_G_THETA_THETA_SINGLE_A2(Icos,II, Nphi, Ntheta_s, Ntheta_r,&
                GRID, TF) RESULT(G)
        INTEGER,INTENT(IN)::Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        COMPLEX(DP)::G
        COMPLEX(DP)::Gtt,Gpp
        INTEGER::I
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

    
    FUNCTION CALCULATE_G_ELEMENT_DOUBLE_A(Icos,II, Nphi, Ntheta_s, Ntheta_r,&
                GRID, TF) RESULT(G)
        INTEGER,INTENT(IN)::Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        COMPLEX(DP)::G(3)
        COMPLEX(DP)::Gtt(3), Gpp(3)
        Gtt=C_ZERO
        Gpp=C_ZERO
        G=C_ZERO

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
        ENDASSOCIATE
        G=Gtt+Gpp
!#define play
#ifdef play
        G(1)=Gtt(2)
        G(2)=Gpp(2)
#undef play
#endif
    ENDFUNCTION
END MODULE  Double_Lateral_Integration_Module
