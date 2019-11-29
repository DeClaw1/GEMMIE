MODULE  CALCULATE_BY_TABLE
    USE TABLE_FUNCTIONS
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE EXPAND_GREEN_SCALARS_MODULE
    USE Lateral_Integration_Utilities
    USE LOGGER_MODULE
    USE INTEGRATION_TRICKS
    USE MPI_UTILITIES_MODULE
    USE TIMER_MODULE
    IMPLICIT NONE

    PRIVATE
#define calc_by_monoms
    INTERFACE INTEGRATE_ALONG_PHI_PHI_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC2
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_THETA_THETA_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_C2
    ENDINTERFACE

    INTERFACE GET_INTERVAL_INDEX_NEW
        MODULE PROCEDURE GET_POSITION_3
    ENDINTERFACE

    

    REAL(DP), PUBLIC, PROTECTED ::min_x(6)=10

    REAL(DP), PUBLIC, PROTECTED :: timer(10)=0
    INTEGER, PUBLIC, PROTECTED :: N_FUNC=0


    PUBLIC :: INTEGRATE_ALONG_PHI_PHI_FUNCTION      
    PUBLIC :: INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE
    PUBLIC :: INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE

    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_FUNCTION



    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_NOT_MATCH
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_MATCH_THETA
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS

    PUBLIC :: INTEGRATE_ALONG_PHI_THETA_FUNCTION

CONTAINS
    FUNCTION INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC2(FT,TABLE,phi_s,&
            &theta_s, theta_r,Kphi, phi_r) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP), INTENT(IN)::phi_s(2), theta_s(0:1), theta_r(0:1)
        INTEGER, INTENT(IN)::Kphi
        REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi,0:1,0:1)
        COMPLEX(DP)::F(Kphi,0:1,0:1,SIZE(FT))
        COMPLEX(DP)::F0(Kphi,SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT))
        INTEGER :: II(Kphi,0:1,0:1)
        INTEGER :: It1,It2,K, Ip
        REAL(DP) ::phi_tmp(2), ALPHA(0:1,0:1)
        RES=C_ZERO
        S=C_ZERO
        IF ( .NOT. PRESENT(phi_r)) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                PhiNs, PhiNr, W)
            phi_tmp=phi_s

        ELSEIF( ALL(phi_r==phi_s)) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                PhiNs, PhiNr, W)
            phi_tmp=phi_s
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2), phi_r(1),&
                phi_r(2), PhiNs, PhiNr, W)
            phi_tmp=phi_r
        ENDIF


        DO Ip=1, Kphi
            DO It1=0,1
                DO It2=0,1
                    a(:,It2,It1)=GET_ANGLE_SIN_HALF(theta_s(It2),theta_r(It1),&
                        PhiNs(:,Ip),PhiNr(:,Ip))
                    IF ( .NOT. (NEAR_POLE(theta_s(It2)) .AND. NEAR_POLE(theta_r(It1))) ) THEN
                        II(:,It2,It1)=GET_INTERVAL_INDEX_NEW(a(:,It2,It1),TABLE)
                        min_x(2)=MIN(min_x(2), MINVAL(a(:,It2,It1)))
                    ELSE
                        II(:,It2,It1)=0
                    ENDIF
                    IF ( .NOT. (NEAR_POLE(theta_s(It2)) .OR. NEAR_POLE(theta_r(It1))) ) THEN
                        ALPHA(It2,It1)=SIN (ABS((theta_s(It2)-theta_r(It1)))/R_TWO)/&
                            SQRT(SIN(theta_s(It2))*SIN(theta_r(It1)))
                    ELSE
                        ALPHA(It2,It1)=-R_ONE
                    ENDIF
                ENDDO
            ENDDO


            F=C_ZERO
            DO K=1, 2
                DO It1=0,1
                    DO It2=0,1
                        IF ( .NOT. (NEAR_POLE(theta_s(It2)) .AND. NEAR_POLE(theta_r(It1))) ) THEN

!                        IF (theta_s(It2)/=0 .OR. theta_r(It1)/=0 ) THEN
                            F(:, It2, It1, K)=CALCULATE_FUNC_BY_TABLE_3(II(:,It2, It1),&
                                a(:,It2, It1), FT(K), TABLE)
                            IF (K==1) THEN
                                F(:, It2, It1, K)=&
                                    F(:, It2, It1, K)+FT(1)%CORR_MULT*&
                                    &LOG_CORR_SIN(PhiNs(:,Ip), PhiNr(:,Ip), ALPHA(It2,It1))
                            ENDIF
                        ELSE
                            F(:, It2, It1, K)=C_ZERO
                        ENDIF
                    ENDDO
                ENDDO

            ENDDO


            DO K=1, 2

                F0(:,K)=  F(:,0,0,K)*SIN(theta_s(0))*SIN(theta_r(0))&
                    +F(:,1,1,K)*SIN(theta_s(1))*SIN(theta_r(1))&
                    -F(:,1,0,K)*SIN(theta_s(1))*SIN(theta_r(0))&
                    -F(:,0,1,K)*SIN(theta_s(0))*SIN(theta_r(1))

                S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))
            ENDDO

        ENDDO
        RES=S
        IF (ALPHA(0,0)> -1 ) THEN 
            RES(1)=RES(1)-FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(0,0))&
                *SIN(theta_s(0))*SIN(theta_r(0))
        ENDIF
        IF (ALPHA(1,1)> -1 ) THEN 
            RES(1)=RES(1)-FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(1,1))&
                *SIN(theta_s(1))*SIN(theta_r(1))
        ENDIF

        IF (ALPHA(1,0)> -1 ) THEN 
            RES(1)=RES(1)+FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(1,0))&
                *SIN(theta_s(1))*SIN(theta_r(0))
        ENDIF
        IF (ALPHA(0,1)> -1 ) THEN 
            RES(1)=RES(1)+FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(0,1))&
                *SIN(theta_s(0))*SIN(theta_r(1))
        ENDIF
    ENDFUNCTION

    ELEMENTAL FUNCTION NEAR_POLE(X) RESULT(RES)
        REAL(DP), INTENT(IN)::X
        LOGICAL::RES
        RES=.TRUE.
        IF (ABS(X)< POLE_THRESHOLD) RETURN
        IF (ABS(X - PI) < POLE_THRESHOLD) RETURN
        RES=.FALSE.
    ENDFUNCTION


    FUNCTION INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(FT,TABLE,phi_s,&
            &theta_s, theta_r, NS, Kphi, phi_r) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP), INTENT(IN) :: phi_s(2), theta_s(0:1), theta_r
        INTEGER, INTENT(IN) :: NS
        INTEGER, INTENT(IN) :: Kphi
        REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi,0:1)
        COMPLEX(DP)::F(Kphi,0:1,SIZE(FT))
        COMPLEX(DP)::F0(Kphi,SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT))
        INTEGER :: II(Kphi,0:1)
        INTEGER :: It1,K, Ip
        REAL(DP) ::phi_tmp(2), ALPHA(0:1)
        RES=C_ZERO
        S=C_ZERO
        IF ( .NOT. PRESENT(phi_r)) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                PhiNs, PhiNr, W)
            phi_tmp=phi_s
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2), phi_r(1),&
                phi_r(2), PhiNs, PhiNr, W)
            phi_tmp=phi_r
        ENDIF
        ALPHA=-R_ONE
        DO Ip=1, Kphi
            DO It1=0,1
                a(:,It1)=GET_ANGLE_SIN_HALF(theta_s(It1),theta_r,&
                    PhiNs(:,Ip),PhiNr(:,Ip))
            ENDDO
            II(:,1-NS)=GET_INTERVAL_INDEX_NEW(a(:,1-NS),TABLE)
            II(:,NS)=0
            min_x(3)=MIN(min_x(3), MINVAL(a(:,1-NS)))
            ALPHA(1-NS)=SIN (ABS((theta_s(1-NS)-theta_r))/R_TWO)/&
                SQRT(SIN(theta_s(1-NS))*SIN(theta_r))


            F=C_ZERO
            DO K=1, 2
                F(:, 1-NS, K)=CALCULATE_FUNC_BY_TABLE_3(II(:, 1-NS),&
                    a(:, 1-NS), FT(K), TABLE)
                IF (K==1) THEN

                    F(:, 1-NS, K)=&
                        F(:,  1-NS, K)+FT(1)%CORR_MULT*&
                        &LOG_CORR_SIN(PhiNs(:,Ip), PhiNr(:,Ip), ALPHA(1-NS))
                ENDIF
            ENDDO

            DO K=1, 2
                F(:,  NS, K)=C_ZERO
            ENDDO

            DO K=1, 2

                F0(:,K)=  F(:,1,K)*SIN(theta_s(1))&
                    -F(:,0,K)*SIN(theta_s(0))

                S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))
            ENDDO

        ENDDO
        RES=S
        IF (ALPHA(0)> -1 ) THEN 
            RES(1)=RES(1)+FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(0))&
                *SIN(theta_s(0))
        ENDIF
        IF (ALPHA(1)> -1 ) THEN 
            RES(1)=RES(1)-FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(1))&
                *SIN(theta_s(1))
        ENDIF

    ENDFUNCTION


    FUNCTION INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(FT,TABLE,phi_s,&
            &theta_s, theta_r,Kphi, phi_r) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP), INTENT(IN)::phi_s(2), theta_s(0:1), theta_r
        INTEGER, INTENT(IN)::Kphi
        REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi,0:1)
        COMPLEX(DP)::F(Kphi,0:1,SIZE(FT))
        COMPLEX(DP)::F0(Kphi,SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT))
        INTEGER :: II(Kphi,0:1)
        INTEGER :: It1, K, Ip
        REAL(DP) ::phi_tmp(2), ALPHA(0:1)
        RES=C_ZERO
        S=C_ZERO
        !    time1=GetTime()
        IF ( .NOT. PRESENT(phi_r)) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                PhiNs, PhiNr, W)
            phi_tmp=phi_s
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2), phi_r(1),&
                phi_r(2), PhiNs, PhiNr, W)
            phi_tmp=phi_r
        ENDIF

        DO Ip=1, Kphi
            !       time1(1)=GetTime()
            DO It1=0,1
                a(:,It1)=GET_ANGLE_SIN_HALF(theta_s(It1),theta_r,&   !1.6
                    PhiNs(:,Ip),PhiNr(:,Ip))

                ALPHA(It1)=SIN (ABS((theta_s(It1)-theta_r))/R_TWO)/&
                    SQRT(SIN(theta_s(It1))*SIN(theta_r))
            ENDDO
            !      time1(2)=GetTime()
            !      timer(3)=timer(3)+time1(2)-time1(1)


            II(:,0)=GET_INTERVAL_INDEX_NEW(a(:,0),TABLE)    ! 1.5
            II(:,1)=GET_INTERVAL_INDEX_NEW(a(:,1),TABLE)    ! 1.5
            min_x(3)=MIN(min_x(3), MINVAL(a))

            F=C_ZERO

            !     time1(1)=GetTime()
            !     timer(4)=timer(4)+time1(1)-time1(2)

            DO It1=0,1  !1.5
                F(:, It1, 1)=CALCULATE_FUNC_BY_TABLE_3(II(:, It1), a(:,It1), FT(1)&
                    , TABLE)
            ENDDO
            !    time1(2)=GetTime()
            !    timer(5)=timer(5)+time1(2)-time1(1)

            !   time1(1)=GetTime()

            !  timer(6)=timer(6)+time1(1)-time1(2)

            DO It1=0,1  !1.5
                F(:, It1, 2)=CALCULATE_FUNC_BY_TABLE_3(II(:, It1), a(:,It1), FT(2)&
                    , TABLE)
            ENDDO


            DO K=1, 2

                F0(:,K)=  F(:,1,K)*SIN(theta_s(1))&
                    -F(:,0,K)*SIN(theta_s(0))

                S(K)=S(K)+SUM(F0(:,K)*W(:,Ip))
            ENDDO

        ENDDO
        RES=S
    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_PHI_THETA_FUNCTION(FT,TABLE,phi_r,theta_r,phi_s,theta_s,Kphi,Ktheta) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_r,theta_r
        REAL(DP),INTENT(IN)::phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)::Kphi, Ktheta
        COMPLEX(DP)::RES(SIZE(FT)+1)

        REAL(DP)::Phi(Ktheta,Kphi),W(Ktheta,Kphi),Theta(Ktheta,Kphi)
        REAL(DP)::a(Ktheta),c(Ktheta,4)
        COMPLEX(DP)::F(Ktheta,SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT)+1)

        INTEGER :: Iphi_s, II(Ktheta)

        RES=C_ZERO
        S=C_ZERO
        IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) .AND. theta_r>theta_s(1) .AND. theta_r <theta_s(2) ) THEN
            CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),&
                phi_s(1),phi_s(2),Kphi/2,Ktheta/2,Theta,Phi,W)
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(&
                &phi_s(1),phi_s(2),&
                &theta_s(1),theta_s(2),Phi,Theta,W)
        ENDIF
        DO Iphi_s=1,Kphi

            a=GET_ANGLE_SIN_HALF(theta_r,Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))

            min_x(1)=MIN(min_x(1), MINVAL(a))
            II=GET_INTERVAL_INDEX_NEW(a,TABLE)

            c(:,1)=-GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))*R_TWO*COS(Theta(:,Iphi_s))
            
            c(:,2)=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))*R_TWO*SIN(Theta(:,Iphi_s))

            c(:,3)=GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta_r,&
                Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))*R_TWO

            c(:,4)=SIN(Theta(:,Iphi_s))

            F(:,1)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II, a, FT(1), TABLE)

            S(1)=S(1)+SUM(c(:,1)*F(:,1)*W(:,Iphi_s))

            F(:,2)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II, a, FT(2), TABLE)
            S(2)=S(2)+SUM(c(:,1)*F(:,2)*W(:,Iphi_s))

            F(:,3)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(3),TABLE)
            S(3)=S(3)+SUM(c(:,2)*F(:,3)*W(:,Iphi_s))
            S(4)=S(4)+SUM(c(:,3)*F(:,3)*W(:,Iphi_s))

            F(:,4)=CALCULATE_FUNC_BY_TABLE_3(II,a,FT(4),TABLE)
            S(5)=S(5)+SUM(c(:,4)*F(:,4)*W(:,Iphi_s))
        ENDDO
        RES=S

    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(FT,TABLE,sin_delta_phi, theta_s,&
            theta_r, Ktheta, WN_theta, TrigMult,  I_src, I_recv) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2), theta_s(2), theta_r(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src, I_recv

        COMPLEX(DP)::RES(SIZE(FT)+1)

        REAL(DP) ::  W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,5)
        REAL(DP)::der_corr(Ktheta)
        COMPLEX(DP)::F(Ktheta, SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT)+1)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It
        REAL(DP)::theta_tmp(2)
        RES=C_ZERO
        S=C_ZERO


        theta_tmp=theta_r
        DO It=1, WN_theta%Ng_s
            W(:,It)=WN_theta%Ws(:,I_src)*WN_theta%Ws(It,I_recv)
            Q_Sin_Theta_s(:,It)=WN_theta%Q_Sin_Theta_s(:,I_src)
            Q_Sin_Theta_r(It,:)=WN_theta%Q_Sin_Theta_s(:,I_recv)
            Q_Cos_Theta_s(:,It)=WN_theta%Q_Cos_Theta_s(:,I_src)
            Q_Cos_Theta_r(It,:)=WN_theta%Q_Cos_Theta_s(:,I_recv)
        ENDDO
        Q_delta_sin2=WN_theta%Q_delta_sin2(:,:,I_src, I_recv)
        Q_delta_sin=WN_theta%Q_delta_sin(:,:,I_src, I_recv)
       

        DO It=1, Ktheta

            a= Q_delta_sin2(:,It)+&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)

            a=SQRT(a)

            der_corr=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)



            c(:,1)= - der_corr*TrigMult(:,It,1)*R_TWO
            c(:,2)= - der_corr*TrigMult(:,It,2)*R_TWO

            c(:,3)= - der_corr*R_TWO*&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)

            c(:,4)= Q_Sin_Theta_r(:,It)*&
                Q_Sin_Theta_s(:,It)**2*sin_delta_phi(1)

            c(:,5)=Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)

            II=GET_INTERVAL_INDEX_NEW(a, TABLE)


            F(:,1)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(1), TABLE)
            F(:,1)=F(:,1)*c(:,1)
            F(:,2)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(2), TABLE)
            F(:,2)=F(:,2)*c(:,2)
            F(:,3)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(3), TABLE)
            F(:,4)=CALCULATE_FUNC_BY_TABLE_3(II,a,FT(4), TABLE)
            F(:,4)=F(:,4)*c(:,5)

            S(1)=S(1)+SUM(F(:,1)*W(:,It))
            S(2)=S(2)+SUM(F(:,2)*W(:,It))
            S(3)=S(3)+SUM(F(:,3)*W(:,It)*c(:,3))
            S(4)=S(4)+SUM(F(:,3)*W(:,It)*c(:,4))
            S(5)=S(5)+SUM(F(:,4)*W(:,It))

        ENDDO

        RES=S

    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(FT,TABLE,sin_delta_phi, theta_s,&
            theta_r, Ktheta, WN_theta, TrigMult,  I_src, I_recv) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2), theta_s(2), theta_r(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src, I_recv

        COMPLEX(DP)::RES(SIZE(FT)+1)

        REAL(DP) ::  W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,5)
        REAL(DP)::der_corr(Ktheta,2)
        COMPLEX(DP)::F(Ktheta, SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT)+1)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It
        REAL(DP)::theta_tmp(2)
        RES=C_ZERO
        S=C_ZERO


        theta_tmp=theta_r
        DO It=1, WN_theta%Ng_s
            W(:,It)=WN_theta%Ws(:,I_src)*WN_theta%Ws(It,I_recv)
            Q_Sin_Theta_s(:,It)=WN_theta%Q_Sin_Theta_s(:,I_src)
            Q_Sin_Theta_r(It,:)=WN_theta%Q_Sin_Theta_s(:,I_recv)
            Q_Cos_Theta_s(:,It)=WN_theta%Q_Cos_Theta_s(:,I_src)
            Q_Cos_Theta_r(It,:)=WN_theta%Q_Cos_Theta_s(:,I_recv)
        ENDDO
        Q_delta_sin2=WN_theta%Q_delta_sin2(:,:,I_src, I_recv)
        Q_delta_sin=WN_theta%Q_delta_sin(:,:,I_src, I_recv)
       

        DO It=1, Ktheta

            a= Q_delta_sin2(:,It)+&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)

            a=SQRT(a)

            der_corr(:,1)=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)

            der_corr(:,2)=-Q_delta_sin(:,It)/R_TWO+&
                Q_Sin_Theta_r(:,It)*Q_Cos_Theta_s(:,It)*&
                sin_delta_phi(2)


            c(:,1)= - der_corr(:, 1)*TrigMult(:,It,1)*R_TWO
            c(:,2)= - der_corr(:, 2)*TrigMult(:,It,2)*R_TWO
            

            II=GET_INTERVAL_INDEX_NEW(a, TABLE)

            F(:,1)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(1), TABLE)
            F(:,1)=F(:,1)*c(:,1)
            F(:,2)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(2), TABLE)
            F(:,2)=F(:,2)*c(:,2)
            S(1)=S(1)+SUM(F(:,1)*W(:,It))
            S(2)=S(2)+SUM(F(:,2)*W(:,It))
        ENDDO
        RES=S

    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_THETA_THETA_MATCH_THETA(FT,TABLE,sin_delta_phi, theta_s,&
             Ktheta, WN_theta, TrigMult,  I_src) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2), theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src
        
        COMPLEX(DP)::RES(SIZE(FT)+1)

        REAL(DP) :: W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,5)
        REAL(DP)::der_corr(Ktheta)
        COMPLEX(DP)::F(Ktheta, SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT)+1)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It
        REAL(DP)::theta_tmp(2) 
        RES=C_ZERO
        S=C_ZERO


        theta_tmp=theta_s
        W=WN_theta%W_match(:,:,I_src)
        Q_delta_sin2=WN_theta%M_delta_sin2(:,:,I_src)
        Q_delta_sin=WN_theta%M_delta_sin(:,:,I_src)
        Q_Sin_Theta_s=WN_theta%M_Sin_Theta_s(:,:,I_src)
        Q_Sin_Theta_r=WN_theta%M_Sin_Theta_r(:,:,I_src)
        Q_Cos_Theta_s=WN_theta%M_Cos_Theta_s(:,:,I_src)
        Q_Cos_Theta_r=WN_theta%M_Cos_Theta_r(:,:,I_src)
        
        DO It=1, Ktheta

            a= Q_delta_sin2(:,It)+&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)

            a=SQRT(a)

            der_corr=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)


            c(:,1) = - der_corr*TrigMult(:,It,1)*R_TWO
            c(:,2) = - der_corr*TrigMult(:,It,2)*R_TWO

            c(:,3) = - der_corr*R_TWO*&
                    Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)
           
            c(:,4) = Q_Sin_Theta_r(:,It)*&
                    Q_Sin_Theta_s(:,It)**2*sin_delta_phi(1)



            c(:,5) = Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)

            II=GET_INTERVAL_INDEX_NEW(a, TABLE)
            min_x(6)=MIN(min_x(6),MINVAL(a))
            F(:,1)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(1), TABLE)

            F(:,1)=F(:,1)*c(:,1)

            F(:,2)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(2), TABLE)

            F(:,2)=F(:,2)*c(:,2)

            F(:,3)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(3), TABLE)

            F(:,4)=CALCULATE_FUNC_BY_TABLE_3(II,a,FT(4), TABLE)
            F(:,4)=F(:,4)*c(:,5)

            S(1)=S(1)+SUM(F(:,1)*W(:,It))
            S(2)=S(2)+SUM(F(:,2)*W(:,It))
            
            S(3)=S(3)+SUM(F(:,3)*W(:,It)*c(:,3))
            S(4)=S(4)+SUM(F(:,3)*W(:,It)*c(:,4))

            S(5)=S(5)+SUM(F(:,4)*W(:,It))
        ENDDO
        RES=S
    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS(FT,TABLE,sin_delta_phi, theta_s,&
             Ktheta, WN_theta, TrigMult, I_src) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2), theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src
        
        COMPLEX(DP)::RES(SIZE(FT)+1)

        REAL(DP) :: W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,5)
        REAL(DP)::der_corr(Ktheta,2)
        COMPLEX(DP)::F(Ktheta, SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT)+1)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It
        REAL(DP)::theta_tmp(2) 
        RES=C_ZERO
        S=C_ZERO


        theta_tmp=theta_s
        W=WN_theta%W_match(:,:,I_src)
        Q_delta_sin2=WN_theta%M_delta_sin2(:,:,I_src)
        Q_delta_sin=WN_theta%M_delta_sin(:,:,I_src)
        Q_Sin_Theta_s=WN_theta%M_Sin_Theta_s(:,:,I_src)
        Q_Sin_Theta_r=WN_theta%M_Sin_Theta_r(:,:,I_src)
        Q_Cos_Theta_s=WN_theta%M_Cos_Theta_s(:,:,I_src)
        Q_Cos_Theta_r=WN_theta%M_Cos_Theta_r(:,:,I_src)
        
        DO It=1, Ktheta

            a= Q_delta_sin2(:,It)+&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)

            a=SQRT(a)

            der_corr(:,1)=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)

            der_corr(:,2)=-Q_delta_sin(:,It)/R_TWO+&
                Q_Sin_Theta_r(:,It)*Q_Cos_Theta_s(:,It)*&
                sin_delta_phi(2)


            c(:,1) = - der_corr(:, 1)*TrigMult(:,It,1)*R_TWO
            c(:,2) = - der_corr(:, 2)*TrigMult(:,It,2)*R_TWO

            II=GET_INTERVAL_INDEX_NEW(a, TABLE)

            F(:,1)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(1), TABLE)
            F(:,1)=F(:,1)*c(:,1)

            F(:,2)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II,a,FT(2), TABLE)
            F(:,2)=F(:,2)*c(:,2)


            S(1)=S(1)+SUM(F(:,1)*W(:,It))
            S(2)=S(2)+SUM(F(:,2)*W(:,It))
            
        ENDDO
        RES=S
    ENDFUNCTION

    FUNCTION INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_C2(FT,TABLE,phi_s,phi_r, theta_s,&
            theta_r, Ktheta, WN_theta, I_src, I_recv) RESULT(RES)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s(2), phi_r(2), theta_s(2), theta_r(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP)::RES(SIZE(FT))
        REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta, 2, 2)
        COMPLEX(DP)::F(Ktheta, 2, 2,SIZE(FT))
        COMPLEX(DP)::F0(Ktheta,SIZE(FT))
        COMPLEX(DP) ::S(SIZE(FT))
        INTEGER ::  II(Ktheta,2,2)
        INTEGER :: Ip1, Ip2, It
        REAL(DP)::theta_tmp(2), ALPHA(2,2)
        RES=C_ZERO
        S=C_ZERO
        DO Ip1=1,2
            DO Ip2=1,2
                ALPHA(Ip2,Ip1)=SIN (ABS((phi_s(Ip2)-phi_r(Ip1)))/R_TWO)
            ENDDO
        ENDDO
        IF ( I_src == I_recv) THEN  
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2),&
                ThetaNs, ThetaNr, W)
            theta_tmp=theta_s
            Q_delta_sin2=WN_theta%M_delta_sin2(:,:,I_src)
            Q_Sin_Theta_s=WN_theta%M_Sin_Theta_s(:,:,I_src)
            Q_Sin_Theta_r=WN_theta%M_Sin_Theta_r(:,:,I_src)
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2), theta_r(1),&
                theta_r(2), ThetaNs, ThetaNr, W)
            theta_tmp=theta_r
            DO It=1, WN_theta%Ng_s
                Q_Sin_Theta_s(:,It)=WN_theta%Q_Sin_Theta_s(:,I_src)
                Q_Sin_Theta_r(It,:)=WN_theta%Q_Sin_Theta_s(:,I_recv)
            ENDDO
            Q_delta_sin2=WN_theta%Q_delta_sin2(:,:,I_src, I_recv)
        ENDIF

        IF (MAX(theta_s(2), theta_tmp(2))>=HIGH_LATTITUDES) THEN
            ALPHA=ALPHA*SQRT(SIN(SUM(theta_s)/R_TWO)*SIN(SUM(theta_tmp)/R_TWO))
        ENDIF
#define corr
        DO It=1, Ktheta
            DO Ip1=1,2
                DO Ip2=1,2


                    a(:,Ip2,Ip1)= Q_delta_sin2(:,It)+&
                        Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                        SIN((phi_s(Ip2)-phi_r(Ip1))/2.0_DP)**2

                    a(:,Ip2,Ip1)=SQRT(a(:,Ip2,Ip1))



                    II(:,Ip2,Ip1)=GET_INTERVAL_INDEX_NEW(a(:,Ip2,Ip1),TABLE)
                    min_x(5)=MIN(min_x(5),MINVAL(a(:,Ip2,Ip1)))
                    F(:, Ip2, Ip1,1)=&
                        &CALCULATE_FUNC_BY_TABLE_3(II(:,Ip2, Ip1), a(:,Ip2,Ip1), FT(1), TABLE)
#ifdef corr
                    IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
                        F(:,Ip2,Ip1,1)=F(:,Ip2,Ip1,1)+FT(1)%CORR_MULT*&
                            &THETA_THETA_POLAR_CORR_FUNC(ThetaNs(:,It), ThetaNr(:,It),ALPHA(Ip2,Ip1))
                    ELSE
                        F(:,Ip2,Ip1,1)=F(:,Ip2,Ip1,1)+FT(1)%CORR_MULT*&
                            &LOG_CORR_LIN(ThetaNs(:,It), ThetaNr(:,It),ALPHA(Ip2,Ip1))
                    ENDIF
#endif                  
                    F(:, Ip2, Ip1,2)=&
                        &CALCULATE_FUNC_BY_TABLE_3(II(:,Ip2, Ip1), a(:,Ip2,Ip1), FT(2), TABLE)
                ENDDO
            ENDDO

            F0(:,1)=F(:,1,1,1)+F(:,2,2,1)-F(:,1,2,1)-F(:,2,1,1)
            F0(:,2)=F(:,1,1,2)+F(:,2,2,2)-F(:,1,2,2)-F(:,2,1,2)

            S(1)=S(1)+SUM(F0(:,1)*W(:,It))
            S(2)=S(2)+SUM(F0(:,2)*W(:,It))
        ENDDO
        RES=S
#ifdef corr            
        IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
            RES(1)=RES(1)+FT(1)%CORR_MULT*&
                INTEGRATE_THETA_THETA_POLAR(&
                theta_s(1),  theta_s(2),&
                theta_tmp(1), theta_tmp(2), ALPHA(1,1),ALPHA(2,1))
            RES(1)=RES(1)-FT(1)%CORR_MULT*&
                INTEGRATE_THETA_THETA_POLAR(&
                theta_s(1),  theta_s(2),&
                theta_tmp(1), theta_tmp(2), ALPHA(1,2),ALPHA(2,2))
        ELSE
            RES(1)=RES(1)+FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_LIN(&
                theta_s(1),  theta_s(2),&
                theta_tmp(1), theta_tmp(2), ALPHA(1,1),ALPHA(2,1))
            RES(1)=RES(1)-FT(1)%CORR_MULT*&
                INTEGRATE_LOG_CORR_LIN(&
                theta_s(1),  theta_s(2),&
                theta_tmp(1), theta_tmp(2), ALPHA(1,2),ALPHA(2,2))
        ENDIF
#undef corr
#endif
    ENDFUNCTION

    PURE FUNCTION GET_POSITION_3(x,TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES(SIZE(x))
        RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
    ENDFUNCTION

#ifdef calc_by_monoms
    FUNCTION CALCULATE_FUNC_BY_TABLE_3(II, x, FT, TABLE) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        COMPLEX(DP)::RES(SIZE(x))
        INTEGER:: I
        REAL(DP) ::y
        DO I=1,SIZE(II)
            y=R_TWO*x(I)**2
            RES(I)=POL_HORNER3(FT%F_cos(:,II(I)),y)
        ENDDO
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II, x, FT, TABLE) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        COMPLEX(DP)::RES(SIZE(x))
        INTEGER:: I
        REAL(DP) ::y
        DO I=1,SIZE(II)
            y=R_TWO*x(I)**2
            RES(I)=POL_HORNER2(FT%F_cos_der(:,II(I)),y)
        ENDDO
    ENDFUNCTION

#else

    FUNCTION CALCULATE_FUNC_BY_TABLE_3(II, x, FT, TABLE) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        COMPLEX(DP)::RES(SIZE(x))
        INTEGER:: I
        INTEGER:: J, J1(1)
        REAL(DP) ::y, ly,y1,y2, v, s1
        DO I=1,SIZE(II)
            RES(I)=CALCULATE_FUNC_BY_TABLE_2(TABLE,FT,x(I))
        ENDDO
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_BY_TABLE_DERIVATIVE_3(II, x, FT, TABLE) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        COMPLEX(DP)::RES(SIZE(x))
        INTEGER:: I
        INTEGER:: J, J1(1)
        REAL(DP) ::y, ly,y1,y2, v, s1
        DO I=1,SIZE(II)
            RES(I)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE_2(TABLE,FT,x(I))
        ENDDO
    ENDFUNCTION
#endif

    ELEMENTAL   FUNCTION GET_ANGLE_SIN_HALF(theta1,theta2,phi1,phi2) RESULT(RES)
        REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
        REAL(DP)::RES
        RES=SQRT(SIN((theta1-theta2)/2.0_DP)**2+SIN(theta1)*SIN(theta2)*SIN((phi1-phi2)/2.0_DP)**2)
    ENDFUNCTION

    ELEMENTAL   FUNCTION GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta1,theta2,phi1,phi2) RESULT(RES)
        REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
        REAL(DP)::RES
        RES=SIN((theta1-theta2))/R_TWO+COS(theta1)*SIN(theta2)*SIN((phi1-phi2)/2.0_DP)**2
    ENDFUNCTION

    ELEMENTAL   FUNCTION GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta1,theta2,phi1,phi2) RESULT(RES)
        REAL(DP),INTENT(IN)::theta1,theta2,phi1,phi2
        REAL(DP)::RES
        RES=SIN(theta1)*SIN(theta2)*SIN((phi1-phi2))/2.0_DP
    ENDFUNCTION

END MODULE  CALCULATE_BY_TABLE
