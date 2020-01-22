MODULE  CALCULATE_BY_TABLE
    USE TABLE_FUNCTIONS
    USE GEMMIE_CONSTANTS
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
    REAL(DP), PUBLIC, PROTECTED :: first_node=10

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
    SUBROUTINE INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC2(FT,TABLE,phi_s,&
            &theta_s, theta_r, Kphi,  res_r_symm, phi_r) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP), INTENT(IN)::phi_s(2), theta_s(0:1), theta_r(0:1)
        INTEGER, INTENT(IN)::Kphi
        REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)

        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi,0:1,0:1)

        COMPLEX(DP)::F(Kphi, FT(IE_LP)%Nrr, 0:1, 0:1, 2)

        COMPLEX(DP)::F0(Kphi, FT(IE_LP)%Nrr)
        INTEGER :: II(Kphi,0:1,0:1)
        INTEGER :: It1, It2, K, Ip, I
        REAL(DP) ::phi_tmp(2), ALPHA(0:1,0:1), tmp

        res_r_symm=C_ZERO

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

                            F(:, :, It2, It1, K)=CALCULATE_FUNC_BY_TABLE(II(:,It2, It1),&
                                a(:,It2, It1), FT(K))
                            IF (K==1) THEN
                                DO I=1, FT(1)%Nrr
                                    F(:, I, It2, It1, K)=&
                                        F(:, I, It2, It1, K)+FT(1)%CORR_MULT(I)*&
                                        &LOG_CORR_SIN(PhiNs(:, Ip), PhiNr(:, Ip), ALPHA(It2, It1))
                                ENDDO
                            ENDIF
                        ELSE
                            F(:, :, It2, It1, K)=C_ZERO
                        ENDIF
                    ENDDO
                ENDDO

            ENDDO


            DO K=1, 2

                F0(:, :)=  F(:, :,0,0,K)*SIN(theta_s(0))*SIN(theta_r(0))&
                    +F(:, :,1,1,K)*SIN(theta_s(1))*SIN(theta_r(1))&
                    -F(:, :,1,0,K)*SIN(theta_s(1))*SIN(theta_r(0))&
                    -F(:, :,0,1,K)*SIN(theta_s(0))*SIN(theta_r(1))
                DO I=1, FT(K)%Nrr
                    res_r_symm(I, K)=SUM(F0(:,I)*W(:, Ip))+res_r_symm(I, K)
                ENDDO

            ENDDO

        ENDDO

        IF (ALPHA(0,0)> -1 ) THEN 
            tmp= INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(0,0))&
                *SIN(theta_s(0))*SIN(theta_r(0))
            res_r_symm(:,1)=res_r_symm(:,1)-FT(1)%CORR_MULT(:)*tmp
        ENDIF
        IF (ALPHA(1,1)> -1 ) THEN 
            tmp=INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(1,1))&
                *SIN(theta_s(1))*SIN(theta_r(1))

            res_r_symm(:,1)=res_r_symm(:,1)-FT(1)%CORR_MULT(:)*tmp
        ENDIF

        IF (ALPHA(1,0)> -1 ) THEN 
            tmp=INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(1,0))&
                *SIN(theta_s(1))*SIN(theta_r(0))

            res_r_symm(:,1)=res_r_symm(:,1)+FT(1)%CORR_MULT(:)*tmp
        ENDIF
        IF (ALPHA(0,1)> -1 ) THEN 
            tmp=INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(0,1))&
                *SIN(theta_s(0))*SIN(theta_r(1))

            res_r_symm(:,1)=res_r_symm(:,1)+FT(1)%CORR_MULT(:)*tmp
        ENDIF
    ENDSUBROUTINE

    ELEMENTAL FUNCTION NEAR_POLE(X) RESULT(RES)
        REAL(DP), INTENT(IN)::X
        LOGICAL::RES
        RES=.TRUE.
        IF (ABS(X)< POLE_THRESHOLD) RETURN
        IF (ABS(X - PI) < POLE_THRESHOLD) RETURN
        RES=.FALSE.
    ENDFUNCTION


    SUBROUTINE INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_POLE(FT,TABLE,phi_s,&
            &theta_s, theta_r, NS, Kphi,  res_r_symm, phi_r) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP), INTENT(IN) :: phi_s(2), theta_s(0:1), theta_r
        INTEGER, INTENT(IN) :: NS
        INTEGER, INTENT(IN) :: Kphi
        REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)

        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi,0:1)
        COMPLEX(DP)::F(Kphi, FT(IE_LP)%Nrr, 0:1, 2)
        COMPLEX(DP)::F0(Kphi, FT(IE_LP)%Nrr )
        INTEGER :: II(Kphi,0:1)
        INTEGER :: It1,K, Ip, I
        REAL(DP) ::phi_tmp(2), ALPHA(0:1), tmp
        res_r_symm=C_ZERO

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

            ALPHA(1-NS)=SIN (ABS((theta_s(1-NS)-theta_r))/R_TWO)/&
                SQRT(SIN(theta_s(1-NS))*SIN(theta_r))


            F=C_ZERO
            DO K=1, 2
                F(:, :, 1-NS, K)=CALCULATE_FUNC_BY_TABLE(II(:, 1-NS),&
                    a(:, 1-NS), FT(K))
                IF (K==1) THEN
                    DO I=1, FT(1)%Nrr
                        F(:, I,  1-NS, K)=&
                            F(:, I,  1-NS, K)+FT(1)%CORR_MULT(I)*&
                            &LOG_CORR_SIN(PhiNs(:,Ip), PhiNr(:,Ip), ALPHA(1-NS))
                    ENDDO
                ENDIF
            ENDDO

            DO K=1, 2
                F(:, :,  NS, K)=C_ZERO
            ENDDO

            DO K=1, 2

                F0=  F(:, :, 1, K)*SIN(theta_s(1))&
                    -F(:, :, 0, K)*SIN(theta_s(0))

                DO I=1, FT(K)%Nrr
                    res_r_symm(I, K)=SUM(F0(:,I)*W(:, Ip))+res_r_symm(I, K)
                ENDDO
            ENDDO

        ENDDO

        IF (ALPHA(0)> -1 ) THEN 
            tmp=INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(0))&
                *SIN(theta_s(0))
            res_r_symm(:,1)=res_r_symm(:, 1)+FT(1)%CORR_MULT(:)*tmp
        ENDIF
        IF (ALPHA(1)> -1 ) THEN 
            tmp=INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(1))&
                *SIN(theta_s(1))
            res_r_symm(:,1)=res_r_symm(:, 1)-FT(1)%CORR_MULT(:)*tmp
        ENDIF

    ENDSUBROUTINE


    SUBROUTINE INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NO_POLE(FT,TABLE,phi_s,&
            &theta_s, theta_r,Kphi, res_r_symm, phi_r) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP), INTENT(IN)::phi_s(2), theta_s(0:1), theta_r
        INTEGER, INTENT(IN)::Kphi
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)
        REAL(DP), OPTIONAL, INTENT(IN)::phi_r(2)

        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi,0:1)
        COMPLEX(DP)::F(Kphi, FT(IE_LP)%Nrr, 0:1, 2)
        COMPLEX(DP)::F0(Kphi, FT(IE_LP)%Nrr )
        INTEGER :: II(Kphi,0:1)
        INTEGER :: It1, K, Ip, I 
        REAL(DP) ::phi_tmp(2), ALPHA(0:1)
        res_r_symm=C_ZERO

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
            DO It1=0,1
                a(:,It1)=GET_ANGLE_SIN_HALF(theta_s(It1),theta_r,&   !1.6
                    PhiNs(:,Ip),PhiNr(:,Ip))

                ALPHA(It1)=SIN (ABS((theta_s(It1)-theta_r))/R_TWO)/&
                    SQRT(SIN(theta_s(It1))*SIN(theta_r))
            ENDDO


            II(:,0)=GET_INTERVAL_INDEX_NEW(a(:,0),TABLE)    ! 1.5
            II(:,1)=GET_INTERVAL_INDEX_NEW(a(:,1),TABLE)    ! 1.5



            DO It1=0,1  !1.5
                F(:, :, It1, 1)=CALCULATE_FUNC_BY_TABLE(II(:, It1), a(:,It1), FT(1))
            ENDDO

            DO It1=0,1  !1.5
                F(:, :, It1, 2)=CALCULATE_FUNC_BY_TABLE(II(:, It1), a(:,It1), FT(2))
            ENDDO


            DO K=1, 2

                F0=  F(:, :, 1, K)*SIN(theta_s(1))&
                    -F(:, :, 0, K)*SIN(theta_s(0))

                DO I=1, FT(K)%Nrr
                    res_r_symm(I, K)=SUM(F0(:,I)*W(:, Ip))+res_r_symm(I, K)
                ENDDO
            ENDDO

        ENDDO
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_ALONG_PHI_THETA_FUNCTION(FT, TABLE, phi_r, theta_r, phi_s,&
            theta_s, Kphi, Ktheta, res_r_symm, res_r_nsym) 
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)  :: Kphi, Ktheta
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 3), res_r_nsym(FT(IE_LR)%Nrr, 2)

        REAL(DP)::Phi(Ktheta,Kphi), W(Ktheta,Kphi), Theta(Ktheta,Kphi)
        REAL(DP)::a(Ktheta),c(Ktheta,4)
        COMPLEX(DP)::F(Ktheta, FT(IE_LR)%Nrr)

        INTEGER :: Iphi_s, II(Ktheta), I

        res_r_symm=C_ZERO
        res_r_nsym=C_ZERO

        IF (phi_r>phi_s(1) .AND. phi_r <phi_s(2) .AND. theta_r>theta_s(1) .AND. theta_r <theta_s(2) ) THEN
            CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),&
                phi_s(1),phi_s(2),Kphi/2,Ktheta/2,Theta,Phi,W)
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(&
                &phi_s(1),phi_s(2),&
                &theta_s(1),theta_s(2),Phi,Theta,W)
        ENDIF
        DO Iphi_s=1, Kphi

            a=GET_ANGLE_SIN_HALF(theta_r,Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))

            II=GET_INTERVAL_INDEX_NEW(a,TABLE)

            c(:,1)=-GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))*R_TWO*COS(Theta(:,Iphi_s))

            c(:,2)=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))*R_TWO*SIN(Theta(:,Iphi_s))

            c(:,3)=GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta_r,&
                Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))*R_TWO

            c(:,4)=SIN(Theta(:,Iphi_s))

            F(:, 1:FT(IE_LP)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LP))

            DO I=1, FT(IE_LP)%Nrr
                res_r_symm(I, IE_LP)=SUM(F(:,I)*c(:,1)*W(:, Iphi_s))+res_r_symm(I, IE_LP)
            ENDDO

            F(:, 1:FT(IE_LT)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LT))

            DO I=1, FT(IE_LT)%Nrr
                res_r_symm(I, IE_LT)=SUM(F(:,I)*c(:,1)*W(:, Iphi_s))+res_r_symm(I, IE_LT)
            ENDDO


            F(:, 1:FT(IE_LR)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
                res_r_nsym(I, 1)=SUM(F(:,I)*c(:,2)*W(:, Iphi_s))+res_r_nsym(I,1)
                res_r_nsym(I, 2)=SUM(F(:,I)*c(:,3)*W(:, Iphi_s))+res_r_nsym(I,2)
            ENDDO

            F(:, 1:FT(IE_RR)%Nrr)=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_RR))

            DO I=1, FT(IE_RR)%Nrr
                res_r_symm(I, 3)=SUM(F(:,I)*c(:,4)*W(:, Iphi_s))+res_r_symm(I, 3)
            ENDDO


        ENDDO

    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(FT, TABLE, sin_delta_phi, &
            Ktheta, WN_theta, TrigMult,  I_src, I_recv, res_r_symm, res_r_nsym) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 3),&
            res_r_nsym(FT(IE_LR)%Nrr, 2)


        REAL(DP) ::  W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,5)
        REAL(DP)::der_corr(Ktheta)
        COMPLEX(DP)::F(Ktheta, FT(IE_LR)%Nrr)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I

        res_r_symm=C_ZERO
        res_r_nsym=C_ZERO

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


            F(:, 1:FT(IE_LP)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LP))

            DO I=1, FT(IE_LP)%Nrr
                res_r_symm(I, IE_LP)=SUM(F(:,I)*c(:,1)*W(:, It))&
                    +res_r_symm(I, IE_LP)
            ENDDO


            F(:, 1:FT(IE_LT)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LT))

            DO I=1, FT(IE_LT)%Nrr
                res_r_symm(I, IE_LT)=SUM(F(:,I)*c(:,2)*W(:, It))&
                    +res_r_symm(I, IE_LT)
            ENDDO

            F(:, 1:FT(IE_LR)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
                res_r_nsym(I, 1)=SUM(F(:,I)*c(:,3)*W(:, It))+res_r_nsym(I,1)
                res_r_nsym(I, 2)=SUM(F(:,I)*c(:,4)*W(:, It))+res_r_nsym(I,2)
            ENDDO

            F(:, 1:FT(IE_RR)%Nrr)=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_RR))

            DO I=1, FT(IE_RR)%Nrr
                res_r_symm(I, 3)=SUM(F(:,I)*c(:,5)*W(:, It))&
                    +res_r_symm(I, 3)
            ENDDO

        ENDDO

    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(FT, TABLE, sin_delta_phi,&
            Ktheta, WN_theta, TrigMult,  I_src, I_recv, res_r_symm) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)


        REAL(DP) ::  W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,5)
        REAL(DP)::der_corr(Ktheta,2)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I

        res_r_symm=C_ZERO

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

            F(:, 1:FT(IE_LP)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LP))

            DO I=1, FT(IE_LP)%Nrr
                res_r_symm(I, IE_LP)=SUM(F(:,I)*c(:,1)*W(:, It))&
                    +res_r_symm(I, IE_LP)
            ENDDO


            F(:, 1:FT(IE_LT)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LT))

            DO I=1, FT(IE_LT)%Nrr
                res_r_symm(I, IE_LT)=SUM(F(:,I)*c(:,2)*W(:, It))&
                    +res_r_symm(I, IE_LT)
            ENDDO

        ENDDO

    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_ALONG_THETA_THETA_MATCH_THETA(FT, TABLE, sin_delta_phi, theta_s,&
            Ktheta, WN_theta, TrigMult,  I_src, res_r_symm, res_r_nsym) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2), theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 3),&
            res_r_nsym(FT(IE_LR)%Nrr, 2)


        REAL(DP) :: W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,5)
        REAL(DP)::der_corr(Ktheta)
        COMPLEX(DP)::F(Ktheta, FT(IE_LR)%Nrr)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I
        REAL(DP)::theta_tmp(2) 

        res_r_symm=C_ZERO
        res_r_nsym=C_ZERO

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

            F(:, 1:FT(IE_LP)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LP))

            DO I=1, FT(IE_LP)%Nrr
                res_r_symm(I, IE_LP)=SUM(F(:,I)*c(:,1)*W(:, It))&
                    +res_r_symm(I, IE_LP)
            ENDDO


            F(:, 1:FT(IE_LT)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LT))

            DO I=1, FT(IE_LT)%Nrr
                res_r_symm(I, IE_LT)=SUM(F(:,I)*c(:,2)*W(:, It))&
                    +res_r_symm(I, IE_LT)
            ENDDO

            F(:, 1:FT(IE_LR)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
                res_r_nsym(I, 1)=SUM(F(:,I)*c(:,3)*W(:, It))+res_r_nsym(I,1)
                res_r_nsym(I, 2)=SUM(F(:,I)*c(:,4)*W(:, It))+res_r_nsym(I,2)
            ENDDO

            F(:, 1:FT(IE_RR)%Nrr)=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_RR))

            DO I=1, FT(IE_RR)%Nrr
                res_r_symm(I, 3)=SUM(F(:,I)*c(:,5)*W(:, It))&
                    +res_r_symm(I, 3)
            ENDDO

        ENDDO
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS(FT,TABLE,sin_delta_phi, theta_s,&
            Ktheta, WN_theta, TrigMult, I_src, res_r_symm )
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2), theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)


        REAL(DP) :: W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,5)
        REAL(DP)::der_corr(Ktheta,2)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I
        REAL(DP)::theta_tmp(2) 

        res_r_symm=C_ZERO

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

            F(:, 1:FT(IE_LP)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LP))

            DO I=1, FT(IE_LP)%Nrr
                res_r_symm(I, IE_LP)=SUM(F(:,I)*c(:,1)*W(:, It))&
                    +res_r_symm(I, IE_LP)
            ENDDO


            F(:, 1:FT(IE_LT)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LT))

            DO I=1, FT(IE_LT)%Nrr
                res_r_symm(I, IE_LT)=SUM(F(:,I)*c(:,2)*W(:, It))&
                    +res_r_symm(I, IE_LT)
            ENDDO

        ENDDO
    ENDSUBROUTINE


    SUBROUTINE INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_C2(FT,TABLE,phi_s,phi_r, theta_s,&
            theta_r, Ktheta, WN_theta, I_src, I_recv, res_r_symm) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s(2), phi_r(2), theta_s(2), theta_r(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)

        REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta, 2, 2)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr, 2, 2, 2)
        COMPLEX(DP)::F0(Ktheta, FT(IE_LP)%Nrr)
        INTEGER ::  II(Ktheta,2,2)
        INTEGER :: Ip1, Ip2, It, I
        REAL(DP)::theta_tmp(2), ALPHA(2,2), tmp

        res_r_symm=C_ZERO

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
                    F(:, :, Ip2, Ip1,1)=&
                        &CALCULATE_FUNC_BY_TABLE(II(:,Ip2, Ip1), a(:,Ip2,Ip1), FT(1))
#ifdef corr
                    IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
                        DO I=1, FT(1)%Nrr
                            F(:, I, Ip2,Ip1,1)=F(:, I, Ip2,Ip1,1)+FT(1)%CORR_MULT(I)*&
                                &THETA_THETA_POLAR_CORR_FUNC(ThetaNs(:,It), ThetaNr(:,It),ALPHA(Ip2,Ip1))
                        ENDDO
                    ELSE
                        DO I=1, FT(1)%Nrr
                            F(:, I, Ip2,Ip1,1)=F(:, I, Ip2,Ip1,1)+FT(1)%CORR_MULT(I)*&
                                &LOG_CORR_LIN(ThetaNs(:,It), ThetaNr(:,It), ALPHA(Ip2,Ip1))
                        ENDDO
                    ENDIF
#endif                  
                    F(:, : , Ip2, Ip1,2)=&
                        &CALCULATE_FUNC_BY_TABLE(II(:,Ip2, Ip1), a(:,Ip2,Ip1), FT(2))
                ENDDO
            ENDDO

            F0=F(:, :,1,1,1)+F(:, :,2,2,1)-F(:, :,1,2,1)-F(:, :,2,1,1)
            DO I=1, FT(1)%Nrr
                res_r_symm(I,1)=res_r_symm(I,1)+ SUM(F0(:,I)*W(:,It))
            ENDDO

            F0=F(:, :,1,1, 2)+F(:, :,2,2, 2)-F(:, :,1,2,2)-F(:, :,2,1,2)
            DO I=1, FT(2)%Nrr
                res_r_symm(I,2)=res_r_symm(I,2)+ SUM(F0(:,I)*W(:,It))
            ENDDO
        ENDDO

#ifdef corr            
        IF (MAX(theta_s(2), theta_tmp(2))<HIGH_LATTITUDES) THEN
            tmp=INTEGRATE_THETA_THETA_POLAR(&
                theta_s(1),  theta_s(2),&
                theta_tmp(1), theta_tmp(2), ALPHA(1,1),ALPHA(2,1))
            res_r_symm(:, 1)=res_r_symm(:, 1)+FT(1)%CORR_MULT(:)*tmp
            tmp=INTEGRATE_THETA_THETA_POLAR(&
                theta_s(1),  theta_s(2),&
                theta_tmp(1), theta_tmp(2), ALPHA(1,2),ALPHA(2,2))

            res_r_symm(:, 1)=res_r_symm(:, 1)-FT(1)%CORR_MULT(:)*tmp
        ELSE
            tmp= INTEGRATE_LOG_CORR_LIN(&
                theta_s(1),  theta_s(2),&
                theta_tmp(1), theta_tmp(2), ALPHA(1,1),ALPHA(2,1))
            res_r_symm(:, 1)=res_r_symm(:, 1)+FT(1)%CORR_MULT(:)*tmp
            tmp= INTEGRATE_LOG_CORR_LIN(&
                theta_s(1),  theta_s(2),&
                theta_tmp(1), theta_tmp(2), ALPHA(1,2),ALPHA(2,2))
            res_r_symm(:, 1)=res_r_symm(:, 1)-FT(1)%CORR_MULT(:)*tmp
        ENDIF
#undef corr
#endif
    ENDSUBROUTINE


    !PURE FUNCTION GET_POSITION_3(x,TABLE) RESULT(RES)
    FUNCTION GET_POSITION_3(x,TABLE) RESULT(RES)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN)  :: TABLE
        INTEGER::RES(SIZE(x))

        first_node=MIN(first_node,MINVAL(x))
        RES=GET_POSITION_LOG_DIST(x,TABLE%min_y0,TABLE%g(1), TABLE%lg(1))
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_BY_TABLE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES( SIZE(x), FT%Nrr)
        COMPLEX(DP)::TMP(FT%Nrr, SIZE(x))
        INTEGER:: I
        REAL(DP) ::y
        DO I=1,SIZE(II)
            y=R_TWO*x(I)**2
            TMP(:, I)=POL_HORNER3(FT%Nrr, FT%F_cos(:, :, II(I)), y)
        ENDDO
        RES=TRANSPOSE(TMP)
    ENDFUNCTION

    FUNCTION CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, x, FT) RESULT(RES)
        INTEGER, INTENT(IN)::II(:)
        REAL(DP),INTENT(IN)::x(:)
        TYPE(TABLE_FUNCTION),INTENT(IN)::FT
        COMPLEX(DP)::RES(SIZE(x), FT%Nrr)
        COMPLEX(DP)::TMP(FT%Nrr, SIZE(x))
        INTEGER:: I
        REAL(DP) ::y
        DO I=1,SIZE(II)
            y=R_TWO*x(I)**2
            TMP(:, I)=POL_HORNER2(FT%Nrr, FT%F_cos_der(:, :, II(I)),y)
        ENDDO
        RES=TRANSPOSE(TMP)
    ENDFUNCTION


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
