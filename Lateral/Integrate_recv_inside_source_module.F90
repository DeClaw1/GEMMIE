MODULE  INTEGRATE_RECV_INSIDE_SOURCE_MODULE
    USE TABLE_FUNCTIONS, &
        & CALCULATE_FUNC_BY_TABLE_DERIVATIVE=>CALCULATE_DERIV_1_BY_TABLE,&
        & CALCULATE_FUNC_BY_TABLE_DERIVATIVES_12=>CALCULATE_DERIV_12_BY_TABLE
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

    INCLUDE 'include/Lateral/S2O_INTERFACES_NOT_CACHED_INC.F90'
#ifdef site2site
    INCLUDE 'include/Lateral/S2O_INTERFACES_SITE_TO_SITE_INC.F90'
#endif
    
!#define use_old_finalizers

    PUBLIC :: INTEGRATE_EJ_AND_HJ_TENSORS_RECV_INSIDE_SRC


CONTAINS

    SUBROUTINE INTEGRATE_EJ_AND_HJ_TENSORS_RECV_INSIDE_SRC(CORR_TYPE, FT, TABLE, phi_r, theta_r, phi_s,&
            theta_s, Kphi, Ktheta, G_E, G_H) 
        INTEGER, INTENT(IN) :: CORR_TYPE(2)
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_E_LP:RC_H_RL)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)  :: Kphi, Ktheta
        COMPLEX(DP), INTENT(OUT) :: G_E(FT(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR ),&
            G_H(FT(RC_H_LP)%Nrr, S2O_H_TT:S2O_H_RP)
        REAL(DP)::Phi(Ktheta,Kphi), W(Ktheta,Kphi), Theta(Ktheta,Kphi)
        REAL(DP) :: SinTheta(Ktheta)
        INTEGER :: Iphi_s,  Ir, Icmp, Nr
        COMPLEX(DP) :: E(Ktheta,FT(RC_E_LP)%Nrr,  DIPOLE_E_TT:DIPOLE_E_RR),&
            H(Ktheta,FT(RC_H_LP)%Nrr, DIPOLE_H_TT:DIPOLE_H_RP)
        REAL(DP) :: CORR_FUNC_E(S2O_E_TT:S2O_E_RR, Ktheta, Kphi)
        REAL(DP) :: CORR_FUNC_E2(S2O_E_TT:S2O_E_RR, Ktheta, Kphi)
        REAL(DP) :: CORR_INTEGRAL_E(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: CORR_INTEGRAL_E2(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: CORR_FUNC_H(S2O_H_TT:S2O_H_RP, Ktheta, Kphi)
        REAL(DP) :: CORR_INTEGRAL_H(S2O_H_TT:S2O_H_RP)
        REAL(DP) :: sin_dphi(2), sin_dphi2, cos_dphi(2), dtheta, sin_site
        REAL(DP) :: c_s, c_r, c, c2
        COMPLEX(DP) :: TMP(FT(RC_E_LP)%Nrr,2)
        REAL(DP) :: TMP_T
        INTEGER :: Jphi, Jtheta
        LOGICAL :: USE_CORR

        USE_CORR= CORR_TYPE(1)==MATCH_DIST_1 .OR. CORR_TYPE(2)==USE_CORR_FOR_COLLOCATION
        IF (CORR_TYPE(1)==MATCH_DIST_1 .OR. CORR_TYPE(1)==MATCH_DIST_2 ) THEN 
            CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r,phi_r,SIN(theta_r),theta_s(1),theta_s(2),&
                phi_s(1),phi_s(2),Kphi/2,Ktheta/2,Theta,Phi,W)
        ELSE
           CALL GET_GAUSS_WEIGHTS_NODES(&
               &phi_s(1),phi_s(2),&
               &theta_s(1),theta_s(2),Phi,Theta,W)
        ENDIF

        G_E=C_ZERO
        G_H=C_ZERO
        Nr=FT(RC_E_LP)%Nrr
        c_r=SIN(theta_r)
        c_s=SIN( SUM(theta_s)/R_TWO)
        c2=c_r*c_s
        c=SQRT(c2)
        
        CORR_FUNC_E=R_ZERO
        CORR_FUNC_E2=R_ZERO
        CORR_FUNC_H=R_ZERO
        CORR_INTEGRAL_E=R_ZERO
        CORR_INTEGRAL_E2=R_ZERO
        CORR_INTEGRAL_H=R_ZERO
        IF (CORR_TYPE(1)==MATCH_DIST_1 .OR. CORR_TYPE(1)==MATCH_DIST_2 ) THEN 
            DO Jphi=1, Kphi
                DO Jtheta=1, Ktheta
                    CALL GET_CORRECTORS_FOR_E_LP_MATCH(phi_r, theta_r, Phi(Jtheta, Jphi),&
                        Theta(Jtheta, Jphi), c_s, c_r, c, CORR_FUNC_E(:, Jtheta, Jphi))

                    CALL GET_CORRECTORS_FOR_E_LR_RL_MATCH(phi_r, theta_r, Phi(Jtheta, Jphi),&
                        Theta(Jtheta, Jphi), c_s, c_r, c2, CORR_FUNC_E(:, Jtheta, Jphi))

        !            CALL GET_CORRECTORS_FOR_H_LR_RL_MATCH(phi_r, theta_r, Phi(Jtheta, Jphi),&
        !                Theta(Jtheta, Jphi), c_s, c_r, c2, CORR_FUNC_H(:, Jtheta, Jphi))
                ENDDO
            ENDDO

            CALL GET_INTEGRALS_FOR_E_LP_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, CORR_INTEGRAL_E)
           ! CALL GET_INTEGRALS_FOR_E_LP_MATCH2(phi_r, theta_r, phi_s, theta_s, c_s, c_r, CORR_INTEGRAL_E2)


            CALL GET_INTEGRALS_FOR_E_LR_RL_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, CORR_INTEGRAL_E)
         !   CALL GET_INTEGRALS_FOR_H_LR_RL_MATCH(phi_r, theta_r, phi_s, theta_s, c_s, c_r, CORR_INTEGRAL_H)
        ELSE
            sin_dphi=SIN(phi_r-phi_s)
            cos_dphi=COS(phi_r-phi_s)
            dtheta=theta_s(2)-theta_s(1)
        ENDIF

        IF (CORR_TYPE(1)==NEAR_NORTH_POLE ) THEN
            TMP_T=R_ZERO
            DO Jphi=1, Kphi
                DO Jtheta=1, Ktheta
                    sin_dphi2=SIN ( (phi_r-Phi(Jtheta, Jphi))/R_TWO)**2
                    sin_site = SIN (phi_r- Phi(Jtheta, Jphi))

                    CALL GET_CORRECTORS_FOR_E_LP_POLAR(&
                        sin_dphi2, sin_site,  theta_r, Theta(Jtheta, Jphi),&
                        dtheta, c_r, CORR_FUNC_E(:,Jtheta,  Jphi))
                    TMP_T=TMP_T+CORR_FUNC_E(S2O_E_PP, Jtheta, Jphi)*W(Jtheta, Jphi)
                ENDDO
            ENDDO
            CALL GET_INTEGRALS_FOR_E_LP_POLAR(sin_dphi, cos_dphi, theta_r,  theta_s, c_r, CORR_INTEGRAL_E)
        ENDIF

        IF (CORR_TYPE(1)==NEAR_SOUTH_POLE ) THEN
            DO Jphi=1, Kphi
                DO Jtheta=1, Ktheta

                    sin_dphi2 = SIN ( (phi_r-Phi(Jtheta, Jphi))/R_TWO)**2
                    sin_site  = SIN (phi_r- Phi(Jtheta, Jphi))

                    CALL GET_CORRECTORS_FOR_E_LP_POLAR(&
                        sin_dphi2, sin_site, PI- theta_r, PI- Theta(Jtheta, Jphi),&
                        dtheta, c_r, CORR_FUNC_E(:,Jtheta,  Jphi))
                    CORR_FUNC_E(S2O_E_TP, Jtheta, Jphi)=-CORR_FUNC_E(S2O_E_TP, Jtheta,Jphi)
                    CORR_FUNC_E(S2O_E_PT, Jtheta, Jphi)=-CORR_FUNC_E(S2O_E_PT, Jtheta,Jphi)
                ENDDO
            ENDDO
            CALL GET_INTEGRALS_FOR_E_LP_POLAR(sin_dphi, cos_dphi,&
                PI- theta_r, PI- theta_s([2,1]), c_r, CORR_INTEGRAL_E)
            CORR_INTEGRAL_E(S2O_E_TP)=-CORR_INTEGRAL_E(S2O_E_TP)
            CORR_INTEGRAL_E(S2O_E_PT)=-CORR_INTEGRAL_E(S2O_E_PT)
        ENDIF
        
        IF (CORR_TYPE(2)==USE_CORR_FOR_COLLOCATION) THEN
            CORR_FUNC_E(S2O_E_TT,:,:)=C_ZERO
            CORR_FUNC_E(S2O_E_PP,:,:)=C_ZERO
            CORR_INTEGRAL_E(S2O_E_TT)=C_ZERO
            CORR_INTEGRAL_E(S2O_E_PP)=C_ZERO
        ENDIF

        DO Iphi_s=1, Kphi

            CALL GET_EH_FIELDS_FROM_MANY_SRC(FT, TABLE,  phi_r, theta_r, Phi(:,Iphi_s),&
                Theta(:,Iphi_s), E, H, USE_CORR)
            SinTheta=SIN(Theta(:, Iphi_s))

            DO Ir=1, Nr
                DO Jtheta=1, Ktheta
                    E(Jtheta, Ir, S2O_E_TT)=E(Jtheta, Ir, S2O_E_TT)*SinTheta(Jtheta)-&
                        FT(RC_E_LP)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_TT, Jtheta, Iphi_s)

                    E(Jtheta, Ir, S2O_E_TP)=E(Jtheta,Ir, S2O_E_TP)*SinTheta(Jtheta)-&
                        FT(RC_E_LP)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_TP, Jtheta,Iphi_s)

                    E(Jtheta, Ir, S2O_E_PT)=E(Jtheta,Ir, S2O_E_PT)*SinTheta(Jtheta)-&             
                        FT(RC_E_LP)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_PT, Jtheta,Iphi_s)

                    E(Jtheta, Ir, S2O_E_PP)=E(Jtheta, Ir, S2O_E_PP)*SinTheta(Jtheta)-&             
                        FT(RC_E_LP)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_PP, Jtheta, Iphi_s)

                    E(Jtheta,Ir, S2O_E_TR)=E(Jtheta,Ir, S2O_E_TR)*SinTheta(Jtheta)-&             
                                FT(RC_E_LR)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_TR, Jtheta,Iphi_s)
                    E(Jtheta,Ir, S2O_E_PR)=E(Jtheta,Ir, S2O_E_PR)*SinTheta(Jtheta)-&             
                                FT(RC_E_LR)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_PR, Jtheta,Iphi_s)
                                                                                
                    E(Jtheta,Ir, S2O_E_RT)=E(Jtheta,Ir, S2O_E_RT)*SinTheta(Jtheta)-&             
                                FT(RC_E_RL)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_RT, Jtheta,Iphi_s)
                    E(Jtheta,Ir, S2O_E_RP)=E(Jtheta,Ir, S2O_E_RP)*SinTheta(Jtheta)-&             
                                FT(RC_E_RL)%CORR_MULT(1,Ir)*CORR_FUNC_E(S2O_E_RP, Jtheta,Iphi_s)
                                                                                
                    E(Jtheta,Ir, S2O_E_RR)=E(Jtheta,Ir, S2O_E_RR)*SinTheta(Jtheta)               
                                                                                
                    H(Jtheta,Ir, S2O_H_TT)=H(Jtheta,Ir, S2O_H_TT)*SinTheta(Jtheta)-&             
                                FT(RC_H_LP)%CORR_MULT(1, Ir)*CORR_FUNC_H(S2O_H_TT, Jtheta,Iphi_s)
                    H(Jtheta,Ir, S2O_H_TP)=H(Jtheta,Ir, S2O_H_TP)*SinTheta(Jtheta)-&             
                                FT(RC_H_LP)%CORR_MULT(1, Ir)*CORR_FUNC_H(S2O_H_TP, Jtheta,Iphi_s)
                    H(Jtheta,Ir, S2O_H_PT)=H(Jtheta,Ir, S2O_H_PT)*SinTheta(Jtheta)-&             
                                FT(RC_H_LP)%CORR_MULT(1, Ir)*CORR_FUNC_H(S2O_H_PT, Jtheta,Iphi_s)
                    H(Jtheta,Ir, S2O_H_PP)=H(Jtheta,Ir, S2O_H_PP)*SinTheta(Jtheta)-&             
                                FT(RC_H_LP)%CORR_MULT(1, Ir)*CORR_FUNC_H(S2O_H_PP, Jtheta,Iphi_s)
                                                                                
                    H(Jtheta,Ir, S2O_H_TR)=H(Jtheta,Ir, S2O_H_TR)*SinTheta(Jtheta)-&             
                                FT(RC_H_LR)%CORR_MULT(1, Ir)*CORR_FUNC_H(S2O_H_TR, Jtheta,Iphi_s)
                    H(Jtheta,Ir, S2O_H_PR)=H(Jtheta,Ir, S2O_H_PR)*SinTheta(Jtheta)-&             
                                FT(RC_H_LR)%CORR_MULT(1, Ir)*CORR_FUNC_H(S2O_H_PR, Jtheta,Iphi_s)
                                                                              
                    H(Jtheta,Ir, S2O_H_RT)=H(Jtheta,Ir, S2O_H_RT)*SinTheta(Jtheta)-&           
                                FT(RC_H_RL)%CORR_MULT(1, Ir)*CORR_FUNC_H(S2O_H_RT, Jtheta, Iphi_s )
                    H(Jtheta,Ir, S2O_H_RP)=H(Jtheta,Ir, S2O_H_RP)*SinTheta(Jtheta)-&           
                                FT(RC_H_RL)%CORR_MULT(1, Ir)*CORR_FUNC_H(S2O_H_RP, Jtheta, Iphi_s )
                ENDDO
            ENDDO

            DO Icmp=S2O_E_TT, S2O_E_RR
                DO Ir=1, Nr
                    G_E(Ir,Icmp)=G_E(Ir, Icmp)+SUM(E(:, Ir, Icmp)*W(:, Iphi_s))
                ENDDO
            ENDDO


            DO Icmp=S2O_H_TT, S2O_H_RP
                DO Ir=1, Nr
                    G_H(Ir,Icmp)=G_H(Ir, Icmp)+SUM(H(:, Ir, Icmp)*W(:, Iphi_s))
                ENDDO
            ENDDO
        ENDDO


        DO Ir=1, Nr
            G_E(Ir, S2O_E_TT)=G_E(Ir, S2O_E_TT)+FT(RC_E_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_TT)
            G_E(Ir, S2O_E_TP)=G_E(Ir, S2O_E_TP)+FT(RC_E_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_TP)
            G_E(Ir, S2O_E_PT)=G_E(Ir, S2O_E_PT)+FT(RC_E_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_PT)
            G_E(Ir, S2O_E_PP)=G_E(Ir, S2O_E_PP)+FT(RC_E_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_PP)




            G_E(Ir, S2O_E_TR)=G_E(Ir, S2O_E_TR)+FT(RC_E_LR)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_TR)
            G_E(Ir, S2O_E_PR)=G_E(Ir, S2O_E_PR)+FT(RC_E_LR)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_PR)
            G_E(Ir, S2O_E_RT)=G_E(Ir, S2O_E_RT)+FT(RC_E_RL)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_RT)
            G_E(Ir, S2O_E_RP)=G_E(Ir, S2O_E_RP)+FT(RC_E_RL)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_RP)

            G_H(Ir, S2O_H_TT)=G_H(Ir, S2O_H_TT)+FT(RC_H_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_H(S2O_H_TT)
            G_H(Ir, S2O_H_TP)=G_H(Ir, S2O_H_TP)+FT(RC_H_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_H(S2O_H_TP)
            G_H(Ir, S2O_H_PT)=G_H(Ir, S2O_H_PT)+FT(RC_H_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_H(S2O_H_PT)
            G_H(Ir, S2O_H_PP)=G_H(Ir, S2O_H_PP)+FT(RC_H_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_H(S2O_H_PP)

            G_H(Ir, S2O_H_TR)=G_H(Ir, S2O_H_TR)+FT(RC_H_LR)%CORR_MULT(1,Ir)*CORR_INTEGRAL_H(S2O_H_TR)
            G_H(Ir, S2O_H_TP)=G_H(Ir, S2O_H_TP)+FT(RC_H_LR)%CORR_MULT(1,Ir)*CORR_INTEGRAL_H(S2O_H_TP)
            G_H(Ir, S2O_H_RT)=G_H(Ir, S2O_H_RT)+FT(RC_H_RL)%CORR_MULT(1,Ir)*CORR_INTEGRAL_H(S2O_H_RT)
            G_H(Ir, S2O_H_RP)=G_H(Ir, S2O_H_RP)+FT(RC_H_RL)%CORR_MULT(1,Ir)*CORR_INTEGRAL_H(S2O_H_RP)
        ENDDO

        IF (CORR_TYPE(1)==MATCH_DIST_1 .OR. CORR_TYPE(2)==USE_CORR_FOR_COLLOCATION) THEN
            CALL INTEGRATE_ALONG_PHI_SINGLE(FT, TABLE, phi_s, phi_r, theta_s,&
            theta_r, Kphi, TMP) 
            G_E(:, S2O_E_TT)=G_E(:, S2O_E_TT)+TMP(:,1)
            CALL INTEGRATE_ALONG_THETA_SINGLE(FT, TABLE, phi_s, phi_r, theta_s,&
            theta_r, Ktheta, TMP)
            G_E(:, S2O_E_PP)=G_E(:, S2O_E_PP)+TMP(:,1)
        ENDIF
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_ALONG_THETA_SINGLE(FT, TABLE, phi_s,phi_r, theta_s,&
            theta_r, Ktheta, res_r_symm) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s(2), phi_r, theta_s(2), theta_r
        INTEGER,INTENT(IN)::Ktheta
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)
        REAL(DP):: ThetaNs(Ktheta), W(Ktheta)
        REAL(DP) :: Q_Sin_Theta_r
        REAL(DP) :: Q_Sin_Theta_s(Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta)
        REAL(DP)::a(Ktheta, 2)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr, 2, 2)
        COMPLEX(DP)::F0(Ktheta, FT(IE_LP)%Nrr)
        INTEGER ::  II(Ktheta,2)
        INTEGER ::  Ip2,  I,J
        REAL(DP) :: WW
        res_r_symm=C_ZERO

        IF ( theta_r>theta_s(1) .AND. theta_r<theta_s(2)) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_r,&
                ThetaNs(1:Ktheta/2),  W(1:Ktheta/2))
            CALL GET_GAUSS_WEIGHTS_NODES(theta_r, theta_s(2),&
                ThetaNs(Ktheta/2+1:Ktheta),  W(Ktheta/2+1:Ktheta))
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2),&
                ThetaNs,  W)
        ENDIF

        Q_delta_sin2=SIN ( (ThetaNs-theta_r)/R_TWO)**2
        Q_Sin_Theta_s=SIN (ThetaNs)
        Q_Sin_Theta_r=SIN (theta_r)

        DO Ip2=1,2


            a(:,Ip2)= Q_delta_sin2+&
                Q_Sin_Theta_r*Q_Sin_Theta_s*&
                SIN((phi_s(Ip2)-phi_r)/2.0_DP)**2
            a(:,Ip2)=SQRT(a(:,Ip2))

            II(:,Ip2)=GET_INTERVAL(a(:,Ip2),TABLE)
            F(:, :, Ip2,1)=&
                &CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II(:,Ip2), a(:,Ip2), FT(RC_E_LP))
            F(:, : , Ip2,2)=&
                &CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II(:,Ip2), a(:,Ip2), FT(RC_E_LT))
            DO I=1, FT(1)%Nrr
                F(:, I, Ip2, 1)=F(:, I, Ip2, 1)*Q_Sin_Theta_s*SIN(phi_s(Ip2)-phi_r)
                F(:, I, Ip2, 2)=F(:, I, Ip2, 2)*Q_Sin_Theta_s*SIN(phi_s(Ip2)-phi_r)
            ENDDO
        ENDDO

        F0=F(:, :,2,1)-F(:, :,1,1)
        
        WW=R_ZERO
        IF (IN_NORTH_POLAR_AREA_FOR_COLLOCATION2(theta_s, theta_r)) THEN
            DO I=1, FT(RC_E_LP)%Nrr
                DO J=1,Ktheta

                    F0(J, I)=F0( J, I)-FT(RC_E_LP)%CORR_MULT(1,I)*&
                        GET_CORRECTORS_FOR_E_LP_TT_POLAR(phi_r, theta_r, phi_s, ThetaNs(J))&
                        /Q_Sin_Theta_r


                ENDDO
            ENDDO
        ENDIF 
        IF (IN_SOUTH_POLAR_AREA_FOR_COLLOCATION2(theta_s, theta_r)) THEN
            DO I=1, FT(RC_E_LP)%Nrr
                DO J=1,Ktheta
                    F0(J, I)=F0( J, I)-FT(RC_E_LP)%CORR_MULT(1,I)*&
                        GET_CORRECTORS_FOR_E_LP_TT_POLAR(phi_r, PI-theta_r, phi_s, PI-ThetaNs(J))&
                        /Q_Sin_Theta_r
                ENDDO
            ENDDO
        ENDIF 

        DO I=1, FT(1)%Nrr
            res_r_symm(I,1)=res_r_symm(I,1)+ SUM(F0(:,I)*W)
        ENDDO

            IF (IN_NORTH_POLAR_AREA_FOR_COLLOCATION2(theta_s, theta_r)) THEN
                DO I=1, FT(RC_E_LP)%Nrr
                    res_r_symm(I,1)=res_r_symm(I,1)+ FT(RC_E_LP)%CORR_MULT(1,I)*&
                        GET_INTEGRALS_FOR_E_LP_TT_POLAR(phi_r, theta_r, phi_s,  theta_s)&
                        /Q_Sin_Theta_r
                ENDDO

            ENDIF

            IF (IN_SOUTH_POLAR_AREA_FOR_COLLOCATION2(theta_s, theta_r)) THEN
                DO I=1, FT(RC_E_LP)%Nrr
                        res_r_symm(I,1)=res_r_symm(I,1)+ FT(RC_E_LP)%CORR_MULT(1,I)*&
                            GET_INTEGRALS_FOR_E_LP_TT_POLAR(phi_r, PI-theta_r,&
                            phi_s, PI- theta_s([2,1]))&
                        /Q_Sin_Theta_r
                ENDDO
            ENDIF 

        F0=F(:, :,2,2)-F(:, :,1,2)
        DO I=1, FT(2)%Nrr
            res_r_symm(I,2)=res_r_symm(I,2)+ SUM(F0(:,I)*W)
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_ALONG_PHI_SINGLE(FT, TABLE, phi_s,phi_r, theta_s,&
            theta_r, Kphi, res_r_symm) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s(2), phi_r, theta_s(2), theta_r
        INTEGER,INTENT(IN)::Kphi
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)
        REAL(DP):: PhiNs(Kphi), W(Kphi)
        REAL(DP)::a(Kphi, 2), der_corr(Kphi)
        COMPLEX(DP)::F(Kphi, FT(IE_LP)%Nrr, 2, 2)
        COMPLEX(DP)::F0(Kphi, FT(IE_LP)%Nrr)
        INTEGER ::  II(Kphi,2)
        INTEGER ::  It2,  I

        res_r_symm=C_ZERO

        CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
            PhiNs,  W)
        DO It2=1,2
            a(:,It2)=GET_ANGLE_SIN_HALF(theta_s(It2), theta_r,&
                PhiNs, phi_r)

            II(:,It2)=GET_INTERVAL(a(:,It2),TABLE)

            F(:, :, It2, 1)=&
                &CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II(:,It2), a(:,It2), FT(RC_E_LP))
            F(:, :, It2, 2)=&
                &CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II(:,It2), a(:,It2), FT(RC_E_LT))

            der_corr=-R_TWO*GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r, theta_s(It2), phi_r, phiNs)

            DO I=1, FT(1)%Nrr
                F(:, I, It2, 1)=F(:, I, It2, 1)*der_corr
                F(:, I, It2, 2)=F(:, I, It2, 2)*der_corr
            ENDDO
        ENDDO

        F0=F(:, :,2,1)*SIN(theta_s(2))-F(:, :,1,1)*SIN(theta_s(1))
        DO I=1, FT(1)%Nrr
            res_r_symm(I,1)=res_r_symm(I,1)+ SUM(F0(:,I)*W)
        ENDDO

        F0=F(:, :,2,2)*SIN(theta_s(2))-F(:, :,1,2)*SIN(theta_s(1))
        DO I=1, FT(2)%Nrr
            res_r_symm(I,2)=res_r_symm(I,2)+ SUM(F0(:,I)*W)
        ENDDO

    ENDSUBROUTINE

    SUBROUTINE GET_EH_FIELDS_FROM_MANY_SRC(FT, TABLE,  phi_r, theta_r, phi_s,&
            theta_s, E, H, USE_CORR) 
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_E_LP:RC_H_RL)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:)
        COMPLEX(DP), INTENT(OUT) :: E(1:SIZE(phi_s),FT(RC_E_LP)%Nrr, DIPOLE_E_TT:DIPOLE_E_RR),&
            H(1:SIZE(phi_s),FT(RC_H_LP)%Nrr, DIPOLE_H_TT:DIPOLE_H_RP)
        LOGICAL,  INTENT(IN) :: USE_CORR
        REAL(DP)::a(SIZE(phi_s))
        INTEGER :: II (SIZE(phi_s))
        COMPLEX(DP) :: F_RR(SIZE(phi_s),FT(RC_E_LP)%Nrr)
        COMPLEX(DP) :: DER_F_E(SIZE(phi_s), FT(RC_E_LP)%Nrr,  RC_E_LR:RC_E_RL)
        COMPLEX(DP) :: DER_F_H(SIZE(phi_s), FT(RC_E_LP)%Nrr,  RC_H_LR:RC_H_RL)
        COMPLEX(DP) :: DER12_F_E(SIZE(phi_s), FT(RC_E_LP)%Nrr, 2, RC_E_LP:RC_E_LT)
        COMPLEX(DP) :: DER12_F_H(SIZE(phi_s), FT(RC_E_LP)%Nrr, 2, RC_H_LP:RC_H_LT)
        a=GET_ANGLE_SIN_HALF(theta_r,theta_s, phi_r, phi_s)

        II=GET_INTERVAL(a,TABLE)


        CALL PREPARE_SCALARS_DERIVATIVES_FOR_E(FT(RC_E_LP:RC_E_RR), II, a, DER12_F_E, DER_F_E, F_RR)
        CALL FINALIZE_DIPOLE_E_FIELDS(phi_r, theta_r, phi_s, theta_s, &
            F_RR, DER_F_E, DER12_F_E, E, USE_CORR)

        CALL PREPARE_SCALARS_DERIVATIVES_FOR_H(FT(RC_H_LP:RC_H_RL), II, a, DER12_F_H, DER_F_H, F_RR)
        CALL FINALIZE_DIPOLE_H_FIELDS(phi_r, theta_r, phi_s, theta_s, &
            DER_F_H, DER12_F_H, H)
    ENDSUBROUTINE

    PURE  SUBROUTINE PREPARE_SCALARS_DERIVATIVES_FOR_E(FT, II, a, DER12_F_E, DER_F_E, F_RR)
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_E_LP:)
        REAL(DP), INTENT(IN)::a(:)
        INTEGER, INTENT(IN) :: II (:)
        COMPLEX(DP), INTENT(OUT) :: F_RR(:,:)
        COMPLEX(DP), INTENT(OUT)  :: DER_F_E(1:, 1:,  RC_E_LR:)
        COMPLEX(DP), INTENT(OUT)  :: DER12_F_E(1:,1:, 1:, RC_E_LP:)

        DER12_F_E(:,:,:,RC_E_LP)=CALCULATE_FUNC_BY_TABLE_DERIVATIVES_12(II, a, FT(RC_E_LP))
        DER12_F_E(:,:,:,RC_E_LT)=CALCULATE_FUNC_BY_TABLE_DERIVATIVES_12(II, a, FT(RC_E_LT))

        DER_F_E(:,:,RC_E_LR)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_E_LR))
        DER_F_E(:,:,RC_E_RL)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_E_RL))

        F_RR(:,:)=CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_RR))
    ENDSUBROUTINE

    PURE SUBROUTINE PREPARE_SCALARS_DERIVATIVES_FOR_H(FT, II, a, DER12_F_H, DER_F_H, F_RR)
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_H_LP:)
        REAL(DP), INTENT(IN)::a(:)
        INTEGER, INTENT(IN) :: II (:)
        COMPLEX(DP), INTENT(OUT) :: F_RR(:,:)
        COMPLEX(DP), INTENT(OUT)  :: DER_F_H(1:, 1:,  RC_H_LR:)
        COMPLEX(DP), INTENT(OUT)  :: DER12_F_H(1:,1:, 1:, RC_H_LP:)

        DER12_F_H(:,:,:,RC_H_LP)=CALCULATE_FUNC_BY_TABLE_DERIVATIVES_12(II, a, FT(RC_H_LP))
        DER12_F_H(:,:,:,RC_H_LT)=CALCULATE_FUNC_BY_TABLE_DERIVATIVES_12(II, a, FT(RC_H_LT))

        DER_F_H(:,:,RC_H_LR)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_LR))
        DER_F_H(:,:,RC_H_RL)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_RL))

        F_RR(:,:)=CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_RL))
    ENDSUBROUTINE

    SUBROUTINE FINALIZE_DIPOLE_E_FIELDS(phi_r, theta_r, phi_s, theta_s, &
            F_RR, DER_F_E, DER12_F_E, E, USE_CORR)
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:)
        COMPLEX(DP), INTENT(IN) :: F_RR(:,:)
        COMPLEX(DP), INTENT(IN)  :: DER_F_E(1:, 1:,  RC_E_LR:)
        COMPLEX(DP), INTENT(IN)  :: DER12_F_E(1:,1:, 1:, RC_E_LP:)
        COMPLEX(DP), INTENT(OUT) :: E(:,:, DIPOLE_E_TT:)
        LOGICAL,  INTENT(IN) :: USE_CORR
        
        IF ( .NOT. USE_CORR) THEN
            E(:,:, DIPOLE_E_TT)=FINALIZE_G_E_THETA_THETA(phi_r,theta_r, phi_s,&
                theta_s, DER12_F_E)
        ELSE
            E(:,:, DIPOLE_E_TT)=FINALIZE_G_E_THETA_THETA_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
                theta_s, DER12_F_E)
        ENDIF
        E(:,:, DIPOLE_E_TP)=FINALIZE_G_E_THETA_PHI  (phi_r,theta_r, phi_s,&
            theta_s, DER12_F_E)
        E(:,:, DIPOLE_E_TR)=FINALIZE_G_E_THETA_R    (phi_r,theta_r, phi_s,&
            theta_s, DER_F_E(:,:,RC_E_LR))

        E(:,:, DIPOLE_E_PT)=FINALIZE_G_E_PHI_THETA(phi_r,theta_r, phi_s,&
            theta_s, DER12_F_E)
        IF ( .NOT. USE_CORR) THEN
            E(:,:, DIPOLE_E_PP)=FINALIZE_G_E_PHI_PHI(phi_r,theta_r, phi_s,&
                theta_s, DER12_F_E)
        ELSE
            E(:,:, DIPOLE_E_PP)=FINALIZE_G_E_PHI_PHI_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
                theta_s, DER12_F_E)
        ENDIF
        E(:,:, DIPOLE_E_PR)=FINALIZE_G_E_PHI_R   (phi_r,theta_r, phi_s,&
            theta_s, DER_F_E(:,:,RC_E_LR))

        E(:,:, DIPOLE_E_RT)=FINALIZE_G_E_R_THETA(phi_r,theta_r, phi_s,&
            theta_s, DER_F_E(:,:,RC_E_RL))
        E(:,:, DIPOLE_E_RP)=FINALIZE_G_E_R_PHI(phi_r,theta_r, phi_s,&
            theta_s, DER_F_E(:,:,RC_E_RL))
        E(:,:, DIPOLE_E_RR)=FINALIZE_G_E_R_R  (phi_r,theta_r, phi_s,&
            theta_s, F_RR)
    ENDSUBROUTINE


   PURE SUBROUTINE FINALIZE_DIPOLE_H_FIELDS(phi_r, theta_r, phi_s, theta_s, &
            DER_F_H, DER12_F_H, H)
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:)
        COMPLEX(DP), INTENT(IN)  :: DER_F_H(1:, 1:,  RC_H_LR:)
        COMPLEX(DP), INTENT(IN)  :: DER12_F_H(1:,1:, 1:, RC_H_LP:)
        COMPLEX(DP), INTENT(OUT) :: H(:,:, DIPOLE_H_TT:)

        H(:,:, DIPOLE_H_TT)=FINALIZE_G_H_THETA_THETA(phi_r,theta_r, phi_s,&
            theta_s, DER12_F_H)
        H(:,:, DIPOLE_H_TP)=FINALIZE_G_H_THETA_PHI  (phi_r,theta_r, phi_s,&
            theta_s, DER12_F_H)
        H(:,:, DIPOLE_H_TR)=FINALIZE_G_H_THETA_R    (phi_r,theta_r, phi_s,&
            theta_s, DER_F_H(:,:,RC_H_LR))

        H(:,:, DIPOLE_H_PT)=FINALIZE_G_H_PHI_THETA(phi_r,theta_r, phi_s,&
            theta_s, DER12_F_H)
        H(:,:, DIPOLE_H_PP)=FINALIZE_G_H_PHI_PHI(phi_r,theta_r, phi_s,&
            theta_s, DER12_F_H)
        H(:,:, DIPOLE_H_PR)=FINALIZE_G_H_PHI_R   (phi_r,theta_r, phi_s,&
            theta_s, DER_F_H(:,:,RC_H_LR))

        H(:,:, DIPOLE_H_RT)=FINALIZE_G_H_R_THETA(phi_r,theta_r, phi_s,&
            theta_s, DER_F_H(:,:,RC_H_RL))
        H(:,:, DIPOLE_H_RP)=FINALIZE_G_H_R_PHI(phi_r,theta_r, phi_s,&
            theta_s, DER_F_H(:,:,RC_H_RL))
    ENDSUBROUTINE

    !--------------------  MANY SOURCES ----------------------------------------!

    INCLUDE "include/Lateral/S2O_E_NOT_CACHED_INC.F90"
    INCLUDE "include/Lateral/S2O_E_CORR_INC.F90"

#ifdef site2site
    INCLUDE "include/Lateral/S2O_E_SITE_TO_SITE_INC.F90"
#endif

    INCLUDE "include/Lateral/S2O_H_NOT_CACHED_INC.F90"

#ifdef site2site
    INCLUDE "include/Lateral/S2O_H_SITE_TO_SITE_INC.F90"
#endif
    !---------------------------------------------------------------------------------!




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

ENDMODULE
