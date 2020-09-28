MODULE  INTEGRATE_RECV_OUTSIDE_SOURCE_MODULE
    USE TABLE_FUNCTIONS, &
        & CALCULATE_FUNC_BY_TABLE_DERIVATIVE=>CALCULATE_DERIV_1_BY_TABLE,&
        & CALCULATE_FUNC_BY_TABLE_DERIVATIVES_12=>CALCULATE_DERIV_12_BY_TABLE
    USE GEMMIE_CONSTANTS
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE INTEGRATION_TRICKS
    USE EXPAND_GREEN_SCALARS_MODULE
    USE Lateral_Integration_Utilities
    USE LOGGER_MODULE
    USE MPI_UTILITIES_MODULE
    USE TIMER_MODULE
    IMPLICIT NONE

    PRIVATE
    INTERFACE FINALIZE_G_E_THETA_THETA 
        MODULE PROCEDURE FINALIZE_G_E_THETA_THETA_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    
    INTERFACE FINALIZE_G_E_THETA_R 
        MODULE PROCEDURE FINALIZE_G_E_THETA_R_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    
    INTERFACE FINALIZE_G_E_PHI_PHI 
        MODULE PROCEDURE FINALIZE_G_E_PHI_PHI_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 


    INTERFACE FINALIZE_G_E_R_THETA 
        MODULE PROCEDURE FINALIZE_G_E_R_THETA_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 

    INTERFACE FINALIZE_G_E_R_R 
        MODULE PROCEDURE FINALIZE_G_E_R_R_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_H_THETA_THETA 
        MODULE PROCEDURE FINALIZE_G_H_THETA_THETA_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_H_THETA_PHI 
        MODULE PROCEDURE FINALIZE_G_H_THETA_PHI_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_H_THETA_R 
        MODULE PROCEDURE FINALIZE_G_H_THETA_R_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_H_PHI_THETA 
        MODULE PROCEDURE FINALIZE_G_H_PHI_THETA_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_H_PHI_PHI 
        MODULE PROCEDURE FINALIZE_G_H_PHI_PHI_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_H_PHI_R 
        MODULE PROCEDURE FINALIZE_G_H_PHI_R_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_H_R_THETA 
        MODULE PROCEDURE FINALIZE_G_H_R_THETA_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_H_R_PHI 
        MODULE PROCEDURE FINALIZE_G_H_R_PHI_MANY_SRC_ALONG_PHI_NOT_CACHED 
    END INTERFACE 
    
    !INCLUDE 'include/Lateral/S2O_INTERFACES_NOT_CACHED_INC.F90'
#ifdef site2site
    INCLUDE 'include/Lateral/S2O_INTERFACES_SITE_TO_SITE_INC.F90'
#endif
    
    INTEGER, PARAMETER :: MAGICK_N_THETA=16
    

    PUBLIC :: INTEGRATE_EJ_AND_HJ_TENSORS_RECV_OUTSIDE_SRC
    PUBLIC :: INTEGRATE_EJ_TENSORS_RECV_OUTSIDE_SRC


CONTAINS


    SUBROUTINE INTEGRATE_EJ_AND_HJ_TENSORS_RECV_OUTSIDE_SRC(CORR_TYPE, FT, TABLE, phi_r, theta_r, phi_s,&
            theta_s, Kphi, Ktheta, G_E, G_H) 
        INTEGER, INTENT(IN) :: CORR_TYPE(2)
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_E_LP:RC_H_RL)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)  :: Kphi, Ktheta
        COMPLEX(DP), INTENT(OUT) :: G_E(FT(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR ),&
            G_H(FT(RC_H_LP)%Nrr, S2O_H_TT:S2O_H_RP)

        COMPLEX(DP) :: TMP_E(FT(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR ),&
            TMP_H(FT(RC_H_LP)%Nrr, S2O_H_TT:S2O_H_RP)
        REAL(DP)::Phi(Kphi, Ktheta), W(Kphi, Ktheta), Theta(Kphi, Ktheta)
        REAL(DP) :: SinTheta(Ktheta)
        INTEGER :: Itheta_s,  Ir, Icmp, Nr
        COMPLEX(DP) :: E(Kphi,FT(RC_E_LP)%Nrr,  DIPOLE_E_TT:DIPOLE_E_RR),&
            H(Ktheta,FT(RC_H_LP)%Nrr, DIPOLE_H_TT:DIPOLE_H_RP)
        INTEGER :: Jphi, I_cmp
        LOGICAL :: USE_CORR

        USE_CORR= CORR_TYPE(2)==USE_CORR_FOR_COLLOCATION
        
        IF (CORR_TYPE(1)==MATCH_DIST_1 .OR. CORR_TYPE(1)==MATCH_DIST_2 ) THEN 
            CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r, phi_r, SIN(theta_r), theta_s(1), theta_s(2),&
                phi_s(1), phi_s(2), Ktheta/2, Kphi/2, Theta, Phi, W)
        ELSE
           CALL GET_GAUSS_WEIGHTS_NODES(&
               &phi_s(1), phi_s(2),&
               &theta_s(1), theta_s(2), Phi, Theta, W)
        ENDIF

        G_E=C_ZERO
        G_H=C_ZERO
        Nr=FT(RC_E_LP)%Nrr


        DO Itheta_s=1, Ktheta

            CALL GET_EH_FIELDS_FROM_MANY_SRC(USE_CORR, FT, TABLE,  phi_r, theta_r, Phi(:,Itheta_s),&
                Theta(:,Itheta_s), E, H)

            SinTheta=SIN(Theta(:, Itheta_s))

            IF ( .NOT. USE_CORR) THEN
                DO I_cmp=S2O_E_TT, S2O_E_RR
                    DO Ir=1, Nr
                        DO Jphi=1, Kphi
                            E(Jphi,Ir, I_cmp)=E(Jphi,Ir, I_cmp)*SinTheta(Jphi)             
                        ENDDO
                    ENDDO
                ENDDO

                DO I_cmp=S2O_H_TT, S2O_H_RP
                    DO Ir=1, Nr
                        DO Jphi=1, Kphi
                            H(Jphi,Ir, I_cmp)=H(Jphi,Ir, I_cmp)*SinTheta(Jphi)             
                        ENDDO
                    ENDDO
                ENDDO
            ENDIF
            
            DO Icmp=S2O_E_TT, S2O_E_RR
                DO Ir=1, Nr
                    G_E(Ir,Icmp)=G_E(Ir, Icmp)+SUM(E(:, Ir, Icmp)*W(:, Itheta_s))
                ENDDO
            ENDDO


            DO Icmp=S2O_H_TT, S2O_H_RP
                DO Ir=1, Nr
                    G_H(Ir,Icmp)=G_H(Ir, Icmp)+SUM(H(:, Ir, Icmp)*W(:, Itheta_s))
                ENDDO
            ENDDO
        ENDDO



        IF (USE_CORR) THEN    
            CALL INTEGRATE_ALONG_PHI_SINGLE_NUMERICALLY(FT, TABLE, phi_s, phi_r, theta_s,&
                theta_r, Kphi, TMP_E, TMP_H)

            G_E=G_E+TMP_E
            G_H=G_H+TMP_H
        ENDIF

        CALL INTEGRATE_ALONG_THETA_SINGLE_NUMERICALLY(.FALSE., FT, TABLE, phi_s, phi_r, theta_s,&
            theta_r, Ktheta, TMP_E, TMP_H) ! ???

        G_E=G_E+TMP_E
        G_H=G_H+TMP_H

    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_EJ_TENSORS_RECV_OUTSIDE_SRC(CORR_TYPE, FT, TABLE, phi_r, theta_r, phi_s,&
            theta_s, Kphi, Ktheta, G_E) 
        INTEGER, INTENT(IN) :: CORR_TYPE(2)
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_E_LP:RC_H_RL)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)  :: Kphi, Ktheta
        COMPLEX(DP), INTENT(OUT) :: G_E(FT(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR )

        COMPLEX(DP) :: TMP_E(FT(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR )

        REAL(DP)::Phi(Kphi, Ktheta), W(Kphi, Ktheta), Theta(Kphi, Ktheta)
        REAL(DP) :: SinTheta(Ktheta)
        INTEGER :: Itheta_s,  Ir, Icmp, Nr
        COMPLEX(DP) :: E(Kphi,FT(RC_E_LP)%Nrr,  DIPOLE_E_TT:DIPOLE_E_RR)
        INTEGER :: Jphi, I_cmp
        LOGICAL :: USE_CORR

        USE_CORR= CORR_TYPE(2)==USE_CORR_FOR_COLLOCATION
        
        IF (CORR_TYPE(1)==MATCH_DIST_1 .OR. CORR_TYPE(1)==MATCH_DIST_2 ) THEN 
            CALL GET_GAUSS_WEIGHTS_NODES_2D_ELLIPTIC(theta_r, phi_r, SIN(theta_r), theta_s(1), theta_s(2),&
                phi_s(1), phi_s(2), Ktheta/2, Kphi/2, Theta, Phi, W)
        ELSE
           CALL GET_GAUSS_WEIGHTS_NODES(&
               &phi_s(1), phi_s(2),&
               &theta_s(1), theta_s(2), Phi, Theta, W)
        ENDIF

        G_E=C_ZERO
        Nr=FT(RC_E_LP)%Nrr


        DO Itheta_s=1, Ktheta

            CALL GET_EH_FIELDS_FROM_MANY_SRC(USE_CORR, FT, TABLE,  phi_r, theta_r, Phi(:,Itheta_s),&
                Theta(:,Itheta_s), E)

            SinTheta=SIN(Theta(:, Itheta_s))

            IF ( .NOT. USE_CORR) THEN
                DO I_cmp=S2O_E_TT, S2O_E_RR
                    DO Ir=1, Nr
                        DO Jphi=1, Kphi
                            E(Jphi,Ir, I_cmp)=E(Jphi,Ir, I_cmp)*SinTheta(Jphi)             
                        ENDDO
                    ENDDO
                ENDDO
            ENDIF
            
            DO Icmp=S2O_E_TT, S2O_E_RR
                DO Ir=1, Nr
                    G_E(Ir,Icmp)=G_E(Ir, Icmp)+SUM(E(:, Ir, Icmp)*W(:, Itheta_s))
                ENDDO
            ENDDO

        ENDDO



        IF (USE_CORR) THEN    
            CALL INTEGRATE_ALONG_PHI_SINGLE_NUMERICALLY(FT, TABLE, phi_s, phi_r, theta_s,&
                theta_r, Kphi, TMP_E)
            G_E=G_E+TMP_E
        ENDIF

        CALL INTEGRATE_ALONG_THETA_SINGLE_NUMERICALLY(.FALSE., FT, TABLE, phi_s, phi_r, theta_s,&
            theta_r, Ktheta, TMP_E) ! ???

        G_E=G_E+TMP_E

    ENDSUBROUTINE


    PURE SUBROUTINE CORRECT_G_E_FUNC_NEAR_POLES(FT, phi_r, theta_r, phi_s,&
            theta_s, Phi, Theta, J_theta, G_E) 
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_E_LP:RC_H_RL)
        REAL(DP), INTENT(IN)  :: phi_r,theta_r
        REAL(DP), INTENT(IN) :: Phi(:, :), Theta(:, :)
        REAL(DP),INTENT(IN) :: phi_s(2),theta_s(2)
        INTEGER, INTENT(IN) :: J_theta
        COMPLEX(DP), INTENT(OUT) :: G_E(:, :, S2O_E_TT:)

        REAL(DP) :: CORR_FUNC_E(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: sin_dphi(2), sin_dphi2, cos_dphi(2), dtheta, sin_site
        REAL(DP) ::  c_r
        INTEGER :: J_phi, Ir

        c_r=SIN(theta_r)
        dtheta=theta_s(2)-theta_s(1)
        DO Ir=1, SIZE(G_E,2)
            DO J_phi=1, SIZE(G_E,1)
                sin_dphi2=SIN ( (phi_r-Phi(J_theta, J_phi))/R_TWO)**2
                sin_site = SIN (phi_r- Phi(J_theta, J_phi))

                CALL GET_CORRECTORS_FOR_E_LP_POLAR(&
                    sin_dphi2, sin_site,  theta_r, Theta(J_theta, J_phi),&
                    dtheta, c_r, CORR_FUNC_E(:))

 !               G_E(J_phi, Ir, S2O_E_TT)=G_E(J_phi, Ir, S2O_E_TT)-&
  !                  FT(RC_E_LP)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_TT)

                G_E(J_phi, Ir, S2O_E_TP)=G_E(J_phi, Ir, S2O_E_TP)-&
                    FT(RC_E_LP)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_TP)

                G_E(J_phi, Ir, S2O_E_PT)=G_E(J_phi, Ir, S2O_E_PT)-&
                    FT(RC_E_LP)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_PT)

!                G_E(J_phi, Ir, S2O_E_PP)=G_E(J_phi, Ir, S2O_E_PP)-&
!                    FT(RC_E_LP)%CORR_MULT(1, Ir)*CORR_FUNC_E(S2O_E_PP)
            ENDDO
        ENDDO
    ENDSUBROUTINE

   PURE SUBROUTINE CORRECT_G_E_INTEGRAL_NEAR_POLES(FT, phi_r, theta_r, phi_s,&
            theta_s, G_E) 
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_E_LP:RC_H_RL)
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(2),theta_s(2)
        COMPLEX(DP), INTENT(INOUT) :: G_E(FT(RC_E_LP)%Nrr, S2O_E_TT: S2O_E_RR )

        REAL(DP) :: CORR_INTEGRAL_E(S2O_E_TT:S2O_E_RR)
        REAL(DP) :: sin_dphi(2), sin_dphi2, cos_dphi(2), dtheta, sin_site
        REAL(DP) :: c_s, c_r, c, c2
        INTEGER :: Ir
        
        c_r=SIN(theta_r)

        sin_dphi=SIN(phi_r-phi_s)
        cos_dphi=COS(phi_r-phi_s)
        CALL GET_INTEGRALS_FOR_E_LP_POLAR(sin_dphi, cos_dphi, theta_r,  theta_s, c_r, CORR_INTEGRAL_E)

        DO Ir=1, SIZE(G_E,1)
        !    G_E(Ir, S2O_E_TT)=G_E(Ir, S2O_E_TT)+FT(RC_E_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_TT)
            G_E(Ir, S2O_E_TP)=G_E(Ir, S2O_E_TP)+FT(RC_E_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_TP)
            G_E(Ir, S2O_E_PT)=G_E(Ir, S2O_E_PT)+FT(RC_E_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_PT)
         !   G_E(Ir, S2O_E_PP)=G_E(Ir, S2O_E_PP)+FT(RC_E_LP)%CORR_MULT(1,Ir)*CORR_INTEGRAL_E(S2O_E_PP)
        ENDDO
    ENDSUBROUTINE

   PURE SUBROUTINE INTEGRATE_ALONG_THETA_SINGLE_NUMERICALLY(USE_CORR, FT, TABLE, phi_s, phi_r, theta_s,&
            theta_r, Ktheta, G_E, G_H) 
        LOGICAL, INTENT(IN) :: USE_CORR
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s(2), phi_r, theta_s(2), theta_r
        INTEGER,INTENT(IN)::Ktheta
        COMPLEX(DP), INTENT(INOUT) :: G_E(FT(1)%Nrr, S2O_E_TT: S2O_E_RR)
        COMPLEX(DP), OPTIONAL, INTENT(INOUT) :: G_H(FT(1)%Nrr, S2O_H_TT: S2O_H_RP)

        COMPLEX(DP) :: G_E1(FT(1)%Nrr, S2O_E_TT: S2O_E_RR)
        COMPLEX(DP) :: G_H1(FT(1)%Nrr, S2O_H_TT: S2O_H_RP)

        REAL(DP):: Theta(Ktheta), W(Ktheta), SinTheta(Ktheta)
        INTEGER ::  J_theta
        LOGICAL :: in_cell

        in_cell= (theta_r>theta_s(1) .AND. theta_r<theta_s(2)) .AND. MODULO(Ktheta,2)==0

        IF ( in_cell) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_r,&
                Theta(1:Ktheta/2),  W(1:Ktheta/2))
            CALL GET_GAUSS_WEIGHTS_NODES(theta_r, theta_s(2),&
                Theta(Ktheta/2+1:Ktheta),  W(Ktheta/2+1:Ktheta))
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2),&
                Theta,  W)
        ENDIF
        SinTheta=SIN(Theta)
        G_E=C_ZERO
        IF (PRESENT(G_H)) THEN
            G_H=C_ZERO
            IF (.NOT. USE_CORR) THEN
                DO J_theta=1, Ktheta
                    CALL INTEGRATE_ALONG_PHI_S_ANALYTICALLY(FT, TABLE, phi_s, phi_r, Theta(J_theta),&
                        theta_r, G_E1, G_H1)

                    G_E=G_E+G_E1*W(J_theta)!*SinTheta(J_theta)
                    G_H=G_H+G_H1*W(J_theta)!*SinTheta(J_theta)
                ENDDO
            ELSE
                DO J_theta=1, Ktheta
                    CALL INTEGRATE_ALONG_PHI_S_ANALYTICALLY_CORR(FT, TABLE, phi_s, phi_r, Theta(J_theta),&
                        theta_r, G_E1, G_H1)

                    G_E=G_E+G_E1*W(J_theta)
                    G_H=G_H+G_H1*W(J_theta)
                ENDDO
                CALL INTEGRATE_ALONG_PHI_THETA_ANALYTICALLY(FT, TABLE, phi_s, phi_r, theta_s,&
                    theta_r, G_E1, G_H1) 
                G_E(:,S2O_E_TP)=G_E(:,S2O_E_TP)+G_E1(:, S2O_E_TP)
                G_E(:,S2O_E_PT)=G_E(:,S2O_E_PT)+G_E1(:, S2O_E_PT)

                G_H(:,S2O_H_TT)=G_H(:,S2O_H_TT)+G_H1(:, S2O_H_TT)
                G_H(:,S2O_H_PP)=G_H(:,S2O_H_PP)+G_H1(:, S2O_H_PP)
            ENDIF
        ELSE
            IF (.NOT. USE_CORR) THEN
                DO J_theta=1, Ktheta
                    CALL INTEGRATE_ALONG_PHI_S_ANALYTICALLY(FT, TABLE, phi_s, phi_r, Theta(J_theta),&
                        theta_r, G_E1)
                    G_E=G_E+G_E1*W(J_theta)!*SinTheta(J_theta)
                ENDDO
            ELSE
                DO J_theta=1, Ktheta
                    CALL INTEGRATE_ALONG_PHI_S_ANALYTICALLY_CORR(FT, TABLE, phi_s, phi_r, Theta(J_theta),&
                        theta_r, G_E1)
                    G_E=G_E+G_E1*W(J_theta)
                ENDDO
                CALL INTEGRATE_ALONG_PHI_THETA_ANALYTICALLY(FT, TABLE, phi_s, phi_r, theta_s,&
                    theta_r, G_E1) 
                G_E(:,S2O_E_TP)=G_E(:,S2O_E_TP)+G_E1(:, S2O_E_TP)
                G_E(:,S2O_E_PT)=G_E(:,S2O_E_PT)+G_E1(:, S2O_E_PT)
            ENDIF
        ENDIF
    ENDSUBROUTINE


   PURE SUBROUTINE INTEGRATE_ALONG_PHI_SINGLE_NUMERICALLY(FT, TABLE, phi_s, phi_r, theta_s,&
            theta_r, Kphi, G_E, G_H) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s(2), phi_r, theta_s(2), theta_r
        INTEGER,INTENT(IN)::Kphi
        COMPLEX(DP), INTENT(INOUT) :: G_E(FT(1)%Nrr, S2O_E_TT: S2O_E_RR)
        COMPLEX(DP), OPTIONAL, INTENT(INOUT) :: G_H(FT(1)%Nrr, S2O_H_TT: S2O_H_RP)

        COMPLEX(DP) :: G_E1(FT(1)%Nrr, S2O_E_TT: S2O_E_RR)
        COMPLEX(DP) :: G_H1(FT(1)%Nrr, S2O_H_TT: S2O_H_RP)

        REAL(DP):: Phi(Kphi), W(Kphi)
        INTEGER ::  J_phi
        LOGICAL :: in_cell

        in_cell= (phi_r>phi_s(1) .AND. phi_r<phi_s(2)) .AND. MODULO(Kphi,2)==0

        IF ( in_cell) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_r,&
                Phi(1:Kphi/2),  W(1:Kphi/2))
            CALL GET_GAUSS_WEIGHTS_NODES(phi_r, phi_s(2),&
                Phi(Kphi/2+1:Kphi),  W(Kphi/2+1:Kphi))
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                Phi,  W)
        ENDIF

        G_E=C_ZERO
        IF (PRESENT(G_H)) THEN
            G_H=C_ZERO
            DO J_phi=1, Kphi
                CALL INTEGRATE_ALONG_THETA_S_ANALYTICALLY(FT, TABLE, theta_s, theta_r, Phi(J_phi),&
                    phi_r, G_E1, G_H1)

                G_E=G_E+G_E1*W(J_phi)
                G_H=G_H+G_H1*W(J_phi)
            ENDDO
        ELSE
            DO J_phi=1, Kphi
                CALL INTEGRATE_ALONG_THETA_S_ANALYTICALLY(FT, TABLE, theta_s, theta_r, Phi(J_phi),&
                    phi_r, G_E1)
                G_E=G_E+G_E1*W(J_phi)
            ENDDO
        ENDIF
    ENDSUBROUTINE

   PURE SUBROUTINE INTEGRATE_ALONG_PHI_S_ANALYTICALLY(FT, TABLE, phi_s, phi_r, theta_s,&
            theta_r, G_E, G_H) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s(2), phi_r, theta_s, theta_r
        COMPLEX(DP), INTENT(OUT) :: G_E(FT(1)%Nrr, S2O_E_TT: S2O_E_RR)
        COMPLEX(DP), OPTIONAL,  INTENT(OUT) :: G_H(FT(1)%Nrr, S2O_H_TT: S2O_H_RP)
        REAL(DP) :: Q_Sin_Theta_r
        REAL(DP) :: Q_Sin_Theta_s
        REAL(DP) :: Q_Cos_Theta_r
        REAL(DP) :: Q_Cos_Theta_s
        REAL(DP) :: Q_delta_sin2
        REAL(DP) :: Q_sin_phi(2)
        REAL(DP) :: Q_cos_phi(2)
        REAL(DP) :: D_theta_r_mult(2)
        REAL(DP) :: D_theta_s_mult(2)
        REAL(DP) :: D_phi_r_mult(2)
        REAL(DP)::a(2)
        COMPLEX(DP)::F(2, FT(1)%Nrr, 1: 9)
        COMPLEX(DP)::F0(2)
        INTEGER ::  II(2)
        INTEGER ::  Ip2,  I

        G_E=C_ZERO

        Q_Sin_Theta_r=SIN(theta_r)
        Q_Sin_Theta_s=SIN(theta_s)

        Q_Cos_Theta_r=COS(theta_r)
        Q_Cos_Theta_s=COS(theta_s)

        Q_delta_sin2=SIN((theta_r-theta_s)/R_TWO)**2

        Q_sin_phi=SIN(phi_r-phi_s)
        Q_cos_phi=COS(phi_r-phi_s)

        D_theta_r_mult=-Q_Sin_Theta_r*Q_Cos_Theta_s+&
            Q_Cos_Theta_r*Q_Sin_Theta_s*Q_cos_phi

        D_theta_s_mult=-Q_Sin_Theta_s*Q_Cos_Theta_r+&
            Q_Cos_Theta_s*Q_Sin_Theta_r*Q_cos_phi

        D_phi_r_mult=-Q_sin_phi

        DO Ip2=1,2
            a(Ip2)=Q_delta_sin2+Q_Sin_Theta_r*Q_Sin_Theta_s*&
                SIN((phi_s(Ip2)-phi_r)/2.0_DP)**2
        ENDDO
        a=SQRT(a)

        II=GET_INTERVAL(a, TABLE)


        F(:, :, RC_E_LT) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_E_LT))
        F(:, :, RC_E_LP) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_E_LP))
        F(:, :, RC_E_LR) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_LR))
        F(:, :, RC_E_RL) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_RL))


        DO I=1, FT(1)%Nrr
            !-------------------------------- G^E_TT
            DO Ip2=1,2
                F0(Ip2)=F(Ip2, I, RC_E_LT)*D_phi_r_mult(Ip2)*Q_Sin_Theta_s
            ENDDO

            G_E(I ,S2O_E_TT)=F0(2)-F0(1)


            !-------------------------------- G^E_TP
            DO Ip2=1,2
                F0(Ip2)=F(Ip2, I, RC_E_LT)*D_theta_s_mult(Ip2)/Q_Sin_Theta_r*Q_Sin_Theta_s
                F0(Ip2)=F0(Ip2)+F(Ip2, I, RC_E_LP)*D_theta_r_mult(Ip2)
            ENDDO
            G_E(I, S2O_E_TP)=F0(2)-F0(1)

            !-------------------------------- G^E_TR
            ! G_E(I, S2O_E_TR)=C_ZERO

            !-------------------------------- G^E_PT
            DO Ip2=1,2
                F0(Ip2)=-F(Ip2, I, RC_E_LT)*D_theta_r_mult(Ip2)
                F0(Ip2)=F0(Ip2)-F(Ip2, I, RC_E_LP)*D_theta_s_mult(Ip2)&
                    /Q_Sin_Theta_r*Q_Sin_Theta_s
            ENDDO

            G_E(I, S2O_E_PT)=F0(2)-F0(1)

            !-------------------------------- G^E_PP
            DO Ip2=1,2
                F0(Ip2)=F(Ip2, I, RC_E_LP)*D_phi_r_mult(Ip2)*Q_Sin_Theta_s
            ENDDO

            G_E(I ,S2O_E_PP)=F0(2)-F0(1)

            !-------------------------------- G^E_PR
            DO Ip2=1,2
                F0(Ip2)=-F(Ip2, I, RC_E_LR)/Q_Sin_Theta_r*Q_Sin_Theta_s
            ENDDO

            G_E(I ,S2O_E_PR)=F0(2)-F0(1)

            !-------------------------------- G^E_RT
            ! G_E(I, S2O_E_RT)=C_ZERO

            !-------------------------------- G^E_RP
            DO Ip2=1,2
                F0(Ip2)=-F(Ip2, I, RC_E_RL)
            ENDDO

            G_E(I ,S2O_E_RP)=F0(2)-F0(1)

            !-------------------------------- G^E_RR

            ! G_E(I, S2O_E_RR)=C_ZERO
            !==============================================================================!
        ENDDO

        IF (PRESENT(G_H)) THEN 
            G_H=C_ZERO
            F(:, :, RC_H_LT) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_LT))
            F(:, :, RC_H_LP) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_LP))
            F(:, :, RC_H_LR) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_LR))
            F(:, :, RC_H_RL) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_RL))

            DO I=1, FT(1)%Nrr
                !-------------------------------- G^H_TT   !! ??
                DO Ip2=1,2
                    F0(Ip2)=F(Ip2, I, RC_H_LT)*D_theta_r_mult(Ip2)
                    F0(Ip2)=F0(Ip2)-F(Ip2, I, RC_H_LP)*D_theta_s_mult(Ip2)&
                        /Q_Sin_Theta_r*Q_Sin_Theta_s
                ENDDO

                G_H(I ,S2O_H_TT)=F0(2)-F0(1)

                !-------------------------------- G^H_TP   !! ??
                DO Ip2=1,2
                    F0(Ip2)=F(Ip2, I, RC_H_LP)*D_phi_r_mult(Ip2)*Q_Sin_Theta_s
                ENDDO
                G_H(I, S2O_H_TP)=F0(2)-F0(1)

                !-------------------------------- G^H_TR
                DO Ip2=1,2
                    F0(Ip2)=-F(Ip2, I, RC_H_LR)/Q_Sin_Theta_r*Q_Sin_Theta_s
                ENDDO
                G_H(I, S2O_H_TR)=F0(2)-F0(1)

                !-------------------------------- G^H_PT
                DO Ip2=1,2
                    F0(Ip2)=F(Ip2, I, RC_H_LT)*D_phi_r_mult(Ip2)*Q_Sin_Theta_s
                ENDDO

                G_H(I ,S2O_H_PT)=F0(2)-F0(1)
                !-------------------------------- G^H_PP  !! ??
                DO Ip2=1,2
                    F0(Ip2)=F(Ip2, I, RC_H_LT)*D_theta_s_mult(Ip2)/Q_Sin_Theta_r*Q_Sin_Theta_s
                    F0(Ip2)=F0(Ip2)-F(Ip2, I, RC_H_LP)*D_theta_r_mult(Ip2)
                ENDDO

                G_H(I ,S2O_H_PP)=F0(2)-F0(1)
                !-------------------------------- G^H_RT

                DO Ip2=1,2
                    F0(Ip2)=F(Ip2, I, RC_H_RL)
                ENDDO
                G_H(I, S2O_H_RT)=F0(2)-F0(1)
            ENDDO
        ENDIF
    ENDSUBROUTINE

   PURE SUBROUTINE INTEGRATE_ALONG_PHI_S_ANALYTICALLY_CORR(FT, TABLE, phi_s, phi_r, theta_s,&
            theta_r, G_E, G_H) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s(2), phi_r, theta_s, theta_r
        COMPLEX(DP), INTENT(OUT) :: G_E(FT(1)%Nrr, S2O_E_TT: S2O_E_RR)
        COMPLEX(DP), OPTIONAL, INTENT(OUT) :: G_H(FT(1)%Nrr, S2O_H_TT: S2O_H_RP)
        REAL(DP) :: Q_Sin_Theta_r
        REAL(DP) :: Q_Sin_Theta_s
        REAL(DP) :: Q_Cos_Theta_r
        REAL(DP) :: Q_Cos_Theta_s
        REAL(DP) :: Q_delta_sin2
        REAL(DP) :: Q_sin_phi(2)
        REAL(DP) :: Q_cos_phi(2)
        REAL(DP) :: D_theta_r_mult(2)
        REAL(DP) :: D_theta_s_mult(2)
        REAL(DP)::a(2)
        COMPLEX(DP)::F(2, FT(1)%Nrr, 1: 9)
        COMPLEX(DP)::F_C(2, FT(1)%Nrr, 1: 2)
        COMPLEX(DP)::F0(2)
        INTEGER ::  II(2)
        INTEGER ::  Ip2,  I


        Q_Sin_Theta_r=SIN(theta_r)
        Q_Sin_Theta_s=SIN(theta_s)

        Q_Cos_Theta_r=COS(theta_r)
        Q_Cos_Theta_s=COS(theta_s)

        Q_delta_sin2=SIN((theta_r-theta_s)/R_TWO)**2

        Q_sin_phi=SIN(phi_r-phi_s)
        Q_cos_phi=COS(phi_r-phi_s)

        D_theta_r_mult=-Q_Sin_Theta_r*Q_Cos_Theta_s+&
            Q_Cos_Theta_r*Q_Sin_Theta_s*Q_cos_phi

        D_theta_s_mult=-Q_Sin_Theta_s*Q_Cos_Theta_r+&
            Q_Cos_Theta_s*Q_Sin_Theta_r*Q_cos_phi

        DO Ip2=1,2
            a(Ip2)=Q_delta_sin2+Q_Sin_Theta_r*Q_Sin_Theta_s*&
                SIN((phi_s(Ip2)-phi_r)/2.0_DP)**2
        ENDDO
        a=SQRT(a)

        II=GET_INTERVAL(a, TABLE)

        G_E=C_ZERO

        F(:, :, RC_E_LT) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_E_LT))
        F(:, :, RC_E_LP) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_E_LP))
        F(:, :, RC_E_LR) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_LR))
        F(:, :, RC_E_RL) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_RL))

        F_C(:, :, 1) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_LP))
        F_C(:, :, 2) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_LT))

        DO I=1, FT(1)%Nrr
!-------------------------------- G^E_TT
            DO Ip2=1,2
                F0(Ip2)=-F(Ip2, I, RC_E_LT)*Q_sin_phi(Ip2)*Q_Sin_Theta_s
            ENDDO
            
            G_E(I ,S2O_E_TT)=F0(2)-F0(1)


!-------------------------------- G^E_TP
            DO Ip2=1,2
                F0(Ip2)=-F_C(Ip2, I, 2)/Q_Sin_Theta_r*Q_Cos_Theta_s
                F0(Ip2)=F0(Ip2)+F(Ip2, I, RC_E_LP)*D_theta_r_mult(Ip2)
            ENDDO
            G_E(I, S2O_E_TP)=F0(2)-F0(1)

!-------------------------------- G^E_TR
           ! G_E(I, S2O_E_TR)=C_ZERO

!-------------------------------- G^E_PT
            DO Ip2=1,2
                F0(Ip2)=-F(Ip2, I, RC_E_LT)*D_theta_r_mult(Ip2)
                F0(Ip2)=F0(Ip2)+F_C(Ip2, I, 1)/Q_Sin_Theta_r*Q_Cos_Theta_s
            ENDDO

            G_E(I, S2O_E_PT)=F0(2)-F0(1)

!-------------------------------- G^E_PP
            DO Ip2=1,2
                F0(Ip2)=-F(Ip2, I, RC_E_LP)*Q_sin_phi(Ip2)*Q_Sin_Theta_s
            ENDDO
            
            G_E(I ,S2O_E_PP)=F0(2)-F0(1)

!-------------------------------- G^E_PR
            DO Ip2=1,2
                F0(Ip2)=-F(Ip2, I, RC_E_LR)/Q_Sin_Theta_r*Q_Sin_Theta_s
            ENDDO
            
            G_E(I ,S2O_E_PR)=F0(2)-F0(1)
            
!-------------------------------- G^E_RT
           ! G_E(I, S2O_E_RT)=C_ZERO

!-------------------------------- G^E_RP
            DO Ip2=1,2
                F0(Ip2)=-F(Ip2, I, RC_E_RL)
            ENDDO
            
            G_E(I ,S2O_E_RP)=F0(2)-F0(1)

!-------------------------------- G^E_RR

           ! G_E(I, S2O_E_RR)=C_ZERO
!==============================================================================!
        ENDDO
       
        IF (PRESENT(G_H)) THEN 
            G_H=C_ZERO
            F(:, :, RC_H_LT) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_LT))
            F(:, :, RC_H_LP) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_LP))
            F(:, :, RC_H_LR) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_LR))
            F(:, :, RC_H_RL) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_RL))

            F_C(:, :, 1) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_LP))
            F_C(:, :, 2) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_LT))

            DO I=1, FT(1)%Nrr
                !-------------------------------- G^H_TT
                DO Ip2=1,2
                    F0(Ip2)=F(Ip2, I, RC_H_LT)*D_theta_r_mult(Ip2)
                    F0(Ip2)=F0(Ip2)+F_C(Ip2, I, 1)/Q_Sin_Theta_r*Q_Cos_Theta_s
                ENDDO

                G_H(I ,S2O_H_TT)=F0(2)-F0(1)

                !-------------------------------- G^H_TP
                DO Ip2=1,2
                    F0(Ip2)=-F(Ip2, I, RC_H_LP)*Q_sin_phi(Ip2)*Q_Sin_Theta_s
                ENDDO
                G_H(I, S2O_H_TP)=F0(2)-F0(1)

                !-------------------------------- G^H_TR
                DO Ip2=1,2
                    F0(Ip2)=-F(Ip2, I, RC_H_LR)/Q_Sin_Theta_r*Q_Sin_Theta_s
                ENDDO
                G_H(I, S2O_H_TR)=F0(2)-F0(1)

                !-------------------------------- G^H_PT
                DO Ip2=1,2
                    F0(Ip2)=-F(Ip2, I, RC_H_LT)*Q_sin_phi(Ip2)*Q_Sin_Theta_s
                ENDDO

                G_H(I ,S2O_H_PT)=F0(2)-F0(1)
                !-------------------------------- G^H_PP
                DO Ip2=1,2
                    F0(Ip2)=-F_C(Ip2, I, 2)/Q_Sin_Theta_r*Q_Cos_Theta_s
                    F0(Ip2)=F0(Ip2)-F(Ip2, I, RC_H_LP)*D_theta_r_mult(Ip2)
                ENDDO

                G_H(I ,S2O_H_PP)=F0(2)-F0(1)
                !-------------------------------- G^H_RT

                DO Ip2=1,2
                    F0(Ip2)=F(Ip2, I, RC_H_RL)
                ENDDO
                G_H(I, S2O_H_RT)=F0(2)-F0(1)
            ENDDO
        ENDIF
    ENDSUBROUTINE

   PURE SUBROUTINE INTEGRATE_ALONG_PHI_THETA_ANALYTICALLY(FT, TABLE, phi_s, phi_r, theta_s,&
            theta_r, G_E, G_H) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s(2), phi_r, theta_s(2), theta_r
        COMPLEX(DP), INTENT(OUT) :: G_E(FT(1)%Nrr, S2O_E_TT: S2O_E_RR)
        COMPLEX(DP), OPTIONAL, INTENT(OUT) :: G_H(FT(1)%Nrr, S2O_H_TT: S2O_H_RP)
        REAL(DP) :: Q_Sin_Theta_r
        REAL(DP) :: Q_Sin_Theta_s(2)
        REAL(DP) :: Q_Cos_Theta_r
        REAL(DP) :: Q_Cos_Theta_s(2)
        REAL(DP) :: Q_delta_sin2(2)
        REAL(DP) :: Q_sin_phi(2)
        REAL(DP) :: Q_cos_phi(2)
        REAL(DP) :: D_theta_r_mult(2)
        REAL(DP) :: D_theta_s_mult(2)
        REAL(DP)::a(2)
        COMPLEX(DP)::F_C(2, FT(1)%Nrr, 1:2, 1:4)
        COMPLEX(DP)::F0(2,2)
        INTEGER ::  II(2)
        INTEGER ::  Ip2, It2,  I

        G_E=C_ZERO

        Q_Sin_Theta_r=SIN(theta_r)
        Q_Sin_Theta_s=SIN(theta_s)

        Q_Cos_Theta_r=COS(theta_r)
        Q_Cos_Theta_s=COS(theta_s)

        Q_delta_sin2=SIN((theta_r-theta_s)/R_TWO)**2

        Q_sin_phi=SIN(phi_r-phi_s)
        Q_cos_phi=COS(phi_r-phi_s)

        DO It2=1,2
            DO Ip2=1,2
                a(Ip2)=Q_delta_sin2(It2)+Q_Sin_Theta_r*Q_Sin_Theta_s(It2)*&
                    SIN((phi_s(Ip2)-phi_r)/2.0_DP)**2
            ENDDO
            a=SQRT(a)
            II=GET_INTERVAL(a, TABLE)
            F_C(:, :, It2, 1) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_LP))
            F_C(:, :, It2, 2) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_LT))

            F_C(:, :, It2, 3) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_LP))
            F_C(:, :, It2, 4) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_LT))
        ENDDO



        DO I=1, FT(1)%Nrr
            !-------------------------------- G^E_TT


            !-------------------------------- G^E_TP
            DO It2=1,2
                DO Ip2=1,2
                    F0(Ip2, It2)=F_C(Ip2, I, It2, 2)/Q_Sin_Theta_r*Q_Sin_Theta_s(It2)
                ENDDO
            ENDDO
            G_E(I, S2O_E_TP)=(F0(2, 2)-F0(1, 2))-(F0(2, 1)-F0(1, 1))

            !-------------------------------- G^E_TR
            ! G_E(I, S2O_E_TR)=C_ZERO

            !-------------------------------- G^E_PT
            DO It2=1,2
                DO Ip2=1,2
                    F0(Ip2, It2)=-F_C(Ip2, I, It2, 1)/Q_Sin_Theta_r*Q_Sin_Theta_s(It2)
                ENDDO
            ENDDO

            G_E(I, S2O_E_PT)=(F0(2, 2)-F0(1, 2))-(F0(2, 1)-F0(1, 1))

!==============================================================================!
        ENDDO
        IF (PRESENT(G_H)) THEN
            G_H=C_ZERO
            DO I=1, FT(1)%Nrr
                !-------------------------------- G^H_TT
                DO It2=1,2
                    DO Ip2=1,2
                        F0(Ip2, It2)=-F_C(Ip2, I, It2, 3)/Q_Sin_Theta_r*Q_Sin_Theta_s(It2)
                    ENDDO
                ENDDO

                G_H(I, S2O_H_TT)=(F0(2, 2)-F0(1, 2))-(F0(2, 1)-F0(1, 1))

                !-------------------------------- G^H_PP
                DO It2=1,2
                    DO Ip2=1,2
                        F0(Ip2, It2)=F_C(Ip2, I, It2, 4)/Q_Sin_Theta_r*Q_Sin_Theta_s(It2)
                    ENDDO
                ENDDO

                G_H(I, S2O_H_PP)=(F0(2, 2)-F0(1, 2))-(F0(2, 1)-F0(1, 1))
                !-------------------------------- G^H_RT

            ENDDO
        ENDIF
    ENDSUBROUTINE

   PURE SUBROUTINE INTEGRATE_ALONG_THETA_S_ANALYTICALLY(FT, TABLE, theta_s, theta_r,phi_s, phi_r,&
             G_E, G_H) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::phi_s, phi_r, theta_s(2), theta_r
        COMPLEX(DP), INTENT(INOUT) :: G_E(FT(1)%Nrr, S2O_E_TT: S2O_E_RR)
        COMPLEX(DP), OPTIONAL, INTENT(INOUT) :: G_H(FT(1)%Nrr, S2O_H_TT: S2O_H_RP)
        REAL(DP) :: Q_Sin_Theta_r
        REAL(DP) :: Q_Sin_Theta_s(2)
        REAL(DP) :: Q_Cos_Theta_r
        REAL(DP) :: Q_Cos_Theta_s(2)
        REAL(DP) :: Q_delta_sin2(2)
        REAL(DP) :: Q_sin_phi
        REAL(DP) :: Q_cos_phi
        REAL(DP) :: D_theta_r_mult(2)
        REAL(DP) :: D_theta_s_mult(2)
        REAL(DP)::a(2)
        COMPLEX(DP)::F(2, FT(1)%Nrr, 1:9)
        COMPLEX(DP)::F0(2)
        INTEGER ::  II(2)
        INTEGER ::  Ip2,  I 

        G_E=C_ZERO
        IF (PRESENT(G_H))  G_H=C_ZERO

        Q_Sin_Theta_r=SIN(theta_r)
        Q_Sin_Theta_s=SIN(theta_s)

        Q_Cos_Theta_r=COS(theta_r)
        Q_Cos_Theta_s=COS(theta_s)

        Q_delta_sin2=SIN((theta_r-theta_s)/R_TWO)**2

        Q_sin_phi=SIN(phi_r-phi_s)
        Q_cos_phi=COS(phi_r-phi_s)

        D_theta_r_mult=-Q_Sin_Theta_r*Q_Cos_Theta_s+&
            Q_Cos_Theta_r*Q_Sin_Theta_s*Q_cos_phi

        D_theta_s_mult=-Q_Sin_Theta_s*Q_Cos_Theta_r+&
            Q_Cos_Theta_s*Q_Sin_Theta_r*Q_cos_phi

        a=Q_delta_sin2+Q_Sin_Theta_r*Q_Sin_Theta_s*&
            SIN((phi_s-phi_r)/2.0_DP)**2

        a=SQRT(a)

        II=GET_INTERVAL(a, TABLE)
        
        F(:, :, RC_E_LT) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_E_LT))
        F(:, :, RC_E_LP) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_E_LP))
        F(:, :, RC_E_RL) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_RL))


        DO I=1, FT(1)%Nrr
!-------------------------------- G^E_TT
            DO Ip2=1,2
                F0(Ip2)=F(Ip2, I, RC_E_LP)*D_theta_r_mult(Ip2)*Q_Sin_Theta_s(Ip2)
            ENDDO

            G_E(I ,S2O_E_TT)=F0(2)-F0(1)
!-------------------------------- G^H_TP

            !G_E(I, S2O_E_TP)=C_ZERO
!-------------------------------- G^E_TR
            !G_E(I, S2O_E_TR)=C_ZERO

!-------------------------------- G^E_PT
            !G_E(I, S2O_E_TP)=C_ZERO
!-------------------------------- G^E_PP

            DO Ip2=1,2
                F0(Ip2)=F(Ip2, I, RC_E_LT)*D_theta_r_mult(Ip2)*Q_Sin_Theta_s(Ip2)
            ENDDO

            G_E(I ,S2O_E_PP)=F0(2)-F0(1)

!-------------------------------- G^E_PR
            !G_E(I, S2O_E_PR)=C_ZERO

!-------------------------------- G^E_RT

            DO Ip2=1,2
                F0(Ip2)=F(Ip2, I, RC_E_RL)*Q_Sin_Theta_s(Ip2)
            ENDDO

            G_E(I ,S2O_E_RT)=F0(2)-F0(1)

!-------------------------------- G^E_RP

            ! G_E(I ,S2O_E_RP)=C_ZERO

!-------------------------------- G^H_RR
            !G_E(I, S2O_E_RR)=C_ZERO
        ENDDO

        IF (PRESENT(G_H)) THEN
            F(:, :, RC_H_LT) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_LT))
            F(:, :, RC_H_LP) = CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_LP))
            !        F(:, :, RC_H_LR) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_LR))
            F(:, :, RC_H_RL) = CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_RL))


            DO I=1, FT(1)%Nrr
                !-------------------------------- G^H_TT
                !G_H(I, S2O_H_TT)=C_ZERO
                !-------------------------------- G^H_TP
                DO Ip2=1,2
                    F0(Ip2)=-F(Ip2, I, RC_H_LT)*D_theta_r_mult(Ip2)*Q_Sin_Theta_s(Ip2)
                ENDDO
                G_H(I, S2O_H_TP)=F0(2)-F0(1)

                !-------------------------------- G^H_TR
                !G_H(I, S2O_H_TR)=C_ZERO

                !-------------------------------- G^H_PT
                DO Ip2=1,2
                    F0(Ip2)=-F(Ip2, I, RC_H_LP)*D_theta_r_mult(Ip2)*Q_Sin_Theta_s(Ip2)
                ENDDO

                G_H(I ,S2O_H_PT)=F0(2)-F0(1)
                !-------------------------------- G^H_PP

                ! G_H(I ,S2O_H_PP)=C_ZERO

                !-------------------------------- G^H_PR
                !G_H(I, S2O_H_PR)=C_ZERO

                !-------------------------------- G^H_RP

                DO Ip2=1,2
                    !   F0(Ip2)=F(Ip2, I, RC_H_RL)*Q_Sin_Theta_s(Ip2)
                ENDDO

                !G_H(I ,S2O_H_RP)=F0(2)-F0(1)
            ENDDO
        ENDIF
    ENDSUBROUTINE

   PURE SUBROUTINE GET_EH_FIELDS_FROM_MANY_SRC(USE_CORR, FT, TABLE,  phi_r, theta_r, phi_s,&
            theta_s, E, H) 
        LOGICAL,  INTENT(IN) :: USE_CORR
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_E_LP:RC_H_RL)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:)
        COMPLEX(DP), INTENT(OUT) :: E(1:SIZE(phi_s),FT(RC_E_LP)%Nrr, DIPOLE_E_TT:DIPOLE_E_RR)
        COMPLEX(DP), OPTIONAL, INTENT(OUT) :: H(1:SIZE(phi_s),FT(RC_H_LP)%Nrr, DIPOLE_H_TT:DIPOLE_H_RP)
        REAL(DP)::a(SIZE(phi_s))
        INTEGER :: II (SIZE(phi_s))
        COMPLEX(DP) :: F_RR(SIZE(phi_s),FT(RC_E_LP)%Nrr), F_RL(SIZE(phi_s), FT(RC_E_RL)%Nrr)
        COMPLEX(DP) :: DER_F_E(SIZE(phi_s), FT(RC_E_LP)%Nrr,  RC_E_LR:RC_E_RL)
        COMPLEX(DP) :: DER_F_H(SIZE(phi_s), FT(RC_E_LP)%Nrr,  RC_H_LR:RC_H_RL)
        COMPLEX(DP) :: DER12_F_E(SIZE(phi_s), FT(RC_E_LP)%Nrr, 2, RC_E_LP:RC_E_LT)
        COMPLEX(DP) :: DER12_F_H(SIZE(phi_s), FT(RC_E_LP)%Nrr, 2, RC_H_LP:RC_H_LT)
        a=GET_ANGLE_SIN_HALF(theta_r,theta_s, phi_r, phi_s)

        II=GET_INTERVAL(a,TABLE)

        CALL PREPARE_SCALARS_DERIVATIVES_FOR_E(FT, II, a, DER12_F_E, DER_F_E, F_RR)

        IF (USE_CORR)   F_RL=CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_E_RL))

        CALL FINALIZE_DIPOLE_E_FIELDS(phi_r, theta_r, phi_s, theta_s, &
            F_RL, F_RR, DER_F_E, DER12_F_E, E, USE_CORR)

        IF (PRESENT(H)) THEN
            CALL PREPARE_SCALARS_DERIVATIVES_FOR_H(FT, II, a, DER12_F_H, DER_F_H, F_RR)

            IF (USE_CORR) THEN
                CALL FINALIZE_DIPOLE_H_FIELDS_CORR(phi_r, theta_r, phi_s, theta_s, &
                    F_RR, DER_F_H, DER12_F_H, H)
            ELSE
                CALL FINALIZE_DIPOLE_H_FIELDS(phi_r, theta_r, phi_s, theta_s, &
                    F_RR, DER_F_H, DER12_F_H, H)
            ENDIF
        ENDIF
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

    PURE SUBROUTINE PREPARE_SCALARS_DERIVATIVES_FOR_H(FT, II, a, DER12_F_H, DER_F_H, F_RL)
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(RC_E_LP:)
        REAL(DP), INTENT(IN)::a(:)
        INTEGER, INTENT(IN) :: II (:)
        COMPLEX(DP), INTENT(OUT) :: F_RL(:,:)
        COMPLEX(DP), INTENT(OUT)  :: DER_F_H(1:, 1:,  RC_H_LR:)
        COMPLEX(DP), INTENT(OUT)  :: DER12_F_H(1:,1:, 1:, RC_H_LP:)

        DER12_F_H(:,:,:,RC_H_LP)=CALCULATE_FUNC_BY_TABLE_DERIVATIVES_12(II, a, FT(RC_H_LP))
        DER12_F_H(:,:,:,RC_H_LT)=CALCULATE_FUNC_BY_TABLE_DERIVATIVES_12(II, a, FT(RC_H_LT))

        DER_F_H(:,:,RC_H_LR)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_LR))
        DER_F_H(:,:,RC_H_RL)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(RC_H_RL))

        F_RL=CALCULATE_FUNC_BY_TABLE(II, a, FT(RC_H_RL))
    ENDSUBROUTINE

    PURE SUBROUTINE FINALIZE_DIPOLE_E_FIELDS(phi_r, theta_r, phi_s, theta_s, &
            F_RL, F_RR, DER_F_E, DER12_F_E, E, USE_CORR)
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:)
        COMPLEX(DP), INTENT(IN)  :: F_RL(:,:), F_RR(:,:)
        COMPLEX(DP), INTENT(IN)  :: DER_F_E(1:, 1:,  RC_E_LR:)
        COMPLEX(DP), INTENT(IN)  :: DER12_F_E(1:,1:, 1:, RC_E_LP:)
        COMPLEX(DP), INTENT(OUT) :: E(:,:, DIPOLE_E_TT:)
        LOGICAL,  INTENT(IN) :: USE_CORR
        
        E=C_ZERO
        IF ( .NOT. USE_CORR) THEN
            E(:,:, DIPOLE_E_TT)=FINALIZE_G_E_THETA_THETA(phi_r,theta_r, phi_s,&
                theta_s, DER12_F_E)

            E(:,:, DIPOLE_E_TR)=FINALIZE_G_E_THETA_R    (phi_r,theta_r, phi_s,&
                theta_s, DER_F_E(:,:,RC_E_LR))

            E(:,:, DIPOLE_E_PP)=FINALIZE_G_E_PHI_PHI(phi_r,theta_r, phi_s,&
                theta_s, DER12_F_E)

            E(:,:, DIPOLE_E_RT)=FINALIZE_G_E_R_THETA(phi_r,theta_r, phi_s,&
                theta_s, DER_F_E(:,:,RC_E_RL))

            E(:,:, DIPOLE_E_RR)=FINALIZE_G_E_R_R  (phi_r,theta_r, phi_s,&
                theta_s, F_RR)
        ELSE
            E(:,:, DIPOLE_E_TT)=FINALIZE_G_E_THETA_THETA_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
                theta_s, DER12_F_E(:,:,1, RC_E_LP))

            E(:,:, DIPOLE_E_TR)=FINALIZE_G_E_THETA_R_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
                theta_s, DER_F_E(:,:,RC_E_LR))

            E(:,:, DIPOLE_E_PP)=FINALIZE_G_E_PHI_PHI_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
                theta_s, DER12_F_E(:,:,1,RC_E_LT))

            E(:,:, DIPOLE_E_RT)=FINALIZE_G_E_R_THETA_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
                theta_s,  F_RL)

            E(:,:, DIPOLE_E_RR)=FINALIZE_G_E_R_R_MANY_SRC_ALONG_PHI_CORR (phi_r,theta_r, phi_s,&
                theta_s, F_RR)
        ENDIF
    
    ENDSUBROUTINE

   PURE SUBROUTINE FINALIZE_DIPOLE_H_FIELDS(phi_r, theta_r, phi_s, theta_s, &
            F_RL, DER_F_H, DER12_F_H, H)
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:)
        COMPLEX(DP), INTENT(IN)  :: F_RL(:,:),  DER_F_H(1:, 1:,  RC_H_LR:)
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
       ! H(:,:, DIPOLE_H_RP)=FINALIZE_G_H_R_PHI_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
       !     theta_s, F_RL)
    ENDSUBROUTINE

   PURE  SUBROUTINE FINALIZE_DIPOLE_H_FIELDS_CORR(phi_r, theta_r, phi_s, theta_s, &
           F_RR, DER_F_H, DER12_F_H, H)
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:)
        COMPLEX(DP), INTENT(IN)  :: F_RR(1:,1:)
        COMPLEX(DP), INTENT(IN)  :: DER_F_H(1:, 1:,  RC_H_LR:)
        COMPLEX(DP), INTENT(IN)  :: DER12_F_H(1:,1:, 1:, RC_H_LP:)
        COMPLEX(DP), INTENT(OUT) :: H(:,:, DIPOLE_H_TT:)
        INTEGER :: I

        H=C_ZERO
        H(:,:, DIPOLE_H_TP)=FINALIZE_G_H_THETA_PHI_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
            theta_s, DER12_F_H(:,:, 1,RC_H_LT))


        H(:,:, DIPOLE_H_PT)=FINALIZE_G_H_PHI_THETA_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
            theta_s, DER12_F_H(:,:, 1, RC_H_LP))

        H(:,:, DIPOLE_H_PR)=FINALIZE_G_H_PHI_R_MANY_SRC_ALONG_PHI_CORR (phi_r,theta_r, phi_s,&
            theta_s, DER_F_H(:,:,RC_H_LR))

        !H(:,:, DIPOLE_H_RP)=FINALIZE_G_H_R_PHI_MANY_SRC_ALONG_PHI_CORR(phi_r,theta_r, phi_s,&
        !    theta_s, F_RR)
        H(:,:, DIPOLE_H_RP)=FINALIZE_G_H_R_PHI(phi_r,theta_r, phi_s,&
            theta_s, DER_F_H(:,:,RC_H_RL))

        DO I=1, SIZE(H,2)
            H(:,I, DIPOLE_H_RP)= H(:,I, DIPOLE_H_RP)*SIN(theta_s)
        ENDDO
    ENDSUBROUTINE
    !--------------------  MANY SOURCES ----------------------------------------!

    INCLUDE "include/Lateral/NO_PHI_DIFF_E_NOT_CACHED_INC.F90"
    INCLUDE "include/Lateral/NO_PHI_DIFF_C_E_CORR_INC.F90"

#ifdef site2site
    INCLUDE "include/Lateral/S2O_E_SITE_TO_SITE_INC.F90"
#endif

    INCLUDE "include/Lateral/NO_PHI_DIFF_H_NOT_CACHED_INC.F90"
    INCLUDE "include/Lateral/NO_PHI_DIFF_H_CORR_INC.F90"

#ifdef site2site
    INCLUDE "include/Lateral/S2O_H_SITE_TO_SITE_INC.F90"
#endif
    !---------------------------------------------------------------------------------!


ENDMODULE 
