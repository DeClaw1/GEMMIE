MODULE  Double_Lateral_Integration_Module
    USE TABLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE LATERAL_INTEGRATION_UTILITIES
IMPLICIT NONE
CONTAINS

    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY(GRID,INTERVAL_DATA,TF,Ng_s,Ng_r,WN_phi,WN_theta,G)
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(IN)  :: INTERVAL_DATA(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        TYPE(TABLE_FUNC2),INTENT(IN)::TF(5)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP),INTENT(OUT)::G(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        INTEGER::Iphi,Itheta_r,Itheta_s
        INTEGER::I
        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    I=INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)
                    SELECT CASE (I)
                        CASE (:-1)
                            !CALL INTEGRATE_ANALLYTICALLY(-I,2)
                        CASE (0)
                            IF (Iphi==1 .AND. Itheta_r==Itheta_s) THEN
                                G(Itheta_s,Itheta_r,Iphi)= CALCULATE_G_PHI_PHI_DOUBLE(Iphi-1,GRID%dphi,&
                                            &GRID%thetas(Itheta_s-1:Itheta_s),&
                                            &GRID%thetas(Itheta_r-1:Itheta_r),&
                                            &TF(1),TF(2),Ng_s,Ng_r)
                                    ELSE
                             G(Itheta_s,Itheta_r,Iphi)= CALCULATE_G_PHI_PHI_DOUBLE2(Iphi-1, Itheta_s-1, Itheta_r-1,&
                                    WN_phi,WN_theta,TF(1),TF(2))
                            ENDIF
                        CASE (1:)
                            !CALL INTEGRATE_ANALLYTICALLY(I,1)
                    ENDSELECT
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE



      FUNCTION CALCULATE_G_PHI_PHI_DOUBLE(Nphi,dphi,theta_s,theta_r,&
                &F_TT,F_PP,Ng_s,Ng_r) RESULT(RES)
            INTEGER,INTENT(IN)::Nphi
            REAL(DP),INTENT(IN)::dphi
            REAL(DP),INTENT(IN)::theta_s(2)
            REAL(DP),INTENT(IN)::theta_r(2)
            TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
            TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
            INTEGER,INTENT(IN)::Ng_s,Ng_r
            COMPLEX(DP)::RES
            REAL(DP)::X(Ng_r,Ng_r),W(Ng_r,Ng_r),Y(Ng_r,Ng_r)
            REAL(DP)::phi_s(2)
            INTEGER::I1,I2
            INTEGER::I
            COMPLEX(DP)::S
            CALL GET_GAUSS_WEIGHTS_NODES(&
                    &R_ZERO,dphi,&
                    &theta_r(1),theta_r(2),X,Y,W)
            RES=C_ZERO
            phi_s(1)=Nphi*dphi
            phi_s(2)=(Nphi+1)*dphi
            DO I1=1,Ng_r
                DO I2=1,Ng_r
                    S=INTEGRATE_BY_TABLE_G_PP(F_PP,X(I1,I2),Y(I1,I2),phi_s,theta_s,Ng_s)
                    
                    !S=S+INTEGRATE_BY_TABLE_G_TT(F_TT,X(I1,I2),Y(I1,I2),phi_s,theta_s,Ng_s)
                    RES=RES+S*SIN(Y(I1,I2))*W(I1,I2)
                ENDDO
            ENDDO
      ENDFUNCTION
      
      FUNCTION CALCULATE_G_PHI_PHI_DOUBLE2(Nphi, Ntheta_s, Ntheta_r,&
                                    WN_phi,WN_theta,&
                            &F_TT,F_PP) RESULT(RES)
            INTEGER,INTENT(IN)::Nphi, Ntheta_s, Ntheta_r
            TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
            TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
            TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
            TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
            COMPLEX(DP)::RES
            INTEGER::Iphi,Itheta
            COMPLEX(DP)::S
            RES=C_ZERO
            DO Iphi=1,WN_phi%Ng_r
                DO Itheta=1,WN_theta%Ng_r
                    S=INTEGRATE_BY_TABLE_G_PP(F_PP,Nphi,Ntheta_r,Ntheta_s,Iphi,Itheta,WN_phi,WN_theta)
                !    S=S+INTEGRATE_BY_TABLE_G_TT2(F_TT,X(I1,I2),Y(I1,I2),phi_s,theta_s,Ng_s)
                    RES=RES+S*WN_theta%Sin_Theta_r(Itheta,Ntheta_r)*&
                        WN_phi%Wr(Iphi)*WN_theta%Wr(Itheta,Ntheta_r)
                ENDDO
            ENDDO
      ENDFUNCTION
  END MODULE  Double_Lateral_Integration_Module
