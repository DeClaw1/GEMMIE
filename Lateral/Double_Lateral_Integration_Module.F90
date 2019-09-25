MODULE  Double_Lateral_Integration_Module
    USE TABLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE LATERAL_INTEGRATION_UTILITIES
    IMPLICIT NONE
CONTAINS

    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_SINGLE(GRID,INTERVAL_DATA,TF,Ng_s,Ng_r,WN_phi,WN_theta,G)
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(IN)  :: INTERVAL_DATA(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        TYPE(TABLE_FUNC2),INTENT(IN)::TF(5)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP),INTENT(OUT)::G(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        COMPLEX(DP)::tmp1,tmp2
        INTEGER::Iphi,Itheta_r,Itheta_s
        INTEGER::I
        G=C_ZERO
        IF (WN_phi%Ng_r>1) STOP "Wrong nodes number for single integration"
        IF (WN_theta%Ng_r>1) STOP "Wrong nodes number for single integration"
!#define check_num1
        DO Iphi=1,1!GRID%Nphi
            DO Itheta_r=46,46!GRID%Ntheta
                DO Itheta_s=1,1!GRID%Ntheta
                    I=INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)
                    SELECT CASE (I)
                    CASE (:-1)
                        !CALL INTEGRATE_ANALLYTICALLY(-I,2)
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_PHI_PHI_SINGLE_A2(-I, Iphi, Itheta_s, Itheta_r,&
                            GRID, TF(1), TF(2))
                    CASE (0)
                        IF (Iphi==1 .AND. Itheta_r==Itheta_s) THEN
                            G(Itheta_s,Itheta_r,Iphi)= CALCULATE_G_PHI_PHI_SINGLE(Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &TF(1),TF(2),Ng_s,1)
                        ELSE
#ifdef check_num1
                            tmp1 = CALCULATE_G_PHI_PHI_SINGLE(Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &TF(1),TF(2),WN_phi%Ng_s,1)
                            tmp2 = CALCULATE_G_PHI_PHI_SINGLE2(Iphi-1, Itheta_s-1, Itheta_r-1,&
                                WN_phi,WN_theta,TF(1),TF(2))
                            PRINT*, Iphi, Itheta_r, Itheta_s, tmp1,  ABS(tmp1/tmp2-1)
#else
                            G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_PHI_PHI_SINGLE2(Iphi-1, Itheta_s-1, Itheta_r-1,&
                                WN_phi,WN_theta,TF(1),TF(2))
#endif
                        ENDIF
                    CASE (1:)
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_PHI_PHI_SINGLE_A1(I, Iphi, Itheta_s, Itheta_r,&
                            GRID, TF(1), TF(2))
                        !CALL INTEGRATE_ANALLYTICALLY(I,1)
                    ENDSELECT
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_TENSOR_COMPONENTS_LATERALLY_DOUBLE(GRID,INTERVAL_DATA,TF,Ng_s,Ng_r,WN_phi,WN_theta,G)
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        INTEGER,INTENT(IN)  :: INTERVAL_DATA(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        TYPE(TABLE_FUNC2),INTENT(IN)::TF(5)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        COMPLEX(DP),INTENT(OUT)::G(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        COMPLEX(DP)::tmp1,tmp2
        INTEGER::Iphi,Itheta_r,Itheta_s
        INTEGER::I
        G=C_ZERO
!#define check_num1
        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    I=INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)
                    SELECT CASE (I)
                    CASE (:-1)
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_PHI_PHI_DOUBLE_A2(-I, Iphi, Itheta_s, Itheta_r,&
                            GRID, TF(1), TF(2))
                    CASE (0)
                        IF (Iphi==1 .AND. Itheta_r==Itheta_s) THEN
                            G(Itheta_s,Itheta_r,Iphi)= CALCULATE_G_PHI_PHI_DOUBLE(Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &TF(1),TF(2),WN_phi%Ng_s,WN_phi%Ng_r)
                        ELSE
#ifdef check_num1
                            tmp1 = CALCULATE_G_PHI_PHI_DOUBLE(Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &TF(1),TF(2),WN_phi%Ng_s,WN_phi%Ng_r)
                            tmp2 = CALCULATE_G_PHI_PHI_DOUBLE2(Iphi-1, Itheta_s-1, Itheta_r-1,&
                                WN_phi,WN_theta,TF(1),TF(2))
                            PRINT*, Iphi, Itheta_r, Itheta_s,  ABS(tmp1/tmp2-1)
#else
                            G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_PHI_PHI_DOUBLE2(Iphi-1, Itheta_s-1, Itheta_r-1,&
                                WN_phi,WN_theta,TF(1),TF(2))
#endif
                        ENDIF
                    CASE (1:)
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_PHI_PHI_DOUBLE_A1(I, Iphi, Itheta_s, Itheta_r,&
                            GRID, TF(1), TF(2))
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

                S=S+INTEGRATE_BY_TABLE_G_TT(F_TT,X(I1,I2),Y(I1,I2),phi_s,theta_s,Ng_s)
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
        COMPLEX(DP)::S,S1
        RES=C_ZERO
        DO Iphi=1,WN_phi%Ng_r
            S1=C_ZERO
            DO Itheta=1,WN_theta%Ng_r
                S=INTEGRATE_BY_TABLE_G_PP(F_PP,Nphi,Ntheta_r,Ntheta_s,Iphi,Itheta,WN_phi,WN_theta)
                S=S*WN_theta%Q_Sin_Theta_r(Itheta,Ntheta_r)+&
                    &INTEGRATE_BY_TABLE_G_TT(F_TT,Nphi,Ntheta_r,Ntheta_s,Iphi,Itheta,WN_phi,WN_theta)
                S1=S1+S*WN_theta%Wr(Itheta,Ntheta_r)
            ENDDO
            RES=RES+S1*WN_phi%Wr(Iphi)
        ENDDO
    ENDFUNCTION

    FUNCTION CALCULATE_G_PHI_PHI_SINGLE(Nphi,dphi,theta_s,theta_r,&
            &F_TT,F_PP,Ng_s,Ng_r) RESULT(RES)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
        TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        COMPLEX(DP)::RES
        REAL(DP)::X(1,1),W(1,1),Y(1,1)
        REAL(DP)::phi_s(2)
        COMPLEX(DP)::S
        CALL GET_GAUSS_WEIGHTS_NODES(&
            &R_ZERO,dphi,&
            &theta_r(1),theta_r(2),X,Y,W)
        RES=C_ZERO
        phi_s(1)=Nphi*dphi
        phi_s(2)=(Nphi+1)*dphi
        S=C_ZERO
        S=INTEGRATE_BY_TABLE_G_PP(F_PP,X(1,1),Y(1,1),phi_s,theta_s,Ng_s)
        S=S+INTEGRATE_BY_TABLE_G_TT(F_TT,X(1,1),Y(1,1),phi_s,theta_s,Ng_s)
        RES=RES+S
    ENDFUNCTION

    FUNCTION CALCULATE_G_PHI_PHI_SINGLE2(Nphi, Ntheta_s, Ntheta_r,&
            WN_phi,WN_theta,&
            &F_TT,F_PP) RESULT(RES)
        INTEGER,INTENT(IN)::Nphi, Ntheta_s, Ntheta_r
        TYPE(NODES_WEIGHTS_PHI_TYPE),INTENT(IN)::WN_phi
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
        TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
        COMPLEX(DP)::RES
        INTEGER::Iphi,Itheta
        COMPLEX(DP)::S,S1
        RES=C_ZERO
        DO Iphi=1,1
            S1=C_ZERO
            DO Itheta=1,1
                S=C_ZERO
                S=INTEGRATE_BY_TABLE_G_PP(F_PP,Nphi,Ntheta_r,Ntheta_s,Iphi,Itheta,WN_phi,WN_theta)
                S=S+&
                    &INTEGRATE_BY_TABLE_G_TT(F_TT,Nphi,Ntheta_r,Ntheta_s,Iphi,Itheta,WN_phi,WN_theta)/&
                    WN_theta%Q_Sin_Theta_r(Itheta,Ntheta_r)
                S1=S1+S
            ENDDO
            RES=RES+S1
        ENDDO
    ENDFUNCTION

    FUNCTION CALCULATE_G_PHI_PHI_DOUBLE_A1(Icos, Nphi, Ntheta_s, Ntheta_r,&
            GRID, F_TT,F_PP) RESULT(G)
        INTEGER,INTENT(IN)::Icos, Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
        TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
        COMPLEX(DP)::G
        COMPLEX(DP)::Gtt,Gpp
        ASSOCIATE (SC_X=>GRID%SC_Theta_d(:,:,Ntheta_r),&  
                SC_Y=>GRID%SC_Theta_d(:,:,Ntheta_s),&
                SC_Z=>GRID%SC_Phi_d(:,:,Nphi)&
                &)
            ASSOCIATE (U=>F_TT%F_cos_coeffs1(:,Icos), RES=>Gtt)
                INCLUDE "include/Lateral/G_1_COMPUTE.F90"
            ENDASSOCIATE
            ASSOCIATE (U=>F_PP%F_cos_coeffs1(:,Icos), RES=>Gpp)
                INCLUDE "include/Lateral/G_2_COMPUTE.F90"
            ENDASSOCIATE
        ENDASSOCIATE
        G=Gtt+Gpp
    ENDFUNCTION
    
    FUNCTION CALCULATE_G_PHI_PHI_DOUBLE_A2(Icos, Nphi, Ntheta_s, Ntheta_r,&
            GRID, F_TT,F_PP) RESULT(G)
        INTEGER,INTENT(IN)::Icos, Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
        TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
        COMPLEX(DP)::G
        COMPLEX(DP)::Gtt,Gpp
        ASSOCIATE (SC_X=>GRID%SC_Theta_d(:,:,Ntheta_r),&  
                SC_Y=>GRID%SC_Theta_d(:,:,Ntheta_s),&
                SC_Z=>GRID%SC_Phi_d(:,:,Nphi)&
                &)
            ASSOCIATE (U=>F_TT%F_cos_coeffs2(:,Icos), RES=>Gtt)
                INCLUDE "include/Lateral/G_1_COMPUTE.F90"
            ENDASSOCIATE
            ASSOCIATE (U=>F_PP%F_cos_coeffs2(:,Icos), RES=>Gpp)
                INCLUDE "include/Lateral/G_2_COMPUTE.F90"
            ENDASSOCIATE
        ENDASSOCIATE
        G=Gtt+Gpp
    ENDFUNCTION

    FUNCTION CALCULATE_G_PHI_PHI_SINGLE_A1(Icos, Nphi, Ntheta_s, Ntheta_r,&
            GRID, F_TT,F_PP) RESULT(G)
        INTEGER,INTENT(IN)::Icos, Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
        TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
        COMPLEX(DP)::G
        COMPLEX(DP)::Gtt,Gpp
        ASSOCIATE (SC_X=>GRID%SC_Theta_s(:,:,Ntheta_r),&  
                SC_Y=>GRID%SC_Theta_d(:,:,Ntheta_s),&
                SC_Z=>GRID%SC_Phi_s(:,:,Nphi)&
                &)
            ASSOCIATE (U=>F_TT%F_cos_coeffs1(:,Icos), RES=>Gtt)
                INCLUDE "include/Lateral/G_1_COMPUTE.F90"
            ENDASSOCIATE
            ASSOCIATE (U=>F_PP%F_cos_coeffs1(:,Icos), RES=>Gpp)
                INCLUDE "include/Lateral/G_2_COMPUTE.F90"
            ENDASSOCIATE
        ENDASSOCIATE
        G=Gtt!+Gpp
        G=G/GRID%SC_Theta_s(1,2,Ntheta_r)
    ENDFUNCTION
    
    FUNCTION CALCULATE_G_PHI_PHI_SINGLE_A2(Icos, Nphi, Ntheta_s, Ntheta_r,&
            GRID, F_TT,F_PP) RESULT(G)
        INTEGER,INTENT(IN)::Icos, Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
        TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
        COMPLEX(DP)::G
        COMPLEX(DP)::Gtt,Gpp
        ASSOCIATE (SC_X=>GRID%SC_Theta_s(:,:,Ntheta_r),&  
                SC_Y=>GRID%SC_Theta_d(:,:,Ntheta_s),&
                SC_Z=>GRID%SC_Phi_s(:,:,Nphi)&
                &)
            ASSOCIATE (U=>F_TT%F_cos_coeffs2(:,Icos), RES=>Gtt)
                INCLUDE "include/Lateral/G_1_COMPUTE.F90"
            ENDASSOCIATE
            ASSOCIATE (U=>F_PP%F_cos_coeffs2(:,Icos), RES=>Gpp)
                INCLUDE "include/Lateral/G_2_COMPUTE.F90"
            ENDASSOCIATE
        ENDASSOCIATE
        G=Gtt!+Gpp
        G=G/GRID%SC_Theta_s(1,2,Ntheta_r)
    ENDFUNCTION
END MODULE  Double_Lateral_Integration_Module
