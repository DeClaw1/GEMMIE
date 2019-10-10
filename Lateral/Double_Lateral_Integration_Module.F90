MODULE  Double_Lateral_Integration_Module
    USE TABLE_INTEGRATION_MODULE
    USE PRECISION_CONTROL_MODULE
    USE GAUSS_INTEGRATION_MODULE
    USE LATERAL_INTEGRATION_UTILITIES
    USE ANALYTICAL_INTEGRATION_MODULE
    USE TABLE_FUNCTIONS
    IMPLICIT NONE
    INTERFACE CALCULATE_G_THETA_THETA_SINGLE_A
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_SINGLE_A1
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_SINGLE_A2
    ENDINTERFACE

    INTERFACE CALCULATE_G_THETA_THETA_DOUBLE_A
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_DOUBLE_A1
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_DOUBLE_A2
    ENDINTERFACE
    
    INTERFACE CALCULATE_G_THETA_THETA_SINGLE
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_SINGLE_OLD_NC
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_SINGLE_OLD_C

        MODULE PROCEDURE CALCULATE_G_THETA_THETA_SINGLE_NC
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_SINGLE_C
    ENDINTERFACE

    INTERFACE CALCULATE_G_THETA_THETA_DOUBLE
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_DOUBLE_OLD_NC
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_DOUBLE_OLD_C

        MODULE PROCEDURE CALCULATE_G_THETA_THETA_DOUBLE_NC
        MODULE PROCEDURE CALCULATE_G_THETA_THETA_DOUBLE_C
    ENDINTERFACE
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
        INTEGER::I,J
        G=C_ZERO
        IF (WN_phi%Ng_r>1) STOP "Wrong nodes number for single integration"
        IF (WN_theta%Ng_r>1) STOP "Wrong nodes number for single integration"
        !#define check_num1
        DO Iphi=20, 80 !GRID%Nphi
            DO Itheta_r=45,45!GRID%Ntheta
                DO Itheta_s=45,45!GRID%Ntheta
                    I=INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)
                    SELECT CASE (I)
!#define check_num1

                    CASE (:-1)
                        J=TF(2)%Ncos+I+1
#ifdef check_num1
                        tmp1 = CALCULATE_G_THETA_THETA_SINGLE(Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &TF(1),TF(2),WN_phi%Ng_s,1)

                        tmp2  = CALCULATE_G_THETA_THETA_SINGLE_A(J,2, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF(1), TF(2))
                        PRINT*, Iphi, Itheta_r, Itheta_s, tmp1, tmp2,  ABS(tmp1/tmp2 - R_ONE)
                        PRINT*, "D -1"
                        G(Itheta_s,Itheta_r,Iphi)=tmp1
#else
                        !CALL INTEGRATE_ANALLYTICALLY(-I,2)
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_SINGLE_A(J,2, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF(1), TF(2))
#endif
                    CASE (0)
                        IF (Iphi==1 .AND. Itheta_r==Itheta_s) THEN
                            G(Itheta_s,Itheta_r,Iphi)= CALCULATE_G_THETA_THETA_SINGLE(Iphi-1,GRID%dphi,&
                                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                                    &TF(1),TF(2),Ng_s,1)
                        ELSE
#ifdef check_num1
                            tmp1 = CALCULATE_G_THETA_THETA_SINGLE(Iphi-1,GRID%dphi,&
                                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                                    &TF(1),TF(2),WN_phi%Ng_s,1)
                            tmp2 = CALCULATE_G_THETA_THETA_SINGLE(Iphi-1, Itheta_s-1, Itheta_r-1,&
                                    WN_phi,WN_theta,TF(1),TF(2))
                            PRINT*, Iphi, Itheta_r, Itheta_s, tmp1,  tmp2,  ABS(tmp1/tmp2-1)
                            PRINT*, "D 0"
                            G(Itheta_s,Itheta_r,Iphi) = tmp1

#else
                            G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_SINGLE(Iphi-1, Itheta_s-1, Itheta_r-1,&
                                    WN_phi,WN_theta,TF(1),TF(2))
#endif
                        ENDIF
                    CASE (1:)
                        J=TF(2)%Ncos-I+1
#ifdef check_num1
                        tmp1 = CALCULATE_G_THETA_THETA_SINGLE(Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &TF(1),TF(2),Ng_s,1)
                        tmp2  = CALCULATE_G_THETA_THETA_SINGLE_A(J,1, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF(1), TF(2))
                        PRINT*, Iphi, Itheta_r, Itheta_s, tmp1, tmp2,  tmp1/tmp2
                        !    PRINT*,"TTT:", tmp1/TF(2)%F_cos1(1,J)*(TF(2)%Y1(J)-TF(2)%Y1(J-1)), tmp1/tmp2
                        PRINT*, "D + 1"
                        G(Itheta_s,Itheta_r,Iphi)=tmp1
#else
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_SINGLE_A(J,1, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF(1), TF(2))
#endif
                        !CALL INTEGRATE_ANALLYTICALLY(I,1)
                    ENDSELECT
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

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
        INTEGER::I,J
        G=C_ZERO
        !#define check_num1
        DO Iphi=1,GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1,GRID%Ntheta
                    I=INTERVAL_DATA(Itheta_s,Itheta_r,Iphi)
                    SELECT CASE (I)
                    CASE (:-1)
                        J=TF(2)%Ncos+I+1
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_DOUBLE_A(J,2, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF(1), TF(2))
                    CASE (0)
                        IF (Iphi==1 .AND. Itheta_r==Itheta_s) THEN
                            G(Itheta_s,Itheta_r,Iphi)= CALCULATE_G_THETA_THETA_DOUBLE(Iphi-1,GRID%dphi,&
                                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                                    &TF(1),TF(2),WN_phi%Ng_s,WN_phi%Ng_r)
                        ELSE
#ifdef check_num1
                            tmp1 = CALCULATE_G_THETA_THETA_DOUBLE(Iphi-1,GRID%dphi,&
                                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                                    &TF(1),TF(2),WN_phi%Ng_s,WN_phi%Ng_r)
                            tmp2 = CALCULATE_G_THETA_THETA_DOUBLE2(Iphi-1, Itheta_s-1, Itheta_r-1,&
                                    WN_phi,WN_theta,TF(1),TF(2))
                            PRINT*, Iphi, Itheta_r, Itheta_s,  ABS(tmp1/tmp2-1)
#else
                            G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_DOUBLE(Iphi-1, Itheta_s-1, Itheta_r-1,&
                                    WN_phi,WN_theta,TF(1),TF(2))
#endif
                        ENDIF
                    CASE (1:)
                        J=TF(2)%Ncos-I+1
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_DOUBLE_A(J,1, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF(1), TF(2))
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
        COMPLEX(DP),INTENT(OUT)::G(GRID%Ntheta,GRID%Ntheta,GRID%Nphi)
        COMPLEX(DP)::tmp1,tmp2
        INTEGER::Iphi,Itheta_r,Itheta_s
        INTEGER::I,J,KK, Ns1, Nr1
        G=C_ZERO
        KK=0
#define testing
#ifndef testing
        DO Iphi=1,1,GRID%Nphi
            DO Itheta_r=1,GRID%Ntheta
                DO Itheta_s=1, GRID%Ntheta
#else
        DO Iphi=1,GRID%Nphi, 1
            DO Itheta_r=1,90,1!GRID%Ntheta
                DO Itheta_s=1, Itheta_r !GRID%Ntheta
                !DO Itheta_s=Itheta_r, Itheta_r !GRID%Ntheta
#endif
                    I=TABLE%MAPPER(Itheta_s,Itheta_r,Iphi)
                    SELECT CASE (I)

                    CASE (:-1)
                        J=TABLE%Ny2+I+1
#ifdef check_num2
                        tmp1 = CALCULATE_G_THETA_THETA_DOUBLE(&
                                &TF,TABLE,Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &Ng_s,Ng_r)

                        tmp2  = CALCULATE_G_THETA_THETA_DOUBLE_A(J,2, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF)
                        PRINT*, Iphi, Itheta_r, Itheta_s, tmp1, tmp2,  ABS(tmp1/tmp2 - R_ONE)
                        PRINT*, "D -1"
                        G(Itheta_s,Itheta_r,Iphi)=tmp1
#else
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_DOUBLE_A(J,2, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF)
                            KK=KK+1
#endif
                    CASE (0)
!#define no_num
#ifndef no_num
                        !J=CHOOSE_QUADRATURE_ORDER2(Iphi, Itheta_s, Itheta_r, TABLE%DIST(Itheta_s,Itheta_r,Iphi))
                        J=CHOOSE_QUADRATURE_ORDER(TABLE%DIST(Itheta_s,Itheta_r,Iphi))
                        !J=J(TABLE%dist,...)
#define no_cache
#ifndef no_cache
                        IF (Iphi==1 .AND. Itheta_r==Itheta_s) THEN
#else

                        Ns1=INT_GRID(J)%WN_phi%Ng_s
                        Nr1=INT_GRID(J)%WN_phi%Ng_r

#endif
                            G(Itheta_s,Itheta_r,Iphi)= CALCULATE_G_THETA_THETA_DOUBLE(&
                                    &TF,TABLE,Iphi-1,GRID%dphi,&
                                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                                    &Ns1,Nr1)
#ifndef no_cache
                        ELSE
#ifdef check_num2
                            tmp1 = CALCULATE_G_THETA_THETA_DOUBLE(&
                                    &TF,TABLE,Iphi-1,GRID%dphi,&
                                    &GRID%thetas(Itheta_s-1:Itheta_s),&
                                    &GRID%thetas(Itheta_r-1:Itheta_r),&
                                    &Ng_s,Ng_r)
                            tmp2 =  CALCULATE_G_THETA_THETA_DOUBLE(&
                                    &TF,TABLE,Iphi-1, Itheta_s-1, Itheta_r-1,&
                                    INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
                            PRINT*, Iphi, Itheta_r, Itheta_s, tmp1,  tmp2,  ABS(tmp1/tmp2-1)
                            PRINT*, "D 0"
                            G(Itheta_s,Itheta_r,Iphi) = tmp2

#else
                            G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_DOUBLE(&
                                    &TF,TABLE,Iphi-1, Itheta_s-1, Itheta_r-1,&
                                    INT_GRID(J)%WN_phi,INT_GRID(J)%WN_theta)
#endif
                        ENDIF
                            KK=KK+1
#endif
#endif
                    CASE (1:)
                        J=TABLE%Ny1-I+1
#ifdef check_num2
                        tmp1 = CALCULATE_G_THETA_THETA_DOUBLE(&
                                &TF,TABLE,Iphi-1,GRID%dphi,&
                                &GRID%thetas(Itheta_s-1:Itheta_s),&
                                &GRID%thetas(Itheta_r-1:Itheta_r),&
                                &Ng_s,Ng_r)
                        tmp2  = CALCULATE_G_THETA_THETA_DOUBLE_A(J,1, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF)
                        PRINT*, Iphi, Itheta_r, Itheta_s, tmp1, tmp2,  ABS(tmp1/tmp2-R_ONE)
                        !    PRINT*,"TTT:", tmp1/TF(2)%F_cos1(1,J)*(TF(2)%Y1(J)-TF(2)%Y1(J-1)), tmp1/tmp2
                        PRINT*, "D + 1"
                        G(Itheta_s,Itheta_r,Iphi)=tmp1
#else
                        G(Itheta_s,Itheta_r,Iphi) = CALCULATE_G_THETA_THETA_DOUBLE_A(J,1, Iphi, Itheta_s, Itheta_r,&
                                GRID, TF)
                            KK=KK+1
#endif
                    ENDSELECT
                ENDDO
            ENDDO
        ENDDO
    ENDSUBROUTINE

    FUNCTION CHOOSE_QUADRATURE_ORDER(DIST) RESULT(RES)
        REAL(DP),INTENT(IN)::DIST
        INTEGER::RES
        RES=3
        IF (DIST<0.036) RES=2
        IF (DIST<0.018) RES=1
    ENDFUNCTION

    FUNCTION CHOOSE_QUADRATURE_ORDER2(Iphi, Itheta1, Itheta2, d) RESULT(RES)
        INTEGER, INTENT(IN):: Iphi, Itheta1, Itheta2
        REAL(DP),INTENT(IN)::d
        INTEGER :: RES
        RES=3
        IF (Iphi<=2 .AND. ABS(Itheta1-Itheta2)<=1) THEN
            RES=1
        ELSEIF (d<0.025) THEN
            RES=2
        ENDIF

    ENDFUNCTION

    FUNCTION CALCULATE_G_THETA_THETA_DOUBLE_OLD_NC(Nphi,dphi,theta_s,theta_r,&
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

    FUNCTION CALCULATE_G_THETA_THETA_DOUBLE_OLD_C(Nphi, Ntheta_s, Ntheta_r,&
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

    FUNCTION CALCULATE_G_THETA_THETA_SINGLE_OLD_NC(Nphi,dphi,theta_s,theta_r,&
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

    FUNCTION CALCULATE_G_THETA_THETA_SINGLE_OLD_C(Nphi, Ntheta_s, Ntheta_r,&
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

    FUNCTION CALCULATE_G_THETA_THETA_DOUBLE_NC(TF, TABLE, Nphi,dphi,theta_s,theta_r,&
            &Ng_s,Ng_r) RESULT(RES)
        TYPE(TABLE_STRUCTURE),INTENT(IN)::TABLE
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        INTEGER,INTENT(IN)::Nphi
        REAL(DP),INTENT(IN)::dphi
        REAL(DP),INTENT(IN)::theta_s(2)
        REAL(DP),INTENT(IN)::theta_r(2)
        INTEGER,INTENT(IN)::Ng_s,Ng_r
        COMPLEX(DP)::RES
        REAL(DP) :: X(Ng_r,Ng_r),W(Ng_r,Ng_r),Y(Ng_r,Ng_r)
        REAL(DP) :: Theta(Ng_s),WT(Ng_s)
        REAL(DP) :: Phi1(Ng_r, Ng_r), Phi2(Ng_r, Ng_r), WP(Ng_r, Ng_r)
        REAL(DP)::phi_s(2), phi_r(2)
        INTEGER::I1,I2
        INTEGER::I
        COMPLEX(DP)::S(2,2),S1(2)
        COMPLEX(DP) :: TMP0(2), TMP1(2), TMP2(2)
        COMPLEX(DP) :: S_PHI_THETA2(2)
        COMPLEX(DP) :: S_PHI_1(2), S_PHI_2(2)
        COMPLEX(DP) :: S_THETA_THETA(2)
        COMPLEX(DP) :: S_PHI_PHI(2)


        CALL GET_GAUSS_WEIGHTS_NODES(&
            &R_ZERO,dphi,&
            &theta_r(1),theta_r(2),X,Y,W)


        RES=C_ZERO
        phi_s(1)=Nphi*dphi
        phi_s(2)=(Nphi+1)*dphi
        phi_r(1)=R_ZERO
        phi_r(2)=dphi
        RES=C_ZERO

        S=C_ZERO
        S_PHI_THETA2=C_ZERO
        TMP2=C_ZERO
    
        IF (ALL(theta_s==theta_r) .AND. ALL(phi_s==phi_r)) THEN

            DO I1=1,Ng_r
                DO I2=1,Ng_r
                    TMP0=-INTEGRATE_ALONG_PHI_THETA_FUNCTION(TF(1:2),[.TRUE., .TRUE.],TABLE,&
                        & X(I1,I2),Y(I1,I2),phi_s,theta_s,Ng_s, Ng_s)

                    S_PHI_THETA2=S_PHI_THETA2+TMP0*SIN(Y(I1,I2))*W(I1,I2)

                ENDDO
            ENDDO

        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(&
                &R_ZERO,dphi,&
                &phi_s(1),phi_s(2),Phi1,Phi2,WP)
            DO I1=1,Ng_r
                DO I2=1,Ng_r
                    TMP0=-INTEGRATE_ALONG_THETA_THETA_FUNCTION(TF(1:2),TABLE,&
                        & Phi1(I2,I1), Phi2(I2,I1),theta_s, theta_r, Ng_s)

                    S_PHI_THETA2=S_PHI_THETA2+TMP0*WP(I1,I2)

                ENDDO
            ENDDO
        ENDIF

!        PRINT*, "CMP:",TMP2(1), S_PHI_THETA2(1)
!        PRINT*, "CMP:",TMP2(2), S_PHI_THETA2(2)

        CALL GET_GAUSS_WEIGHTS_NODES(&
            &theta_r(1),theta_r(2),Theta,WT)


        S_THETA_THETA=INTEGRATE_ALONG_THETA_THETA_FUNCTION(TF(1:2),TABLE,&
            & phi_r, phi_s, theta_r, theta_s, Ng_s)

        IF (ALL(theta_s==theta_r) .AND. Nphi==0 ) THEN
            S_PHI_PHI=INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                & phi_r, theta_s, theta_r, Ng_s)
            S_PHI_2=C_ZERO

            DO I1=1,Ng_s

                TMP0=-INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                    & phi_r, theta_s, Theta(I1), Ng_s)
                S_PHI_2=S_PHI_2+TMP0*COS(Theta(I1))*WT(I1)

            ENDDO
        ELSE
            S_PHI_PHI=INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                & phi_r, theta_s, theta_r, Ng_s, phi_s)

            S_PHI_2=C_ZERO

            DO I1=1,Ng_s

                TMP0=-INTEGRATE_ALONG_PHI_PHI_FUNCTION(TF(1:2),TABLE,&
                    & phi_r, theta_s, Theta(I1), Ng_s, phi_s)
                S_PHI_2=S_PHI_2+TMP0*COS(Theta(I1))*WT(I1)

            ENDDO
        ENDIF

        !RES=S_PHI_THETA2(1)+S_PHI_PHI(1)+S_PHI_2(1)+S_THETA_THETA(2)
        TMP1(1)=S_PHI_THETA2(1)+S_PHI_PHI(1)+S_PHI_2(1)+S_THETA_THETA(2)
        TMP1(2)=S_PHI_THETA2(2)+S_PHI_PHI(2)+S_PHI_2(2)+S_THETA_THETA(1)
        !TMP1(2)=S_PHI_THETA2(2)+TMP2(2)+S_THETA_THETA(1)
 !       TMP1(2)=S_THETA_THETA(1)
        RES=S_PHI_THETA2(2)+S_PHI_PHI(2)+S_PHI_2(2)+S_THETA_THETA(1)


!          PRINT*, S_PHI_THETA2(1)!/ TMP1(1)
!          PRINT*, S_PHI_PHI(1)!/TMP1(1)
!          PRINT*, S_PHI_2(1)!/TMP1(1)
!          PRINT*, S_THETA_THETA(2)!/TMP1(1)

     !   PRINT*, S_PHI_THETA2(2) / TMP1(2)
     !   PRINT*, TMP2(2) / TMP1(2)
     !   PRINT*, S_THETA_THETA(1) / TMP1(2)

!        PRINT*, S_PHI_PHI(2)+S_PHI_2(2), TMP2(2)
        PRINT '(4ES20.10E3)', TMP1
    CONTAINS 
        ELEMENTAL   FUNCTION SIN_LOG_SIN(X) RESULT(RES)
            REAL(DP), INTENT(IN)::X
            REAL(DP) ::RES
            RES=R_ZERO
            IF (X<=0) RETURN
            RES=SIN(X)*(LOG(SIN(X))-R_ONE)
        ENDFUNCTION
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

    FUNCTION CALCULATE_G_THETA_THETA_SINGLE_A1(Icos,II, Nphi, Ntheta_s, Ntheta_r,&
                GRID, F_TT,F_PP) RESULT(G)
        INTEGER,INTENT(IN)::Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
        TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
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
                    SC_X, SC_Y, SC_Z, F_TT%G(1)%C(:,II,Icos)) 
            Gpp=CALCULATE_ANALYTICALLY_G_2(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, F_PP%G(2)%C(:,II,Icos))
        ENDASSOCIATE
        G=Gtt+Gpp
        G=G/GRID%SC_Theta_s(1,2,Ntheta_r)
    ENDFUNCTION
    FUNCTION CALCULATE_G_THETA_THETA_DOUBLE_A1(Icos,II, Nphi, Ntheta_s, Ntheta_r,&
                GRID, F_TT,F_PP) RESULT(G)
        INTEGER,INTENT(IN)::Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNC2),INTENT(IN)::F_TT
        TYPE(TABLE_FUNC2),INTENT(IN)::F_PP
        COMPLEX(DP)::G
        COMPLEX(DP)::Gtt,Gpp

        ASSOCIATE (SC_X=>GRID%SC_Theta_d(:,:,Ntheta_r),&  
                    SC_Y=>GRID%SC_Theta_d(:,:,Ntheta_s),&
                    SC_Z=>GRID%SC_Phi_d(:,:,Nphi),&
                    S0_X=>GRID%Dtheta(Ntheta_r),&
                    S0_Y=>GRID%Dtheta(Ntheta_s),&
                    S0_Z=>GRID%dphi**2&
                    &)
            Gtt=CALCULATE_ANALYTICALLY_G_1(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, F_TT%G(1)%C(:,II,Icos)) 
            Gpp=CALCULATE_ANALYTICALLY_G_2(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, F_PP%G(2)%C(:,II,Icos))

        ENDASSOCIATE
        G=Gtt+Gpp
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

    
    FUNCTION CALCULATE_G_THETA_THETA_DOUBLE_A2(Icos,II, Nphi, Ntheta_s, Ntheta_r,&
                GRID, TF) RESULT(G)
        INTEGER,INTENT(IN)::Icos, II,  Nphi, Ntheta_s, Ntheta_r
        TYPE(GRID_TRIGONOMETRY),INTENT(IN)::GRID
        TYPE(TABLE_FUNCTION),INTENT(IN)::TF(:)
        COMPLEX(DP)::G
        COMPLEX(DP)::Gtt,Gpp

        ASSOCIATE (SC_X=>GRID%SC_Theta_d(:,:,Ntheta_r),&  
                    SC_Y=>GRID%SC_Theta_d(:,:,Ntheta_s),&
                    SC_Z=>GRID%SC_Phi_d(:,:,Nphi),&
                    S0_X=>GRID%Dtheta(Ntheta_r),&
                    S0_Y=>GRID%Dtheta(Ntheta_s),&
                    S0_Z=>GRID%dphi**2&
                    &)
            Gtt=CALCULATE_ANALYTICALLY_G_1(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(2)%G(1)%C(:,II,Icos)) 
            Gpp=CALCULATE_ANALYTICALLY_G_2(S0_X, S0_Y, S0_Z,&
                    SC_X, SC_Y, SC_Z, TF(1)%G(2)%C(:,II,Icos))

        ENDASSOCIATE
        G=Gtt+Gpp
    ENDFUNCTION
END MODULE  Double_Lateral_Integration_Module
