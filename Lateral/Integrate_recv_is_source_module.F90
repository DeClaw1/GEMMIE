MODULE  INTEGRATE_RECV_IS_SOURCE_MODULE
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
    INTERFACE INTEGRATE_ALONG_PHI_PHI_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC2
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_THETA_THETA_FUNCTION
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_C2
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_THETA_THETA_NOT_MATCH
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_TT_PP_TR
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_ONLY_TR
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_THETA_THETA_MATCH
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_MATCH_TT_PP_TR
        MODULE PROCEDURE INTEGRATE_ALONG_THETA_THETA_MATCH_ONLY_TR
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_PHI_PHI_FUNCTION_NO_POLE
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_PHI_FUNCTION_NO_POLE_DIAG_TR
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_PHI_FUNCTION_NO_POLE_TR
    ENDINTERFACE

    INTERFACE INTEGRATE_ALONG_PHI_PHI_FUNCTION_POLE
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_PHI_FUNCTION_POLE_DIAG_TR
        MODULE PROCEDURE INTEGRATE_ALONG_PHI_PHI_FUNCTION_POLE_TR
    ENDINTERFACE

    INTERFACE FINALIZE_G_E_THETA_THETA 
        MODULE PROCEDURE FINALIZE_G_E_THETA_THETA_MANY_SRC_ALONG_PHI_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_E_THETA_PHI 
        MODULE PROCEDURE FINALIZE_G_E_THETA_PHI_MANY_SRC_ALONG_PHI_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_E_THETA_R 
        MODULE PROCEDURE FINALIZE_G_E_THETA_R_MANY_SRC_ALONG_PHI_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_E_PHI_THETA 
        MODULE PROCEDURE FINALIZE_G_E_PHI_THETA_MANY_SRC_ALONG_PHI_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_E_PHI_PHI 
        MODULE PROCEDURE FINALIZE_G_E_PHI_PHI_MANY_SRC_ALONG_PHI_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_E_PHI_R 
        MODULE PROCEDURE FINALIZE_G_E_PHI_R_MANY_SRC_ALONG_PHI_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_E_R_THETA 
        MODULE PROCEDURE FINALIZE_G_E_R_THETA_MANY_SRC_ALONG_PHI_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_E_R_PHI 
        MODULE PROCEDURE FINALIZE_G_E_R_PHI_MANY_SRC_ALONG_PHI_CACHED 
    END INTERFACE 
    INTERFACE FINALIZE_G_E_R_R 
        MODULE PROCEDURE FINALIZE_G_E_R_R_MANY_SRC_ALONG_PHI_CACHED 
    END INTERFACE 



    PUBLIC :: INTEGRATE_ALONG_PHI_PHI_FUNCTION      
    PUBLIC :: INTEGRATE_ALONG_PHI_PHI_FUNCTION_POLE
    PUBLIC :: INTEGRATE_ALONG_PHI_PHI_FUNCTION_NO_POLE

    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_FUNCTION



!    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_NOT_MATCH
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_NOT_MATCH
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS
    !PUBLIC :: INTEGRATE_ALONG_THETA_THETA_MATCH_THETA
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_MATCH
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS2
    PUBLIC :: INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS3

    PUBLIC :: INTEGRATE_ALONG_PHI_THETA_FUNCTION

    PUBLIC ::INTEGRATE_DOUBLE_EJ_CORR
    PUBLIC ::INTEGRATE_DOUBLE_EJ_NAIVE
    PUBLIC ::INTEGRATE_DOUBLE_EJ2

CONTAINS
!#define  check_for_nans
   PURE SUBROUTINE INTEGRATE_ALONG_PHI_PHI_FUNCTION_SPECIAL_NC2(FT,TABLE,phi_s,&
            &theta_s, theta_r, Kphi,  res_r_symm, phi_r) 
        USE DEBUG_UTILITIES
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
        INTEGER :: I_nan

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
                        II(:,It2,It1)=GET_INTERVAL(a(:,It2,It1),TABLE)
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
                                        F(:, I, It2, It1, K)+FT(1)%CORR_MULT(1, I)*&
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
            res_r_symm(:,1)=res_r_symm(:,1)-FT(1)%CORR_MULT(1, :)*tmp
        ENDIF

        IF (ALPHA(1,1)> -1 ) THEN 
            tmp=INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(1,1))&
                *SIN(theta_s(1))*SIN(theta_r(1))

            res_r_symm(:,1)=res_r_symm(:,1)-FT(1)%CORR_MULT(1, :)*tmp
        ENDIF

        IF (ALPHA(1,0)> -1 ) THEN 
            tmp=INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(1,0))&
                *SIN(theta_s(1))*SIN(theta_r(0))

            res_r_symm(:,1)=res_r_symm(:,1)+FT(1)%CORR_MULT(1, :)*tmp
        ENDIF

        IF (ALPHA(0,1)> -1 ) THEN 
            tmp=INTEGRATE_LOG_CORR_SIN(&
                phi_s(1),  phi_s(2),&
                phi_tmp(1), phi_tmp(2),ALPHA(0,1))&
                *SIN(theta_s(0))*SIN(theta_r(1))

            res_r_symm(:,1)=res_r_symm(:,1)+FT(1)%CORR_MULT(1, :)*tmp
        ENDIF
    ENDSUBROUTINE

    ELEMENTAL FUNCTION NEAR_POLE(X) RESULT(RES)
        REAL(DP), INTENT(IN)::X
        LOGICAL::RES
        RES=.TRUE.
        IF (ABS(X)<  POLE_THRESHOLD) RETURN
        IF (ABS(X - PI) < POLE_THRESHOLD) RETURN
        RES=.FALSE.
    ENDFUNCTION

   PURE SUBROUTINE INTEGRATE_ALONG_PHI_PHI_FUNCTION_POLE_DIAG_TR(FT,TABLE,Nphi, dphi,&
            &theta_s, theta_r, NS, Kphi, G_DIAG, G_TR) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        INTEGER, INTENT(IN) :: Nphi
        REAL(DP), INTENT(IN) :: dphi, theta_s(0:1), theta_r
        INTEGER, INTENT(IN) :: NS
        INTEGER, INTENT(IN) :: Kphi
        COMPLEX(DP), INTENT(OUT) :: G_DIAG(FT(IE_LP)%Nrr, 3)
        COMPLEX(DP), INTENT(OUT) :: G_TR(FT(IE_LR)%Nrr)

        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi), c(Kphi)
        COMPLEX(DP)::F_DIAG(Kphi, FT(IE_LP)%Nrr,  3)
        COMPLEX(DP)::F_TR(Kphi, FT(IE_LR)%Nrr)
        INTEGER :: II(Kphi)
        INTEGER :: It1,K, Ip, I
        REAL(DP) :: phi_s(2), phi_r(2), ALPHA, tmp
        REAL(DP) :: theta_sin
        G_DIAG=C_ZERO
        G_TR=C_ZERO
        ALPHA=-R_ONE

        CALL PREPARE_WEIGHTS_NODES_PHI_PHI(Nphi, dphi, phi_s, phi_r, PhiNs, PhiNr, W)
        theta_sin=SIN(theta_s(1-NS))
        W=(1-2*NS)*W*theta_sin

        DO Ip=1, Kphi
            a=GET_ANGLE_SIN_HALF(theta_s(1-NS),theta_r,&
                PhiNs(:,Ip),PhiNr(:,Ip))

            II=GET_INTERVAL(a,TABLE)

            ALPHA=SIN (ABS((theta_s(1-NS)-theta_r))/R_TWO)/&
                SQRT(theta_sin*SIN(theta_r))

            F_DIAG=C_ZERO

            DO K=1, 2
                F_DIAG(:, :, K)=CALCULATE_FUNC_BY_TABLE(II, a, FT(K))
                IF (K==1) THEN
                    DO I=1, FT(1)%Nrr
                        F_DIAG(:, I, K)=&
                            F_DIAG(:, I, K)+FT(1)%CORR_MULT(1, I)*&
                            &LOG_CORR_SIN(PhiNs(:,Ip), PhiNr(:,Ip), ALPHA)
                    ENDDO
                ENDIF
            ENDDO

            F_DIAG(:, :, 3)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_RR2))

            c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_s(1-NS),&
                theta_r, PhiNs(:, Ip),PhiNr(:,Ip))*R_TWO

            DO I=1, FT(K)%Nrr
                F_DIAG(:, I,  3)=F_DIAG(:,I,  3)*c 
            ENDDO

            DO K=1, 3
                DO I=1, FT(K)%Nrr
                    G_DIAG(I, K)=SUM(F_DIAG(:,I,K)*W(:, Ip))+G_DIAG(I, K)
                ENDDO
            ENDDO
            
            F_TR=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
                G_TR(I)=SUM(F_TR(:,I)*W(:, Ip))+G_TR(I)
            ENDDO
        ENDDO

        tmp=INTEGRATE_LOG_CORR_SIN(&
            phi_s(1),  phi_s(2),&
            phi_r(1), phi_r(2),ALPHA)&
            *theta_sin

        G_DIAG(:,1)=G_DIAG(:, 1)&
            -FT(1)%CORR_MULT(1, :)*tmp*(R_ONE-2*NS)


    ENDSUBROUTINE

   PURE SUBROUTINE INTEGRATE_ALONG_PHI_PHI_FUNCTION_POLE_TR(FT,TABLE,Nphi, dphi,&
            &theta_s, theta_r, NS, Kphi,  G_TR) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        INTEGER, INTENT(IN) :: Nphi
        REAL(DP), INTENT(IN) :: dphi, theta_s(0:1), theta_r
        INTEGER, INTENT(IN) :: NS
        INTEGER, INTENT(IN) :: Kphi
        COMPLEX(DP), INTENT(OUT) :: G_TR(FT(IE_LR)%Nrr)

        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi), c(Kphi)
        COMPLEX(DP)::F_TR(Kphi, FT(IE_LR)%Nrr)
        INTEGER :: II(Kphi)
        INTEGER :: It1,K, Ip, I
        REAL(DP) :: phi_s(2), phi_r(2), ALPHA, tmp
        REAL(DP) :: theta_sin
        G_TR=C_ZERO

        CALL PREPARE_WEIGHTS_NODES_PHI_PHI(Nphi, dphi, phi_s, phi_r, PhiNs, PhiNr, W)
        theta_sin=SIN(theta_s(1-NS))
        W=(1-2*NS)*W*theta_sin

        DO Ip=1, Kphi
            a=GET_ANGLE_SIN_HALF(theta_s(1-NS),theta_r,&
                PhiNs(:,Ip),PhiNr(:,Ip))
            II=GET_INTERVAL(a,TABLE)
            
            F_TR=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
                G_TR(I)=SUM(F_TR(:,I)*W(:, Ip))+G_TR(I)
            ENDDO
        ENDDO


    ENDSUBROUTINE


    PURE SUBROUTINE INTEGRATE_ALONG_PHI_PHI_FUNCTION_NO_POLE_DIAG_TR(FT,TABLE, Nphi, dphi, &
            &theta_s, theta_r,Kphi, G_DIAG, G_TR) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        INTEGER, INTENT(IN) :: Nphi
        REAL(DP), INTENT(IN):: dphi, theta_s(0:1), theta_r
        INTEGER, INTENT(IN)::Kphi
        COMPLEX(DP), INTENT(OUT) :: G_DIAG(FT(IE_LP)%Nrr, 3)
        COMPLEX(DP), INTENT(OUT) :: G_TR(FT(IE_LR)%Nrr)

        REAL(DP) ::phi_s(2), phi_r(2)
        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi,0:1), c(Kphi)
        REAL(DP) :: SinTheta(0:1)
        COMPLEX(DP)::F_DIAG(Kphi, FT(IE_LP)%Nrr, 0:1, 3)
        COMPLEX(DP)::F_TR(Kphi, FT(IE_LR)%Nrr, 0:1)
        COMPLEX(DP)::F0(Kphi, FT(IE_LP)%Nrr )
        COMPLEX(DP)::F0_TR(Kphi, FT(IE_LR)%Nrr )
        INTEGER :: II(Kphi,0:1)
        INTEGER :: It1, K, Ip, I 
        G_DIAG=C_ZERO
        G_TR=C_ZERO
        CALL PREPARE_WEIGHTS_NODES_PHI_PHI(Nphi, dphi, phi_s, phi_r, PhiNs, PhiNr, W)
        SinTheta=SIN(theta_s)
        DO Ip=1, Kphi
            DO It1=0,1
                a(:,It1)=GET_ANGLE_SIN_HALF(theta_s(It1),theta_r,&   !1.6
                    PhiNs(:,Ip),PhiNr(:,Ip))
            ENDDO


            II(:,0)=GET_INTERVAL(a(:,0),TABLE)    
            II(:,1)=GET_INTERVAL(a(:,1),TABLE)    


            DO It1=0,1  
                F_DIAG(:, :, It1, 1)=CALCULATE_FUNC_BY_TABLE(II(:, It1), a(:,It1), FT(IE_LP))
                F_DIAG(:, :, It1, 2)=CALCULATE_FUNC_BY_TABLE(II(:, It1), a(:,It1), FT(IE_LT))
                F_DIAG(:, :, It1, 3)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II(:, It1), a(:,It1), FT(IE_RR2))

                F_TR(:, :, It1)=CALCULATE_FUNC_BY_TABLE(II(:, It1), a(:,It1), FT(IE_LR))
            ENDDO

            DO It1=0,1  

                c=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_s(It1),&
                    theta_r, PhiNs(:, Ip),PhiNr(:,Ip))*R_TWO

                DO I=1, FT(K)%Nrr
                    F_DIAG(:, I, It1, 3)=F_DIAG(:,I, It1, 3)*c 
                ENDDO
            ENDDO

            DO K=1, 3

                F0=  F_DIAG(:, :, 1, K)*SinTheta(1)&
                    -F_DIAG(:, :, 0, K)*SinTheta(0)

                DO I=1, FT(K)%Nrr
                    G_DIAG(I, K)=SUM(F0(:,I)*W(:, Ip))+G_DIAG(I, K)
                ENDDO
            ENDDO

            F0_TR=  F_TR(:, :, 1)*SinTheta(1)&
                -F_TR(:, :, 0)*SinTheta(0)

            DO I=1, FT(IE_LR)%Nrr
                G_TR(I)=SUM(F0_TR(:,I)*W(:, Ip))+G_TR(I)
            ENDDO

        ENDDO
    ENDSUBROUTINE

    PURE SUBROUTINE INTEGRATE_ALONG_PHI_PHI_FUNCTION_NO_POLE_TR(FT,TABLE, Nphi, dphi, &
            &theta_s, theta_r,Kphi,  G_TR) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        INTEGER, INTENT(IN) :: Nphi
        REAL(DP), INTENT(IN):: dphi, theta_s(0:1), theta_r
        INTEGER, INTENT(IN)::Kphi
        COMPLEX(DP), INTENT(OUT) :: G_TR(FT(IE_LR)%Nrr)

        REAL(DP) ::phi_s(2), phi_r(2)
        REAL(DP)::PhiNr(Kphi,Kphi), PhiNs(Kphi,Kphi), W(Kphi,Kphi)
        REAL(DP)::a(Kphi,0:1), c(Kphi)
        REAL(DP) :: SinTheta(0:1)
        COMPLEX(DP)::F_TR(Kphi, FT(IE_LR)%Nrr, 0:1)
        COMPLEX(DP)::F0_TR(Kphi, FT(IE_LR)%Nrr )
        INTEGER :: II(Kphi,0:1)
        INTEGER :: It1, Ip, I 
        
        G_TR=C_ZERO
        CALL PREPARE_WEIGHTS_NODES_PHI_PHI(Nphi, dphi, phi_s, phi_r, PhiNs, PhiNr, W)
        SinTheta=SIN(theta_s)
        DO Ip=1, Kphi
            DO It1=0,1
                a(:,It1)=GET_ANGLE_SIN_HALF(theta_s(It1),theta_r,&   
                    PhiNs(:,Ip),PhiNr(:,Ip))
            ENDDO


            II(:,0)=GET_INTERVAL(a(:,0),TABLE)    
            II(:,1)=GET_INTERVAL(a(:,1),TABLE)    


            DO It1=0,1  
                F_TR(:, :, It1)=CALCULATE_FUNC_BY_TABLE(II(:, It1), a(:,It1), FT(IE_LR))
            ENDDO

            F0_TR=  F_TR(:, :, 1)*SinTheta(1)&
                -F_TR(:, :, 0)*SinTheta(0)

            DO I=1, FT(IE_LR)%Nrr
                G_TR(I)=SUM(F0_TR(:,I)*W(:, Ip))+G_TR(I)
            ENDDO

        ENDDO
    ENDSUBROUTINE

    PURE SUBROUTINE  PREPARE_WEIGHTS_NODES_PHI_PHI(Nphi, dphi, phi_s, phi_r, PhiNs, PhiNr, W)
        INTEGER, INTENT(IN) :: Nphi
        REAL(DP), INTENT(IN) :: dphi

        REAL(DP), INTENT(OUT) :: phi_s(2), phi_r(2)
        REAL(DP), INTENT(OUT) :: PhiNr(:, :), PhiNs( :, :), W( :, :)

        phi_s(1)=R_ZERO
        phi_s(2)=dphi

        phi_r(1)=Nphi*dphi
        phi_r(2)=(Nphi+1)*dphi

        IF ( Nphi==0) THEN
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2),&
                PhiNs, PhiNr, W)
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(phi_s(1), phi_s(2), phi_r(1),&
                phi_r(2), PhiNs, PhiNr, W)
        ENDIF
    ENDSUBROUTINE

    PURE SUBROUTINE INTEGRATE_ALONG_PHI_THETA_FUNCTION(FT, TABLE, phi_r, theta_r, phi_s,&
            theta_s, Kphi, Ktheta, G_TT_PP, G_TR) 
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN) :: phi_r,theta_r
        REAL(DP),INTENT(IN) :: phi_s(2),theta_s(2)
        INTEGER,INTENT(IN)  :: Kphi, Ktheta
        COMPLEX(DP), INTENT(OUT) :: G_TT_PP(FT(IE_LP)%Nrr, 2), G_TR(FT(IE_LR)%Nrr)

        REAL(DP)::Phi(Ktheta,Kphi), W(Ktheta,Kphi), Theta(Ktheta,Kphi)
        REAL(DP)::a(Ktheta),c(Ktheta, 3)
        COMPLEX(DP)::F(Ktheta, FT(IE_LR)%Nrr)

        INTEGER :: Iphi_s, II(Ktheta), I

        G_TT_PP=C_ZERO
        G_TR=C_ZERO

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

            II=GET_INTERVAL(a,TABLE)

            c(:,1)=-GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))*R_TWO*COS(Theta(:,Iphi_s))

            c(:,2)=GET_ANGLE_SIN_HALF_THETA_DERIV_NUM(theta_r,&
                Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))*R_TWO*SIN(Theta(:,Iphi_s))

            c(:,3)=GET_ANGLE_SIN_HALF_PHI_DERIV_NUM(theta_r,&
                Theta(:,Iphi_s),phi_r,Phi(:,Iphi_s))*R_TWO

            F(:, 1:FT(IE_LP)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LP))

            DO I=1, FT(IE_LP)%Nrr
               G_TT_PP(I, IE_LP)=SUM(F(:,I)*c(:,1)*W(:, Iphi_s))+G_TT_PP(I, IE_LP)
            ENDDO

            F(:, 1:FT(IE_LT)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LT))

            DO I=1, FT(IE_LT)%Nrr
                G_TT_PP(I, IE_LT)=SUM(F(:,I)*c(:,1)*W(:, Iphi_s))+G_TT_PP(I, IE_LT)
            ENDDO


            !F(:, 1:FT(IE_LR)%Nrr)=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LR))
            F(:, 1:FT(IE_LR)%Nrr)=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
                G_TR(I)=SUM(F(:,I)*SIN(Theta(:,Iphi_s))*W(:, Iphi_s))+G_TR(I)
            ENDDO



        ENDDO

    ENDSUBROUTINE

    PURE SUBROUTINE INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_TT_PP_TR(FT, TABLE, sin_delta_phi, &
            Ktheta, WN_theta, Q_delta_sin, Q_delta_sin2, TrigMult,  I_src, I_recv,&
            G_TT_PP, G_TR) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP) , INTENT(IN) :: Q_delta_sin2(:, :)
        REAL(DP) , INTENT(IN) :: Q_delta_sin(:, :)
        REAL(DP),INTENT(IN)::sin_delta_phi(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP), INTENT(OUT) :: G_TT_PP(FT(IE_LP)%Nrr, 2)
        COMPLEX(DP), INTENT(OUT) :: G_TR(FT(IE_LR)%Nrr)


        REAL(DP) ::  W(Ktheta,Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,2)
        REAL(DP)::der_corr(Ktheta)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr)
        COMPLEX(DP)::F2(Ktheta, FT(IE_LR)%Nrr)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I

        G_TT_PP=C_ZERO
        G_TR=C_ZERO

        DO It=1, WN_theta%Ng_s
            W(:,It)=WN_theta%Ws(1:Ktheta,I_src)*WN_theta%Ws(It,I_recv)
            Q_Sin_Theta_s(:,It)=WN_theta%Q_Sin_Theta_s(1:Ktheta,I_src)
            Q_Sin_Theta_r(It,:)=WN_theta%Q_Sin_Theta_s(1:Ktheta,I_recv)
            Q_Cos_Theta_s(:,It)=WN_theta%Q_Cos_Theta_s(1:Ktheta,I_src)
            Q_Cos_Theta_r(It,:)=WN_theta%Q_Cos_Theta_s(1:Ktheta,I_recv)
        ENDDO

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


            II=GET_INTERVAL(a, TABLE)


            F=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LP))

            DO I=1, FT(IE_LP)%Nrr
                G_TT_PP(I, IE_LP)=SUM(F(:,I)*c(:,1)*W(:, It))&
                    +G_TT_PP(I, IE_LP)
            ENDDO


            F=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LT))

            DO I=1, FT(IE_LT)%Nrr
               G_TT_PP(I, IE_LT)=SUM(F(:,I)*c(:,2)*W(:, It))&
                    +G_TT_PP(I, IE_LT)
            ENDDO

            F2=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
               G_TR(I)=SUM(F2(:,I)*W(:, It)*Q_Sin_Theta_s(:,It)*Q_Cos_Theta_r(:,It))&
                   +G_TR(I)
            ENDDO

        ENDDO

    ENDSUBROUTINE

    PURE SUBROUTINE INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_ONLY_TR(FT, TABLE, sin_delta_phi, &
            Ktheta, WN_theta, Q_delta_sin, Q_delta_sin2, I_src, I_recv,  G_TR) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP) , INTENT(IN) :: Q_delta_sin2(:, :)
        REAL(DP) , INTENT(IN) :: Q_delta_sin(:, :)
        REAL(DP),INTENT(IN)::sin_delta_phi(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP), INTENT(OUT) :: G_TR(FT(IE_LR)%Nrr)


        REAL(DP) ::  W(Ktheta,Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta)
        REAL(DP)::der_corr(Ktheta)
        COMPLEX(DP)::F2(Ktheta, FT(IE_LR)%Nrr)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I
    
        G_TR=C_ZERO

        DO It=1, WN_theta%Ng_s
            W(:,It)=WN_theta%Ws(1:Ktheta,I_src)*WN_theta%Ws(It,I_recv)
            Q_Sin_Theta_s(:,It)=WN_theta%Q_Sin_Theta_s(1:Ktheta,I_src)
            Q_Sin_Theta_r(It,:)=WN_theta%Q_Sin_Theta_s(1:Ktheta,I_recv)
            Q_Cos_Theta_s(:,It)=WN_theta%Q_Cos_Theta_s(1:Ktheta,I_src)
            Q_Cos_Theta_r(It,:)=WN_theta%Q_Cos_Theta_s(1:Ktheta,I_recv)
        ENDDO

        DO It=1, Ktheta

            a= Q_delta_sin2(:,It)+&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)

            a=SQRT(a)

            der_corr=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)

            II=GET_INTERVAL(a, TABLE)

            F2=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
               G_TR(I)=SUM(F2(:,I)*W(:, It)*Q_Sin_Theta_s(:,It)*Q_Cos_Theta_r(:,It))&
                   +G_TR(I)
            ENDDO

        ENDDO

    ENDSUBROUTINE

   PURE SUBROUTINE INTEGRATE_ALONG_THETA_THETA_NOT_MATCH(FT, TABLE, sin_delta_phi, &
            Ktheta, WN_theta, Q_delta_sin, Q_delta_sin2, TrigMult,  I_src, I_recv, res_r_symm, res_r_nsym) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        REAL(DP) , INTENT(IN) :: Q_delta_sin2(:, :)
        REAL(DP) , INTENT(IN) :: Q_delta_sin(:, :)
        REAL(DP),INTENT(IN)::sin_delta_phi(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 3),&
            res_r_nsym(FT(IE_LR)%Nrr, 2)


        REAL(DP) ::  W(Ktheta,Ktheta)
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

            II=GET_INTERVAL(a, TABLE)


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

    PURE SUBROUTINE INTEGRATE_ALONG_THETA_THETA_NOT_MATCH_CROSS(FT, TABLE, sin_delta_phi,&
            Ktheta, WN_theta, Q_delta_sin, Q_delta_sin2, TrigMult,  I_src, I_recv,&
            res_r_symm, G_IE_PR) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP) , INTENT(IN) :: Q_delta_sin(:, :)
        REAL(DP) , INTENT(IN) :: Q_delta_sin2(:, :)
        REAL(DP),INTENT(IN)::sin_delta_phi
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)
        COMPLEX(DP), INTENT(OUT) :: G_IE_PR(FT(IE_LR)%Nrr)


        REAL(DP) ::  W(Ktheta,Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,5)
        REAL(DP)::der_corr(Ktheta,2)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr)
        COMPLEX(DP)::F2(Ktheta, FT(IE_LR)%Nrr)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I

        res_r_symm=C_ZERO
        G_IE_PR=C_ZERO
        DO It=1, WN_theta%Ng_s
            W(:,It)=WN_theta%Ws(:,I_src)*WN_theta%Ws(It,I_recv)
            Q_Sin_Theta_s(:,It)=WN_theta%Q_Sin_Theta_s(:,I_src)
            Q_Sin_Theta_r(It,:)=WN_theta%Q_Sin_Theta_s(:,I_recv)
            Q_Cos_Theta_s(:,It)=WN_theta%Q_Cos_Theta_s(:,I_src)
            Q_Cos_Theta_r(It,:)=WN_theta%Q_Cos_Theta_s(:,I_recv)
        ENDDO
        !Q_delta_sin2=WN_theta%Q_delta_sin2(:,:,I_src, I_recv)
        !Q_delta_sin=WN_theta%Q_delta_sin(:,:,I_src, I_recv)


        DO It=1, Ktheta

            a= Q_delta_sin2(:,It)+&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi

            a=SQRT(a)

            der_corr(:,1)=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi

            der_corr(:,2)=-Q_delta_sin(:,It)/R_TWO+&
                Q_Sin_Theta_r(:,It)*Q_Cos_Theta_s(:,It)*&
                sin_delta_phi


            c(:,1)= - der_corr(:, 1)*TrigMult(:,It,1)*R_TWO
            c(:,2)= - der_corr(:, 2)*TrigMult(:,It,2)*R_TWO


            II=GET_INTERVAL(a, TABLE)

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

            F2=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
                G_IE_PR(I)=SUM(F2(:,I)*W(:, It)*WN_theta%Q_Sin_Theta_s(:, I_src))&
                    +G_IE_PR(I)
            ENDDO

        ENDDO

    ENDSUBROUTINE

    PURE SUBROUTINE INTEGRATE_ALONG_THETA_THETA_MATCH_TT_PP_TR(FT, TABLE, sin_delta_phi, theta_s,&
            Ktheta, WN_theta, TrigMult,  I_src, G_TT_PP, G_TR) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2), theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src
        COMPLEX(DP), INTENT(OUT) :: G_TT_PP(FT(IE_LP)%Nrr, 2)
        COMPLEX(DP), INTENT(OUT) :: G_TR(FT(IE_LR)%Nrr)

        REAL(DP) :: W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,2)
        REAL(DP)::der_corr(Ktheta)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr)
        COMPLEX(DP)::F2(Ktheta, FT(IE_LR)%Nrr)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I
        REAL(DP)::theta_tmp(2) 

        G_TT_PP=C_ZERO
        G_TR=C_ZERO

        theta_tmp=theta_s
        W=WN_theta%W_match(1:Ktheta,1:Ktheta,I_src)
        Q_delta_sin2=WN_theta%M_delta_sin2(1:Ktheta,1:Ktheta, I_src)
        Q_delta_sin=WN_theta%M_delta_sin(1:Ktheta,1:Ktheta, I_src)
        Q_Sin_Theta_s=WN_theta%M_Sin_Theta_s(1:Ktheta,1:Ktheta, I_src)
        Q_Sin_Theta_r=WN_theta%M_Sin_Theta_r(1:Ktheta,1:Ktheta, I_src)
        Q_Cos_Theta_s=WN_theta%M_Cos_Theta_s(1:Ktheta,1:Ktheta, I_src)
        Q_Cos_Theta_r=WN_theta%M_Cos_Theta_r(1:Ktheta,1:Ktheta, I_src)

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


            II=GET_INTERVAL(a, TABLE)

            F=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LP))

            DO I=1, FT(IE_LP)%Nrr
               G_TT_PP(I, IE_LP)=SUM(F(:,I)*c(:,1)*W(:, It))&
                    +G_TT_PP(I, IE_LP)
            ENDDO

            F=CALCULATE_FUNC_BY_TABLE_DERIVATIVE(II, a, FT(IE_LT))

            DO I=1, FT(IE_LT)%Nrr
               G_TT_PP(I, IE_LT)=SUM(F(:,I)*c(:,2)*W(:, It))&
                    +G_TT_PP(I, IE_LT)
            ENDDO

            F2=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
               G_TR(I)=SUM(F2(:,I)*W(:, It)*Q_Sin_Theta_s(:,It)*Q_Cos_Theta_r(:,It))&
                   +G_TR(I)
            ENDDO


        ENDDO
    ENDSUBROUTINE

    PURE SUBROUTINE INTEGRATE_ALONG_THETA_THETA_MATCH_ONLY_TR(FT, TABLE, sin_delta_phi, theta_s,&
            Ktheta, WN_theta,  I_src,  G_TR) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi(2), theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        INTEGER,INTENT(IN):: I_src
        COMPLEX(DP), INTENT(OUT) :: G_TR(FT(IE_LR)%Nrr)

        REAL(DP) :: W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta), c(Ktheta,2)
        REAL(DP)::der_corr(Ktheta)
        COMPLEX(DP)::F2(Ktheta, FT(IE_LR)%Nrr)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I
        REAL(DP)::theta_tmp(2) 

        G_TR=C_ZERO

        theta_tmp=theta_s
        W=WN_theta%W_match(1:Ktheta,1:Ktheta,I_src)
        Q_delta_sin2=WN_theta%M_delta_sin2(1:Ktheta,1:Ktheta, I_src)
        Q_delta_sin=WN_theta%M_delta_sin(1:Ktheta,1:Ktheta, I_src)
        Q_Sin_Theta_s=WN_theta%M_Sin_Theta_s(1:Ktheta,1:Ktheta, I_src)
        Q_Sin_Theta_r=WN_theta%M_Sin_Theta_r(1:Ktheta,1:Ktheta, I_src)
        Q_Cos_Theta_s=WN_theta%M_Cos_Theta_s(1:Ktheta,1:Ktheta, I_src)
        Q_Cos_Theta_r=WN_theta%M_Cos_Theta_r(1:Ktheta,1:Ktheta, I_src)

        DO It=1, Ktheta

            a= Q_delta_sin2(:,It)+&
                Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)

            a=SQRT(a)

            der_corr=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi(2)




            II=GET_INTERVAL(a, TABLE)

            F2=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
               G_TR(I)=SUM(F2(:,I)*W(:, It)*Q_Sin_Theta_s(:,It)*Q_Cos_Theta_r(:,It))&
                   +G_TR(I)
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
#define old_version
#ifdef old_version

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
        W=WN_theta%W_match(1:Ktheta,1:Ktheta,I_src)
        Q_delta_sin2=WN_theta%M_delta_sin2(1:Ktheta,1:Ktheta,I_src)
        Q_delta_sin=WN_theta%M_delta_sin(1:Ktheta,1:Ktheta,I_src)
        Q_Sin_Theta_s=WN_theta%M_Sin_Theta_s(1:Ktheta,1:Ktheta,I_src)
        Q_Sin_Theta_r=WN_theta%M_Sin_Theta_r(1:Ktheta,1:Ktheta,I_src)
        Q_Cos_Theta_s=WN_theta%M_Cos_Theta_s(1:Ktheta,1:Ktheta,I_src)
        Q_Cos_Theta_r=WN_theta%M_Cos_Theta_r(1:Ktheta,1:Ktheta,I_src)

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

            II=GET_INTERVAL(a, TABLE)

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
#else
        PRINT*, "DEPRECTATED CODE FROM", __FILE__, __LINE__
        STOP
#endif
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS(FT,TABLE,sin_delta_phi, theta_s,&
            Ktheta, WN_theta, TrigMult, I_src, res_r_symm )
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi, theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)

#ifdef old_version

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
                sin_delta_phi

            a=SQRT(a)

            der_corr(:,1)=Q_delta_sin(:,It)/R_TWO+&
                Q_Cos_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                sin_delta_phi

            der_corr(:,2)=-Q_delta_sin(:,It)/R_TWO+&
                Q_Sin_Theta_r(:,It)*Q_Cos_Theta_s(:,It)*&
                sin_delta_phi


            c(:,1) = - der_corr(:, 1)*TrigMult(:,It,1)*R_TWO
            c(:,2) = - der_corr(:, 2)*TrigMult(:,It,2)*R_TWO

            II=GET_INTERVAL(a, TABLE)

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
#else
        PRINT*, "DEPRECTATED CODE FROM", __FILE__, __LINE__
        STOP
#endif
    ENDSUBROUTINE


    SUBROUTINE INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS2(FT,TABLE,sin_delta_phi, theta_s,&
            Ktheta, WN_theta, TrigMult, I_src, res_r_symm, G_IE_PR )
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi, theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)
        COMPLEX(DP), INTENT(OUT) :: G_IE_PR(FT(IE_LR)%Nrr)


        REAL(DP) :: W(Ktheta,Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Cos_Theta_s(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr)
        COMPLEX(DP)::F2(Ktheta, FT(IE_LR)%Nrr)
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
                sin_delta_phi

            a=SQRT(a)


            II=GET_INTERVAL(a, TABLE)

            F(:, 1:FT(IE_LP)%Nrr)=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LP))

            DO I=1, FT(IE_LP)%Nrr
                res_r_symm(I, IE_LP)=SUM(F(:,I)*W(:, It)*TrigMult(:,It,1))&
                    +res_r_symm(I, IE_LP)
            ENDDO


            F(:, 1:FT(IE_LT)%Nrr)=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LT))

            DO I=1, FT(IE_LT)%Nrr
                res_r_symm(I, IE_LT)=SUM(F(:,I)*W(:, It)*TrigMult(:,It,2))&
                    +res_r_symm(I, IE_LT)
            ENDDO

            F2=CALCULATE_FUNC_BY_TABLE(II, a, FT(IE_LR))

            DO I=1, FT(IE_LR)%Nrr
                G_IE_PR(I)=SUM(F2(:,I)*W(:, It)*Q_Sin_Theta_s(:, It))&
                    +G_IE_PR(I)
            ENDDO

        ENDDO
    ENDSUBROUTINE

    SUBROUTINE INTEGRATE_ALONG_THETA_THETA_MATCH_THETA_CROSS3(FT,TABLE,sin_delta_phi, theta_s,&
            Ktheta, WN_theta, TrigMult, I_src, res_r_symm )
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(1:2)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP),INTENT(IN)::sin_delta_phi, theta_s(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        REAL(DP), INTENT(IN) ::TrigMult(:,:,:)
        INTEGER,INTENT(IN):: I_src
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 2)


        REAL(DP):: a(Ktheta)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr,2,2)
        COMPLEX(DP)::F0(FT(IE_LP)%Nrr,2)
        INTEGER ::  II(Ktheta)
        INTEGER ::  It, I, I1, I2
        REAL(DP)::theta_tmp(2) 

        res_r_symm=C_ZERO

        theta_tmp=theta_s
       
        DO It=1, 2 

            a=SQRT(SIN((theta_s(It)-WN_theta%Thetas_s(:,I_src))/2.0_DP)**2+&
                WN_theta%G_Sin_Theta_s(I_src+It-2)*WN_theta%Q_Sin_Theta_s(:, I_src)*sin_delta_phi)

            II=GET_INTERVAL(a, TABLE)

            DO I1=IE_LP, IE_LT
                F(:, 1:FT(IE_LP)%Nrr, I1, It)=CALCULATE_FUNC_BY_TABLE(II, a, FT(I1))
            ENDDO

        ENDDO

        DO I=1, FT(IE_LP)%Nrr
            DO I1=IE_LP, IE_LT

                DO I2=1,2
                    F0(I, I2)=SUM(F(:, I, I1, I2)*WN_theta%Ws(:,I_src))
                ENDDO

                res_r_symm(I, I1)=WN_theta%G_Sin_Theta_s(I_src)*F0(I,2)- &
                    WN_theta%G_Sin_Theta_s(I_src-1)*F0(I,1)
            ENDDO 

        ENDDO
        
        
    ENDSUBROUTINE

#define use_int_theta_theta

#ifdef use_int_theta_theta
#define old_version
#endif


   PURE SUBROUTINE INTEGRATE_ALONG_THETA_THETA_FUNCTION_SPECIAL_C2(FT, TABLE, phi_s,phi_r, theta_s,&
            theta_r, Ktheta, WN_theta, Q_delta_sin21, I_src, I_recv, res_r_symm) 
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        TYPE(TABLE_STRUCTURE),INTENT(IN) :: TABLE
        REAL(DP), INTENT(IN) :: Q_delta_sin21(:, :)
        REAL(DP),INTENT(IN)::phi_s(2), phi_r(2), theta_s(2), theta_r(2)
        INTEGER,INTENT(IN)::Ktheta
        TYPE(NODES_WEIGHTS_THETA_TYPE),INTENT(IN)::WN_theta
        INTEGER,INTENT(IN):: I_src, I_recv
        COMPLEX(DP), INTENT(OUT) :: res_r_symm(FT(IE_LP)%Nrr, 3)
        
        REAL(DP)::ThetaNr(Ktheta,Ktheta), ThetaNs(Ktheta,Ktheta), W(Ktheta,Ktheta)
        REAL(DP) :: Q_Sin_Theta_r(Ktheta, Ktheta)
        REAL(DP) :: Q_Sin_Theta_s(Ktheta, Ktheta)
        REAL(DP) :: Q_delta_sin2(Ktheta, Ktheta)
        REAL(DP)::a(Ktheta, 2, 2)
        COMPLEX(DP)::F(Ktheta, FT(IE_LP)%Nrr, 2, 2, 3)
        COMPLEX(DP)::F0(Ktheta, FT(IE_LP)%Nrr)
        INTEGER ::  II(Ktheta,2,2)
        INTEGER :: Ip1, Ip2, It, I
        REAL(DP):: ALPHA(2,2), ALPHA2(2,2), A_rr

        res_r_symm=C_ZERO

        DO Ip1=1,2
            DO Ip2=1,2
                ALPHA(Ip2, Ip1)=SIN (ABS((phi_s(Ip2)-phi_r(Ip1)))/R_TWO)
                ALPHA2(Ip2, Ip1)=ALPHA(Ip2,Ip1)**2
            ENDDO
        ENDDO

        A_rr=(ALPHA2(1,1)+ALPHA2(2,2)-ALPHA2(1,2)-ALPHA2(2,1))

        IF ( I_src == I_recv) THEN  
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2),&
                ThetaNs, ThetaNr, W)
            Q_delta_sin2=WN_theta%M_delta_sin2(1:Ktheta,1:Ktheta,I_src)
            Q_Sin_Theta_s=WN_theta%M_Sin_Theta_s(1:Ktheta,1:Ktheta,I_src)
            Q_Sin_Theta_r=WN_theta%M_Sin_Theta_r(1:Ktheta,1:Ktheta,I_src)
        ELSE
            CALL GET_GAUSS_WEIGHTS_NODES(theta_s(1), theta_s(2), theta_r(1),&
                theta_r(2), ThetaNs, ThetaNr, W)
            DO It=1, WN_theta%Ng_s
                Q_Sin_Theta_s(:,It)=WN_theta%Q_Sin_Theta_s(1:Ktheta,I_src)
                Q_Sin_Theta_r(It,:)=WN_theta%Q_Sin_Theta_s(1:Ktheta,I_recv)
            ENDDO
            Q_delta_sin2=Q_delta_sin21
        ENDIF

        IF (.NOT. IN_POLAR_AREA(theta_s, theta_r)) THEN
            ALPHA=ALPHA*SQRT(SIN(SUM(theta_s)/R_TWO)*SIN(SUM(theta_r)/R_TWO))
        ENDIF
        
        DO It=1, Ktheta
            DO Ip1=1,2
                DO Ip2=1,2


                    a(:,Ip2,Ip1)= Q_delta_sin2(:,It)+&
                        Q_Sin_Theta_r(:,It)*Q_Sin_Theta_s(:,It)*&
                        SIN((phi_s(Ip2)-phi_r(Ip1))/2.0_DP)**2

                    a(:,Ip2,Ip1)=SQRT(a(:,Ip2,Ip1))



                    II(:,Ip2,Ip1)=GET_INTERVAL(a(:,Ip2,Ip1),TABLE)
                    F(:, :, Ip2, Ip1,1)=&
                        &CALCULATE_FUNC_BY_TABLE(II(:,Ip2, Ip1), a(:,Ip2,Ip1), FT(IE_LP))
                    
                    IF (IN_NORTH_POLAR_AREA(theta_s, theta_r)) THEN
                        DO I=1, FT(1)%Nrr
                            F(:, I, Ip2,Ip1,1)=F(:, I, Ip2,Ip1,1)+FT(1)%CORR_MULT(1, I)*&
                                &THETA_THETA_POLAR_CORR_FUNC(ThetaNs(:,It), ThetaNr(:,It),ALPHA(Ip2,Ip1))
                        ENDDO
                    ELSEIF (IN_SOUTH_POLAR_AREA(theta_s, theta_r)) THEN
                        DO I=1, FT(1)%Nrr
                            F(:, I, Ip2,Ip1,1)=F(:, I, Ip2,Ip1,1)+FT(1)%CORR_MULT(1, I)*&
                                &THETA_THETA_POLAR_CORR_FUNC(PI-ThetaNs(:,It), PI-ThetaNr(:,It),ALPHA(Ip2,Ip1))
                        ENDDO
                    ELSE
                        DO I=1, FT(1)%Nrr
                            F(:, I, Ip2,Ip1,1)=F(:, I, Ip2,Ip1,1)+FT(1)%CORR_MULT(1, I)*&
                                &LOG_CORR_LIN(ThetaNs(:,It), ThetaNr(:,It), ALPHA(Ip2,Ip1))
                        ENDDO
                    ENDIF
                  
                    F(:, : , Ip2, Ip1,2)=&
                        &CALCULATE_FUNC_BY_TABLE(II(:,Ip2, Ip1), a(:,Ip2,Ip1), FT(IE_LT))

                    F(:, : , Ip2, Ip1,3)=&
                        &CALCULATE_FUNC_BY_TABLE(II(:,Ip2, Ip1), a(:,Ip2,Ip1), FT(IE_RR2))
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

            F0=F(:, :,1,1, 3)+F(:, :,2,2, 3)-F(:, :,1,2,3)-F(:, :,2,1,3)
#ifdef corr_RR
            IF (IN_NORTH_POLAR_AREA(theta_s, theta_tmp)) THEN
                DO I=1, FT(1)%Nrr
                    F0(:, I)=F0(:, I)-FT(IE_RR2)%CORR_MULT(1, I)*&
                        LOG_CORR_POLAR_RR2(ThetaNr(:, It), ThetaNs(:, It))*A_rr
                ENDDO
            ELSEIF (IN_SOUTH_POLAR_AREA(theta_s, theta_tmp)) THEN
                DO I=1, FT(1)%Nrr
                    F0(:, I)=F0(:, I)-FT(IE_RR2)%CORR_MULT(1, I)*&
                        LOG_CORR_POLAR_RR2(PI-ThetaNr(:, It), PI-ThetaNs(:, It))*A_rr
                ENDDO
            ENDIF
#endif
            DO I=1, FT(2)%Nrr
                res_r_symm(I,3)=res_r_symm(I,3)+ &
                    SUM(F0(:,I)*W(:,It)*Q_Sin_Theta_r(:,It)/Q_Sin_Theta_s(:,It))
            ENDDO
        ENDDO

        CALL CORRECT_INTEGRALS_THETA_THETA(FT, theta_s, theta_r, ALPHA, A_rr, res_r_symm)
            

    ENDSUBROUTINE

   PURE  SUBROUTINE CORRECT_INTEGRALS_THETA_THETA(FT, theta_s, theta_r, ALPHA, A_rr, res_r_symm)
        TYPE(TABLE_FUNCTION),INTENT(IN)  :: FT(:)
        REAL(DP),INTENT(IN):: theta_s(2), theta_r(2)
        REAL(DP), INTENT(IN) :: ALPHA(2,2), A_rr
        COMPLEX(DP), INTENT(INOUT) :: res_r_symm(FT(IE_LP)%Nrr, 3)

        REAL(DP) ::  tmp

        IF (IN_NORTH_POLAR_AREA(theta_s, theta_r)) THEN
            tmp=INTEGRATE_THETA_THETA_POLAR(&
                theta_s(1),  theta_s(2),&
                theta_r(1), theta_r(2), ALPHA(1,1),ALPHA(2,1))
            res_r_symm(:, 1)=res_r_symm(:, 1)+FT(IE_LP)%CORR_MULT(1, :)*tmp

            tmp=INTEGRATE_THETA_THETA_POLAR(&
                theta_s(1),  theta_s(2),&
                theta_r(1), theta_r(2), ALPHA(1,2),ALPHA(2,2))

            res_r_symm(:, 1)=res_r_symm(:, 1)-FT(IE_LP)%CORR_MULT(1, :)*tmp
#ifdef corr_RR
            tmp=INTEGRAL_CORR_POLAR_RR2(theta_r(1))*(theta_s(2)-theta_s(1))
            res_r_symm(:,3)=res_r_symm(:,3)-FT(IE_RR2)%CORR_MULT(1,:)*tmp*A_rr

            tmp=INTEGRAL_CORR_POLAR_RR2(theta_r(2))*(theta_s(2)-theta_s(1))

            res_r_symm(:,3)=res_r_symm(:,3)+FT(IE_RR2)%CORR_MULT(1,:)*tmp*A_rr
#endif
        ELSEIF (IN_SOUTH_POLAR_AREA(theta_s, theta_r)) THEN
            tmp=INTEGRATE_THETA_THETA_POLAR(&
                PI-theta_s(2),  PI-theta_s(1),&
                PI- theta_r(2), PI-theta_r(1), ALPHA(1,1),ALPHA(2,1))
            res_r_symm(:, 1)=res_r_symm(:, 1)+FT(IE_LP)%CORR_MULT(1, :)*tmp

            tmp=INTEGRATE_THETA_THETA_POLAR(&
                PI-theta_s(2),  PI-theta_s(1),&
                PI- theta_r(2), PI-theta_r(1), ALPHA(1,2),ALPHA(2,2))

            res_r_symm(:, 1)=res_r_symm(:, 1)-FT(IE_LP)%CORR_MULT(1, :)*tmp

#ifdef corr_RR
            tmp=INTEGRAL_CORR_POLAR_RR2(PI-theta_r(1))*(theta_s(2)-theta_s(1))
            res_r_symm(:,3)=res_r_symm(:,3)-FT(IE_RR2)%CORR_MULT(1,:)*tmp*A_rr

            tmp=INTEGRAL_CORR_POLAR_RR2(PI-theta_r(2))*(theta_s(2)-theta_s(1))
            res_r_symm(:,3)=res_r_symm(:,3)+FT(IE_RR2)%CORR_MULT(1,:)*tmp*A_rr
#endif
        ELSE
            tmp= INTEGRATE_LOG_CORR_LIN(&
                theta_s(1),  theta_s(2),&
                theta_r(1), theta_r(2), ALPHA(1,1),ALPHA(2,1))
            res_r_symm(:, 1)=res_r_symm(:, 1)+FT(IE_LP)%CORR_MULT(1, :)*tmp

            tmp= INTEGRATE_LOG_CORR_LIN(&
                theta_s(1),  theta_s(2),&
                theta_r(1), theta_r(2), ALPHA(1,2),ALPHA(2,2))
            res_r_symm(:, 1)=res_r_symm(:, 1)-FT(IE_LP)%CORR_MULT(1, :)*tmp

        ENDIF
    ENDSUBROUTINE



#ifdef use_int_theta_theta
#undef old_version
#endif

    PURE SUBROUTINE INTEGRATE_DOUBLE_EJ_CORR(CORR_TYPE, GRID_LAT, INT_NODES, TABLE, FT, &
            Iphi_r, Itheta_r, Nphi_rs, Ntheta_s, Ntheta_r,& 
            Wr, &
            Q_delta_sin2_SR, Q_delta_sin2_RS, &
            G_E_SYMM1, G_E_NSYMM1,   G_E_SYMM2, G_E_NSYMM2)  
        INTEGER, INTENT(IN) :: CORR_TYPE
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_NODES
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(IE_LP:IE_RR)

        INTEGER, INTENT(IN) :: Iphi_r, Itheta_r
        INTEGER, INTENT(IN) :: Nphi_rs, Ntheta_s, Ntheta_r
        REAL(DP), INTENT(IN) :: Wr(2)
        REAL(DP), INTENT(IN) :: Q_delta_sin2_SR(INT_NODES%WN_theta%Ng_s, INT_NODES%WN_theta%Ng_r)
        REAL(DP), INTENT(IN) :: Q_delta_sin2_RS(INT_NODES%WN_theta%Ng_s, INT_NODES%WN_theta%Ng_r)
        COMPLEX(DP), INTENT(INOUT) :: G_E_SYMM1(FT(IE_LP)%Nrr, PR_A2A_TT: PR_A2A_RR ),&
            G_E_NSYMM1(FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)
        COMPLEX(DP), INTENT(INOUT) :: G_E_SYMM2(FT(IE_LP)%Nrr, PR_A2A_TP:PR_A2A_TP ),&
            G_E_NSYMM2(FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)

        INTEGER :: Itheta_s,  Ir, Icmp, Jphi
        COMPLEX(DP) :: E_SYMM1(INT_NODES%WN_phi%Ng_s, FT(IE_LP)%Nrr,PR_A2A_TT: PR_A2A_RR )
        COMPLEX(DP) :: E_NSYMM1(INT_NODES%WN_phi%Ng_s, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )

        COMPLEX(DP) :: E_SYMM2(INT_NODES%WN_phi%Ng_s, FT(IE_LP)%Nrr,PR_A2A_TP: PR_A2A_TP )
        COMPLEX(DP) :: E_NSYMM2(INT_NODES%WN_phi%Ng_s, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )

        REAL(DP) :: CORR_FUNC_E(S2O_E_TT:S2O_E_RR, INT_NODES%WN_phi%Ng_s, 1:2 )
        REAL(DP) :: CORR_INTEGRAL_E(S2O_E_TT:S2O_E_RR, 1:2)
        REAL(DP) :: CORR_FUNC_H(S2O_H_TT:S2O_H_RP, INT_NODES%WN_phi%Ng_s, 1:2 )
        REAL(DP) :: CORR_INTEGRAL_H(S2O_H_TT:S2O_H_RP, 1:2)
        
        REAL(DP) :: c1, c1_2, c2, c2_2

        REAL(DP) :: TMP(S2O_E_TT:S2O_E_RR)
        TMP=R_ZERO
        ASSOCIATE(Ktheta=>INT_NODES%WN_theta%Ng_s, Kphi=>INT_NODES%WN_phi%Ng_s, &
                Theta  => INT_NODES%WN_theta%Thetas_s(:, Ntheta_s),   &
                Theta2 => INT_NODES%WN_theta%Thetas_s(:, Ntheta_r),   &
                W_theta =>INT_NODES%WN_theta%Ws(1:INT_NODES%WN_theta%Ng_s, Ntheta_s), &
                W_theta2=>INT_NODES%WN_theta%Ws(1:INT_NODES%WN_theta%Ng_s, Ntheta_r), &
                Phi=>INT_NODES%WN_phi%Phi(1:INT_NODES%WN_phi%Ng_s, Nphi_rs),   &
                W_phi=>INT_NODES%WN_phi%Ws(1:INT_NODES%WN_phi%Ng_s), &
                SinTheta =>INT_NODES%WN_theta%Q_Sin_Theta_s(1:INT_NODES%WN_theta%Ng_s, Ntheta_s),&
                SinTheta2=>INT_NODES%WN_theta%Q_Sin_Theta_s(1:INT_NODES%WN_theta%Ng_s, Ntheta_r),&
                phi_r=>INT_NODES%Wn_phi%Phi_r(Iphi_r),&
                theta_r => INT_NODES%Wn_theta%Thetas_r(Itheta_r, Ntheta_r),&
                theta_r2=> INT_NODES%Wn_theta%Thetas_r(Itheta_r, Ntheta_s),&
                phi_s=>GRID_LAT%phis(Nphi_rs-1:Nphi_rs),&
                theta_s=>  GRID_LAT%thetas(Ntheta_s-1:Ntheta_s),&
                theta_s2=> GRID_LAT%thetas(Ntheta_r-1:Ntheta_r),&
                c_r1=>INT_NODES%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_r),&
                c_r2=>INT_NODES%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_s),&
                c_s1=>GRID_LAT%SinTheta_C(Ntheta_s),&
                c_s2=>GRID_LAT%SinTheta_C(Ntheta_r),&
                dtheta1=>GRID_LAT%Dtheta(Ntheta_s),&
                dtheta2=>GRID_LAT%Dtheta(Ntheta_r)&
                )

#define use_corr
#ifdef use_corr
            c1_2=c_r1*c_s1
            c2_2=c_r2*c_s2
            c1=SQRT(c1_2) 
            c2=SQRT(c2_2)

            CORR_FUNC_E=R_ZERO
            CORR_FUNC_H=R_ZERO
            CORR_INTEGRAL_E=R_ZERO
            CORR_INTEGRAL_H=R_ZERO



            IF(CORR_TYPE==NEAR_NORTH_POLE) THEN  
                CALL GET_INTEGRALS_FOR_E_LP_POLAR(&
                    INT_NODES%Wn_phi%SinGrid(:,Iphi_r, Nphi_rs),&
                    INT_NODES%Wn_phi%CosGrid(:,Iphi_r, Nphi_rs),&
                    theta_r, theta_s, c_r1,  CORR_INTEGRAL_E(:,1))

                CALL GET_INTEGRALS_FOR_E_LP_POLAR(&
                    INT_NODES%Wn_phi%SinGrid(:,Iphi_r, Nphi_rs),&
                    INT_NODES%Wn_phi%CosGrid(:,Iphi_r, Nphi_rs),&
                    theta_r2, theta_s2, c_r2,  CORR_INTEGRAL_E(:,2))


            ELSEIF (CORR_TYPE==NEAR_SOUTH_POLE) THEN  
                CALL GET_INTEGRALS_FOR_E_LP_POLAR(&
                    INT_NODES%Wn_phi%SinGrid(:,Iphi_r, Nphi_rs),&
                    INT_NODES%Wn_phi%CosGrid(:,Iphi_r, Nphi_rs),&
                    PI-theta_r, PI-theta_s([2,1]), c_r1,  CORR_INTEGRAL_E(:,1))

                CALL GET_INTEGRALS_FOR_E_LP_POLAR(&
                    INT_NODES%Wn_phi%SinGrid(:,Iphi_r, Nphi_rs),&
                    INT_NODES%Wn_phi%CosGrid(:,Iphi_r, Nphi_rs),&
                    PI-theta_r2, PI-theta_s2([2,1]), c_r2,  CORR_INTEGRAL_E(:,2))

               CORR_INTEGRAL_E(S2O_E_TP,:)=-CORR_INTEGRAL_E(S2O_E_TP,:)
                CORR_INTEGRAL_E(S2O_E_PT,:)=-CORR_INTEGRAL_E(S2O_E_PT,:)

            ENDIF
#endif
            DO Itheta_s=1, Ktheta

                CALL GET_DOUBLE_RADIAL_INTEGRATED_E_FROM_MANY_SRC(FT, TABLE,  Kphi,&
                    INT_NODES, Iphi_r, Nphi_rs, &
                    Itheta_r, Ntheta_r, Itheta_s, Ntheta_s, &
                    Q_delta_sin2_SR(Itheta_s, Itheta_r),&
                    Q_delta_sin2_RS(Itheta_s, Itheta_r),&
                    E_SYMM1, E_NSYMM1, E_SYMM2, E_NSYMM2)
#ifdef use_corr
                IF (CORR_TYPE==NEAR_NORTH_POLE) THEN  
                    DO Jphi=1, Kphi
                        CALL GET_CORRECTORS_FOR_E_LP_POLAR(&
                            INT_NODES%WN_phi%Q_delta_sin2(Jphi, Iphi_r, Nphi_rs),&
                            INT_NODES%WN_phi%Q_delta_sin(Jphi, Iphi_r, Nphi_rs),&
                            theta_r, Theta(Itheta_s), dtheta1, c_r1, CORR_FUNC_E(:, Jphi, 1))


                        CALL GET_CORRECTORS_FOR_E_LP_POLAR(&
                            INT_NODES%WN_phi%Q_delta_sin2(Jphi, Iphi_r, Nphi_rs),&
                            INT_NODES%WN_phi%Q_delta_sin(Jphi, Iphi_r, Nphi_rs),&
                            theta_r2, Theta2(Itheta_s), dtheta2, c_r2, CORR_FUNC_E(:, Jphi, 2))
                    ENDDO
                ELSEIF (CORR_TYPE==NEAR_SOUTH_POLE) THEN  
                    DO Jphi=1, Kphi
                        CALL GET_CORRECTORS_FOR_E_LP_POLAR(&
                            INT_NODES%WN_phi%Q_delta_sin2(Jphi, Iphi_r, Nphi_rs),&
                            INT_NODES%WN_phi%Q_delta_sin(Jphi, Iphi_r, Nphi_rs),&
                            PI-theta_r, PI-Theta(Itheta_s), dtheta1, c_r1, CORR_FUNC_E(:, Jphi, 1))

                        CALL GET_CORRECTORS_FOR_E_LP_POLAR(&
                            INT_NODES%WN_phi%Q_delta_sin2(Jphi, Iphi_r, Nphi_rs),&
                            INT_NODES%WN_phi%Q_delta_sin(Jphi, Iphi_r, Nphi_rs),&
                            PI-theta_r2, PI-Theta2(Itheta_s), dtheta2, c_r2, CORR_FUNC_E(:, Jphi, 2))

                        CORR_FUNC_E(S2O_E_TP, Jphi,:)=-CORR_FUNC_E(S2O_E_TP, Jphi,:)
                        CORR_FUNC_E(S2O_E_PT, Jphi,:)=-CORR_FUNC_E(S2O_E_PT, Jphi,:)
                    ENDDO
                ENDIF
#endif

                DO Ir=1, FT(IE_LP)%Nrr
                    DO Jphi=1, Kphi
                        E_SYMM1(Jphi, Ir, PR_A2A_TT)=E_SYMM1(Jphi, Ir, PR_A2A_TT)*SinTheta(Itheta_s)-&
                            FT(IE_LP)%CORR_MULT(1, Ir)* CORR_FUNC_E(S2O_E_TT, Jphi, 1)
                    

                        E_SYMM1(Jphi, Ir, PR_A2A_TP)=E_SYMM1(Jphi, Ir, PR_A2A_TP)*SinTheta(Itheta_s)-&
                            FT(IE_LP)%CORR_MULT(1, Ir)* CORR_FUNC_E(S2O_E_TP, Jphi ,1)

                        E_SYMM2(Jphi, Ir, PR_A2A_TP)=E_SYMM2(Jphi, Ir, PR_A2A_TP)*SinTheta2(Itheta_s)-&
                            FT(IE_LP)%CORR_MULT(1, Ir)* CORR_FUNC_E(S2O_E_TP, Jphi ,2)

                        E_SYMM1(Jphi, Ir, PR_A2A_PP)=E_SYMM1(Jphi, Ir, PR_A2A_PP)*SinTheta(Itheta_s)-&
                            FT(IE_LP)%CORR_MULT(1, Ir)* CORR_FUNC_E(S2O_E_PP, Jphi, 1 )

                        E_SYMM1(Jphi, Ir, PR_A2A_RR)=E_SYMM1(Jphi, Ir, PR_A2A_RR)*SinTheta(Itheta_s)
                    ENDDO
                ENDDO

                DO Ir=1, FT(IE_LR)%Nrr
                    DO Jphi=1, Kphi
                        E_NSYMM1(Jphi, Ir, PR_A2A_TR)=E_NSYMM1(Jphi, Ir, PR_A2A_TR)*SinTheta(Itheta_s)-&
                            FT(IE_LR)%CORR_MULT(1, Ir)*( - CORR_FUNC_H(S2O_H_PR, Jphi, 1))
                        E_NSYMM2(Jphi, Ir, PR_A2A_TR)=E_NSYMM2(Jphi, Ir, PR_A2A_TR)*SinTheta2(Itheta_s)-&
                            FT(IE_LR)%CORR_MULT(1, Ir)*( - CORR_FUNC_H(S2O_H_PR, Jphi, 2))

                        E_NSYMM1(Jphi, Ir, PR_A2A_PR)=E_NSYMM1(Jphi, Ir, PR_A2A_PR)*SinTheta(Itheta_s)-&
                            FT(IE_LR)%CORR_MULT(1, Ir)*(  CORR_FUNC_H(S2O_H_TR, Jphi, 1))

                        E_NSYMM2(Jphi, Ir, PR_A2A_PR)=E_NSYMM2(Jphi, Ir, PR_A2A_PR)*SinTheta2(Itheta_s)-&
                            FT(IE_LR)%CORR_MULT(1, Ir)*(  CORR_FUNC_H( S2O_H_TR, Jphi ,2))
                    ENDDO
                ENDDO

                DO Icmp=PR_A2A_TT, PR_A2A_RR
                    DO Ir=1, FT(IE_LP)%Nrr
                        G_E_SYMM1(Ir,Icmp)=G_E_SYMM1(Ir, Icmp)+SUM(E_SYMM1(:, Ir, Icmp)*W_phi)*&
                            W_theta(Itheta_s)*Wr(1)
                    ENDDO
                ENDDO

                DO Ir=1, FT(IE_LP)%Nrr
                    G_E_SYMM2(Ir, PR_A2A_TP)=G_E_SYMM2(Ir, PR_A2A_TP)+SUM(E_SYMM2(:, Ir, PR_A2A_TP)*W_phi)*&
                        W_theta2(Itheta_s)*Wr(2)
                ENDDO

                DO Icmp=PR_A2A_TR, PR_A2A_PR
                    DO Ir=1, FT(IE_LR)%Nrr
                        G_E_NSYMM1(Ir,Icmp)=G_E_NSYMM1(Ir, Icmp)+SUM(E_NSYMM1(:, Ir, Icmp)*W_phi)*&
                            W_theta(Itheta_s)*Wr(1)
                    ENDDO
                ENDDO
                DO Icmp=PR_A2A_TR, PR_A2A_PR
                    DO Ir=1, FT(IE_LR)%Nrr
                        G_E_NSYMM2(Ir,Icmp)=G_E_NSYMM2(Ir, Icmp)+SUM(E_NSYMM2(:, Ir, Icmp)*W_phi)*&
                            W_theta2(Itheta_s)*Wr(2)
                    ENDDO
                ENDDO
            ENDDO
#ifdef use_corr
            DO Ir=1, FT(IE_LP)%Nrr
                G_E_SYMM1(Ir, PR_A2A_TT)=G_E_SYMM1(Ir, PR_A2A_TT)+&
                    FT(IE_LP)%CORR_MULT(1, Ir)* CORR_INTEGRAL_E(S2O_E_TT,1)*Wr(1)

                G_E_SYMM1( Ir, PR_A2A_TP)=G_E_SYMM1( Ir, PR_A2A_TP)+&
                    FT(IE_LP)%CORR_MULT(1, Ir)* CORR_INTEGRAL_E( S2O_E_TP,1)*Wr(1)

                G_E_SYMM2( Ir, PR_A2A_TP)=G_E_SYMM2( Ir, PR_A2A_TP)+&
                    FT(IE_LP)%CORR_MULT(1, Ir)* CORR_INTEGRAL_E( S2O_E_TP,2)*Wr(2)

                G_E_SYMM1( Ir, PR_A2A_PP)=G_E_SYMM1( Ir, PR_A2A_PP)+&
                    FT(IE_LP)%CORR_MULT(1, Ir)* CORR_INTEGRAL_E( S2O_E_PP,1)*Wr(1)

            ENDDO

            DO Ir=1, FT(IE_LR)%Nrr
                G_E_NSYMM1(Ir, PR_A2A_TR)=G_E_NSYMM1(Ir, PR_A2A_TR)+&
                    FT(IE_LP)%CORR_MULT(1, Ir)*(- CORR_INTEGRAL_H(S2O_H_PR,1))*Wr(1)

                G_E_NSYMM2(Ir, PR_A2A_TR)=G_E_NSYMM2(Ir, PR_A2A_TR)+&
                    FT(IE_LP)%CORR_MULT(1, Ir)*(- CORR_INTEGRAL_H(S2O_H_PR,2))*Wr(2)

                G_E_NSYMM1(Ir, PR_A2A_PR)=G_E_NSYMM1(Ir, PR_A2A_PR)+&
                    FT(IE_LP)%CORR_MULT(1, Ir)*( CORR_INTEGRAL_H(S2O_H_TR,1))*Wr(1)

                G_E_NSYMM2(Ir, PR_A2A_PR)=G_E_NSYMM2(Ir, PR_A2A_PR)+&
                    FT(IE_LP)%CORR_MULT(1, Ir)*( CORR_INTEGRAL_H(S2O_H_TR,2))*Wr(2)

            ENDDO
#undef use_corr
#endif

        ENDASSOCIATE
    ENDSUBROUTINE
    
    !PURE SUBROUTINE INTEGRATE_DOUBLE_EJ_NAIVE(GRID_LAT, INT_NODES, TABLE, FT, &
    PURE SUBROUTINE INTEGRATE_DOUBLE_EJ_NAIVE(INT_NODES, TABLE, FT, &
            Iphi_r, Itheta_r, Nphi_rs, Ntheta_s, Ntheta_r,& 
            Wr, &
            Q_delta_sin2_SR, Q_delta_sin2_RS, &
            G_E_SYMM1, G_E_NSYMM1,   G_E_SYMM2, G_E_NSYMM2)  
!        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_NODES
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(IE_LP:IE_RR)

        INTEGER, INTENT(IN) :: Iphi_r, Itheta_r
        INTEGER, INTENT(IN) :: Nphi_rs, Ntheta_s, Ntheta_r
        REAL(DP), INTENT(IN) :: Wr(2)
        REAL(DP), INTENT(IN) :: Q_delta_sin2_SR(INT_NODES%WN_theta%Ng_s, INT_NODES%WN_theta%Ng_r)
        REAL(DP), INTENT(IN) :: Q_delta_sin2_RS(INT_NODES%WN_theta%Ng_s, INT_NODES%WN_theta%Ng_r)
        COMPLEX(DP), INTENT(INOUT) :: G_E_SYMM1(FT(IE_LP)%Nrr, PR_A2A_TT: PR_A2A_RR ),&
            G_E_NSYMM1(FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)
        COMPLEX(DP), INTENT(INOUT) :: G_E_SYMM2(FT(IE_LP)%Nrr, PR_A2A_TP:PR_A2A_TP ),&
            G_E_NSYMM2(FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)

        INTEGER :: Itheta_s,  Ir, Icmp
        COMPLEX(DP) :: E_SYMM1(INT_NODES%WN_phi%Ng_s, FT(IE_LP)%Nrr,PR_A2A_TT: PR_A2A_RR )
        COMPLEX(DP) :: E_NSYMM1(INT_NODES%WN_phi%Ng_s, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )

        COMPLEX(DP) :: E_SYMM2(INT_NODES%WN_phi%Ng_s, FT(IE_LP)%Nrr,PR_A2A_TP: PR_A2A_TP )
        COMPLEX(DP) :: E_NSYMM2(INT_NODES%WN_phi%Ng_s, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )

        REAL(DP) :: WW(2)

        ASSOCIATE(Ktheta=>INT_NODES%WN_theta%Ng_s, Kphi=>INT_NODES%WN_phi%Ng_s, &
!                Theta  => INT_NODES%WN_theta%Thetas_s(:, Ntheta_s),   &
!                Theta2 => INT_NODES%WN_theta%Thetas_s(:, Ntheta_r),   &
                W_theta =>INT_NODES%WN_theta%Ws(:, Ntheta_s), &
                W_theta2=>INT_NODES%WN_theta%Ws(:, Ntheta_r), &
 !               Phi=>INT_NODES%WN_phi%Phi(1:INT_NODES%WN_phi%Ng_s, Nphi_rs),   &
                W_phi=>INT_NODES%WN_phi%Ws, &
                SinTheta =>INT_NODES%WN_theta%Q_Sin_Theta_s(:, Ntheta_s),&
                SinTheta2=>INT_NODES%WN_theta%Q_Sin_Theta_s(:, Ntheta_r)&
!                phi_r=>INT_NODES%Wn_phi%Phi_r(Iphi_r),&
!                theta_r => INT_NODES%Wn_theta%Thetas_r(Itheta_r, Ntheta_r),&
!                theta_r2=> INT_NODES%Wn_theta%Thetas_r(Itheta_r, Ntheta_s),&
!                phi_s=>GRID_LAT%phis(Nphi_rs-1:Nphi_rs),&
!                theta_s=>  GRID_LAT%thetas(Ntheta_s-1:Ntheta_s),&
!                theta_s2=> GRID_LAT%thetas(Ntheta_r-1:Ntheta_r),&
!                c_r1=>INT_NODES%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_r),&
!                c_r2=>INT_NODES%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_s),&
!                c_s1=>GRID_LAT%SinTheta_C(Ntheta_s),&
!                c_s2=>GRID_LAT%SinTheta_C(Ntheta_r),&
!               dtheta1=>GRID_LAT%Dtheta(Ntheta_s),&
!                dtheta2=>GRID_LAT%Dtheta(Ntheta_r)&
                )


            DO Itheta_s=1, Ktheta

                WW(1)=Wr(1)*W_theta(Itheta_s)*SinTheta(Itheta_s)
                WW(2)=Wr(2)*W_theta2(Itheta_s)*SinTheta2(Itheta_s)

                CALL GET_DOUBLE_RADIAL_INTEGRATED_E_FROM_MANY_SRC(FT, TABLE,  Kphi,&
                    INT_NODES, Iphi_r, Nphi_rs, &
                    Itheta_r, Ntheta_r, Itheta_s, Ntheta_s, &
                    Q_delta_sin2_SR(Itheta_s, Itheta_r),&
                    Q_delta_sin2_RS(Itheta_s, Itheta_r),&
                    E_SYMM1, E_NSYMM1, E_SYMM2, E_NSYMM2)

                DO Icmp=PR_A2A_TT, PR_A2A_RR
                    DO Ir=1, FT(IE_LP)%Nrr
                        CALL SUM_ALONG_PHI(Kphi, E_SYMM1(:, Ir, Icmp), W_phi, WW(1), G_E_SYMM1(Ir, Icmp))
                    ENDDO
                ENDDO


                DO Icmp=PR_A2A_TR, PR_A2A_PR
                    DO Ir=1, FT(IE_LR)%Nrr
                        CALL SUM_ALONG_PHI(Kphi, E_NSYMM1(:, Ir, Icmp), W_phi, WW(1), G_E_NSYMM1(Ir, Icmp))
                    ENDDO
                ENDDO

                DO Ir=1, FT(IE_LP)%Nrr
                    CALL SUM_ALONG_PHI(Kphi, E_SYMM2(:, Ir, PR_A2A_TP), W_phi, WW(2), G_E_SYMM2(Ir, PR_A2A_TP))
                ENDDO

                DO Icmp=PR_A2A_TR, PR_A2A_PR
                    DO Ir=1, FT(IE_LR)%Nrr
                        CALL SUM_ALONG_PHI(Kphi, E_NSYMM2(:, Ir, Icmp), W_phi, WW(2), G_E_NSYMM2(Ir, Icmp))
                    ENDDO
                ENDDO

            ENDDO

        ENDASSOCIATE
    ENDSUBROUTINE

    PURE SUBROUTINE SUM_ALONG_PHI(N, X, W, W0, RES)
        INTEGER, INTENT(IN) :: N 
        COMPLEX(DP), INTENT(IN) :: X(1:)
        REAL(DP), INTENT(IN) :: W(1:), W0
        COMPLEX(DP), INTENT(INOUT) :: RES

        INTEGER :: I
        COMPLEX(DP) :: y
        y=C_ZERO

        DO I=1, N
            y=y+X(I)*W(I)
        ENDDO

        RES=RES+y*W0
    ENDSUBROUTINE

   PURE SUBROUTINE INTEGRATE_DOUBLE_EJ2(GRID_LAT, INT_NODES, TABLE, FT, &
            Iphi_r, Itheta_r, Nphi_rs, Ntheta_s, Ntheta_r,& 
            Wr, &
            Q_delta_sin2_SR, Q_delta_sin2_RS, &
            G_E_NSYMM1,    G_E_NSYMM2)  
        TYPE(GRID_TRIGONOMETRY), INTENT(IN) :: GRID_LAT
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_NODES
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(IE_LP:IE_RR)

        INTEGER, INTENT(IN) :: Iphi_r, Itheta_r
        INTEGER, INTENT(IN) :: Nphi_rs, Ntheta_s, Ntheta_r
        REAL(DP), INTENT(IN) :: Wr(2)
        REAL(DP), INTENT(IN) :: Q_delta_sin2_SR(INT_NODES%WN_theta%Ng_s, INT_NODES%WN_theta%Ng_r)
        REAL(DP), INTENT(IN) :: Q_delta_sin2_RS(INT_NODES%WN_theta%Ng_s, INT_NODES%WN_theta%Ng_r)
        COMPLEX(DP), INTENT(INOUT) :: &!G_E_SYMM1(FT(IE_LP)%Nrr, PR_A2A_TT: PR_A2A_RR ),&
            G_E_NSYMM1(FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)
        COMPLEX(DP), INTENT(INOUT) :: &!G_E_SYMM2(FT(IE_LP)%Nrr, PR_A2A_TP:PR_A2A_TP ),&
            G_E_NSYMM2(FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR)

        INTEGER :: Itheta_s,  Ir, Icmp, Jphi
        COMPLEX(DP) :: E_SYMM1(INT_NODES%WN_phi%Ng_s, FT(IE_LP)%Nrr,PR_A2A_TT: PR_A2A_RR )
        COMPLEX(DP) :: E_NSYMM1(INT_NODES%WN_phi%Ng_s, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )

        COMPLEX(DP) :: E_SYMM2(INT_NODES%WN_phi%Ng_s, FT(IE_LP)%Nrr,PR_A2A_TP: PR_A2A_TP )
        COMPLEX(DP) :: E_NSYMM2(INT_NODES%WN_phi%Ng_s, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )

        
        REAL(DP) :: c1, c1_2, c2, c2_2

        REAL(DP) :: TMP(S2O_E_TT:S2O_E_RR)
        TMP=R_ZERO
        ASSOCIATE(Ktheta=>INT_NODES%WN_theta%Ng_s, Kphi=>INT_NODES%WN_phi%Ng_s, &
                Theta  => INT_NODES%WN_theta%Thetas_s(:, Ntheta_s),   &
                Theta2 => INT_NODES%WN_theta%Thetas_s(:, Ntheta_r),   &
                W_theta =>INT_NODES%WN_theta%Ws(1:INT_NODES%WN_theta%Ng_s, Ntheta_s), &
                W_theta2=>INT_NODES%WN_theta%Ws(1:INT_NODES%WN_theta%Ng_s, Ntheta_r), &
                Phi=>INT_NODES%WN_phi%Phi(1:INT_NODES%WN_phi%Ng_s, Nphi_rs),   &
                W_phi=>INT_NODES%WN_phi%Ws(1:INT_NODES%WN_phi%Ng_s), &
                SinTheta =>INT_NODES%WN_theta%Q_Sin_Theta_s(1:INT_NODES%WN_theta%Ng_s, Ntheta_s),&
                SinTheta2=>INT_NODES%WN_theta%Q_Sin_Theta_s(1:INT_NODES%WN_theta%Ng_s, Ntheta_r),&
                phi_r=>INT_NODES%Wn_phi%Phi_r(Iphi_r),&
                theta_r => INT_NODES%Wn_theta%Thetas_r(Itheta_r, Ntheta_r),&
                theta_r2=> INT_NODES%Wn_theta%Thetas_r(Itheta_r, Ntheta_s),&
                phi_s=>GRID_LAT%phis(Nphi_rs-1:Nphi_rs),&
                theta_s=>  GRID_LAT%thetas(Ntheta_s-1:Ntheta_s),&
                theta_s2=> GRID_LAT%thetas(Ntheta_r-1:Ntheta_r),&
                c_r1=>INT_NODES%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_r),&
                c_r2=>INT_NODES%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_s),&
                c_s1=>GRID_LAT%SinTheta_C(Ntheta_s),&
                c_s2=>GRID_LAT%SinTheta_C(Ntheta_r),&
                dtheta1=>GRID_LAT%Dtheta(Ntheta_s),&
                dtheta2=>GRID_LAT%Dtheta(Ntheta_r)&
                )

            c1_2=c_r1*c_s1
            c2_2=c_r2*c_s2
            c1=SQRT(c1_2) 
            c2=SQRT(c2_2)





            DO Itheta_s=1, Ktheta

                CALL GET_DOUBLE_RADIAL_INTEGRATED_E_FROM_MANY_SRC_WITHOUT_TT_PP(FT, TABLE,  Kphi,&
                    INT_NODES, Iphi_r, Nphi_rs, &
                    Itheta_r, Ntheta_r, Itheta_s, Ntheta_s, &
                    Q_delta_sin2_SR(Itheta_s, Itheta_r),&
                    Q_delta_sin2_RS(Itheta_s, Itheta_r),&
                    E_SYMM1, E_NSYMM1, E_SYMM2, E_NSYMM2)


                DO Ir=1, FT(IE_LP)%Nrr
                    DO Jphi=1, Kphi

                     !   E_SYMM1(Jphi, Ir, PR_A2A_TP)=E_SYMM1(Jphi, Ir, PR_A2A_TP)*SinTheta(Itheta_s)

                      !  E_SYMM2(Jphi, Ir, PR_A2A_TP)=E_SYMM2(Jphi, Ir, PR_A2A_TP)*SinTheta2(Itheta_s)

!                        E_SYMM1(Jphi, Ir, PR_A2A_RR)=E_SYMM1(Jphi, Ir, PR_A2A_RR)*SinTheta(Itheta_s)
                    ENDDO
                ENDDO

                DO Ir=1, FT(IE_LR)%Nrr
                    DO Jphi=1, Kphi
                        E_NSYMM1(Jphi, Ir, PR_A2A_TR)=E_NSYMM1(Jphi, Ir, PR_A2A_TR)*SinTheta(Itheta_s)
                        
                        E_NSYMM2(Jphi, Ir, PR_A2A_TR)=E_NSYMM2(Jphi, Ir, PR_A2A_TR)*SinTheta2(Itheta_s)

                        E_NSYMM1(Jphi, Ir, PR_A2A_PR)=E_NSYMM1(Jphi, Ir, PR_A2A_PR)*SinTheta(Itheta_s)

                        E_NSYMM2(Jphi, Ir, PR_A2A_PR)=E_NSYMM2(Jphi, Ir, PR_A2A_PR)*SinTheta2(Itheta_s)
                    ENDDO
                ENDDO

                DO Ir=1, FT(IE_LP)%Nrr
                  !  G_E_SYMM1(Ir, PR_A2A_TP)=G_E_SYMM1(Ir, PR_A2A_TP)+SUM(E_SYMM1(:, Ir, PR_A2A_TP)*W_phi)*&
                  !      W_theta(Itheta_s)*Wr(1)
    !                G_E_SYMM1(Ir, PR_A2A_RR)=G_E_SYMM1(Ir, PR_A2A_RR)+SUM(E_SYMM1(:, Ir, PR_A2A_RR)*W_phi)*&
    !                    W_theta(Itheta_s)*Wr(1)
                ENDDO

                DO Ir=1, FT(IE_LP)%Nrr
                  !  G_E_SYMM2(Ir, PR_A2A_TP)=G_E_SYMM2(Ir, PR_A2A_TP)+SUM(E_SYMM2(:, Ir, PR_A2A_TP)*W_phi)*&
                  !      W_theta2(Itheta_s)*Wr(2)
                ENDDO

                DO Icmp=PR_A2A_TR, PR_A2A_PR
                    DO Ir=1, FT(IE_LR)%Nrr
                        G_E_NSYMM1(Ir,Icmp)=G_E_NSYMM1(Ir, Icmp)+SUM(E_NSYMM1(:, Ir, Icmp)*W_phi)*&
                            W_theta(Itheta_s)*Wr(1)
                    ENDDO
                ENDDO
                DO Icmp=PR_A2A_TR, PR_A2A_PR
                    DO Ir=1, FT(IE_LR)%Nrr
                        G_E_NSYMM2(Ir,Icmp)=G_E_NSYMM2(Ir, Icmp)+SUM(E_NSYMM2(:, Ir, Icmp)*W_phi)*&
                            W_theta2(Itheta_s)*Wr(2)
                    ENDDO
                ENDDO
            ENDDO

        ENDASSOCIATE
    ENDSUBROUTINE

   PURE  SUBROUTINE GET_DOUBLE_RADIAL_INTEGRATED_E_FROM_MANY_SRC(FT, TABLE, Kphi,&
            INT_GRID, Iphi_r, Nphi, Itheta_r, Ntheta_r, Itheta_s, Ntheta_s,&
            Q_delta_sin_SR, Q_delta_sin_RS,&
            E_SYMM1, E_NSYMM1, E_SYMM2, E_NSYMM2) 
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(IE_LP:IE_RR)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        INTEGER, INTENT(IN) :: Kphi
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
        INTEGER, INTENT(IN) :: Iphi_r, Nphi
        INTEGER, INTENT(IN) :: Itheta_r, Ntheta_r, Itheta_s, Ntheta_s
        REAL(DP), INTENT(IN) :: Q_delta_sin_SR
        REAL(DP), INTENT(IN) :: Q_delta_sin_RS
        COMPLEX(DP), INTENT(OUT) :: E_SYMM1(Kphi,  FT(IE_LP)%Nrr, PR_A2A_TT: PR_A2A_RR )
        COMPLEX(DP), INTENT(OUT) :: E_NSYMM1(Kphi, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )
        COMPLEX(DP), INTENT(OUT) :: E_SYMM2(Kphi,  FT(IE_LP)%Nrr, PR_A2A_TP: PR_A2A_TP )
        COMPLEX(DP), INTENT(OUT) :: E_NSYMM2(Kphi, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )
        REAL(DP)::a(Kphi), a2(Kphi)
        INTEGER :: II (Kphi)
        COMPLEX(DP) :: F_RR(Kphi,FT(IE_RR)%Nrr)
        COMPLEX(DP) :: DER12(Kphi, FT(IE_LP)%Nrr, 2, IE_LP:IE_LT )
        COMPLEX(DP) :: DER(Kphi, FT(IE_LR)%Nrr)
        !CALL START_TIMER(T_A)
        a2= Q_delta_sin_SR+&
            INT_GRID%WN_theta%Q_Sin_Theta_s(Itheta_s, Ntheta_s)*INT_GRID%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_r)*&
            INT_GRID%WN_phi%Q_delta_sin2(1 : Kphi, Iphi_r, Nphi)

        a=SQRT(a2)
        a2=R_TWO*a2
        !CALL STOP_TIMER(T_A)

        !CALL START_TIMER(T_II)

        II=GET_INTERVAL(a,TABLE)

        !CALL STOP_TIMER(T_II)

        CALL PREPARE_SCALARS_DERIVATIVES_FOR_E_PACKED(FT, II, a2, DER12, DER, F_RR)

        CALL FINALIZE_DIPOLE_E_FIELDS_PACKED_ALL(&
            F_RR, DER, DER12, INT_GRID, Iphi_r, Nphi, &
            Itheta_r, Ntheta_r, Itheta_s, Ntheta_s, &
            E_SYMM1, E_NSYMM1)

        !CALL START_TIMER(T_a)
        a2= Q_delta_sin_RS+&
            INT_GRID%WN_theta%Q_Sin_Theta_s(Itheta_s, Ntheta_r)*INT_GRID%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_s)*&
            INT_GRID%WN_phi%Q_delta_sin2(1: Kphi, Iphi_r, Nphi)

        a=SQRT(a2)

        a2=R_TWO*a2
        !CALL STOP_TIMER(T_A)

        !CALL START_TIMER(T_II)
        II=GET_INTERVAL(a,TABLE)
        !CALL STOP_TIMER(T_II)

        CALL PREPARE_SCALARS_DERIVATIVES_FOR_E_PACKED(FT, II, a2, DER12, DER, F_RR)

        CALL FINALIZE_DIPOLE_E_FIELDS_PACKED_SRC_UPPER_RECV( &
            DER, DER12, INT_GRID, Iphi_r, Nphi, &
            Itheta_r, Ntheta_s, Itheta_s, Ntheta_r, &
            E_SYMM2, E_NSYMM2)

    ENDSUBROUTINE

  PURE SUBROUTINE GET_DOUBLE_RADIAL_INTEGRATED_E_FROM_MANY_SRC_WITHOUT_TT_PP(FT, TABLE, Kphi,&
            INT_GRID, Iphi_r, Nphi, Itheta_r, Ntheta_r, Itheta_s, Ntheta_s,&
            Q_delta_sin_SR, Q_delta_sin_RS,&
            E_SYMM1, E_NSYMM1, E_SYMM2, E_NSYMM2) 
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(IE_LP:IE_RR)
        TYPE(TABLE_STRUCTURE), INTENT(IN) :: TABLE
        INTEGER, INTENT(IN) :: Kphi
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
        INTEGER, INTENT(IN) :: Iphi_r, Nphi
        INTEGER, INTENT(IN) :: Itheta_r, Ntheta_r, Itheta_s, Ntheta_s
        REAL(DP), INTENT(IN) :: Q_delta_sin_SR
        REAL(DP), INTENT(IN) :: Q_delta_sin_RS
        COMPLEX(DP), INTENT(OUT) :: E_SYMM1(Kphi,  FT(IE_LP)%Nrr, PR_A2A_TT: PR_A2A_RR )
        COMPLEX(DP), INTENT(OUT) :: E_NSYMM1(Kphi, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )
        COMPLEX(DP), INTENT(OUT) :: E_SYMM2(Kphi,  FT(IE_LP)%Nrr, PR_A2A_TP: PR_A2A_TP )
        COMPLEX(DP), INTENT(OUT) :: E_NSYMM2(Kphi, FT(IE_LR)%Nrr, PR_A2A_TR:PR_A2A_PR )
        REAL(DP)::a(Kphi), a2(Kphi)
        INTEGER :: II (Kphi)
        COMPLEX(DP) :: F_RR(Kphi,FT(IE_RR)%Nrr)
        COMPLEX(DP) :: DER12(Kphi, FT(IE_LP)%Nrr, 2, IE_LP:IE_LT )
        COMPLEX(DP) :: DER(Kphi, FT(IE_LR)%Nrr)

        a2= Q_delta_sin_SR+&
            INT_GRID%WN_theta%Q_Sin_Theta_s(Itheta_s, Ntheta_s)*INT_GRID%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_r)*&
            INT_GRID%WN_phi%Q_delta_sin2(1 : Kphi, Iphi_r, Nphi)

        a=SQRT(a2)
        a2=R_TWO*a2

        II=GET_INTERVAL(a,TABLE)


        DER=CALCULATE_BY_TABLE_IND2(II, a2, FT(IE_LR), CALC_DERIV_1)

        CALL FINALIZE_DIPOLE_E_FIELDS_PACKED_WITHOUT_TT_PP(&
            F_RR, DER, DER12, INT_GRID, Iphi_r, Nphi, &
            Itheta_r, Ntheta_r, Itheta_s, Ntheta_s, &
            E_SYMM1, E_NSYMM1)

        a2= Q_delta_sin_RS+&
            INT_GRID%WN_theta%Q_Sin_Theta_s(Itheta_s, Ntheta_r)*INT_GRID%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_s)*&
            INT_GRID%WN_phi%Q_delta_sin2(1: Kphi, Iphi_r, Nphi)

        a=SQRT(a2)
        a2=R_TWO*a2

        II=GET_INTERVAL(a,TABLE)

        DER=CALCULATE_BY_TABLE_IND2(II, a2, FT(IE_LR), CALC_DERIV_1)

        CALL FINALIZE_DIPOLE_E_FIELDS_PACKED_SRC_UPPER_RECV( &
            DER, DER12, INT_GRID, Iphi_r, Nphi, &
            Itheta_r, Ntheta_s, Itheta_s, Ntheta_r, &
            E_SYMM2, E_NSYMM2)

    ENDSUBROUTINE

    PURE SUBROUTINE PREPARE_SCALARS_DERIVATIVES_FOR_E_PACKED(FT, II, a, DER12_PT, DER_P, F_RR)
        TYPE(TABLE_FUNCTION), INTENT(IN)  :: FT(IE_LP:IE_RR)
        REAL(DP), INTENT(IN):: a(:)
        INTEGER, INTENT(IN) :: II (:)
        COMPLEX(DP), INTENT(OUT)  :: F_RR(:,:)
        COMPLEX(DP), INTENT(OUT)  :: DER_P(1:, 1:)
        COMPLEX(DP), INTENT(OUT)  :: DER12_PT(1:,1:, 1:, IE_LP:)

        DER12_PT(:,:,1,IE_LP)=CALCULATE_BY_TABLE_IND2(II, a, FT(IE_LP), CALC_DERIV_1)
        DER12_PT(:,:,2,IE_LP)=CALCULATE_BY_TABLE_IND2(II, a, FT(IE_LP), CALC_DERIV_2)

        DER12_PT(:,:,1,IE_LT)=CALCULATE_BY_TABLE_IND2(II, a, FT(IE_LT), CALC_DERIV_1)
        DER12_PT(:,:,2,IE_LT)=CALCULATE_BY_TABLE_IND2(II, a, FT(IE_LT), CALC_DERIV_2)

        DER_P=CALCULATE_BY_TABLE_IND2(II, a, FT(IE_LR), CALC_DERIV_1)

        F_RR=CALCULATE_BY_TABLE_IND2(II, a, FT(IE_RR), CALC_FUNC)
    ENDSUBROUTINE


    PURE SUBROUTINE FINALIZE_DIPOLE_E_FIELDS_PACKED_SRC_UPPER_RECV(&
            DER_P, DER12_PT, INT_GRID, Iphi_r, Nphi,&
            Itheta_r, Ntheta_r, Itheta_s, Ntheta_s, E_SYMM, E_NSYMM)
        COMPLEX(DP), INTENT(IN)  :: DER_P(1:, 1:)
        COMPLEX(DP), INTENT(IN)  :: DER12_PT(1:,1:, 1:, IE_LP:)
        INTEGER, INTENT(IN):: Iphi_r, Nphi
        INTEGER, INTENT(IN):: Itheta_r, Itheta_s,  Ntheta_r, Ntheta_s
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
        COMPLEX(DP), INTENT(OUT) :: E_SYMM(:,:, PR_A2A_TP:)
        COMPLEX(DP), INTENT(OUT) :: E_NSYMM(:,:, PR_A2A_TR:)

        ASSOCIATE(&
                sin_dphi=>INT_GRID%WN_phi%Q_delta_sin(:, Iphi_r ,Nphi),&
                cos_dphi=>INT_GRID%WN_phi%Q_delta_cos(:, Iphi_r ,Nphi),&
                sin_theta_s=>INT_GRID%WN_theta%Q_Sin_Theta_s(Itheta_s, Ntheta_s),&
                cos_theta_s=>INT_GRID%WN_theta%Q_Cos_Theta_s(Itheta_s, Ntheta_s),&
                sin_theta_r=>INT_GRID%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_r),&
                cos_theta_r=>INT_GRID%WN_theta%Q_Cos_Theta_r(Itheta_r, Ntheta_r)&
               )
           E_SYMM(:,:, PR_A2A_TP)=FINALIZE_G_E_THETA_PHI  (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
               sin_theta_s, cos_theta_s, DER12_PT)

           E_NSYMM(:,:, PR_A2A_TR)=FINALIZE_G_E_THETA_R (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
               sin_theta_s, cos_theta_s, DER_P)

           E_NSYMM(:,:, PR_A2A_PR)=FINALIZE_G_E_PHI_R (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
               sin_theta_s, cos_theta_s, DER_P)
        ENDASSOCIATE
    ENDSUBROUTINE

   PURE SUBROUTINE FINALIZE_DIPOLE_E_FIELDS_PACKED_ALL(&
            F_RR, DER_P, DER12_PT, INT_GRID, Iphi_r, Nphi,&
            Itheta_r, Ntheta_r, Itheta_s, Ntheta_s, E_SYMM, E_NSYMM)
        COMPLEX(DP), INTENT(IN) :: F_RR(:,:)
        COMPLEX(DP), INTENT(IN)  :: DER_P(1:, 1:)
        COMPLEX(DP), INTENT(IN)  :: DER12_PT(1:,1:, 1:, IE_LP:)
        INTEGER, INTENT(IN):: Iphi_r, Nphi
        INTEGER, INTENT(IN):: Itheta_r, Itheta_s,  Ntheta_r, Ntheta_s
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
        COMPLEX(DP), INTENT(OUT) :: E_SYMM(:,:, PR_A2A_TT:)
        COMPLEX(DP), INTENT(OUT) :: E_NSYMM(:,:, PR_A2A_TR:)

        ASSOCIATE(&
                sin_dphi=>INT_GRID%WN_phi%Q_delta_sin(:, Iphi_r ,Nphi),&
                cos_dphi=>INT_GRID%WN_phi%Q_delta_cos(:, Iphi_r ,Nphi),&
                sin_theta_s=>INT_GRID%WN_theta%Q_Sin_Theta_s(Itheta_s, Ntheta_s),&
                cos_theta_s=>INT_GRID%WN_theta%Q_Cos_Theta_s(Itheta_s, Ntheta_s),&
                sin_theta_r=>INT_GRID%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_r),&
                cos_theta_r=>INT_GRID%WN_theta%Q_Cos_Theta_r(Itheta_r, Ntheta_r)&
                )
            E_SYMM(:,:, PR_A2A_TT)=FINALIZE_G_E_THETA_THETA(sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
                sin_theta_s, cos_theta_s, DER12_PT)  


            E_SYMM(:,:, PR_A2A_PP)=FINALIZE_G_E_PHI_PHI(sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
                sin_theta_s, cos_theta_s, DER12_PT)

            E_SYMM(:,:, PR_A2A_RR)=FINALIZE_G_E_R_R(sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
                sin_theta_s, cos_theta_s, F_RR)
            E_SYMM(:,:, PR_A2A_TP)=FINALIZE_G_E_THETA_PHI  (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
                sin_theta_s, cos_theta_s, DER12_PT)

            E_NSYMM(:,:, PR_A2A_TR)=FINALIZE_G_E_THETA_R (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
                sin_theta_s, cos_theta_s, DER_P)

            E_NSYMM(:,:, PR_A2A_PR)=FINALIZE_G_E_PHI_R (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
                sin_theta_s, cos_theta_s, DER_P)
        ENDASSOCIATE
    ENDSUBROUTINE

    PURE  SUBROUTINE FINALIZE_DIPOLE_E_FIELDS_PACKED_WITHOUT_TT_PP(&
            F_RR, DER_P, DER12_PT, INT_GRID, Iphi_r, Nphi,&
            Itheta_r, Ntheta_r, Itheta_s, Ntheta_s, E_SYMM, E_NSYMM)
        COMPLEX(DP), INTENT(IN) :: F_RR(:,:)
        COMPLEX(DP), INTENT(IN)  :: DER_P(1:, 1:)
        COMPLEX(DP), INTENT(IN)  :: DER12_PT(1:,1:, 1:, IE_LP:)
        INTEGER, INTENT(IN):: Iphi_r, Nphi
        INTEGER, INTENT(IN):: Itheta_r, Itheta_s,  Ntheta_r, Ntheta_s
        TYPE(INTEGRATION_NODES_GRID), INTENT(IN)::INT_GRID
        COMPLEX(DP), INTENT(OUT) :: E_SYMM(:,:, PR_A2A_TT:)
        COMPLEX(DP), INTENT(OUT) :: E_NSYMM(:,:, PR_A2A_TR:)

        ASSOCIATE(&
                sin_dphi=>INT_GRID%WN_phi%Q_delta_sin(:, Iphi_r ,Nphi),&
                cos_dphi=>INT_GRID%WN_phi%Q_delta_cos(:, Iphi_r ,Nphi),&
                sin_theta_s=>INT_GRID%WN_theta%Q_Sin_Theta_s(Itheta_s, Ntheta_s),&
                cos_theta_s=>INT_GRID%WN_theta%Q_Cos_Theta_s(Itheta_s, Ntheta_s),&
                sin_theta_r=>INT_GRID%WN_theta%Q_Sin_Theta_r(Itheta_r, Ntheta_r),&
                cos_theta_r=>INT_GRID%WN_theta%Q_Cos_Theta_r(Itheta_r, Ntheta_r)&
                )

            E_NSYMM(:,:, PR_A2A_TR)=FINALIZE_G_E_THETA_R (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
                sin_theta_s, cos_theta_s, DER_P)

            E_NSYMM(:,:, PR_A2A_PR)=FINALIZE_G_E_PHI_R (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
                sin_theta_s, cos_theta_s, DER_P)
        ENDASSOCIATE
    ENDSUBROUTINE


    !--------------------  MANY SOURCES ----------------------------------------!
    INCLUDE "include/Lateral/S2O_E_CACHED_INC.F90"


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
