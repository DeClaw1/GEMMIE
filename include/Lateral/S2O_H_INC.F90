FUNCTION  FINALIZE_G_H_THETA_THETA_MANY_SRC & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_H) RESULT( G_H_TT ) 
    REAL(DP),INTENT(IN) :: phi_r,theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, :, :, RC_H_LP:) 
    COMPLEX(DP) :: G_H_TT(SIZE(phi_s), SIZE(DER12_F_H,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_H,2) 
        DO I=1, SIZE(phi_s) 
            G_H_TT(I,Ir) = DER12_F_H(I,Ir,2,RC_H_LT)*cos(theta_s(I))*sin(phi_&
                &r-phi_s(I))*sin(theta_r)**2-DER12_F_H(I,Ir,2,RC_H_LT)*sin(theta_s&
                &(I))*cos(phi_r-phi_s(I))*sin(phi_r-phi_s(I))*cos(theta_r)*sin(the&
                &ta_r)-DER12_F_H(I,Ir,2,RC_H_LP)*cos(theta_s(I))*sin(theta_s(I))*c&
                &os(phi_r-phi_s(I))*sin(phi_r-phi_s(I))*sin(theta_r)+DER12_F_H(I,I&
                &r,2,RC_H_LP)*sin(theta_s(I))**2*sin(phi_r-phi_s(I))*cos(theta_r)-&
                &DER12_F_H(I,Ir,1,RC_H_LT)*sin(phi_r-phi_s(I))*cos(theta_r)-DER12_&
                &F_H(I,Ir,1,RC_H_LP)*cos(theta_s(I))*sin(phi_r-phi_s(I))
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_THETA_PHI_MANY_SRC & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_H) RESULT( G_H_TP ) 
    REAL(DP),INTENT(IN) :: phi_r,theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, :, :, RC_H_LP:) 
    COMPLEX(DP) :: G_H_TP(SIZE(phi_s), SIZE(DER12_F_H,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_H,2) 
        DO I=1, SIZE(phi_s) 
            G_H_TP(I,Ir) = (-DER12_F_H(I,Ir,2,RC_H_LT)*cos(theta_s(I))**2*cos&
                &(phi_r-phi_s(I))*sin(theta_r)**2)+DER12_F_H(I,Ir,2,RC_H_LT)*cos(t&
                &heta_s(I))*sin(theta_s(I))*cos(phi_r-phi_s(I))**2*cos(theta_r)*si&
                &n(theta_r)+DER12_F_H(I,Ir,2,RC_H_LT)*cos(theta_s(I))*sin(theta_s(&
                &I))*cos(theta_r)*sin(theta_r)+DER12_F_H(I,Ir,2,RC_H_LP)*sin(theta&
                &_s(I))*sin(phi_r-phi_s(I))**2*sin(theta_r)+DER12_F_H(I,Ir,1,RC_H_&
                &LT)*sin(theta_s(I))*sin(theta_r)-DER12_F_H(I,Ir,2,RC_H_LT)*sin(th&
                &eta_s(I))**2*cos(phi_r-phi_s(I))*cos(theta_r)**2+DER12_F_H(I,Ir,1&
                &,RC_H_LT)*cos(theta_s(I))*cos(phi_r-phi_s(I))*cos(theta_r)-DER12_&
                &F_H(I,Ir,1,RC_H_LP)*cos(phi_r-phi_s(I))
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_THETA_R_MANY_SRC & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_LP) RESULT( G_H_TR ) 
    REAL(DP),INTENT(IN) :: phi_r,theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_H_LP(:,:) 
    COMPLEX(DP) :: G_H_TR(SIZE(phi_s), SIZE(DER_H_LP,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_H_LP,2) 
        DO I=1, SIZE(phi_s) 
            G_H_TR(I,Ir) = -DER_H_LP(I,Ir)*sin(theta_s(I))*sin(phi_r-phi_s(I)&
                &)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_PHI_THETA_MANY_SRC & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_H) RESULT( G_H_PT ) 
    REAL(DP),INTENT(IN) :: phi_r,theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, :, :, RC_H_LP:) 
    COMPLEX(DP) :: G_H_PT(SIZE(phi_s), SIZE(DER12_F_H,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_H,2) 
        DO I=1, SIZE(phi_s) 
            G_H_PT(I,Ir) = DER12_F_H(I,Ir,2,RC_H_LP)*cos(theta_s(I))**2*cos(p&
                &hi_r-phi_s(I))*sin(theta_r)**2-DER12_F_H(I,Ir,2,RC_H_LP)*cos(thet&
                &a_s(I))*sin(theta_s(I))*cos(phi_r-phi_s(I))**2*cos(theta_r)*sin(t&
                &heta_r)-DER12_F_H(I,Ir,2,RC_H_LP)*cos(theta_s(I))*sin(theta_s(I))&
                &*cos(theta_r)*sin(theta_r)+DER12_F_H(I,Ir,2,RC_H_LT)*sin(theta_s(&
                &I))*sin(phi_r-phi_s(I))**2*sin(theta_r)-DER12_F_H(I,Ir,1,RC_H_LP)&
                &*sin(theta_s(I))*sin(theta_r)+DER12_F_H(I,Ir,2,RC_H_LP)*sin(theta&
                &_s(I))**2*cos(phi_r-phi_s(I))*cos(theta_r)**2-DER12_F_H(I,Ir,1,RC&
                &_H_LP)*cos(theta_s(I))*cos(phi_r-phi_s(I))*cos(theta_r)-DER12_F_H&
                &(I,Ir,1,RC_H_LT)*cos(phi_r-phi_s(I))
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_PHI_PHI_MANY_SRC & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_H) RESULT( G_H_PP ) 
    REAL(DP),INTENT(IN) :: phi_r,theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, :, :, RC_H_LP:) 
    COMPLEX(DP) :: G_H_PP(SIZE(phi_s), SIZE(DER12_F_H,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_H,2) 
        DO I=1, SIZE(phi_s) 
            G_H_PP(I,Ir) = DER12_F_H(I,Ir,2,RC_H_LP)*cos(theta_s(I))*sin(phi_&
                &r-phi_s(I))*sin(theta_r)**2-DER12_F_H(I,Ir,2,RC_H_LP)*sin(theta_s&
                &(I))*cos(phi_r-phi_s(I))*sin(phi_r-phi_s(I))*cos(theta_r)*sin(the&
                &ta_r)-DER12_F_H(I,Ir,2,RC_H_LT)*cos(theta_s(I))*sin(theta_s(I))*c&
                &os(phi_r-phi_s(I))*sin(phi_r-phi_s(I))*sin(theta_r)+DER12_F_H(I,I&
                &r,2,RC_H_LT)*sin(theta_s(I))**2*sin(phi_r-phi_s(I))*cos(theta_r)-&
                &DER12_F_H(I,Ir,1,RC_H_LP)*sin(phi_r-phi_s(I))*cos(theta_r)-DER12_&
                &F_H(I,Ir,1,RC_H_LT)*cos(theta_s(I))*sin(phi_r-phi_s(I))
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_PHI_R_MANY_SRC & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_LP) RESULT( G_H_PR ) 
    REAL(DP),INTENT(IN) :: phi_r,theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_H_LP(:,:) 
    COMPLEX(DP) :: G_H_PR(SIZE(phi_s), SIZE(DER_H_LP,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_H_LP,2) 
        DO I=1, SIZE(phi_s) 
            G_H_PR(I,Ir) = DER_H_LP(I,Ir)*cos(theta_s(I))*sin(theta_r)-DER_H_&
                &LP(I,Ir)*sin(theta_s(I))*cos(phi_r-phi_s(I))*cos(theta_r)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_R_THETA_MANY_SRC & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_LT) RESULT( G_H_RT ) 
    REAL(DP),INTENT(IN) :: phi_r,theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_H_LT(:,:) 
    COMPLEX(DP) :: G_H_RT(SIZE(phi_s), SIZE(DER_H_LT,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_H_LT,2) 
        DO I=1, SIZE(phi_s) 
            G_H_RT(I,Ir) = -DER_H_LT(I,Ir)*sin(phi_r-phi_s(I))*sin(theta_r)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_R_PHI_MANY_SRC & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_LT) RESULT( G_H_RP ) 
    REAL(DP),INTENT(IN) :: phi_r,theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:),theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_H_LT(:,:) 
    COMPLEX(DP) :: G_H_RP(SIZE(phi_s), SIZE(DER_H_LT,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_H_LT,2) 
        DO I=1, SIZE(phi_s) 
            G_H_RP(I,Ir) = DER_H_LT(I,Ir)*sin(theta_s(I))*cos(theta_r)-DER_H_&
                &LT(I,Ir)*cos(theta_s(I))*cos(phi_r-phi_s(I))*sin(theta_r)
        ENDDO 
    ENDDO 
ENDFUNCTION 

