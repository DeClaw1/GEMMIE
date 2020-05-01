FUNCTION  FINALIZE_G_H_THETA_THETA_MANY_SRC_ALONG_PHI_CACHED & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER12_F_H) RESULT( G_H_TT ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s, cos_theta_s 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, :, :, RC_H_LP:) 
    COMPLEX(DP) :: G_H_TT(SIZE(DER12_F_H,1), SIZE(DER12_F_H,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_H,2) 
        DO I=1,  SIZE(DER12_F_H,1) 
            G_H_TT(I,Ir) = sin_theta_s&
                &*((-sin_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LP)*cos_theta_r*sin_theta_s)&
                &+cos_dphi(I)*sin_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LP)*cos_theta_s*sin_theta_r&
                &+cos_dphi(I)*sin_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LT)*cos_theta_r&
                &*sin_theta_r)+cos_theta_s&
                &*(sin_dphi(I)*DER12_F_H(I,Ir,1,RC_H_LP)-sin_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LT)*sin_theta_r**2)&
                +sin_dphi(I)*DER12_F_H(I,Ir,1,RC_H_LT)&
                &*cos_theta_r
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_THETA_PHI_MANY_SRC_ALONG_PHI_CACHED & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER12_F_H) RESULT( G_H_TP ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s, cos_theta_s 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, :, :, RC_H_LP:) 
    COMPLEX(DP) :: G_H_TP(SIZE(DER12_F_H,1), SIZE(DER12_F_H,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_H,2) 
        DO I=1,  SIZE(DER12_F_H,1) 
            G_H_TP(I,Ir) = sin_theta_s&
                &*(cos_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LT)*cos_theta_r**2*sin_theta_s+((-cos_dphi(I)&
                &**2*DER12_F_H(I,Ir,2,RC_H_LT))-DER12_F_H(I,Ir,2,RC_H_LT))&
                &*cos_theta_r*cos_theta_s*sin_theta_r+(sin_dphi(I)&
                &**2*DER12_F_H(I,Ir,2,RC_H_LP)-DER12_F_H(I,Ir,1,RC_H_LT))*sin_theta_r)&
                &+cos_theta_s*(cos_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LT)*cos_theta_s*sin_theta_r&
                &**2-cos_dphi(I)*DER12_F_H(I,Ir,1,RC_H_LT)*cos_theta_r)-cos_dphi(I)*DER12_F_H(I,Ir,1,RC_H_LP)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_THETA_R_MANY_SRC_ALONG_PHI_CACHED & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER_H_LR) RESULT( G_H_TR ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s, cos_theta_s 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER_H_LR(:, :) 
    COMPLEX(DP) :: G_H_TR(SIZE(DER_H_LR,1), SIZE(DER_H_LR,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_H_LR,2) 
        DO I=1,  SIZE(DER_H_LR,1) 
            G_H_TR(I,Ir) = -sin_dphi(I)*DER_H_LR(I,Ir)*sin_theta_s
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_PHI_THETA_MANY_SRC_ALONG_PHI_CACHED & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER12_F_H) RESULT( G_H_PT ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s, cos_theta_s 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, :, :, RC_H_LP:) 
    COMPLEX(DP) :: G_H_PT(SIZE(DER12_F_H,1), SIZE(DER12_F_H,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_H,2) 
        DO I=1,  SIZE(DER12_F_H,1) 
            G_H_PT(I,Ir) = sin_theta_s&
                &*((-cos_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LP)*cos_theta_r**2*sin_theta_s)+(cos_dphi(I)&
                &**2*DER12_F_H(I,Ir,2,RC_H_LP)+DER12_F_H(I,Ir,2,RC_H_LP))&
                &*cos_theta_r*cos_theta_s*sin_theta_r+(DER12_F_H(I,Ir,1,RC_H_LP)-sin_dphi(I)&
                &**2*DER12_F_H(I,Ir,2,RC_H_LT))*sin_theta_r)&
                &+cos_theta_s*(cos_dphi(I)*DER12_F_H(I,Ir,1,RC_H_LP)&
                &*cos_theta_r-cos_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LP)*cos_theta_s*sin_theta_r**2)+&
                cos_dphi(I)*DER12_F_H(I,Ir,1,RC_H_LT)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_PHI_PHI_MANY_SRC_ALONG_PHI_CACHED & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER12_F_H) RESULT( G_H_PP ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s, cos_theta_s 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, :, :, RC_H_LP:) 
    COMPLEX(DP) :: G_H_PP(SIZE(DER12_F_H,1), SIZE(DER12_F_H,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_H,2) 
        DO I=1,  SIZE(DER12_F_H,1) 
            G_H_PP(I,Ir) = sin_theta_s&
                &*((-sin_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LT)*cos_theta_r*sin_theta_s)&
                &+cos_dphi(I)*sin_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LT)*cos_theta_s*sin_theta_r&
                &+cos_dphi(I)*sin_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LP)*cos_theta_r&
                &*sin_theta_r)+cos_theta_s&
                &*(sin_dphi(I)*DER12_F_H(I,Ir,1,RC_H_LT)-sin_dphi(I)*DER12_F_H(I,Ir,2,RC_H_LP)*sin_theta_r**2)+&
                sin_dphi(I)*DER12_F_H(I,Ir,1,RC_H_LP)&
                &*cos_theta_r
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_PHI_R_MANY_SRC_ALONG_PHI_CACHED & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER_H_LR) RESULT( G_H_PR ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s, cos_theta_s 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER_H_LR(:, :) 
    COMPLEX(DP) :: G_H_PR(SIZE(DER_H_LR,1), SIZE(DER_H_LR,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_H_LR,2) 
        DO I=1,  SIZE(DER_H_LR,1) 
            G_H_PR(I,Ir) = DER_H_LR(I,Ir)&
                &*cos_theta_s*sin_theta_r-cos_dphi(I)*DER_H_LR(I,Ir)*cos_theta_r*sin_theta_s
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_R_THETA_MANY_SRC_ALONG_PHI_CACHED & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER_H_RL) RESULT( G_H_RT ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s, cos_theta_s 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER_H_RL(:, :) 
    COMPLEX(DP) :: G_H_RT(SIZE(DER_H_RL,1), SIZE(DER_H_RL,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_H_RL,2) 
        DO I=1,  SIZE(DER_H_RL,1) 
            G_H_RT(I,Ir) = sin_dphi(I)*DER_H_RL(I,Ir)*sin_theta_r
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_R_PHI_MANY_SRC_ALONG_PHI_CACHED & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER_H_RL) RESULT( G_H_RP ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s, cos_theta_s 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER_H_RL(:, :) 
    COMPLEX(DP) :: G_H_RP(SIZE(DER_H_RL,1), SIZE(DER_H_RL,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_H_RL,2) 
        DO I=1,  SIZE(DER_H_RL,1) 
            G_H_RP(I,Ir) = DER_H_RL(I,Ir)&
                &*cos_theta_r*sin_theta_s-cos_dphi(I)*DER_H_RL(I,Ir)*cos_theta_s*sin_theta_r
        ENDDO 
    ENDDO 
ENDFUNCTION 

