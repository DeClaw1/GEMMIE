FUNCTION  FINALIZE_G_E_THETA_THETA_MANY_SRC2 & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER12_F_E) RESULT( G_E_TT ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s(:), cos_theta_s(:) 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, :, :, RC_E_LP:) 
    COMPLEX(DP) :: G_E_TT(SIZE(sin_dphi), SIZE(DER12_F_E,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_E,2) 
        DO I=1, SIZE(sin_dphi) 
            G_E_TT(I,Ir) = (-cos_dphi(I)*cos_theta_s(I)**2*DER12_F_E(I,Ir,2,R&
                &C_E_LP)*sin_theta_r**2)+cos_dphi(I)**2*cos_theta_s(I)*sin_theta_s&
                &(I)*DER12_F_E(I,Ir,2,RC_E_LP)*cos_theta_r*sin_theta_r+cos_theta_s&
                &(I)*sin_theta_s(I)*DER12_F_E(I,Ir,2,RC_E_LP)*cos_theta_r*sin_thet&
                &a_r-sin_dphi(I)**2*sin_theta_s(I)*DER12_F_E(I,Ir,2,RC_E_LT)*sin_t&
                &heta_r+sin_theta_s(I)*DER12_F_E(I,Ir,1,RC_E_LP)*sin_theta_r-cos_d&
                &phi(I)*sin_theta_s(I)**2*DER12_F_E(I,Ir,2,RC_E_LP)*cos_theta_r**2&
                &+cos_dphi(I)*cos_theta_s(I)*DER12_F_E(I,Ir,1,RC_E_LP)*cos_theta_r&
                &+cos_dphi(I)*DER12_F_E(I,Ir,1,RC_E_LT)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_THETA_PHI_MANY_SRC2 & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER12_F_E) RESULT( G_E_TP ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s(:), cos_theta_s(:) 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, :, :, RC_E_LP:) 
    COMPLEX(DP) :: G_E_TP(SIZE(sin_dphi), SIZE(DER12_F_E,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_E,2) 
        DO I=1, SIZE(sin_dphi) 
            G_E_TP(I,Ir) = cos_theta_s(I)*sin_dphi(I)*DER12_F_E(I,Ir,2,RC_E_L&
                &P)*sin_theta_r**2-cos_dphi(I)*sin_dphi(I)*sin_theta_s(I)*DER12_F_&
                &E(I,Ir,2,RC_E_LP)*cos_theta_r*sin_theta_r-cos_dphi(I)*cos_theta_s&
                &(I)*sin_dphi(I)*sin_theta_s(I)*DER12_F_E(I,Ir,2,RC_E_LT)*sin_thet&
                &a_r+sin_dphi(I)*sin_theta_s(I)**2*DER12_F_E(I,Ir,2,RC_E_LT)*cos_t&
                &heta_r-sin_dphi(I)*DER12_F_E(I,Ir,1,RC_E_LP)*cos_theta_r-cos_thet&
                &a_s(I)*sin_dphi(I)*DER12_F_E(I,Ir,1,RC_E_LT)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_THETA_R_MANY_SRC2 & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER_E_LP) RESULT( G_E_TR ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s(:), cos_theta_s(:) 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER_E_LP(:,:) 
    COMPLEX(DP) :: G_E_TR(SIZE(sin_dphi), SIZE(DER_E_LP,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_E_LP,2) 
        DO I=1, SIZE(sin_dphi) 
            G_E_TR(I,Ir) = cos_dphi(I)*sin_theta_s(I)*DER_E_LP(I,Ir)*cos_thet&
                &a_r-cos_theta_s(I)*DER_E_LP(I,Ir)*sin_theta_r
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_PHI_THETA_MANY_SRC2 & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER12_F_E) RESULT( G_E_PT ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s(:), cos_theta_s(:) 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, :, :, RC_E_LP:) 
    COMPLEX(DP) :: G_E_PT(SIZE(sin_dphi), SIZE(DER12_F_E,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_E,2) 
        DO I=1, SIZE(sin_dphi) 
            G_E_PT(I,Ir) = (-cos_theta_s(I)*sin_dphi(I)*DER12_F_E(I,Ir,2,RC_E&
                &_LT)*sin_theta_r**2)+cos_dphi(I)*sin_dphi(I)*sin_theta_s(I)*DER12&
                &_F_E(I,Ir,2,RC_E_LT)*cos_theta_r*sin_theta_r+cos_dphi(I)*cos_thet&
                &a_s(I)*sin_dphi(I)*sin_theta_s(I)*DER12_F_E(I,Ir,2,RC_E_LP)*sin_t&
                &heta_r-sin_dphi(I)*sin_theta_s(I)**2*DER12_F_E(I,Ir,2,RC_E_LP)*co&
                &s_theta_r+sin_dphi(I)*DER12_F_E(I,Ir,1,RC_E_LT)*cos_theta_r+cos_t&
                &heta_s(I)*sin_dphi(I)*DER12_F_E(I,Ir,1,RC_E_LP)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_PHI_PHI_MANY_SRC2 & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER12_F_E) RESULT( G_E_PP ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s(:), cos_theta_s(:) 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, :, :, RC_E_LP:) 
    COMPLEX(DP) :: G_E_PP(SIZE(sin_dphi), SIZE(DER12_F_E,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_E,2) 
        DO I=1, SIZE(sin_dphi) 
            G_E_PP(I,Ir) = (-cos_dphi(I)*cos_theta_s(I)**2*DER12_F_E(I,Ir,2,R&
                &C_E_LT)*sin_theta_r**2)+cos_dphi(I)**2*cos_theta_s(I)*sin_theta_s&
                &(I)*DER12_F_E(I,Ir,2,RC_E_LT)*cos_theta_r*sin_theta_r+cos_theta_s&
                &(I)*sin_theta_s(I)*DER12_F_E(I,Ir,2,RC_E_LT)*cos_theta_r*sin_thet&
                &a_r-sin_dphi(I)**2*sin_theta_s(I)*DER12_F_E(I,Ir,2,RC_E_LP)*sin_t&
                &heta_r+sin_theta_s(I)*DER12_F_E(I,Ir,1,RC_E_LT)*sin_theta_r-cos_d&
                &phi(I)*sin_theta_s(I)**2*DER12_F_E(I,Ir,2,RC_E_LT)*cos_theta_r**2&
                &+cos_dphi(I)*cos_theta_s(I)*DER12_F_E(I,Ir,1,RC_E_LT)*cos_theta_r&
                &+cos_dphi(I)*DER12_F_E(I,Ir,1,RC_E_LP)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_PHI_R_MANY_SRC2 & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER_E_LP) RESULT( G_E_PR ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s(:), cos_theta_s(:) 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER_E_LP(:,:) 
    COMPLEX(DP) :: G_E_PR(SIZE(sin_dphi), SIZE(DER_E_LP,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_E_LP,2) 
        DO I=1, SIZE(sin_dphi) 
            G_E_PR(I,Ir) = sin_dphi(I)*sin_theta_s(I)*DER_E_LP(I,Ir)
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_R_THETA_MANY_SRC2 & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER_E_LP) RESULT( G_E_RT ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s(:), cos_theta_s(:) 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER_E_LP(:,:) 
    COMPLEX(DP) :: G_E_RT(SIZE(sin_dphi), SIZE(DER_E_LP,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_E_LP,2) 
        DO I=1, SIZE(sin_dphi) 
            G_E_RT(I,Ir) = sin_theta_s(I)*DER_E_LP(I,Ir)*cos_theta_r-cos_dphi&
                &(I)*cos_theta_s(I)*DER_E_LP(I,Ir)*sin_theta_r
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_R_PHI_MANY_SRC2 & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, DER_E_LP) RESULT( G_E_RP ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s(:), cos_theta_s(:) 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: DER_E_LP(:,:) 
    COMPLEX(DP) :: G_E_RP(SIZE(sin_dphi), SIZE(DER_E_LP,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER_E_LP,2) 
        DO I=1, SIZE(sin_dphi) 
            G_E_RP(I,Ir) = sin_dphi(I)*DER_E_LP(I,Ir)*sin_theta_r
        ENDDO 
    ENDDO 
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_R_R_MANY_SRC2 & 
        (sin_dphi, cos_dphi, sin_theta_r, cos_theta_r, &  
        sin_theta_s, cos_theta_s, F_RR) RESULT( G_E_RR ) 
    REAL(DP),INTENT(IN) :: sin_dphi(:), cos_dphi(:) 
    REAL(DP),INTENT(IN) :: sin_theta_s(:), cos_theta_s(:) 
    REAL(DP),INTENT(IN) :: cos_theta_r, sin_theta_r 
    COMPLEX(DP), INTENT(IN) :: F_RR(:,:) 
    COMPLEX(DP) :: G_E_RR(SIZE(sin_dphi), SIZE(F_RR,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(F_RR,2) 
        DO I=1, SIZE(sin_dphi) 
            G_E_RR(I,Ir) = F_RR(I,Ir)
        ENDDO 
    ENDDO 
ENDFUNCTION 

