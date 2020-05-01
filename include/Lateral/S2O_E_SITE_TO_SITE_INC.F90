FUNCTION  FINALIZE_G_E_THETA_THETA_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_E) RESULT( G_E_TT ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, RC_E_LP:) 
    COMPLEX(DP) :: G_E_TT 
    G_E_TT = sin(theta_s)&
        &*((-DER12_F_E(2,RC_E_LP)*cos(phi_s-phi_r)*cos(theta_r)**2&
        &*sin(theta_s))+(DER12_F_E(2,RC_E_LP)*cos(phi_s-phi_r)**2+DER12_F_E(2,RC_E_LP))&
        &*cos(theta_r)*sin(theta_r)*cos(theta_s)+(DER12_F_E(1,RC_E_LP)-DER12_F_E(2,RC_E_LT)*sin(phi_s-phi_r)&
        &**2)*sin(theta_r))&
        &+cos(theta_s)*(DER12_F_E(1,RC_E_LP)*cos(phi_s-phi_r)*cos(theta_r)-DER12_F_E(2,RC_E_LP)&
        &*cos(phi_s-phi_r)*sin(theta_r)**2*cos(theta_s))+DER12_F_E(1,RC_E_LT)*cos(phi_s-phi_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_THETA_PHI_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_E) RESULT( G_E_TP ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, RC_E_LP:) 
    COMPLEX(DP) :: G_E_TP 
    G_E_TP = sin(theta_s)&
        &*(DER12_F_E(2,RC_E_LT)*sin(phi_s-phi_r)*cos(theta_r)&
        &*sin(theta_s)-DER12_F_E(2,RC_E_LT)*cos(phi_s-phi_r)*sin(phi_s-phi_r)&
        &*sin(theta_r)*cos(theta_s)-DER12_F_E(2,RC_E_LP)*cos(phi_s-phi_r)*sin(phi_s-phi_r)&
        &*cos(theta_r)*sin(theta_r))+(DER12_F_E(2,RC_E_LP)*sin(phi_s-phi_r)&
        &*sin(theta_r)**2-DER12_F_E(1,RC_E_LT)&
        &*sin(phi_s-phi_r))*cos(theta_s)-DER12_F_E(1,RC_E_LP)*sin(phi_s-phi_r)*cos(theta_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_THETA_R_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER_E_LR) RESULT( G_E_TR ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER_E_LR 
    COMPLEX(DP) :: G_E_TR 
    G_E_TR = DER_E_LR&
        &*cos(phi_s-phi_r)*cos(theta_r)*sin(theta_s)-DER_E_LR*sin(theta_r)*cos(theta_s)
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_PHI_THETA_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_E) RESULT( G_E_PT ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, RC_E_LP:) 
    COMPLEX(DP) :: G_E_PT 
    G_E_PT = sin(theta_s)&
        &*((-DER12_F_E(2,RC_E_LP)*sin(phi_s-phi_r)*cos(theta_r)*sin(theta_s))&
        &+DER12_F_E(2,RC_E_LP)*cos(phi_s-phi_r)*sin(phi_s-phi_r)*sin(theta_r)&
        &*cos(theta_s)+DER12_F_E(2,RC_E_LT)*cos(phi_s-phi_r)*sin(phi_s-phi_r)&
        &*cos(theta_r)*sin(theta_r))&
        &+(DER12_F_E(1,RC_E_LP)*sin(phi_s-phi_r)-DER12_F_E(2,RC_E_LT)*sin(phi_s-phi_r)*sin(theta_r)**2)&
        &*cos(theta_s)+DER12_F_E(1,RC_E_LT)*sin(phi_s-phi_r)*cos(theta_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_PHI_PHI_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_E) RESULT( G_E_PP ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, RC_E_LP:) 
    COMPLEX(DP) :: G_E_PP 
    G_E_PP = sin(theta_s)&
        &*((-DER12_F_E(2,RC_E_LT)*cos(phi_s-phi_r)*cos(theta_r)**2&
        &*sin(theta_s))+(DER12_F_E(2,RC_E_LT)*cos(phi_s-phi_r)**2+DER12_F_E(2,RC_E_LT))&
        &*cos(theta_r)*sin(theta_r)*cos(theta_s)+(DER12_F_E(1,RC_E_LT)-DER12_F_E(2,RC_E_LP)*sin(phi_s-phi_r)&
        &**2)*sin(theta_r))&
        &+cos(theta_s)*(DER12_F_E(1,RC_E_LT)*cos(phi_s-phi_r)*cos(theta_r)-DER12_F_E(2,RC_E_LT)&
        &*cos(phi_s-phi_r)*sin(theta_r)**2*cos(theta_s))+DER12_F_E(1,RC_E_LP)*cos(phi_s-phi_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_PHI_R_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER_E_LR) RESULT( G_E_PR ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER_E_LR 
    COMPLEX(DP) :: G_E_PR 
    G_E_PR = DER_E_LR*sin(phi_s-phi_r)*sin(theta_s)
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_R_THETA_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER_E_RL) RESULT( G_E_RT ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER_E_RL 
    COMPLEX(DP) :: G_E_RT 
    G_E_RT = DER_E_RL&
        &*cos(theta_r)*sin(theta_s)-DER_E_RL*cos(phi_s-phi_r)*sin(theta_r)*cos(theta_s)
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_R_PHI_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER_E_RL) RESULT( G_E_RP ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER_E_RL 
    COMPLEX(DP) :: G_E_RP 
    G_E_RP = DER_E_RL*sin(phi_s-phi_r)*sin(theta_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_E_R_R_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, F_RR) RESULT( G_E_RR ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: F_RR 
    COMPLEX(DP) :: G_E_RR 
    G_E_RR = F_RR
ENDFUNCTION 

