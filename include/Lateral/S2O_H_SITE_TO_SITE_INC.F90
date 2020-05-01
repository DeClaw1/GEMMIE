FUNCTION  FINALIZE_G_H_THETA_THETA_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_H) RESULT( G_H_TT ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, RC_H_LP:) 
    COMPLEX(DP) :: G_H_TT 
    G_H_TT = sin(theta_s)&
        &*(DER12_F_H(2,RC_H_LP)*sin(phi_s-phi_r)*cos(theta_r)&
        &*sin(theta_s)-DER12_F_H(2,RC_H_LP)*cos(phi_s-phi_r)*sin(phi_s-phi_r)&
        &*sin(theta_r)*cos(theta_s)-DER12_F_H(2,RC_H_LT)*cos(phi_s-phi_r)*sin(phi_s-phi_r)&
        &*cos(theta_r)*sin(theta_r))+(DER12_F_H(2,RC_H_LT)*sin(phi_s-phi_r)&
        &*sin(theta_r)**2-DER12_F_H(1,RC_H_LP)&
        &*sin(phi_s-phi_r))*cos(theta_s)-DER12_F_H(1,RC_H_LT)*sin(phi_s-phi_r)*cos(theta_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_THETA_PHI_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_H) RESULT( G_H_TP ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, RC_H_LP:) 
    COMPLEX(DP) :: G_H_TP 
    G_H_TP = sin(theta_s)&
        &*(DER12_F_H(2,RC_H_LT)*cos(phi_s-phi_r)*cos(theta_r)**2&
        &*sin(theta_s)+((-DER12_F_H(2,RC_H_LT)*cos(phi_s-phi_r)**2)-DER12_F_H(2,RC_H_LT))&
        &*cos(theta_r)*sin(theta_r)*cos(theta_s)+(DER12_F_H(2,RC_H_LP)*sin(phi_s-phi_r)&
        &**2-DER12_F_H(1,RC_H_LT))*sin(theta_r))&
        &+cos(theta_s)*(DER12_F_H(2,RC_H_LT)*cos(phi_s-phi_r)*sin(theta_r)*&
        &*2*cos(theta_s)-DER12_F_H(1,RC_H_LT)*cos(phi_s-phi_r)*cos(theta_r))-DER12_F_H(1,RC_H_LP)*cos(phi_s-phi_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_THETA_R_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_LR) RESULT( G_H_TR ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER_H_LR 
    COMPLEX(DP) :: G_H_TR 
    G_H_TR = DER_H_LR*sin(phi_s-phi_r)*sin(theta_s)
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_PHI_THETA_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_H) RESULT( G_H_PT ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, RC_H_LP:) 
    COMPLEX(DP) :: G_H_PT 
    G_H_PT = sin(theta_s)&
        &*((-DER12_F_H(2,RC_H_LP)*cos(phi_s-phi_r)*cos(theta_r)**2&
        &*sin(theta_s))+(DER12_F_H(2,RC_H_LP)*cos(phi_s-phi_r)**2+DER12_F_H(2,RC_H_LP))&
        &*cos(theta_r)*sin(theta_r)*cos(theta_s)+(DER12_F_H(1,RC_H_LP)-DER12_F_H(2,RC_H_LT)*sin(phi_s-phi_r)&
        &**2)*sin(theta_r))&
        &+cos(theta_s)*(DER12_F_H(1,RC_H_LP)*cos(phi_s-phi_r)*cos(theta_r)-DER12_F_H(2,RC_H_LP)&
        &*cos(phi_s-phi_r)*sin(theta_r)**2*cos(theta_s))+DER12_F_H(1,RC_H_LT)*cos(phi_s-phi_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_PHI_PHI_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_H) RESULT( G_H_PP ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER12_F_H(:, RC_H_LP:) 
    COMPLEX(DP) :: G_H_PP 
    G_H_PP = sin(theta_s)&
        &*(DER12_F_H(2,RC_H_LT)*sin(phi_s-phi_r)*cos(theta_r)&
        &*sin(theta_s)-DER12_F_H(2,RC_H_LT)*cos(phi_s-phi_r)*sin(phi_s-phi_r)&
        &*sin(theta_r)*cos(theta_s)-DER12_F_H(2,RC_H_LP)*cos(phi_s-phi_r)*sin(phi_s-phi_r)&
        &*cos(theta_r)*sin(theta_r))+(DER12_F_H(2,RC_H_LP)*sin(phi_s-phi_r)&
        &*sin(theta_r)**2-DER12_F_H(1,RC_H_LT)&
        &*sin(phi_s-phi_r))*cos(theta_s)-DER12_F_H(1,RC_H_LP)*sin(phi_s-phi_r)*cos(theta_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_PHI_R_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_LR) RESULT( G_H_PR ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER_H_LR 
    COMPLEX(DP) :: G_H_PR 
    G_H_PR = DER_H_LR&
        &*sin(theta_r)*cos(theta_s)-DER_H_LR*cos(phi_s-phi_r)*cos(theta_r)*sin(theta_s)
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_R_THETA_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_RL) RESULT( G_H_RT ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER_H_RL 
    COMPLEX(DP) :: G_H_RT 
    G_H_RT = -DER_H_RL*sin(phi_s-phi_r)*sin(theta_r)
ENDFUNCTION 

FUNCTION  FINALIZE_G_H_R_PHI_MANY_SRC_ALONG_PHI_SITE_TO_SITE & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_RL) RESULT( G_H_RP ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s, theta_s 
    COMPLEX(DP), INTENT(IN) :: DER_H_RL 
    COMPLEX(DP) :: G_H_RP 
    G_H_RP = DER_H_RL&
        &*cos(theta_r)*sin(theta_s)-DER_H_RL*cos(phi_s-phi_r)*sin(theta_r)*cos(theta_s)
ENDFUNCTION 

