PURE FUNCTION  FINALIZE_G_E_THETA_THETA_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, DER_E_LP) RESULT( G_E_TT ) 
        !$ACC ROUTINE
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_E_LP(:, :) 
    COMPLEX(DP) :: G_E_TT(SIZE(DER_E_LP,1), SIZE(DER_E_LP,2)) 
    INTEGER :: Ir 
    DO Ir=1, SIZE(DER_E_LP,2) 
        G_E_TT(:,Ir) =- DER_E_LP(:,Ir)&
            &*cos(theta_s)*(cos(phi_s-phi_r)*cos(theta_r)*sin(theta_s)-sin(theta_r)*cos(theta_s))
    ENDDO 
ENDFUNCTION 


PURE FUNCTION  FINALIZE_G_E_THETA_R_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, DER_E_LR) RESULT( G_E_TR ) 
        !$ACC ROUTINE
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_E_LR(:, :) 
    COMPLEX(DP) :: G_E_TR(SIZE(DER_E_LR,1), SIZE(DER_E_LR,2)) 
    INTEGER :: Ir 
    DO Ir=1, SIZE(DER_E_LR,2) 
        G_E_TR(:,Ir) = DER_E_LR(:,Ir)&
            &*sin(theta_s)*(cos(phi_s-phi_r)*cos(theta_r)*sin(theta_s)-sin(theta_r)*cos(theta_s))
    ENDDO 
ENDFUNCTION 


PURE FUNCTION  FINALIZE_G_E_PHI_PHI_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, DER_E_LT) RESULT( G_E_PP ) 
        !$ACC ROUTINE
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_E_LT(:, :) 
    COMPLEX(DP) :: G_E_PP(SIZE(DER_E_LT,1), SIZE(DER_E_LT,2)) 
    INTEGER :: Ir 
    DO Ir=1, SIZE(DER_E_LT, 2) 
        G_E_PP(:,Ir) = - DER_E_LT(:,Ir)&
            &*cos(theta_s)*(cos(phi_s-phi_r)*cos(theta_r)*sin(theta_s)-sin(theta_r)*cos(theta_s))
    ENDDO 
ENDFUNCTION 


PURE FUNCTION  FINALIZE_G_E_R_THETA_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, F_E_RL) RESULT( G_E_RT ) 
        !$ACC ROUTINE
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: F_E_RL(:, :) 
    COMPLEX(DP) :: G_E_RT(SIZE(F_E_RL,1), SIZE(F_E_RL,2)) 
    INTEGER :: Ir 
    DO Ir=1, SIZE(F_E_RL,2) 
        G_E_RT(:,Ir) =F_E_RL(:,Ir)*cos(theta_s)
    ENDDO 
ENDFUNCTION 


PURE FUNCTION  FINALIZE_G_E_R_R_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, F_E_RR) RESULT( G_E_RR ) 
        !$ACC ROUTINE
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: F_E_RR(:, :) 
    COMPLEX(DP) :: G_E_RR(SIZE(F_E_RR,1), SIZE(F_E_RR,2)) 
    INTEGER :: Ir 
    DO Ir=1, SIZE(F_E_RR,2) 
        G_E_RR(:,Ir) = F_E_RR(:,Ir)*sin(theta_s)
    ENDDO 
ENDFUNCTION 

