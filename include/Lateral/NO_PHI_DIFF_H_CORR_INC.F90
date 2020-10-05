
PURE FUNCTION  FINALIZE_G_H_THETA_PHI_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_LT) RESULT( G_H_TP ) 
   !$ACC ROUTINE 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_H_LT(:, :) 
    COMPLEX(DP) :: G_H_TP(SIZE(DER_H_LT,1), SIZE(DER_H_LT,2)) 
    INTEGER :: Ir 
    DO Ir=1, SIZE(DER_H_LT,2) 
        G_H_TP(:,Ir) =  DER_H_LT(:,Ir)&
            &*cos(theta_s)*(cos(phi_s-phi_r)*cos(theta_r)*sin(theta_s)-sin(theta_r)*cos(theta_s))
    ENDDO 
ENDFUNCTION 

PURE FUNCTION  FINALIZE_G_H_PHI_THETA_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_LP) RESULT( G_H_PT ) 
   !$ACC ROUTINE 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_H_LP(:, :) 
    COMPLEX(DP) :: G_H_PT(SIZE(DER_H_LP,1), SIZE(DER_H_LP,2)) 
    INTEGER :: Ir 
    DO Ir=1, SIZE(DER_H_LP,2) 
        G_H_PT(:,Ir) =  DER_H_LP(:,Ir)&
            &*cos(theta_s)*(cos(phi_s-phi_r)*cos(theta_r)*sin(theta_s)-sin(theta_r)*cos(theta_s))
    ENDDO 
ENDFUNCTION 


PURE FUNCTION  FINALIZE_G_H_PHI_R_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, DER_H_LR) RESULT( G_H_PR ) 
   !$ACC ROUTINE 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER_H_LR(:, :) 
    COMPLEX(DP) :: G_H_PR(SIZE(DER_H_LR,1), SIZE(DER_H_LR,2)) 
    INTEGER :: Ir 
    DO Ir=1, SIZE(DER_H_LR,2) 
            G_H_PR(:,Ir) = - DER_H_LR(:,Ir)&
                &*(cos(phi_s-phi_r)*cos(theta_r)*sin(theta_s)-sin(theta_r)*cos(theta_s))
    ENDDO 
ENDFUNCTION 


PURE FUNCTION  FINALIZE_G_H_R_PHI_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, F_RP) RESULT( G_H_RP ) 
   !$ACC ROUTINE 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: F_RP(:, :) 
    COMPLEX(DP) :: G_H_RP(SIZE(F_RP,1), SIZE(F_RP,2)) 
    INTEGER :: Ir 
    DO Ir=1, SIZE(F_RP,2) 
        G_H_RP(:,Ir) = F_RP(:,Ir)*cos(theta_s)
    ENDDO 
ENDFUNCTION 

