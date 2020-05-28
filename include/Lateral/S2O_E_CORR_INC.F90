FUNCTION  FINALIZE_G_E_THETA_THETA_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_E) RESULT( G_E_TT ) 
    REAL(DP),INTENT(IN) :: phi_r, theta_r 
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, :, :, RC_E_LP:) 
    COMPLEX(DP) :: G_E_TT(SIZE(DER12_F_E,1), SIZE(DER12_F_E,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_E,2) 
        DO I=1,  SIZE(DER12_F_E,1) 
            G_E_TT(I,Ir) =((-DER12_F_E(I,Ir,2,RC_E_LT)*sin(phi_s(I)-phi_r)*&
                &*2*sin(theta_r)*sin(theta_s(I)))-DER12_F_E(I,Ir,1,RC_E_LP)*cos(phi_s(I)-phi_r)&
                &*cos(theta_r)*cos(theta_s(I))+DER12_F_E(I,Ir,1,RC_E_LT)*cos(phi_s(I)-phi_r))&
                &+DER12_F_E(I,Ir,1,RC_E_LP)*sin(theta_r)*cos(theta_s(I))**2/sin(theta_s(I))
        ENDDO 
    ENDDO 
ENDFUNCTION 


FUNCTION  FINALIZE_G_E_PHI_PHI_MANY_SRC_ALONG_PHI_CORR & 
        (phi_r, theta_r, phi_s,  theta_s, DER12_F_E) RESULT( G_E_PP )
    REAL(DP),INTENT(IN) :: phi_s(:), theta_s(:) 
    REAL(DP), INTENT(IN) :: phi_r, theta_r
    COMPLEX(DP), INTENT(IN) :: DER12_F_E(:, :, :, RC_E_LP:) 
    COMPLEX(DP) :: G_E_PP(SIZE(DER12_F_E,1), SIZE(DER12_F_E,2)) 
    INTEGER :: I, Ir 
    DO Ir=1, SIZE(DER12_F_E,2) 
        DO I=1,  SIZE(DER12_F_E,1) 
            G_E_PP(I,Ir) = sin(theta_s(I))&
                &*((-DER12_F_E(I,Ir,2,RC_E_LT)*cos(phi_s(I)-phi_r)*cos(theta_r)*&
                &*2*sin(theta_s(I)))+(DER12_F_E(I,Ir,2,RC_E_LT)*cos(phi_s(I)-phi_r)**2&
                &+DER12_F_E(I,Ir,2,RC_E_LT))*cos(theta_r)*sin(theta_r)*cos(theta_s(I))&
                &+DER12_F_E(I,Ir,1,RC_E_LT)*sin(theta_r))+cos(theta_s(I))&
                &*(DER12_F_E(I,Ir,1,RC_E_LT)*cos(phi_s(I)-phi_r)*cos(theta_r)-&
                &DER12_F_E(I,Ir,2,RC_E_LT)*cos(phi_s(I)-phi_r)*sin(theta_r)**2&
                &*cos(theta_s(I)))
        ENDDO 
    ENDDO 
ENDFUNCTION 

