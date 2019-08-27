!\eqref{ initial_DP_G } 
F_0(PolS,PolS) = gamma/alpha+cmu*cnu*ctau*skappa*stheta+ckappa*&
    &ctau*ctheta
F_0(PolS,PolD) = ctau*skappa*smu*snu*stheta
F_0(PolD,PolS) = ckappa*cmu*cnu*stau*stheta-ctheta*skappa*stau
F_0(PolD,PolD) = ckappa*smu*snu*stau*stheta

!\eqref{ initial_DP_G_nrm } 
F_nrm(PolS,PolS) = gamma/alpha+cmu*cnu*ctau*skappa*stheta+ckappa*&
    &ctau*ctheta
F_nrm(PolS,PolD) = ctau*skappa*smu*snu
F_nrm(PolD,PolS) = ckappa*cmu*cnu*stau*stheta-ctheta*skappa*stau
F_nrm(PolD,PolD) = ckappa*smu*snu*stau

!\eqref{ initial_DP_G_dtheta } 
F_theta(PolS,PolS) = cmu*cnu*ctau*ctheta*skappa-ckappa*ctau*&
    &stheta
F_theta(PolS,PolD) = ctau*ctheta*skappa*smu*snu
F_theta(PolD,PolS) = skappa*stau*stheta+ckappa*cmu*cnu*ctheta*&
    &stau
F_theta(PolD,PolD) = ckappa*ctheta*smu*snu*stau

!\eqref{ initial_DP_G_phi } 
F_phi(PolS,PolS) = -cmu*ctau*skappa*snu
F_phi(PolS,PolD) = cnu*ctau*skappa*smu
F_phi(PolD,PolS) = -ckappa*cmu*snu*stau
F_phi(PolD,PolD) = ckappa*cnu*smu*stau
