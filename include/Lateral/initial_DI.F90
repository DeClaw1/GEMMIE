!\eqref{ initial_DI } 
DV0(I0,PolD) = R_ZERO
DV0(I0,PolS) = R_FOUR*mu
DV0(IC,PolD) = R_ZERO
DV0(IC,PolS) = R_FOUR*cnu*smu
DV0(ID0,PolD) = R_ZERO
DV0(ID0,PolS) = R_ZERO
DV0(IDC,PolD) = R_ZERO
DV0(IDC,PolS) = R_ZERO
DV1(I0,PolD) = R_FOUR*ckappa*cnu*smu*stau*stheta-R_FOUR*ctheta*&
    &mu*skappa*stau
DV1(I0,PolS) = (R_FOUR*mu*gamma)/alpha+R_FOUR*cnu*ctau*skappa*&
    &smu*stheta+R_FOUR*ckappa*ctau*ctheta*mu
DV1(IC,PolD) = R_FOUR*ckappa*cmu*cnu2*smu*stau*stheta-R_TWO*&
    &ckappa*cmu*smu*stau*stheta+R_TWO*ckappa*mu*stau*stheta-R_FOUR*cnu*&
    &ctheta*skappa*smu*stau
DV1(IC,PolS) = (R_FOUR*cnu*smu*gamma)/alpha-R_FOUR*cmu*ctau*&
    &skappa*smu*snu2*stheta+R_TWO*cmu*ctau*skappa*smu*stheta+R_TWO*ctau*mu*&
    &skappa*stheta+R_FOUR*ckappa*cnu*ctau*ctheta*smu
DV1(ID0,PolD) = R_ZERO
DV1(ID0,PolS) = R_FOUR*mu
DV1(IDC,PolD) = R_ZERO
DV1(IDC,PolS) = R_FOUR*cnu*smu
