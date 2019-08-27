!\eqref{ initial_DJ } 
DV0(J0,PolD) = R_ZERO
DV0(J0,PolS) = R_FOUR*tau
DV0(JC,PolD) = R_ZERO
DV0(JC,PolS) = R_FOUR*ckappa*stau
DV0(JS,PolD) = R_ZERO
DV0(JS,PolS) = R_FOUR*skappa*stau
DV0(JD0,PolD) = R_ZERO
DV0(JD0,PolS) = R_ZERO
DV0(JDC,PolD) = R_ZERO
DV0(JDC,PolS) = R_ZERO
DV0(JDS,PolD) = R_ZERO
DV0(JDS,PolS) = R_ZERO
DV1(J0,PolD) = R_FOUR*skappa*smu*snu*stau
DV1(J0,PolS) = (R_FOUR*tau*gamma)/alpha+R_FOUR*cmu*cnu*skappa*&
    &stau*stheta+R_FOUR*ckappa*ctheta*stau
DV1(JC,PolD) = R_FOUR*ckappa*ctau*skappa*smu*snu*stau
DV1(JC,PolS) = (R_FOUR*ckappa*stau*gamma)/alpha+R_TWO*ctheta*tau+&
    &R_FOUR*ckappa*cmu*cnu*ctau*skappa*stau*stheta+R_FOUR*ckappa2*&
    &ctau*ctheta*stau-R_TWO*ctau*ctheta*stau
DV1(JS,PolD) = R_TWO*smu*snu*tau-R_FOUR*ckappa2*ctau*smu*snu*&
    &stau+R_TWO*ctau*smu*snu*stau
DV1(JS,PolS) = (R_FOUR*skappa*stau*gamma)/alpha+R_TWO*cmu*cnu*&
    &stheta*tau-R_FOUR*ckappa2*cmu*cnu*ctau*stau*stheta+R_TWO*cmu*cnu*&
    &ctau*stau*stheta+R_FOUR*ckappa*ctau*ctheta*skappa*stau
DV1(JD0,PolD) = R_ZERO
DV1(JD0,PolS) = R_FOUR*tau
DV1(JDC,PolD) = R_ZERO
DV1(JDC,PolS) = R_FOUR*ckappa*stau
DV1(JDS,PolD) = R_ZERO
DV1(JDS,PolS) = R_FOUR*skappa*stau
