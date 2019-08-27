!\eqref{ initial_der_1_theta_DJ } 
DV0(J0,PolD) = R_ZERO
DV0(J0,PolS) = R_ZERO
DV0(JC,PolD) = R_ZERO
DV0(JC,PolS) = R_ZERO
DV0(JS,PolD) = R_ZERO
DV0(JS,PolS) = R_ZERO
DV0(JD0,PolD) = R_ZERO
DV0(JD0,PolS) = R_ZERO
DV0(JDC,PolD) = R_ZERO
DV0(JDC,PolS) = R_ZERO
DV0(JDS,PolD) = R_ZERO
DV0(JDS,PolS) = R_ZERO
DV1(J0,PolD) = R_FOUR*ctheta*skappa*smu*snu*stau
DV1(J0,PolS) = R_FOUR*cmu*cnu*ctheta*skappa*stau-R_FOUR*ckappa*&
    &stau*stheta
DV1(JC,PolD) = R_FOUR*ckappa*ctau*ctheta*skappa*smu*snu*stau
DV1(JC,PolS) = (-R_TWO*stheta*tau)-R_FOUR*ckappa2*ctau*stau*&
    &stheta+R_TWO*ctau*stau*stheta+R_FOUR*ckappa*cmu*cnu*ctau*ctheta*&
    &skappa*stau
DV1(JS,PolD) = R_TWO*ctheta*smu*snu*tau+R_FOUR*ctau*ctheta*&
    &skappa2*smu*snu*stau-R_TWO*ctau*ctheta*smu*snu*stau
DV1(JS,PolS) = R_TWO*cmu*cnu*ctheta*tau-R_FOUR*ckappa*ctau*&
    &skappa*stau*stheta+R_FOUR*cmu*cnu*ctau*ctheta*skappa2*stau-R_TWO*cmu*&
    &cnu*ctau*ctheta*stau
DV1(JD0,PolD) = R_ZERO
DV1(JD0,PolS) = R_ZERO
DV1(JDC,PolD) = R_ZERO
DV1(JDC,PolS) = R_ZERO
DV1(JDS,PolD) = R_ZERO
DV1(JDS,PolS) = R_ZERO
