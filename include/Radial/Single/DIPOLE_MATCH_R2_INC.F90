RES(RC_E_LP) = (1.E+0_DP*HJ2&
	&*NRM*K_bkg(P_mod)*(1.E+0_DP*DJ2*a_bkg(P_mod)+a_bkg(P_mod)+DH2&
	&+1.E+0_DP)*(1.E+0_DP*DH2&
	&*MULT_OR_ZERO(b_bkg(P_mod),W)+MULT_OR_ZERO(b_bkg(P_mod),W)+DJ2+1.E+0_DP))/(n*(n+1.E+0_DP)*r**3)
RES(RC_E_LR) = (1.E+0_DP*HJ2&
	&*NRM*K_bkg(P_mod)*(1.E+0_DP*DJ2&
	&*a_bkg(P_mod)+a_bkg(P_mod)+DH2+1.E+0_DP)*(MULT_OR_ZERO(b_bkg(P_mod),W)+1.E+0_DP))/r**3
RES(RC_E_LT) = (1.E+0_DP&
	&*HJ2*NRM*K_bkg(T_mod)*(a_bkg(T_mod)+1.E+0_DP)&
	&*(MULT_OR_ZERO(b_bkg(T_mod),W)+1.E+0_DP))/(n*(n+1.E+0_DP)*r)
RES(RC_E_RL) = (1.E+0_DP&
	&*HJ2*NRM*K_bkg(P_mod)*(a_bkg(P_mod)+1.E&
	&+0_DP)*(1.E+0_DP*DH2*MULT_OR_ZERO(b_bkg(P_mod),W)+MULT_OR_ZERO(b_bkg(P_mod),W)+DJ2+1.E+0_DP))/r**3
RES(RC_E_RR) = (1.E+0_DP&
	&*HJ2*NRM*K_bkg(P_mod)*(a_bkg(P_mod)+1.E+0_DP)*(MULT_OR_ZERO(b_bkg(P_mod),W)&
	&+1.E+0_DP)*n*(n+1.E+0_DP))/r**3

RES(RC_H_LP) = (1.E+0_DP&
	&*HJ2*NRM*K_bkg(P_mod)*(a_bkg(P_mod)+1.E&
	&+0_DP)*(1.E+0_DP*DH2*MULT_OR_ZERO(b_bkg(P_mod),W)+MULT_OR_ZERO(b_bkg(P_mod),W)+DJ2+1.E+0_DP))/(n*(n+1.E+0_DP)*r**2)
RES(RC_H_LR) = (1.E+0_DP&
	&*HJ2*NRM*K_bkg(P_mod)*(a_bkg(P_mod)+1.E+0_DP)*(MULT_OR_ZERO(b_bkg(P_mod),W)+1.E+0_DP))/r**2
RES(RC_H_LT) = (1.E+0_DP*HJ2&
	&*NRM*K_bkg(T_mod)*(1.E+0_DP*DJ2&
	&*a_bkg(T_mod)+a_bkg(T_mod)+DH2+1.E+0_DP)*(MULT_OR_ZERO(b_bkg(T_mod),W)+1.E+0_DP))/(n*(n+1.E+0_DP)*r**2)
RES(RC_H_RL) = (1.E+0_DP&
	&*HJ2*NRM*K_bkg(T_mod)*(a_bkg(T_mod)+1.E+0_DP)*(MULT_OR_ZERO(b_bkg(T_mod),W)+1.E+0_DP))/r**2
