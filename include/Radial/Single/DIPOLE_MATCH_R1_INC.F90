RES(RC_E_LP) = -(1.E+0_DP*HJ1*NRM*K_bkg(P_mod)*(1.E&
	&+0_DP*DH1*b_bkg(P_mod)+b_bkg(P_mod)+DJ1+1.E+0_DP)*(1.E&
	&+0_DP*DJ1*MULT_OR_ZERO(a_bkg(P_mod),W)+MULT_OR_ZERO(a_bkg(P_mod),W)&
	&+DH1+1.E+0_DP))/(n*(n+1.E+0_DP)*r**3*(s-1.E+0_DP)**3)
RES(RC_E_LR) = -(1.E+0_DP*HJ1*NRM*K_bkg(P_mod)*(1.E&
	&+0_DP*DH1*b_bkg(P_mod)+b_bkg(P_mod)+DJ1&
	&+1.E+0_DP)*(MULT_OR_ZERO(a_bkg(P_mod),W)+1.E+0_DP))/(r**3*(s-1.E+0_DP)**3)
RES(RC_E_LT) = -(1.E+0_DP*HJ1*NRM&
	&*K_bkg(T_mod)*(b_bkg(T_mod)+1.E+0_DP)*(MULT_OR_ZERO(a_bkg(T_mod),W)+1.E+0_DP))/(n&
	&*(n+1.E+0_DP)*r*(s-1.E+0_DP))
RES(RC_E_RL) = -(1.E+0_DP*HJ1*NRM&
	&*K_bkg(P_mod)*(b_bkg(P_mod)+1.E+0_DP)*(1.E+0_DP&
	&*DJ1*MULT_OR_ZERO(a_bkg(P_mod),W)+MULT_OR_ZERO(a_bkg(P_mod),W)+DH1+1.E+0_DP))/(r**3*(s-1.E+0_DP)**3)
RES(RC_E_RR) = -(1.E+0_DP*HJ1*NRM&
	&*K_bkg(P_mod)*(b_bkg(P_mod)+1.E+0_DP)*(MULT_OR_ZERO(a_bkg(P_mod),W)+1.E+0_DP)*n&
	&*(n+1.E+0_DP))/(r**3*(s-1.E+0_DP)**3)
RES(RC_H_LP) = (1.E+0_DP*HJ1*NRM*K_bkg(P_mod)&
	&*(b_bkg(P_mod)+1.E+0_DP)*(1.E+0_DP&
	&*DJ1*MULT_OR_ZERO(a_bkg(P_mod),W)+MULT_OR_ZERO(a_bkg(P_mod),W)+DH1+1.E+0_DP))/(n*(n+1.E+0_DP)*r*&
	&*2*(s-1.E+0_DP)**2)
RES(RC_H_LR) = (1.E+0_DP*HJ1*NRM*K_bkg(P_mod)&
	&*(b_bkg(P_mod)+1.E+0_DP)*(MULT_OR_ZERO(a_bkg(P_mod),W)+1.E+0_DP))/(r*&
	&*2*(s-1.E+0_DP)**2)
RES(RC_H_LT) = (1.E+0_DP*HJ1*NRM*K_bkg(T_mod)*(1.E&
	&+0_DP*DH1*b_bkg(T_mod)+b_bkg(T_mod)+DJ1&
	&+1.E+0_DP)*(MULT_OR_ZERO(a_bkg(T_mod),W)+1.E+0_DP))/(n*(n+1.E+0_DP)*r**2*(s-1.E+0_DP)**2)
RES(RC_H_RL) = (1.E+0_DP*HJ1*NRM*K_bkg(T_mod)&
	&*(b_bkg(T_mod)+1.E+0_DP)*(MULT_OR_ZERO(a_bkg(T_mod),W)+1.E+0_DP))/(r*&
	&*2*(s-1.E+0_DP)**2)
