RES = C_ZERO
RES = RES-C_ONE*A(FUNC_X1,J_r)*s1**(L_r+1)
RES = (A(FUNC_X2,J_r)*(a_bkg+1)*kappa_h)/((W*a_bkg+1)*s1)+RES
RES = RES-(C_ONE*A(DER_X1,J_r)*(Dj1*W*a_bkg+Dh1)*s1&
	&**(L_r+1))/(W*a_bkg+1)
RES = (A(DER_X2,J_r)*(Dj2*a_bkg+Dh2)*kappa_h)/((W*a_bkg+1)*s1)+RE&
	&S
