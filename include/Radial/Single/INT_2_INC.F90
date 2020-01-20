RES = C_ZERO
RES = RES-(C_ONE*A(FUNC_X1,J_r)*(b_bkg+1)*kappa_j&
	&*s1**(L_r+2))/(W*b_bkg+1)
RES = RES+A(FUNC_X2,J_r)
RES = RES-(C_ONE*A(DER_X1,J_r)*(Dh1*b_bkg+Dj1)*kappa_j&
	&*s1**(L_r+2))/(W*b_bkg+1)
RES = (A(DER_X2,J_r)*(Dh2*W*b_bkg+Dj2))/(W*b_bkg+1)+RES
