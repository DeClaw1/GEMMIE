RES = C_ZERO
RES = RES-C_ONE*A(FUNC_X1,I_s)*HJ2*(a_bkg+1)&
	&*(b_bkg+1)*kappa_j*s1**(L_s+2)
RES = A(FUNC_X2,I_s)*HJ2*(a_bkg+1)*(W*b_bkg+1)+RES
RES = RES-C_ONE*A(DER_X1,I_s)*HJ2*(a_bkg+1)&
	&*(Dh1*b_bkg+Dj1)*kappa_j*s1**(L_s+2)
RES = A(DER_X2,I_s)*HJ2*(a_bkg+1)*(Dh2*W*b_bkg+Dj2)+RES
