RES = C_ZERO
RES = RES-C_ONE*A(FUNC_X1,I_s)*HJ1*(W*a_bkg+1)*(b_bkg&
	&+1)*s1**(L_s+2)
RES = A(FUNC_X2,I_s)*HJ1*(a_bkg+1)*(b_bkg+1)*kappa_h+RES
RES = RES-C_ONE*A(DER_X1,I_s)*HJ1*(Dj1*W*a_bkg+Dh1)&
	&*(b_bkg+1)*s1**(L_s+2)
RES = A(DER_X2,I_s)*HJ1*(Dj2*a_bkg+Dh2)*(b_bkg+1)*kappa_h+RES
