RES = C_ZERO
RES = RES-C_ONE*A(FUNC_X1,I_s)*A(FUNC_X1,J_r)*HJ1&
	&*(C_TWO*W*a_bkg*b_bkg*s+W*a_bkg*s-C_TWO*W*a_bkg*b_bkg-C_ONE&
	&*b_bkg-C_ONE*W*a_bkg)*s1**(L_s+L_r+3)
RES = RES-C_ONE*A(FUNC_X1,I_s)*A(FUNC_X2,J_r)*HJ2&
	&*(W*a_bkg*b_bkg+a_bkg*b_bkg+b_bkg+a_bkg)*kappa_j*s1**(L_s+2)
RES = RES-C_ONE*A(DER_X1,J_r)*A(FUNC_X1,I_s)*HJ1&
	&*(Dj1*W*a_bkg*b_bkg*s+Dh1*W*a_bkg*b_bkg*s+Dj1*W*a_bkg*s-C_ONE&
	&*Dj1*W*a_bkg*b_bkg-C_ONE*Dh1*W*a_bkg*b_bkg-C_ONE*Dh1*b_bkg-C_ONE*Dj1*W&
	&*a_bkg)*s1**(L_s+L_r+3)
RES = RES-C_ONE*A(DER_X2,J_r)*A(FUNC_X1,I_s)*HJ2&
	&*(Dh2*W*a_bkg*b_bkg+Dj2*a_bkg*b_bkg+Dh2*b_bkg+Dj2*a_bkg)*kappa_j*s1**(L_s+2)
RES = RES-C_ONE*A(FUNC_X1,J_r)*A(FUNC_X2,I_s)*HJ2&
	&*(W*a_bkg*b_bkg+a_bkg*b_bkg+b_bkg+a_bkg)*kappa_j*s1**(L_r+2)
RES = A(FUNC_X2,I_s)*A(FUNC_X2,J_r)*HJ2*(C_TWO*W&
	&*a_bkg*b_bkg+W*b_bkg+a_bkg)+RES
RES = RES-C_ONE*A(DER_X1,J_r)*A(FUNC_X2,I_s)*HJ2&
	&*(Dj1*W*a_bkg*b_bkg+Dh1*a_bkg*b_bkg+Dh1*b_bkg+Dj1*a_bkg)*kappa_j*s1**(L_r+2)
RES = A(DER_X2,J_r)*A(FUNC_X2,I_s)*HJ2*(Dj2*W*a_bkg&
	&*b_bkg+Dh2*W*a_bkg*b_bkg+Dh2*W*b_bkg+Dj2*a_bkg)+RES
RES = RES-C_ONE*A(DER_X1,I_s)*A(FUNC_X1,J_r)*HJ1&
	&*(Dj1*W*a_bkg*b_bkg*s+Dh1*W*a_bkg*b_bkg*s+Dj1*W*a_bkg*s-C_ONE&
	&*Dj1*W*a_bkg*b_bkg-C_ONE*Dh1*W*a_bkg*b_bkg-C_ONE*Dh1*b_bkg-C_ONE*Dj1*W&
	&*a_bkg)*s1**(L_s+L_r+3)
RES = RES-C_ONE*A(DER_X1,I_s)*A(FUNC_X2,J_r)*HJ2&
	&*(Dj1*W*a_bkg*b_bkg+Dh1*a_bkg*b_bkg+Dh1*b_bkg+Dj1*a_bkg)*kappa_j*s1**(L_s+2)
RES = RES-C_ONE*A(DER_X1,I_s)*A(DER_X1,J_r)*HJ1*(C_TWO&
	&*Dh1*Dj1*W*a_bkg*b_bkg*s+Dj1**2*W*a_bkg*s-C_TWO*Dh1*Dj1&
	&*W*a_bkg*b_bkg-C_ONE*Dh1**2*b_bkg-C_ONE*Dj1**2*W*a_bkg)*s1**(L_s+L_r+3)
RES = RES-C_ONE*A(DER_X1,I_s)*A(DER_X2,J_r)*HJ2*(Dh2&
	&*Dj1*W*a_bkg*b_bkg+Dh1*Dj2*a_bkg*b_bkg+Dh1*Dh2*b_bkg+Dj1&
	&*Dj2*a_bkg)*kappa_j*s1**(L_s+2)
RES = RES-C_ONE*A(DER_X2,I_s)*A(FUNC_X1,J_r)*HJ2&
	&*(Dh2*W*a_bkg*b_bkg+Dj2*a_bkg*b_bkg+Dh2*b_bkg+Dj2*a_bkg)*kappa_j*s1**(L_r+2)
RES = A(DER_X2,I_s)*A(FUNC_X2,J_r)*HJ2*(Dj2*W*a_bkg&
	&*b_bkg+Dh2*W*a_bkg*b_bkg+Dh2*W*b_bkg+Dj2*a_bkg)+RES
RES = RES-C_ONE*A(DER_X1,J_r)*A(DER_X2,I_s)*HJ2*(Dh2&
	&*Dj1*W*a_bkg*b_bkg+Dh1*Dj2*a_bkg*b_bkg+Dh1*Dh2*b_bkg+Dj1&
	&*Dj2*a_bkg)*kappa_j*s1**(L_r+2)
RES = A(DER_X2,I_s)*A(DER_X2,J_r)*HJ2*(C_TWO*Dh2&
	&*Dj2*W*a_bkg*b_bkg+Dh2**2*W*b_bkg+Dj2**2*a_bkg)+RES
