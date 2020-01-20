RES = C_ZERO
RES = A(FUNC_X1,I_s)*A(FUNC_X1,J_r)*(W*(C_TWO&
	&*HJ1*a_bkg*b_bkg+HJ1*a_bkg)*s1**(L_s+L_r+3)+HJ1*b_bkg*s1**(L_s+L_r+3))+RES
RES = A(FUNC_X1,I_s)*A(FUNC_X2,J_r)&
	&*((((-C_ONE*HJ2*a_bkg)-C_ONE*HJ2)*b_bkg-C_ONE*HJ2*a_bkg)*kappa_j*s1**(L_s+2)-C_ONE&
	&*HJ2*W*a_bkg*b_bkg*kappa_j*s1**(L_s+2))+RES
RES = A(DER_X1,J_r)*A(FUNC_X1,I_s)*(W*((Dj1+Dh1)&
	&*HJ1*a_bkg*b_bkg+Dj1*HJ1*a_bkg)*s1**(L_s+L_r+3)+Dh1*HJ1*b_bkg*s1**(L_s+L_r+3))+RES
RES = A(DER_X2,J_r)*A(FUNC_X1,I_s)&
	&*((((-C_ONE*Dj2*HJ2*a_bkg)-C_ONE*Dh2*HJ2)*b_bkg-C_ONE*Dj2*HJ2*a_bkg)*kappa_j*s1&
	&**(L_s+2)-C_ONE*Dh2*HJ2*W*a_bkg*b_bkg*kappa_j*s1**(L_s+2))+RES
RES = A(FUNC_X1,J_r)*A(FUNC_X2,I_s)&
	&*((((-C_ONE*HJ2*a_bkg)-C_ONE*HJ2)*b_bkg-C_ONE*HJ2*a_bkg)*kappa_j*s1**(L_r+2)-C_ONE&
	&*HJ2*W*a_bkg*b_bkg*kappa_j*s1**(L_r+2))+RES
RES = A(FUNC_X2,I_s)*A(FUNC_X2,J_r)*(W*(C_TWO&
	&*HJ2*a_bkg+HJ2)*b_bkg+HJ2*a_bkg)+RES
RES = A(DER_X1,J_r)*A(FUNC_X2,I_s)&
	&*((((-C_ONE*Dh1*HJ2*a_bkg)-C_ONE*Dh1*HJ2)*b_bkg-C_ONE*Dj1*HJ2*a_bkg)*kappa_j*s1&
	&**(L_r+2)-C_ONE*Dj1*HJ2*W*a_bkg*b_bkg*kappa_j*s1**(L_r+2))+RES
RES = A(DER_X2,J_r)*A(FUNC_X2,I_s)*(W*((Dj2+Dh2)&
	&*HJ2*a_bkg+Dh2*HJ2)*b_bkg+Dj2*HJ2*a_bkg)+RES
RES = A(DER_X1,I_s)*A(FUNC_X1,J_r)*(W*((Dj1+Dh1)&
	&*HJ1*a_bkg*b_bkg+Dj1*HJ1*a_bkg)*s1**(L_s+L_r+3)+Dh1*HJ1*b_bkg*s1**(L_s+L_r+3))+RES
RES = A(DER_X1,I_s)*A(FUNC_X2,J_r)&
	&*((((-C_ONE*Dh1*HJ2*a_bkg)-C_ONE*Dh1*HJ2)*b_bkg-C_ONE*Dj1*HJ2*a_bkg)*kappa_j*s1&
	&**(L_s+2)-C_ONE*Dj1*HJ2*W*a_bkg*b_bkg*kappa_j*s1**(L_s+2))+RES
RES = A(DER_X1,I_s)*A(DER_X1,J_r)*(W*(C_TWO*Dh1&
	&*Dj1*HJ1*a_bkg*b_bkg+Dj1**2*HJ1*a_bkg)*s1**(L_s+L_r+3)+Dh1**2*HJ1*b_bkg&
	&*s1**(L_s+L_r+3))+RES
RES = A(DER_X1,I_s)*A(DER_X2,J_r)*((((-C_ONE&
	&*Dh1*Dj2*HJ2*a_bkg)-C_ONE*Dh1*Dh2*HJ2)*b_bkg-C_ONE*Dj1*Dj2*HJ2*a_bkg)&
	&*kappa_j*s1**(L_s+2)-C_ONE*Dh2*Dj1*HJ2*W*a_bkg*b_bkg*kappa_j*s1**(L_s+2))+RES
RES = A(DER_X2,I_s)*A(FUNC_X1,J_r)&
	&*((((-C_ONE*Dj2*HJ2*a_bkg)-C_ONE*Dh2*HJ2)*b_bkg-C_ONE*Dj2*HJ2*a_bkg)*kappa_j*s1&
	&**(L_r+2)-C_ONE*Dh2*HJ2*W*a_bkg*b_bkg*kappa_j*s1**(L_r+2))+RES
RES = A(DER_X2,I_s)*A(FUNC_X2,J_r)*(W*((Dj2+Dh2)&
	&*HJ2*a_bkg+Dh2*HJ2)*b_bkg+Dj2*HJ2*a_bkg)+RES
RES = A(DER_X1,J_r)*A(DER_X2,I_s)*((((-C_ONE&
	&*Dh1*Dj2*HJ2*a_bkg)-C_ONE*Dh1*Dh2*HJ2)*b_bkg-C_ONE*Dj1*Dj2*HJ2*a_bkg)&
	&*kappa_j*s1**(L_r+2)-C_ONE*Dh2*Dj1*HJ2*W*a_bkg*b_bkg*kappa_j*s1**(L_r+2))+RES
RES = A(DER_X2,I_s)*A(DER_X2,J_r)*(W*(C_TWO*Dh2&
	&*Dj2*HJ2*a_bkg+Dh2**2*HJ2)*b_bkg+Dj2**2*HJ2*a_bkg)+RES
