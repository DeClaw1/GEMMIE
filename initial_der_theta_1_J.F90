V0(JS) = R_ZERO
V0(JC) = R_ZERO
V0(J0) = R_ZERO
V0(JDS) = R_ZERO
V0(JDC) = R_ZERO
V0(JD0) = R_ZERO
V1(JS) = ((ctheta*sp*sphi+cp*cphi*ctheta)*v+((-ctheta*sp*&
	&sphi)-cp*cphi*ctheta)*u+((-ctheta*cv*sp*sphi)-cp*cphi*ctheta*cv)*sv+&
	&(ctheta*cu*sp*sphi+cp*cphi*ctheta*cu)*su+(cv2-cu2)*stheta)/R_TWO
V1(JC) = -(stheta*v-stheta*u+cv*stheta*sv-cu*stheta*su+(ctheta*&
	&cv2-ctheta*cu2)*sp*sphi+cp*cphi*ctheta*cv2-cp*cphi*ctheta*cu2)/R_TW&
	&O
V1(J0) = (-stheta*sv)+stheta*su+(ctheta*cu-ctheta*cv)*sp*sphi-cp*&
	&cphi*ctheta*cv+cp*cphi*ctheta*cu
V1(JDS) = R_ZERO
V1(JDC) = R_ZERO
V1(JD0) = R_ZERO
