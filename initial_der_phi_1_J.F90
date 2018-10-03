V0(JS) = R_ZERO
V0(JC) = R_ZERO
V0(J0) = R_ZERO
V0(JDS) = R_ZERO
V0(JDC) = R_ZERO
V0(JD0) = R_ZERO
V1(JS) = -((cp*sphi-cphi*sp)*stheta*v+(cphi*sp-cp*sphi)*stheta*u+&
	&(cphi*cv*sp-cp*cv*sphi)*stheta*sv+(cp*cu*sphi-cphi*cu*sp)*stheta*&
	&su)/R_TWO
V1(JC) = (((cp*cv2-cp*cu2)*sphi+(cphi*cu2-cphi*cv2)*sp)*stheta)/R&
	&_TWO
V1(J0) = ((cp*cv-cp*cu)*sphi+(cphi*cu-cphi*cv)*sp)*stheta
V1(JDS) = R_ZERO
V1(JDC) = R_ZERO
V1(JD0) = R_ZERO
