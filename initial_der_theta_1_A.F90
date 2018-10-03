V0(AS) = R_ZERO
V0(AC) = R_ZERO
V0(AD0) = R_ZERO
V0(ADS) = R_ZERO
V0(ADC) = R_ZERO
V0(ADD0) = R_ZERO
V0(ADDS) = R_ZERO
V0(ADDC) = R_ZERO
V1(AS) = ((cphi*ctheta*sq+(cp-cq)*ctheta*sphi-cphi*ctheta*sp)*v+&
	&((-cphi*ctheta*sq)+(cq-cp)*ctheta*sphi+cphi*ctheta*sp)*u+((-cphi*&
	&ctheta*cv*sq)+(cq-cp)*ctheta*cv*sphi+cphi*ctheta*cv*sp)*sv+(cphi*&
	&ctheta*cu*sq+(cp-cq)*ctheta*cu*sphi-cphi*ctheta*cu*sp)*su+&
	&(cv2-cu2)*q*stheta+(cu2-cv2)*p*stheta)/R_TWO
V1(AC) = -((R_TWO*cphi*sq+(R_TWO*cp-R_TWO*cq)*sphi-R_TWO*cphi*&
	&sp)*stheta*v+((-R_TWO*cphi*sq)+(R_TWO*cq-R_TWO*cp)*sphi+R_TWO*cphi*&
	&sp)*stheta*u+(R_TWO*cphi*cv*sq+(R_TWO*cp-R_TWO*cq)*cv*sphi-R_TWO*&
	&cphi*cv*sp)*stheta*sv+((-R_TWO*cphi*cu*sq)+(R_TWO*cq-R_TWO*cp)*cu*&
	&sphi+R_TWO*cphi*cu*sp)*stheta*su+(cphi*ctheta*cv2-cphi*ctheta*&
	&cu2)*sphi*sq2+((cq*ctheta*cu2-cq*ctheta*cv2)*sphi2+cphi2*cq*ctheta*&
	&cv2-cphi2*cq*ctheta*cu2)*sq+(cp*ctheta*cv2-cp*ctheta*cu2)*sp*&
	&sphi2+((cphi*ctheta*cu2-cphi*ctheta*cv2)*sp2+(cp2*cphi-cphi*cq2)*&
	&ctheta*cv2+(cphi*cq2-cp2*cphi)*ctheta*cu2)*sphi+(cp*cphi2*ctheta*&
	&cu2-cp*cphi2*ctheta*cv2)*sp+(ctheta*cv2-ctheta*cu2)*q+(ctheta*&
	&cu2-ctheta*cv2)*p)/R_FOUR
V1(AD0) = R_ZERO
V1(ADS) = R_ZERO
V1(ADC) = R_ZERO
V1(ADD0) = R_ZERO
V1(ADDS) = R_ZERO
V1(ADDC) = R_ZERO
