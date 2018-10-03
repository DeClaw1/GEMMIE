V0(AS) = (cu-cv)*q+(cv-cu)*p
V0(AC) = (cphi*sq+(cp-cq)*sphi-cphi*sp)*sv+((-cphi*sq)+(cq-cp)*&
	&sphi+cphi*sp)*su
V0(AD0) = R_ZERO
V0(ADS) = R_ZERO
V0(ADC) = R_ZERO
V0(ADD0) = R_ZERO
V0(ADDS) = R_ZERO
V0(ADDC) = R_ZERO
V1(AS) = -(((-cphi*sq)+(cq-cp)*sphi+cphi*sp)*stheta*v+(cphi*sq+&
	&(cp-cq)*sphi-cphi*sp)*stheta*u+(cphi*cv*sq+(cp-cq)*cv*sphi-cphi*cv*&
	&sp)*stheta*sv+((-cphi*cu*sq)+(cq-cp)*cu*sphi+cphi*cu*sp)*stheta*&
	&su+(ctheta*cv2-ctheta*cu2)*q+(ctheta*cu2-ctheta*cv2)*p)/R_TWO
V1(AC) = -(((-R_TWO*cphi*ctheta*sq)+(R_TWO*cq-R_TWO*cp)*ctheta*&
	&sphi+R_TWO*cphi*ctheta*sp)*v+(R_TWO*cphi*ctheta*sq+(R_TWO*cp-R_TWO*&
	&cq)*ctheta*sphi-R_TWO*cphi*ctheta*sp)*u+((-R_TWO*cphi*ctheta*cv*&
	&sq)+(R_TWO*cq-R_TWO*cp)*ctheta*cv*sphi+R_TWO*cphi*ctheta*cv*sp)*&
	&sv+(R_TWO*cphi*ctheta*cu*sq+(R_TWO*cp-R_TWO*cq)*ctheta*cu*&
	&sphi-R_TWO*cphi*ctheta*cu*sp)*su+((cphi*cv2-cphi*cu2)*sphi*sq2+((cq*&
	&cu2-cq*cv2)*sphi2+cphi2*cq*cv2-cphi2*cq*cu2)*sq+(cp*cv2-cp*cu2)*sp*&
	&sphi2+((cphi*cu2-cphi*cv2)*sp2+(cp2*cphi-cphi*cq2)*cv2+(cphi*cq2-cp2*&
	&cphi)*cu2)*sphi+(cp*cphi2*cu2-cp*cphi2*cv2)*sp)*stheta+(cv2-cu2)*&
	&q*stheta+(cu2-cv2)*p*stheta)/R_FOUR
V1(AD0) = (cphi*sq+(cp-cq)*sphi-cphi*sp)*v+((-cphi*sq)+(cq-cp)*&
	&sphi+cphi*sp)*u
V1(ADS) = (cu-cv)*q+(cv-cu)*p
V1(ADC) = (cphi*sq+(cp-cq)*sphi-cphi*sp)*sv+((-cphi*sq)+(cq-cp)*&
	&sphi+cphi*sp)*su
V1(ADD0) = R_ZERO
V1(ADDS) = R_ZERO
V1(ADDC) = R_ZERO
