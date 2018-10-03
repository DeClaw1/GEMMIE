V0(BS) = (cphi*cu-cphi*cv)*sq+((cq-cp)*cv+(cp-cq)*cu)*sphi+(cphi*&
	&cv-cphi*cu)*sp
V0(BC) = q*(sv-su)+p*(su-sv)
V0(B0) = q*(v-u)+p*(u-v)
V0(BDSS) = R_ZERO
V0(BDSC) = R_ZERO
V0(BDS) = R_ZERO
V0(BDC) = R_ZERO
V0(BD0) = R_ZERO
V0(BDDSS) = R_ZERO
V0(BDDSC) = R_ZERO
V0(BDDS) = R_ZERO
V0(BDDC) = R_ZERO
V0(BDD0) = R_ZERO
V1(BS) = (q*(stheta*v-stheta*u-cv*stheta*sv+cu*stheta*su)+p*&
	&((-stheta*v)+stheta*u+cv*stheta*sv-cu*stheta*su)+(cphi*sphi*sq2+&
	&(cphi2*cq-cq*sphi2)*sq+cp*sp*sphi2+((-cphi*sp2)-cphi*cq2+cp2*cphi)*&
	&sphi-cp*cphi2*sp)*stheta*v+((-cphi*sphi*sq2)+(cq*sphi2-cphi2*cq)*&
	&sq-cp*sp*sphi2+(cphi*sp2+cphi*cq2-cp2*cphi)*sphi+cp*cphi2*sp)*stheta*&
	&u+((-cphi*cv*sphi*sq2)+(cq*cv*sphi2-cphi2*cq*cv)*sq-cp*cv*sp*&
	&sphi2+(cphi*cv*sp2+(cphi*cq2-cp2*cphi)*cv)*sphi+cp*cphi2*cv*sp)*&
	&stheta*sv+(cphi*cu*sphi*sq2+(cphi2*cq*cu-cq*cu*sphi2)*sq+cp*cu*sp*&
	&sphi2+((cp2*cphi-cphi*cq2)*cu-cphi*cu*sp2)*sphi-cp*cphi2*cu*sp)*&
	&stheta*su+(R_TWO*cphi*ctheta*cu2-R_TWO*cphi*ctheta*cv2)*sq+((R_TWO*&
	&cq-R_TWO*cp)*ctheta*cv2+(R_TWO*cp-R_TWO*cq)*ctheta*cu2)*sphi+(R_TWO*&
	&cphi*ctheta*cv2-R_TWO*cphi*ctheta*cu2)*sp)/R_FOUR
V1(BC) = (q*(R_TWO*ctheta*v-R_TWO*ctheta*u+R_TWO*ctheta*cv*&
	&sv-R_TWO*ctheta*cu*su)+p*((-R_TWO*ctheta*v)+R_TWO*ctheta*u-R_TWO*&
	&ctheta*cv*sv+R_TWO*ctheta*cu*su)+(cphi*sq+(cp-cq)*sphi-cphi*sp)*stheta*&
	&sv2+((-cphi*sq)+(cq-cp)*sphi+cphi*sp)*stheta*su2+((cphi*cu2-cphi*&
	&cv2)*sq+((cq-cp)*cv2+(cp-cq)*cu2)*sphi+(cphi*cv2-cphi*cu2)*sp)*st&
	&heta)/R_FOUR
V1(B0) = q*(ctheta*sv-ctheta*su)+p*(ctheta*su-ctheta*sv)+((cphi*&
	&cu-cphi*cv)*sq+((cq-cp)*cv+(cp-cq)*cu)*sphi+(cphi*cv-cphi*cu)*sp)*&
	&stheta
V1(BDSS) = (q*(v-u-cv*sv+cu*su)+p*((-v)+u+cv*sv-cu*su))/R_TWO
V1(BDSC) = -((cphi*cv2-cphi*cu2)*sq+((cp-cq)*cv2+(cq-cp)*cu2)*&
	&sphi+(cphi*cu2-cphi*cv2)*sp)/R_TWO
V1(BDS) = (cphi*cu-cphi*cv)*sq+((cq-cp)*cv+(cp-cq)*cu)*sphi+&
	&(cphi*cv-cphi*cu)*sp
V1(BDC) = q*(sv-su)+p*(su-sv)
V1(BD0) = q*(v-u)+p*(u-v)
V1(BDDSS) = R_ZERO
V1(BDDSC) = R_ZERO
V1(BDDS) = R_ZERO
V1(BDDC) = R_ZERO
V1(BDD0) = R_ZERO
