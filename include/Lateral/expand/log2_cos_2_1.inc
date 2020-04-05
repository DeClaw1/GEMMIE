W(3) = log((5.E-1_DP*l**2*u1*(u1+g))/(l*u1+2.E+0_DP))
W(11) = log((2.E+0_DP*(l*u2+2.E+0_DP))/(l**2*u2*(u2+g+1.E&
	&+0_DP)))
W(12) = log((u1*(u1+g)*(l*u2+2.E+0_DP))/((l*u1+2.E&
	&+0_DP)*u2*(u2+g+1.E+0_DP)))


RES(0) = W(11)*g+W(3)*g+W(11)
IF (M== 0 ) RETURN 

RES(1) = -(1.E+0_DP*(g*(W(12)*1.2E+1_DP*g+W(12)*1.2E&
	&+1_DP+2.E+0_DP)+1.E+0_DP))/(g*(2.E+1_DP*g+2.E+1_DP))
IF (M== 1 ) RETURN 

RES(2) = 0.0E+0_DP
IF (M== 2 ) RETURN 

RES(3) = 0.0E+0_DP
IF (M== 3 ) RETURN 
