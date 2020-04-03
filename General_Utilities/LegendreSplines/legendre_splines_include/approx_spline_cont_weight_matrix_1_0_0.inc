DO I=0, N-1 
AB(5,3*I+1) = 2.E+0_DP*y(I+1)-2.E+0_DP*y(I)
AB(5,3*I+2) = 3.333333333333333E-1_DP*(2.E+0_DP&
	&*y(I+1)-2.E+0_DP*y(I))
ENDDO 
DO I=1, N 

IF (3*I-5>0 ) AB(6,3*I-3) = sg(I-1)
IF ( N2>=3*I) AB(3,3*I) = -1.E+0_DP*sg(I-1)
IF ( N2>=3*I) AB(7,3*I-2) = -1.E+0_DP*sg(I-1)
IF ( N2>=3*I) AB(4,3*I+1) = sg(I)

IF (3*I-5>0 ) AB(7,3*I-3) = -1.E+0_DP*sg(I-1)
IF ( N2>=3*I) AB(4,3*I) = -1.E+0_DP*sg(I-1)
IF ( N2>=3*I) AB(6,3*I-1) = -1.E+0_DP*sg(I-1)
IF ( N2>=3*I) AB(3,3*I+2) = -1.E+0_DP*sg(I)
ENDDO 
