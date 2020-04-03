DO I=0, N-1 
AB(7,4*I+1) = 2.E+0_DP*y(I+1)-2.E+0_DP*y(I)
AB(7,4*I+2) = 3.333333333333333E-1_DP*(2.E+0_DP&
	&*y(I+1)-2.E+0_DP*y(I))
AB(7,4*I+3) = 2.E-1_DP*(2.E+0_DP*y(I+1)-2.E+0_DP*y(I))
ENDDO 
DO I=1, N 

IF (4*I-7>0 ) AB(8,4*I-4) = sg(I-1)
IF ( N2>=4*I) AB(4,4*I) = -1.E+0_DP*sg(I-1)
IF ( N2>=4*I) AB(10,4*I-3) = -1.E+0_DP*sg(I-1)
IF ( N2>=4*I) AB(6,4*I+1) = sg(I)

IF (4*I-7>0 ) AB(9,4*I-4) = -1.E+0_DP*sg(I-1)
IF ( N2>=4*I) AB(5,4*I) = -1.E+0_DP*sg(I-1)
IF ( N2>=4*I) AB(9,4*I-2) = -1.E+0_DP*sg(I-1)
IF ( N2>=4*I) AB(5,4*I+2) = -1.E+0_DP*sg(I)

IF (4*I-7>0 ) AB(10,4*I-4) = sg(I-1)
IF ( N2>=4*I) AB(6,4*I) = -1.E+0_DP*sg(I-1)
IF ( N2>=4*I) AB(8,4*I-1) = -1.E+0_DP*sg(I-1)
IF ( N2>=4*I) AB(4,4*I+3) = sg(I)
ENDDO 
