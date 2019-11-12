
PURE FUNCTION  CONVERT_COEFFS_FOR_G_0 (A, y1, y2) RESULT(U) 
COMPLEX(DP),INTENT(IN) :: A(0:MAX_COS_ORDER) 
REAL(DP), INTENT(IN) :: y1, y2 
COMPLEX(DP):: U(1: G_0_COEFFS_LEN ) 
REAL(DP):: l, g 

l = y1-y2
g = y2/l

U(1) = (l*((g*((-A(3)*6.E+1_DP*g)-A(3)*6.E+1_DP&
	&+A(2)*1.2E+1_DP)-A(3)*1.2E+1_DP+A(2)*6.E+0_DP-A(1)*2.E+0_DP)*l&
	&+A(3)*1.2E+2_DP*g+A(3)*6.E+1_DP-A(2)*1.2E+1_DP)-A(3)*7.21875E+1_DP)/l**3
U(2) = -(2.8125E+0_DP*A(3))/l**3
U(3) = -(9.375E-1_DP*A(3))/l**3
U(4) = (9.375E-1_DP*A(3))/l**3
U(5) = (1.875E+0_DP*A(3))/l**3
U(6) = (l*((g*(A(3)*6.E+1_DP*g+A(3)*6.E+1_DP-A(2)&
	&*1.2E+1_DP)+A(3)*1.2E+1_DP-A(2)*6.E+0_DP+A(1)*2.E+0_DP)*l-A(3)&
	&*1.2E+2_DP*g-A(3)*6.E+1_DP+A(2)*1.2E+1_DP)+A(3)*7.3125E+1_DP)/l**3
U(7) = -(1.875E+0_DP*A(3))/l**3
U(8) = (1.875E+0_DP*A(3))/l**3
U(9) = (((-A(3)*6.E+1_DP*g)-A(3)*3.E+1_DP+A(2)*6.E&
	&+0_DP)*l+A(3)*6.E+1_DP)/l**3
U(10) = ((A(3)*1.5E+1_DP*g+A(3)&
	&*7.5E+0_DP-1.4999999999999997E+0_DP*A(2))*l-A(3)*1.5E+1_DP)/l**3
U(11) = ((A(3)*4.5E+1_DP*g+A(3)*2.25E+1_DP-A(2)&
	&*4.5E+0_DP)*l-A(3)*4.5E+1_DP)/l**3
U(12) = (((-A(3)*1.5E+1_DP*g)-A(3)&
	&*7.5E+0_DP+1.4999999999999997E+0_DP*A(2))*l+A(3)*1.5E+1_DP)/l**3
U(13) = ((A(3)*1.5E+1_DP*g+A(3)&
	&*7.5E+0_DP-1.4999999999999997E+0_DP*A(2))*l-A(3)*1.5E+1_DP)/l**3
U(14) = -(2.8125E+0_DP*A(3))/l**3
U(15) = (2.8125E+0_DP*A(3))/l**3
U(16) = -(A(3)*1.40625E+1_DP)/l**3
U(17) = -(9.375E-1_DP*A(3))/l**3
U(18) = -(A(3)*5.625E+0_DP)/l**3
U(19) = (A(3)*5.625E+0_DP)/l**3
U(20) = (A(3)*5.625E+0_DP)/l**3
U(21) = (A(3)*9.375E+0_DP)/l**3
ENDFUNCTION 


PURE FUNCTION  CALCULATE_ANALYTICALLY_G_0 (S0_X, S0_Y, S0_Z, SC_X, SC_Y, SC_Z, U)& 
			& RESULT(RES) 
REAL(DP), INTENT(IN)::S0_X, S0_Y, S0_Z 
REAL(DP), INTENT(IN)::SC_X(PMAX,2), SC_Y(PMAX,2), SC_Z(PMAX,2) 
COMPLEX(DP),INTENT(IN)::U(1: G_0_COEFFS_LEN ) 
COMPLEX(DP)::RES 
RES = (SC_X(2,2)*U(13)*S0_y+SC_Y(3,1)*SC_X(3,2)&
	&*U(21)+SC_Y(1,1)*SC_X(3,2)*U(19)+SC_Y(2,1)*SC_X(2,2)*U(11)&
	&+SC_X(1,2)*SC_Y(3,1)*U(8)+SC_Y(1,1)*SC_X(1,2)*U(6))*S0_z+SC_Z(2,1)*SC_X(2,2)&
	&*U(12)*S0_y+SC_Z(2,1)*SC_Y(3,1)*SC_X(3,2)*U(20)+SC_Y(1,1)&
	&*SC_Z(2,1)*SC_X(3,2)*U(18)+SC_X(3,1)*SC_Z(3,1)*SC_Y(3,2)*U(17)&
	&+SC_Z(1,1)*SC_X(3,1)*SC_Y(3,2)*U(16)+SC_Y(1,2)*SC_X(3,1)*SC_Z(3,1)&
	&*U(15)+SC_Z(1,1)*SC_Y(1,2)*SC_X(3,1)*U(14)+SC_Y(2,1)*SC_Z(2,1)*SC_X(2,2)&
	&*U(10)+SC_Z(1,1)*SC_X(2,1)*SC_Y(2,2)*U(9)+SC_X(1,2)*SC_Z(2,1)&
	&*SC_Y(3,1)*U(7)+SC_Y(1,1)*SC_X(1,2)*SC_Z(2,1)*U(5)+SC_X(1,1)*SC_Z(3,1)&
	&*SC_Y(3,2)*U(4)+SC_X(1,1)*SC_Z(1,1)*U(3)*SC_Y(3,2)+SC_X(1,1)&
	&*SC_Y(1,2)*U(2)*SC_Z(3,1)+U(1)*SC_X(1,1)*SC_Z(1,1)*SC_Y(1,2)
ENDFUNCTION 
