MODULE FRAMES_AND_BOUNDARIES 
USE LEGENDRE_VERTICAL_OPTIONS_MODULE 
IMPLICIT NONE  
INTEGER,PARAMETER::BND_N= 1 
INTEGER,PARAMETER::FRM_N= 2 
CONTAINS  

FUNCTION GET_TOP_FRAME_P0D_0(e,e2,se,se2,t,p) RESULT(RES) 
	COMPLEX(REALPARM),INTENT(IN)::e,e2,se,se2,t, p 
	COMPLEX(REALPARM)::RES 
	COMPLEX(REALPARM)::a,b 
	a = (p+1.E+0_DP)/t
	b = t/(p+1.E+0_DP)
	IF (ABS(t)>FRAME_THRESHOLD) THEN 
		RES = (e*(1.E+0_DP-1.E+0_DP*e)*p-1.E+0_DP*e+1.E+0_DP)/((1.E+0&
&_DP*e2*p+1)*t)
	ELSEIF (ABS(a)>R_ONE) THEN 
		RES = (t*(t*(t*(t*(1.E+0_DP*se**2*t+se*((-1.E+0_DP*b*se)-6.E+0_DP&
&))+(6.E+0_DP*b+1.2E+1_DP)*se+9.E+0_DP)+((-1.2E+1_DP*b)-6.E&
&+0_DP)*se-9.E+0_DP*b-3.6E+1_DP)+3.6E+1_DP*b+5.4E+1_DP)-3.6E+&
&1_DP*b-3.6E+1_DP)/(t*(t*(4.8E+1_DP*se2*t-4.8E+1_DP*b*se2-7.2E&
&+1_DP)+7.2E+1_DP*b+7.2E+1_DP)-7.2E+1_DP*b-3.6E+1_DP)
	ELSE  
		RES = (t*(t*(t*(t*(1.E+0_DP*a*se**2*t+se*((-1.E+0_DP*se)-6.E+0_DP&
&*a))+(1.2E+1_DP*a+6.E+0_DP)*se+9.E+0_DP*a)+((-6.E+0_DP*a)-&
&1.2E+1_DP)*se-3.6E+1_DP*a-9.E+0_DP)+5.4E+1_DP*a+3.6E+1_DP)-3&
&.6E+1_DP*a-3.6E+1_DP)/(t*(t*(4.8E+1_DP*a*se2*t-4.8E+1_DP*se2-&
&7.2E+1_DP*a)+7.2E+1_DP*a+7.2E+1_DP)-3.6E+1_DP*a-7.2E+1_DP)
	ENDIF  
ENDFUNCTION 

FUNCTION GET_TOP_FRAME_P1D_0(e,e2,se,se2,t,p) RESULT(RES) 
	COMPLEX(REALPARM),INTENT(IN)::e,e2,se,se2,t, p 
	COMPLEX(REALPARM)::RES 
	COMPLEX(REALPARM)::a,b 
	a = (p+1.E+0_DP)/t
	b = t/(p+1.E+0_DP)
	IF (ABS(t)>FRAME_THRESHOLD) THEN 
		RES = ((e*((-1.E+0_DP*e)-1.E+0_DP)*p+1.E+0_DP*e+1)*t+e*(2.E+0_DP&
&-2.E+0_DP*e)*p+2.E+0_DP*e-2.E+0_DP)/((1.E+0_DP*e2*p+1)*t**&
&2)
	ELSEIF (ABS(a)>R_ONE) THEN 
		RES = (t*(t*(t*(t*(1.E+0_DP*se**2*t+se*((2.E+0_DP-1.E+0_DP*b)*&
&se-6.E+0_DP))+se*(6.E+0_DP*b-2.E+0_DP*b*se)+9.E+0_DP)+6.E+0_DP&
&*se-9.E+0_DP*b-1.8E+1_DP)-1.2E+1_DP*se+1.8E+1_DP*b+1.8E+1_DP&
&)+2.4E+1_DP*b*se-3.6E+1_DP*b)/(t*(t*(4.8E+1_DP*se2*t-4.8E+1_DP&
&*b*se2-7.2E+1_DP)+7.2E+1_DP*b+7.2E+1_DP)-7.2E+1_DP*b-3.6E+&
&1_DP)
	ELSE  
		RES = (t*(t*(t*(t*(1.E+0_DP*a*se**2*t+se*((2.E+0_DP*a-1.E+0_DP&
&)*se-6.E+0_DP*a))+se*(6.E+0_DP-2.E+0_DP*se)+9.E+0_DP*a)+6.E+0&
&_DP*a*se-1.8E+1_DP*a-9.E+0_DP)-1.2E+1_DP*a*se+1.8E+1_DP*a+1.&
&8E+1_DP)+2.4E+1_DP*se-3.6E+1_DP)/(t*(t*(4.8E+1_DP*a*se2*t-4.8&
&E+1_DP*se2-7.2E+1_DP*a)+7.2E+1_DP*a+7.2E+1_DP)-3.6E+1_DP*a-7&
&.2E+1_DP)
	ENDIF  
ENDFUNCTION 

FUNCTION GET_TOP_FRAME_P0D_1(e,e2,se,se2,t,p) RESULT(RES) 
	COMPLEX(REALPARM),INTENT(IN)::e,e2,se,se2,t, p 
	COMPLEX(REALPARM)::RES 
	COMPLEX(REALPARM)::a,b 
	a = (p+1.E+0_DP)/t
	b = t/(p+1.E+0_DP)
	IF (ABS(t)>FRAME_THRESHOLD) THEN 
		RES = (e*(1.E+0_DP*e-1.E+0_DP)*p-1.E+0_DP*e+1.E+0_DP)/(1.E+0_DP&
&*e2*p+1.E+0_DP)
	ELSEIF (ABS(a)>R_ONE) THEN 
		RES = (t*(t*(t*(t*(t*(se*(1.E+0_DP*b*se+6.E+0_DP)-1.E+0_DP*se*&
&*2*t)+((-6.E+0_DP*b)-1.2E+1_DP)*se-9.E+0_DP)+(1.2E+1_DP*b+6.E&
&+0_DP)*se+9.E+0_DP*b+3.6E+1_DP)-1.2E+1_DP*b*se-3.6E+1_DP*b-5&
&.4E+1_DP)+7.2E+1_DP*b+3.6E+1_DP)-7.2E+1_DP*b)/(t*(t*(4.8E+1_DP&
&*se2*t-4.8E+1_DP*b*se2-7.2E+1_DP)+7.2E+1_DP*b+7.2E+1_DP)-7.&
&2E+1_DP*b-3.6E+1_DP)
	ELSE  
		RES = (t*(t*(t*(t*(t*(se*(1.E+0_DP*se+6.E+0_DP*a)-1.E+0_DP*a*s&
&e**2*t)+((-1.2E+1_DP*a)-6.E+0_DP)*se-9.E+0_DP*a)+(6.E+0_DP*a+&
&1.2E+1_DP)*se+3.6E+1_DP*a+9.E+0_DP)-1.2E+1_DP*se-5.4E+1_DP*a&
&-3.6E+1_DP)+3.6E+1_DP*a+7.2E+1_DP)-7.2E+1_DP)/(t*(t*(4.8E+1_DP&
&*a*se2*t-4.8E+1_DP*se2-7.2E+1_DP*a)+7.2E+1_DP*a+7.2E+1_DP)-&
&3.6E+1_DP*a-7.2E+1_DP)
	ENDIF  
ENDFUNCTION 

FUNCTION GET_TOP_FRAME_P1D_1(e,e2,se,se2,t,p) RESULT(RES) 
	COMPLEX(REALPARM),INTENT(IN)::e,e2,se,se2,t, p 
	COMPLEX(REALPARM)::RES 
	COMPLEX(REALPARM)::a,b 
	a = (p+1.E+0_DP)/t
	b = t/(p+1.E+0_DP)
	IF (ABS(t)>FRAME_THRESHOLD) THEN 
		RES = ((e*(1.E+0_DP*e+1.E+0_DP)*p+1.E+0_DP*e+1)*t+e*(2.E+0_DP&
&*e-2.E+0_DP)*p+2.E+0_DP*e-2.E+0_DP)/((1.E+0_DP*e2*p+1)*t)
	ELSEIF (ABS(a)>R_ONE) THEN 
		RES = (t**2*(t*(t*(t*(se*((1.E+0_DP*b-2.E+0_DP)*se+6.E+0_DP)-1&
&.E+0_DP*se**2*t)+se*(2.E+0_DP*b*se-6.E+0_DP*b)-9.E+0_DP)-6.E+&
&0_DP*se+9.E+0_DP*b+1.8E+1_DP)+(1.2E+1_DP*b+1.2E+1_DP)*se-1.8&
&E+1_DP*b-1.8E+1_DP))/(t*(t*(4.8E+1_DP*se2*t-4.8E+1_DP*b*se2-7&
&.2E+1_DP)+7.2E+1_DP*b+7.2E+1_DP)-7.2E+1_DP*b-3.6E+1_DP)
	ELSE  
		RES = (t**2*(t*(t*(t*(se*((1.E+0_DP-2.E+0_DP*a)*se+6.E+0_DP*a)&
&-1.E+0_DP*a*se**2*t)+se*(2.E+0_DP*se-6.E+0_DP)-9.E+0_DP*a)-6.&
&E+0_DP*a*se+1.8E+1_DP*a+9.E+0_DP)+(1.2E+1_DP*a+1.2E+1_DP)*se&
&-1.8E+1_DP*a-1.8E+1_DP))/(t*(t*(4.8E+1_DP*a*se2*t-4.8E+1_DP*s&
&e2-7.2E+1_DP*a)+7.2E+1_DP*a+7.2E+1_DP)-3.6E+1_DP*a-7.2E+1_DP&
&)
	ENDIF  
ENDFUNCTION 

FUNCTION GET_BOTTOM_FRAME_P0D_0(e,e2,se,se2,t,q) RESULT(RES) 
	COMPLEX(REALPARM),INTENT(IN)::e,e2,se,se2,t, q 
	COMPLEX(REALPARM)::RES 
	COMPLEX(REALPARM)::a,b 
	a = (q+1.E+0_DP)/t
	b = t/(q+1.E+0_DP)
	IF (ABS(t)>FRAME_THRESHOLD) THEN 
		RES = ((1-1.E+0_DP*e)*q-1.E+0_DP*e+1.E+0_DP)/((1.E+0_DP*e*q+1&
&)*t)
	ELSEIF (ABS(a)>R_ONE) THEN 
		RES = (t*(3.E+0_DP-1.E+0_DP*se*t)-6.E+0_DP)/(t*(t*(1.E+0_DP*s&
&e*t-1.E+0_DP*b*se-3.E+0_DP)+3.E+0_DP*b+6.E+0_DP)-6.E+0_DP*b-&
&6.E+0_DP)
	ELSE  
		RES = (t*(3.E+0_DP*a-1.E+0_DP*a*se*t)-6.E+0_DP*a)/(t*(t*(1.E+0&
&_DP*a*se*t-1.E+0_DP*se-3.E+0_DP*a)+6.E+0_DP*a+3.E+0_DP)-6.E+&
&0_DP*a-6.E+0_DP)
	ENDIF  
ENDFUNCTION 

FUNCTION GET_BOTTOM_FRAME_P1D_0(e,e2,se,se2,t,q) RESULT(RES) 
	COMPLEX(REALPARM),INTENT(IN)::e,e2,se,se2,t, q 
	COMPLEX(REALPARM)::RES 
	COMPLEX(REALPARM)::a,b 
	a = (q+1.E+0_DP)/t
	b = t/(q+1.E+0_DP)
	IF (ABS(t)>FRAME_THRESHOLD) THEN 
		RES = (((1.E+0_DP*e+1.E+0_DP)*q-1.E+0_DP*e-1.E+0_DP)*t+(2.E+0&
&_DP*e-2.E+0_DP)*q-2.E+0_DP*e+2.E+0_DP)/((1.E+0_DP*e*q+1)*t**&
&2)
	ELSEIF (ABS(a)>R_ONE) THEN 
		RES = (t*(1.E+0_DP*se*t+(2.E+0_DP-2.E+0_DP*b)*se-3.E+0_DP)-4.&
&E+0_DP*b*se+6.E+0_DP*b)/(t*(t*(1.E+0_DP*se*t-1.E+0_DP*b*se-3.&
&E+0_DP)+3.E+0_DP*b+6.E+0_DP)-6.E+0_DP*b-6.E+0_DP)
	ELSE  
		RES = (t*(1.E+0_DP*a*se*t+(2.E+0_DP*a-2.E+0_DP)*se-3.E+0_DP*a&
&)-4.E+0_DP*se+6.E+0_DP)/(t*(t*(1.E+0_DP*a*se*t-1.E+0_DP*se-3.&
&E+0_DP*a)+6.E+0_DP*a+3.E+0_DP)-6.E+0_DP*a-6.E+0_DP)
	ENDIF  
ENDFUNCTION 

FUNCTION GET_BOTTOM_FRAME_P0D_1(e,e2,se,se2,t,q) RESULT(RES) 
	COMPLEX(REALPARM),INTENT(IN)::e,e2,se,se2,t, q 
	COMPLEX(REALPARM)::RES 
	COMPLEX(REALPARM)::a,b 
	a = (q+1.E+0_DP)/t
	b = t/(q+1.E+0_DP)
	IF (ABS(t)>FRAME_THRESHOLD) THEN 
		RES = ((1-1.E+0_DP*e)*q+e-1.E+0_DP)/(1.E+0_DP*e*q+1.E+0_DP)
	ELSEIF (ABS(a)>R_ONE) THEN 
		RES = (t*(t*((-1.E+0_DP*se*t)+2.E+0_DP*b*se+3.E+0_DP)-6.E+0_DP&
&*b-6.E+0_DP)+1.2E+1_DP*b)/(t*(t*(1.E+0_DP*se*t-1.E+0_DP*b*se&
&-3.E+0_DP)+3.E+0_DP*b+6.E+0_DP)-6.E+0_DP*b-6.E+0_DP)
	ELSE  
		RES = (t*(t*((-1.E+0_DP*a*se*t)+2.E+0_DP*se+3.E+0_DP*a)-6.E+0_DP&
&*a-6.E+0_DP)+1.2E+1_DP)/(t*(t*(1.E+0_DP*a*se*t-1.E+0_DP*se&
&-3.E+0_DP*a)+6.E+0_DP*a+3.E+0_DP)-6.E+0_DP*a-6.E+0_DP)
	ENDIF  
ENDFUNCTION 

FUNCTION GET_BOTTOM_FRAME_P1D_1(e,e2,se,se2,t,q) RESULT(RES) 
	COMPLEX(REALPARM),INTENT(IN)::e,e2,se,se2,t, q 
	COMPLEX(REALPARM)::RES 
	COMPLEX(REALPARM)::a,b 
	a = (q+1.E+0_DP)/t
	b = t/(q+1.E+0_DP)
	IF (ABS(t)>FRAME_THRESHOLD) THEN 
		RES = (((1.E+0_DP*e+1.E+0_DP)*q+1.E+0_DP*e+1)*t+(2.E+0_DP*e-2&
&.E+0_DP)*q+2.E+0_DP*e-2.E+0_DP)/((1.E+0_DP*e*q+1)*t)
	ELSEIF (ABS(a)>R_ONE) THEN 
		RES = (t**2*(1.E+0_DP*se*t+2.E+0_DP*se-3.E+0_DP))/(t*(t*(1.E+0&
&_DP*se*t-1.E+0_DP*b*se-3.E+0_DP)+3.E+0_DP*b+6.E+0_DP)-6.E+0_DP&
&*b-6.E+0_DP)
	ELSE  
		RES = (t**2*(1.E+0_DP*a*se*t+2.E+0_DP*a*se-3.E+0_DP*a))/(t*(t*&
&(1.E+0_DP*a*se*t-1.E+0_DP*se-3.E+0_DP*a)+6.E+0_DP*a+3.E+0_DP&
&)-6.E+0_DP*a-6.E+0_DP)
	ENDIF  
ENDFUNCTION 


SUBROUTINE OBTAIN_FIELD_AT_BOUNDARIES(h,e,se,p,q,eta,A,Ft,Fb) 
	REAL(REALPARM),INTENT(IN)::h 
	COMPLEX(REALPARM),INTENT(IN)::e(2),se(2),p(2),q(2) 
	COMPLEX(REALPARM),INTENT(IN)::eta,A(2) 
	COMPLEX(REALPARM),INTENT(INOUT)::Ft(0:1,3),Fb(0:1) 
	COMPLEX(REALPARM)::etah,etah2,t,p1,p2,q1,q2 
	COMPLEX(REALPARM)::C0,C1,C2 
 p1=p(1) 
 p2=p(2) 
 q1=q(1) 
 q2=q(2) 
 etah=eta*h 
 etah2=etah**2 
 t=etah/C_TWO 
IF (ABS(etah) <BORDER_THRESHOLD) THEN 
!TOP: Order 0 Derivative 0 
C0 = (1.E+0_DP*h*p1+1.E+0_DP*h)*q1+1.E+0_DP*h*p1+h
C1 = (5.E-1_DP*eta*h**2*p1+5.E-1_DP*eta*h**2)*q1-5.E-1_DP*eta*&
&h**2*p1-5.E-1_DP*eta*h**2
C2 = ((-2.E+0_DP*eta*h**2*p1)-2.E+0_DP*eta*h**2)*q1
Ft(0,1) = A(1)*(se(2)*C2+se(1)*C1+C0)

C0 = (1.E+0_DP*h*p2+1.E+0_DP*h)*q2+1.E+0_DP*h*p2+h
C1 = (5.E-1_DP*eta*h**2*p2+5.E-1_DP*eta*h**2)*q2-5.E-1_DP*eta*&
&h**2*p2-5.E-1_DP*eta*h**2
C2 = ((-2.E+0_DP*eta*h**2*p2)-2.E+0_DP*eta*h**2)*q2
Ft(0,2) = A(2)*(se(2)*C2+se(1)*C1+C0)

!TOP: Order 0 Derivative 1 

C0 = (1.E+0_DP*eta*h*p2+1.E+0_DP*eta*h)*q2-1.E+0_DP*eta*h*p2-1&
&.E+0_DP*eta*h
C1 = (5.E-1_DP*eta**2*h**2*p2+5.E-1_DP*eta**2*h**2)*q2+5.E-1_DP&
&*eta**2*h**2*p2+5.E-1_DP*eta**2*h**2
C2 = ((-2.E+0_DP*eta**2*h**2*p2)-2.E+0_DP*eta**2*h**2)*q2
Ft(0,3) = -A(2)*(se(2)*C2+se(1)*C1+C0)

!TOP: Order 1 Derivative 0 
C0 = ((-3.E+0_DP*h*p1)-3.E+0_DP*h)*q1+1.E+0_DP*h*p1+h
C1 = ((5.E-1_DP*etah-1.E+0_DP)*h*p1+(5.E-1_DP*etah-1.E+0_DP)*&
&h)*q1+((-5.E-1_DP*etah)-1.E+0_DP)*h*p1+((-5.E-1_DP*etah)-1.E+0&
&_DP)*h
C2 = ((2.E+0_DP*etah+4.E+0_DP)*h*p1+(2.E+0_DP*etah+4.E+0_DP)*&
&h)*q1
Ft(1,1) = A(1)*(se(2)*C2+se(1)*C1+C0)

C0 = ((-3.E+0_DP*h*p2)-3.E+0_DP*h)*q2+1.E+0_DP*h*p2+h
C1 = ((5.E-1_DP*etah-1.E+0_DP)*h*p2+(5.E-1_DP*etah-1.E+0_DP)*&
&h)*q2+((-5.E-1_DP*etah)-1.E+0_DP)*h*p2+((-5.E-1_DP*etah)-1.E+0&
&_DP)*h
C2 = ((2.E+0_DP*etah+4.E+0_DP)*h*p2+(2.E+0_DP*etah+4.E+0_DP)*&
&h)*q2
Ft(1,2) = A(2)*(se(2)*C2+se(1)*C1+C0)

!TOP: Order 1 Derivative 1 

C0 = ((-3.E+0_DP*etah*p2)-3.E+0_DP*etah)*q2-1.E+0_DP*etah*p2-1&
&.E+0_DP*etah
C1 = (etah*(5.E-1_DP*etah-1.E+0_DP)*p2+etah*(5.E-1_DP*etah-1.E&
&+0_DP))*q2+etah*(5.E-1_DP*etah+1.E+0_DP)*p2+etah*(5.E-1_DP*et&
&ah+1)
C2 = (etah*(2.E+0_DP*etah+4.E+0_DP)*p2+etah*(2.E+0_DP*etah+4.E&
&+0_DP))*q2
Ft(1,3) = -A(2)*(se(2)*C2+se(1)*C1+C0)

!BOTTOM: Order 0 Derivative 0 
C0 = (1.E+0_DP*h*p2+1.E+0_DP*h)*q2+1.E+0_DP*h*p2+h
C1 = (5.E-1_DP*eta*h**2*p2-5.E-1_DP*eta*h**2)*q2+5.E-1_DP*eta*&
&h**2*p2-5.E-1_DP*eta*h**2
C2 = (-2.E+0_DP*eta*h**2*p2*q2)-2.E+0_DP*eta*h**2*p2
Fb(0) = A(2)*(se(2)*C2+se(1)*C1+C0)

!BOTTOM: Order 0 Derivative 1 
!BOTTOM: Order 1 Derivative 0 
C0 = (3.E+0_DP*h*p2-1.E+0_DP*h)*q2+3.E+0_DP*h*p2-1.E+0_DP*h
C1 = ((1.E+0_DP-5.E-1_DP*etah)*h*p2+(5.E-1_DP*etah+1.E+0_DP)*&
&h)*q2+(1.E+0_DP-5.E-1_DP*etah)*h*p2+(5.E-1_DP*etah+1)*h
C2 = ((-2.E+0_DP*etah)-4.E+0_DP)*h*p2*q2+((-2.E+0_DP*etah)-4.E&
&+0_DP)*h*p2
Fb(1) = A(2)*(se(2)*C2+se(1)*C1+C0)

!BOTTOM: Order 1 Derivative 1 
ELSE 
!TOP: Order 0 Derivative 0 
C0 = (1.E+0_DP*p1+1)/eta
C1 = ((1.E+0_DP*p1+1.E+0_DP)*q1-1.E+0_DP*p1-1.E+0_DP)/eta
C2 = (((-1.E+0_DP*p1)-1.E+0_DP)*q1)/eta
Ft(0,1) = A(1)*(e(2)*C2+e(1)*C1+C0)

C0 = (1.E+0_DP*p2+1)/eta
C1 = ((1.E+0_DP*p2+1.E+0_DP)*q2-1.E+0_DP*p2-1.E+0_DP)/eta
C2 = (((-1.E+0_DP*p2)-1.E+0_DP)*q2)/eta
Ft(0,2) = A(2)*(e(2)*C2+e(1)*C1+C0)

!TOP: Order 0 Derivative 1 

C0 = (-1.E+0_DP*p2)-1.E+0_DP
C1 = (1.E+0_DP*p2+1)*q2+p2+1.E+0_DP
C2 = ((-1.E+0_DP*p2)-1.E+0_DP)*q2
Ft(0,3) = -A(2)*(e(2)*C2+e(1)*C1+C0)

!TOP: Order 1 Derivative 0 
C0 = ((2.E+0_DP-1.E+0_DP*etah)*h*p1+(2.E+0_DP-1.E+0_DP*etah)*&
&h)/etah2
C1 = (((1.E+0_DP*etah-2.E+0_DP)*h*p1+(1.E+0_DP*etah-2.E+0_DP)&
&*h)*q1+((-1.E+0_DP*etah)-2.E+0_DP)*h*p1+((-1.E+0_DP*etah)-2.E+&
&0_DP)*h)/etah2
C2 = (((1.E+0_DP*etah+2.E+0_DP)*h*p1+(1.E+0_DP*etah+2.E+0_DP)&
&*h)*q1)/etah2
Ft(1,1) = A(1)*(e(2)*C2+e(1)*C1+C0)

C0 = ((2.E+0_DP-1.E+0_DP*etah)*h*p2+(2.E+0_DP-1.E+0_DP*etah)*&
&h)/etah2
C1 = (((1.E+0_DP*etah-2.E+0_DP)*h*p2+(1.E+0_DP*etah-2.E+0_DP)&
&*h)*q2+((-1.E+0_DP*etah)-2.E+0_DP)*h*p2+((-1.E+0_DP*etah)-2.E+&
&0_DP)*h)/etah2
C2 = (((1.E+0_DP*etah+2.E+0_DP)*h*p2+(1.E+0_DP*etah+2.E+0_DP)&
&*h)*q2)/etah2
Ft(1,2) = A(2)*(e(2)*C2+e(1)*C1+C0)

!TOP: Order 1 Derivative 1 

C0 = ((etah-2.E+0_DP)*p2+1.E+0_DP*etah-2.E+0_DP)/etah
C1 = (((1.E+0_DP*etah-2.E+0_DP)*p2+etah-2.E+0_DP)*q2+(etah+2.E&
&+0_DP)*p2+1.E+0_DP*etah+2.E+0_DP)/etah
C2 = (((1.E+0_DP*etah+2.E+0_DP)*p2+etah+2.E+0_DP)*q2)/etah
Ft(1,3) = -A(2)*(e(2)*C2+e(1)*C1+C0)

!BOTTOM: Order 0 Derivative 0 
C0 = (1.E+0_DP*q2+1)/eta
C1 = ((1.E+0_DP*p2-1.E+0_DP)*q2+1.E+0_DP*p2-1.E+0_DP)/eta
C2 = ((-1.E+0_DP*p2*q2)-1.E+0_DP*p2)/eta
Fb(0) = A(2)*(e(2)*C2+e(1)*C1+C0)

!BOTTOM: Order 0 Derivative 1 
!BOTTOM: Order 1 Derivative 0 
C0 = ((1.E+0_DP*etah-2.E+0_DP)*h*q2+(1.E+0_DP*etah-2.E+0_DP)*&
&h)/etah2
C1 = (((2.E+0_DP-1.E+0_DP*etah)*h*p2+(1.E+0_DP*etah+2.E+0_DP)&
&*h)*q2+(2.E+0_DP-1.E+0_DP*etah)*h*p2+(1.E+0_DP*etah+2.E+0_DP)&
&*h)/etah2
C2 = (((-1.E+0_DP*etah)-2.E+0_DP)*h*p2*q2+((-1.E+0_DP*etah)-2.&
&E+0_DP)*h*p2)/etah2
Fb(1) = A(2)*(e(2)*C2+e(1)*C1+C0)

!BOTTOM: Order 1 Derivative 1 
ENDIF 
ENDSUBROUTINE 
ENDMODULE 
