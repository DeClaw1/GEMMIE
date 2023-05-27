!TOP: Order 0 Derivative 0 
C0 = (p1+1)/eta
C1 = ((p1+1)*(q1-1))/eta
C2 = -((p1+1)*q1)/eta
Ft(0,1) = A(1)*(e(2)*C2+e(1)*C1+C0)

C0 = (p2+1)/eta
C1 = ((p2+1)*(q2-1))/eta
C2 = -((p2+1)*q2)/eta
Ft(0,2) = A(2)*(e(2)*C2+e(1)*C1+C0)

!TOP: Order 0 Derivative 1 

C0 = (-p2)-1
C1 = (p2+1)*(q2+1)
C2 = -(p2+1)*q2
Ft(0,3) = -A(2)*(e(2)*C2+e(1)*C1+C0)

!TOP: Order 1 Derivative 0 
C0 = -((etah-2)*h*(p1+1))/etah2
C1 = (h*(p1+1)*(etah*q1-2*q1-etah-2))/etah2
C2 = ((etah+2)*h*(p1+1)*q1)/etah2
Ft(1,1) = A(1)*(e(2)*C2+e(1)*C1+C0)

C0 = -((etah-2)*h*(p2+1))/etah2
C1 = (h*(p2+1)*(etah*q2-2*q2-etah-2))/etah2
C2 = ((etah+2)*h*(p2+1)*q2)/etah2
Ft(1,2) = A(2)*(e(2)*C2+e(1)*C1+C0)

!TOP: Order 1 Derivative 1 

C0 = ((etah-2)*(p2+1))/etah
C1 = ((p2+1)*(etah*q2-2*q2+etah+2))/etah
C2 = ((etah+2)*(p2+1)*q2)/etah
Ft(1,3) = -A(2)*(e(2)*C2+e(1)*C1+C0)

!BOTTOM: Order 0 Derivative 0 
C0 = (q2+1)/eta
C1 = ((p2-1)*(q2+1))/eta
C2 = -(p2*(q2+1))/eta
Fb(0) = A(2)*(e(2)*C2+e(1)*C1+C0)

!BOTTOM: Order 0 Derivative 1 
!BOTTOM: Order 1 Derivative 0 
C0 = ((etah-2)*h*(q2+1))/etah2
C1 = -(h*(etah*p2-2*p2-etah-2)*(q2+1))/etah2
C2 = -((etah+2)*h*p2*(q2+1))/etah2
Fb(1) = A(2)*(e(2)*C2+e(1)*C1+C0)

!BOTTOM: Order 1 Derivative 1 
